"""Two dated lidar height models of one area, from the public USGS 1/3 arc-second editions.

USGS keeps old editions of each one-degree tile, and with each a map of the surveys it was made from and their flight dates.
For every pixel this takes the oldest and the newest lidar survey found in any edition. Pixels without two are left empty.
Heights are read at half resolution, about 20 m.
"""
import os
import re
import sqlite3
from datetime import date

import numpy as np
import rasterio
import requests
import shapely
from pyproj import Transformer
from rasterio.features import rasterize
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject, transform_bounds

S3 = "https://prd-tnm.s3.amazonaws.com/"
AGENT = "ground-motion-research/1.0"
CELL = 20                                       # metres
GAP = 365                                       # least days between the two flights
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_USERAGENT=AGENT, GDAL_HTTP_TIMEOUT="60", GDAL_HTTP_MAX_RETRY="4",
                  GDAL_HTTP_RETRY_DELAY="3")


def get(url):
    for k in range(4):
        try:
            r = requests.get(url, headers={"User-Agent": AGENT}, timeout=90)
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if k == 3:
                raise


def grid(box):
    """A 20 m UTM grid over west, south, east, north in degrees: EPSG code, transform, shape."""
    epsg = 26900 + int((box[0] + box[2]) / 2 // 6 + 31)
    x0, y0, x1, y1 = (round(v / CELL) * CELL for v in transform_bounds(4326, epsg, *box))
    return epsg, from_origin(x0, y1, CELL, CELL), ((y1 - y0) // CELL, (x1 - x0) // CELL)


def lonlat(g, i, j):
    epsg, t, _ = g
    return Transformer.from_crs(epsg, 4326, always_xy=True).transform(t.c + (np.asarray(j) + .5) * CELL, t.f - (np.asarray(i) + .5) * CELL)


def editions(tile):
    """Every edition of a tile that has a survey map, oldest first: name, height file, survey map."""
    out = []
    for kind in ("historical", "current"):
        x = get(f"{S3}?list-type=2&prefix=StagedProducts/Elevation/13/TIFF/{kind}/{tile}/").decode()
        keys = re.findall(r"<Key>([^<]+)</Key>", x)
        out += [(k.split("/")[-1][:-5], S3 + k[:-5] + ".tif", S3 + k) for k in keys if k.endswith(".gpkg") and k[:-5] + ".tif" in keys]
    return out


def surveys(path):
    """The lidar surveys on an edition's survey map: outline in degrees, name, first and last day."""
    c = sqlite3.connect(path)
    t, = c.execute("select table_name from gpkg_contents where data_type='features'").fetchone()
    names = [r[1].lower() for r in c.execute(f'pragma table_info("{t}")')]
    out = []
    for row in c.execute(f'select * from "{t}"'):
        r = dict(zip(names, row))
        g = r.get("geom") or r.get("shape")
        if "p_method" in r:
            lidar, a, b, name = "lidar" in str(r["p_method"]).lower(), str(r.get("collect_start"))[:10], str(r.get("collect_end"))[:10], r.get("workpackage")
        else:
            y = str(r.get("s_date"))[:4]
            lidar, a, b, name = str(r.get("pmethod")) == "7", y + "-01-01", y + "-12-31", None
        if not (lidar and g and re.match(r"(19|20)\d\d-", a) and re.match(r"(19|20)\d\d-", b)):
            continue
        head = 8 + (0, 32, 48, 48, 64)[g[3] >> 1 & 7]
        out.append((shapely.make_valid(shapely.from_wkb(g[head:])), name or "unnamed lidar " + a[:4], date.fromisoformat(a), date.fromisoformat(b)))
    return out


def choose(day, sign):
    """For each pixel the edition with the smallest sign * day, within a year, using as few editions as possible. -1: none."""
    d = np.where(day == 0, np.inf, sign * day.astype("f8"))
    good = np.isfinite(d) & (d <= d.min(0) + 365)
    out = np.full(day.shape[1:], -1, "i2")
    while True:
        n = [(good[k] & (out < 0)).sum() for k in range(len(d))]
        k = len(n) - 1 - int(np.argmax(n[::-1]))
        if n[k] == 0:
            return out
        out[good[k] & (out < 0)] = k


def heights(url, g, cache):
    """One edition on the grid, at half resolution."""
    if cache.exists():
        return np.load(cache)
    epsg, t, shape = g
    out = np.full(shape, np.nan, "f4")
    b = transform_bounds(epsg, 4269, t.c, t.f - shape[0] * CELL, t.c + shape[1] * CELL, t.f)
    with rasterio.open("/vsicurl/" + url, overview_level=0) as s:
        w = rasterio.windows.from_bounds(max(b[0] - .01, s.bounds.left), max(b[1] - .01, s.bounds.bottom), min(b[2] + .01, s.bounds.right),
                                         min(b[3] + .01, s.bounds.top), s.transform).round_offsets().round_lengths()
        a = s.read(1, window=w).astype("f4")
        a[a < -1000] = np.nan
        reproject(a, out, src_transform=s.window_transform(w), src_crs=s.crs, dst_transform=t, dst_crs=f"EPSG:{epsg}", src_nodata=np.nan,
                  dst_nodata=np.nan, resampling=Resampling.bilinear)
    np.save(cache, out)
    return out


def fetch(box, work):
    """old and new heights on the grid, a survey number for each pixel in both, and the list of surveys and editions."""
    work.mkdir(parents=True, exist_ok=True)
    g = grid(box)
    epsg, t, shape = g
    to = Transformer.from_crs(4269, epsg, always_xy=True)
    old, new = np.full(shape, np.nan, "f4"), np.full(shape, np.nan, "f4")
    which = np.full((2,) + shape, -1, "i2")
    used, files = [], []
    i, j = np.mgrid[:shape[0]:50, :shape[1]:50]
    lon, lat = lonlat(g, i, j)
    for tile in sorted({f"n{int(np.floor(a)) + 1:02d}w{-int(np.floor(o)):03d}" for a, o in zip(lat.ravel(), lon.ravel())}):
        n, w = int(tile[1:3]), int(tile[4:])
        here = rasterize([(shapely.transform(shapely.segmentize(shapely.box(-w, n - 1, -w + 1, n), .05), lambda p: np.column_stack(to.transform(*p.T))), 1)],
                         shape, transform=t).astype(bool)
        if not here.any():
            continue
        cut = tuple(slice(np.flatnonzero(here.any(k))[0], np.flatnonzero(here.any(k))[-1] + 1) for k in (1, 0))
        part = here[cut].shape
        eds, first, last, ids = editions(tile), [], [], []
        for name, _, u in eds:
            p = work / (name + ".gpkg")
            if not p.exists():
                p.write_bytes(get(u))
            m = np.full(part, -1, "i2")
            a, b = np.zeros(part, "i4"), np.zeros(part, "i4")
            for geom, label, d0, d1 in surveys(p):
                q = rasterize([(shapely.transform(geom, lambda v: np.column_stack(to.transform(*v.T))), 1)], shape, transform=t).astype(bool)[cut] & here[cut]
                if q.any():
                    s = (label, str(d0), str(d1))
                    if s not in used:
                        used.append(s)
                    m[q], a[q], b[q] = used.index(s), d0.toordinal(), d1.toordinal()
            ids.append(m), first.append(a), last.append(b)
        if not eds:
            continue
        ids, first, last = np.array(ids), np.array(first), np.array(last)
        eo, en = choose(last, 1), choose(first, -1)
        take = lambda a, e: np.take_along_axis(a, np.maximum(e, 0)[None].astype("i8"), 0)[0]
        ok = (eo >= 0) & (en >= 0) & (take(first, en) - take(last, eo) >= GAP)
        for e, z, k in ((eo, old, 0), (en, new, 1)):
            which[k][cut][ok] = take(ids, e)[ok]
            for v in np.unique(e[ok]):
                q = ok & (e == v)
                if q.sum() * CELL ** 2 < 1e6:           # not worth a download
                    continue
                files.append((("old", "new")[k], eds[v][0], round(q.sum() * CELL ** 2 / 1e6)))
                print(*files[-1], "km2", flush=True)
                z[cut][q] = heights(eds[v][1], g, work / f"{eds[v][0]}_{shape[0]}_{shape[1]}_{int(t.c)}_{int(t.f)}.npy")[cut][q]
    bad = ~(np.isfinite(old) & np.isfinite(new))
    old[bad] = new[bad] = np.nan
    which[:, bad] = -1
    return g, old, new, which, used, files


COVER = ("https://dmsdata.cr.usgs.gov/geoserver/ows?service=WCS&version=2.0.1&request=GetCoverage&format=image/geotiff"
         "&coverageId=mrlc_download__NLCD_{}_Land_Cover_L48&subset=X({:.0f},{:.0f})&subset=Y({:.0f},{:.0f})")


def cover(year, g, work):
    """National land cover (NLCD, 30 m) on the grid. 11 is open water, 31 bare ground."""
    epsg, t, shape = g
    p = work / f"nlcd_{year}_{shape[0]}_{shape[1]}_{int(t.c)}_{int(t.f)}.tif"
    if not p.exists():
        b = transform_bounds(epsg, 5070, t.c, t.f - shape[0] * CELL, t.c + shape[1] * CELL, t.f)
        p.write_bytes(get(COVER.format(year, b[0] - 500, b[2] + 500, b[1] - 500, b[3] + 500)))
    out = np.zeros(shape, "u1")
    with rasterio.open(p) as s:
        reproject(s.read(1), out, src_transform=s.transform, src_crs=s.crs, dst_transform=t, dst_crs=f"EPSG:{epsg}", resampling=Resampling.nearest)
    return out
