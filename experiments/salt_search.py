"""List the places in a region that sink fastest against their surroundings, over years. docs/salt-search.md

    export PYTHONPATH=.:experiments
    python experiments/salt_search.py known                       # opened scenes used for tuning
    python experiments/salt_search.py bare <sealed.json> <regions.json>     # copies names and the area to search, nothing else
    python experiments/salt_search.py seen <sealed.json>          # for the referee: how much of each region is measured, never how it moves
    python experiments/salt_search.py find <regions.json>         # one run; writes the list of finds

Motion is NASA's OPERA velocity from Sentinel-1 (opera.py). OpenStreetMap is asked only for landfills, quarries and heaps.
"""
import json
import os
import sys
import time
import urllib.parse
import urllib.request

import numpy as np
import shapely
from pyproj import Transformer

import opera
from biondi import velocity_field as vf
from old_mines import pool, slug

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
STEP, SIZE = 3, vf.SIZES[1]                          # tile pixels averaged; disc 300 m, ring 600 to 1200 m
LEAST, APART, MOST, WASTE = 12., 1000, 10, 250      # mm per year; spacing (m); list length; distance from mapped waste or pits (m)
SHARE = .5                                          # the second direction is used if it measures at least this share of what the better one does
OPEN = {"Carlsbad": [-105.2, 31.2, -102.4, 33.6], "Daisetta": [-94.9, 30.0, -94.4, 30.4], "Boulder-Weld": [-105.3, 39.85, -104.8, 40.25],
        "Colorado Springs": [-105.0, 38.7, -104.6, 39.05]}


def lonlat(row, col, rows, cols):
    """Middle of a coarse pixel."""
    r, c = row * STEP + STEP / 2 + 256 * rows[0], col * STEP + STEP / 2 + 256 * cols[0]
    return c / opera.SIZE * 360 - 180, np.degrees(np.arctan(np.sinh(2 * np.pi * (.5 - r / opera.SIZE))))


def scene(area):
    """Sinking against the ring at every place in the area, the smaller of the directions that see the region."""
    a, b, c, d = area.bounds
    far = .04
    (r0, r1), (c0, c1) = opera.pixel([d + far, b - far], [a - far, c + far])
    rows, cols = (range(int(p // 256), int(q // 256) + 1) for p, q in ((r0, r1), (c0, c1)))
    pixel = float(opera.metres((b + d) / 2)) * STEP
    views = {w: vf.coarse(opera.velocity(w, rows, cols), STEP) for w in ("asc", "desc")}
    row, col = np.mgrid[:views["asc"].shape[0], :views["asc"].shape[1]]
    lon, lat = lonlat(row, col, rows, cols)
    shapely.prepare(area)
    inside = shapely.contains_xy(area, lon, lat)
    seen = {w: float(np.isfinite(v)[inside].mean()) for w, v in views.items()}
    use = [w for w in views if seen[w] > 0 and seen[w] >= SHARE * max(seen.values())]
    sink = np.min([-vf.against_ring(views[w], pixel, SIZE) for w in use], 0) if use else np.full(inside.shape, np.nan)
    return {"sink": np.where(inside, sink, np.nan), "lon": lon, "lat": lat, "pixel": pixel, "views": use, "seen": seen}


def waste(box):
    """Mapped landfills, quarries, heaps and tailings ponds: (kind, outline in degrees)."""
    a, b, c, d = box
    at = f"({b - .01},{a - .01},{d + .01},{c + .01})"
    q = "[out:json][timeout:120];(" + "".join(f'{t}["landuse"~"^(landfill|quarry)$"]{at};{t}["man_made"~"^(spoil_heap|tailings_pond)$"]{at};' for t in ("way", "relation")) + ");out geom;"
    for i in range(6):
        try:
            req = urllib.request.Request("https://overpass-api.de/api/interpreter", urllib.parse.urlencode({"data": q}).encode(), {"User-Agent": "ground-motion-research/1.0"})
            got = json.load(urllib.request.urlopen(req, timeout=150))
            if "remark" not in got:
                break
        except (OSError, ValueError):
            pass
        time.sleep(10 * (i + 1))
    else:
        raise OSError("no answer from OpenStreetMap")
    out = []
    for e in got["elements"]:
        t = e.get("tags", {})
        for w in [e] if "geometry" in e else [m for m in e.get("members", []) if m.get("role") != "inner" and "geometry" in m]:
            p = [(q["lon"], q["lat"]) for q in w["geometry"] if q]
            if len(p) > 1:
                out.append((t.get("landuse") or t.get("man_made"), shapely.make_valid(shapely.Polygon(p)) if len(p) > 3 and p[0] == p[-1] else shapely.LineString(p)))
    return out


def finds(m, heaps):
    """Places at or above LEAST, strongest first: (listed, dropped). The score is mm per year."""
    from biondi import sag_field as sf
    good, dropped = [], []
    for s, r, c in sf.peaks(m["sink"], m["pixel"], APART, LEAST):
        lon, lat = float(m["lon"][r, c]), float(m["lat"][r, c])
        flat = Transformer.from_crs("EPSG:4326", f"+proj=aeqd +lat_0={lat} +lon_0={lon}", always_xy=True)
        near = shapely.box(lon - .02, lat - .02, lon + .02, lat + .02)
        on = sorted({k for k, g in heaps if g.intersects(near) and shapely.transform(g, flat.transform, interleaved=False).distance(shapely.Point(0, 0)) <= WASTE})
        row = {"score": round(s, 1), "lat": round(lat, 5), "lon": round(lon, 5)}
        if on:
            dropped.append(row | {"why": on})
        elif len(good) < MOST:
            good.append(row)
        else:
            dropped.append(row | {"why": ["list full"]})
    return good, dropped


def weaker(m, least=6., most=20):
    """The strongest places below the cut-off, kept for looking at afterwards."""
    from biondi import sag_field as sf
    got = [p for p in sf.peaks(m["sink"], m["pixel"], APART, least) if p[0] < LEAST][:most]
    return [{"score": round(s, 1), "lat": round(float(m["lat"][r, c]), 5), "lon": round(float(m["lon"][r, c]), 5)} for s, r, c in got]


def near_waste(m, heaps):
    """Places the list would refuse: within WASTE metres of mapped waste or pits."""
    lon, lat = m["lon"], m["lat"]
    mid = Transformer.from_crs("EPSG:4326", f"+proj=laea +lat_0={lat.mean()} +lon_0={lon.mean()}", always_xy=True)
    x, y = mid.transform(lon, lat)
    out = np.zeros(lon.shape, bool)
    for _, g in heaps:
        g = shapely.transform(g, mid.transform, interleaved=False).buffer(WASTE)
        a, b, c, d = g.bounds
        q = np.flatnonzero((x[x.shape[0] // 2] >= a - 2000) & (x[x.shape[0] // 2] <= c + 2000))
        p = np.flatnonzero((y[:, y.shape[1] // 2] >= b - 2000) & (y[:, y.shape[1] // 2] <= d + 2000))
        if len(p) and len(q):
            cut = np.s_[p[0]:p[-1] + 1, q[0]:q[-1] + 1]
            out[cut] |= shapely.contains_xy(g, x[cut], y[cut])
    return out


def polygon(ring):
    return shapely.make_valid(shapely.Polygon(ring))


def search(area):
    m = scene(area)
    heaps = waste(area.bounds)
    good, dropped = finds(m, heaps)
    ok = np.isfinite(m["sink"])
    m["usable"] = ok & ~near_waste(m, heaps)
    book = {"views": m["views"], "seen": {k: round(v, 2) for k, v in m["seen"].items()}, "searched_km2": round(float(ok.sum()) * m["pixel"] ** 2 / 1e6),
            "listed": good, "dropped": dropped, "weaker_not_scored": weaker(m)}
    return m, book


def known():
    out = {}
    for name, box in OPEN.items():
        out[name] = search(shapely.box(*box))[1]
        print(name, json.dumps(out[name]), flush=True)
    json.dump(out, open(os.path.join(OUT, "salt_known.json"), "w"), indent=1)


def strip(path, out):
    """Only the name and the area to search; prints counts, no names."""
    rows = [{"name": slug(r["region"]), "area_wgs84": r["area_wgs84"]} for r in pool(path)]
    if len({r["name"] for r in rows}) != len(rows):
        sys.exit("two regions share a name")
    json.dump({"regions": rows}, open(out, "w"), indent=1)
    print(len(rows), "regions")


def seen(path):
    for r in pool(path):
        m = scene(polygon(r["area_wgs84"]))
        print(slug(r["region"]), {k: round(v, 2) for k, v in m["seen"].items()}, "searchable km2", round(float(np.isfinite(m["sink"]).sum()) * m["pixel"] ** 2 / 1e6))


def find(path):
    out = os.path.join(OUT, "salt_finds.json")
    book = json.load(open(out)) if os.path.exists(out) else {}
    for g in json.load(open(path))["regions"]:
        if g["name"] in book:                       # a region is searched once; a stopped run goes on from there
            continue
        m, got = search(polygon(g["area_wgs84"]))
        ok = m["usable"]
        np.savez_compressed(os.path.join(HERE, "..", "data", "opera", f"salt-{g['name']}-usable.npz"), lon=m["lon"][ok].astype("f8"), lat=m["lat"][ok].astype("f8"))
        book[g["name"]] = got
        json.dump(book, open(out, "w"), indent=1)
        print(g["name"], json.dumps(got), flush=True)


if __name__ == "__main__":
    {"known": known, "bare": strip, "seen": seen, "find": find}[sys.argv[1]](*sys.argv[2:])
