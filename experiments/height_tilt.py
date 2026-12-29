"""Where the -43 m per km range tilt in Capella heights comes from.

    PYTHONPATH=. .venv/bin/python experiments/height_tilt.py

Heights of single bright points (`scan.point_height`) minus the Copernicus elevation model,
in long spotlight scenes from processor versions 2.57 to 3.27. Each scene is fitted with an
offset and a range tilt, and the tilt is compared with the one `Scene.range_defocus`
predicts from metadata alone. The heights are then measured again with that phase removed.

Only a strip of azimuth tiles around the scene centre is read, over HTTP (60 to 250 MB a
scene, kept in data/strips) or from the local TIFF. Exploratory: the cause was worked out on
the scenes marked "found" and the prediction then applied to all; "after" scenes were
fetched once the formula was fixed.
"""
import io
import json
import math
import pathlib
import sys
import time
import urllib.request
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.spatial import cKDTree

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from blind_height import dem_tile, geoid
from giza_heights import OUT, ROOT

from biondi import scan
from biondi.capella import Scene

BUCKET = "https://capella-open-data.s3.amazonaws.com/data/"
DEMS = "https://copernicus-dem-30m.s3.amazonaws.com/"
SCENES = {  # item: (lat, lon, tiles of 512 azimuth lines, set)
    "CAPELLA_C14_SP_SLC_HH_20240515064353_20240515064425": (25.27, 55.31, 14, "found"),
    "CAPELLA_C11_SP_SLC_VV_20240515021801_20240515021830": (45.62, 9.80, 14, "found"),
    "CAPELLA_C14_SP_SLC_HH_20240515045057_20240515045138": (50.42, 8.03, 14, "found"),
    "CAPELLA_C10_SP_SLC_HH_20240801012607_20240801012639": (30.529, -9.673, 40, "found"),
    "CAPELLA_C13_SP_SLC_HH_20240916215711_20240916215743": (29.975, 31.131, 40, "found"),
    "CAPELLA_C13_SP_SLC_HH_20241004001939_20241004002012": (29.975, 31.131, 40, "found"),
    "CAPELLA_C13_SP_SLC_HH_20241123062737_20241123062813": (30.044, 31.236, 40, "found"),
    "CAPELLA_C17_SP_SLC_HH_20250628022859_20250628022938": (64.147, -21.942, 14, "found"),
    "CAPELLA_C17_SP_SLC_HH_20250707232105_20250707232140": (61.211, -149.897, 14, "found"),
    "CAPELLA_C17_SP_SLC_HH_20250708064827_20250708064906": (-12.046, -77.043, 14, "found"),
    "CAPELLA_C13_SP_SLC_HH_20250830031430_20250830031509": (34.074, -118.240, 14, "found"),
    "CAPELLA_C21_SP_SLC_HH_20261124060830_20261124060904": (33.817, 37.149, 40, "found"),
    "CAPELLA_C06_SP_SLC_HH_20230112213855_20230112213922": (42.230, -83.506, 14, "after"),
    "CAPELLA_C10_SP_SLC_HH_20240513191516_20240513191544": (31.308, 121.555, 14, "after"),
    "CAPELLA_C13_SP_SLC_VV_20250821045054_20250821045126": (36.194, -75.742, 14, "after"),
    "CAPELLA_C18_SP_SLC_VV_20260416234622_20260416234701": (47.217, 102.863, 14, "after"),
}
WIDTH, D_AZ, D_RG, CONTRAST = 4096, 600, 75, 3.0
Z = np.arange(-360.0, 361.0, 4.0)


def ranged(url, start, n):
    for i in range(5):
        try:
            q = urllib.request.Request(url, headers={"Range": f"bytes={start}-{start + n - 1}"})
            return urllib.request.urlopen(q, timeout=60).read()
        except OSError as e:
            err = e
            time.sleep(1 + i)
    raise err


class Remote(io.RawIOBase):
    """Enough of a file for tifffile to read the header over HTTP."""

    def __init__(self, url):
        head = urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60)
        self.url, self.size, self.pos, self.cache = url, int(head.headers["Content-Length"]), 0, {}

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = offset + (0, self.pos, self.size)[whence]
        return self.pos

    def read(self, n=-1):
        n, out = min(n if n >= 0 else self.size, self.size - self.pos), b""
        while len(out) < n:
            k = self.pos >> 20
            if k not in self.cache:
                self.cache[k] = ranged(self.url, k << 20, min(1 << 20, self.size - (k << 20)))
            part = self.cache[k][self.pos - (k << 20):][:n - len(out)]
            out, self.pos = out + part, self.pos + len(part)
        return out

    def readinto(self, buf):
        part = self.read(len(buf))
        buf[:len(part)] = part
        return len(part)


def strip(item, tiles):
    """Folder with the metadata and strip.npz: int16 lines [azimuth, range, 2] and first line."""
    import tifffile
    folder = ROOT / "data/strips" / item
    if (folder / "strip.npz").exists():
        return folder
    folder.mkdir(parents=True, exist_ok=True)
    day = item.split("_")[5]
    base = f"{BUCKET}{day[:4]}/{int(day[4:6])}/{int(day[6:8])}/{item}/{item}"
    (folder / f"{item}_extended.json").write_bytes(urllib.request.urlopen(base + "_extended.json", timeout=60).read())
    local = next((ROOT / "data").glob(f"*/{item}.tif"), None)
    page = tifffile.TiffFile(local or Remote(base + ".tif")).pages[0]
    size, across = page.tilelength, -(-page.shape[1] // page.tilewidth)
    first = (page.shape[0] // size - tiles) // 2
    out = np.zeros((tiles * size, across * page.tilewidth, 2), np.int16)

    def tile(a):
        k = (first + a[0]) * across + a[1]
        if page.databytecounts[k]:
            if local:
                with open(local, "rb") as f:
                    f.seek(page.dataoffsets[k])
                    raw = f.read(page.databytecounts[k])
            else:
                raw = ranged(base + ".tif", page.dataoffsets[k], page.databytecounts[k])
            x = np.asarray(page.decode(raw, k)[0]).reshape(-1, page.tilewidth)
            view = out[a[0] * size:a[0] * size + len(x), a[1] * page.tilewidth:(a[1] + 1) * page.tilewidth]
            view[..., 0], view[..., 1] = x.real, x.imag

    with ThreadPoolExecutor(12 if not local else 3) as ex:
        list(ex.map(tile, [(j, i) for j in range(tiles) for i in range(across)]))
    np.savez(folder / "strip.npz", x=out[:, :page.shape[1]], first=first * size)
    return folder


def points(folder):
    """(row, col, height, height with the predicted defocus removed, contrasts) of bright points.

    One candidate per D_AZ x D_RG cell, picked on power smoothed over 48 lines so that
    defocused points are not passed over.
    """
    scene, z = Scene(folder), np.load(folder / "strip.npz")
    x, first = z["x"], int(z["first"])
    f = np.fft.fftfreq(WIDTH)
    on = np.abs(f) < 0.41
    err = np.zeros(WIDTH)
    err[on] = scene.range_defocus(f[on])
    out, step = [], D_AZ * max(1, len(x) // 512 // 20)          # thinner sampling on the long strips
    for c0 in range(WIDTH // 2, len(x) - WIDTH // 2 - D_AZ, step):
        block = x[c0:c0 + D_AZ].astype(np.float32)
        power = uniform_filter1d((block ** 2).sum(axis=2), 48, axis=0)
        for r0 in range(D_RG, x.shape[1] - D_RG, D_RG):
            i, j = np.unravel_index(power[:, r0:r0 + D_RG].argmax(), (D_AZ, D_RG))
            line = x[c0 + i - WIDTH // 2:c0 + i + WIDTH // 2, r0 + j].astype(np.float32)
            line = line[:, 0] + 1j * line[:, 1]
            r = (r0 + j - scene.ref[0]) * scene.dr
            a = scan.point_height(line, WIDTH // 2, scene.height_phase, Z)
            b = scan.point_height(line, WIDTH // 2, scene.height_phase, Z, error=r * err)
            if a and b:
                out.append((r0 + j, first + c0 + i, a[0], b[0], a[2], b[2]))
    return np.array(out)


def model_heights(scene, lat, lon, rc):
    """Elevation model above the reference height at image positions rc."""
    import tifffile
    name = dem_tile(lat, lon)
    path = ROOT / "data/dem" / f"{name}.tif"
    if not path.exists():
        path.write_bytes(urllib.request.urlopen(f"{DEMS}{name}/{name}.tif", timeout=120).read())
    z = tifffile.imread(path).astype(float)
    la = math.floor(lat) + 1 - (np.arange(z.shape[0]) + 0.5) / z.shape[0]
    lo = math.floor(lon) + (np.arange(z.shape[1]) + 0.5) / z.shape[1]
    i = np.flatnonzero(np.abs(la - lat) < 0.05)
    j = np.flatnonzero(np.abs(lo - lon) < 0.05 / np.cos(np.radians(lat)))
    a, o = np.meshgrid(la[i], lo[j], indexing="ij")
    h = z[np.ix_(i, j)] + geoid(lat, lon)
    r, c = scene.pixel(a.ravel(), o.ravel(), h.ravel())
    scale = np.array([scene.dr, scene.da])
    d, k = cKDTree(np.stack([r, c], axis=1) * scale).query(rc * scale, k=4)
    return np.where(d.max(axis=1) < 90, h.ravel()[k].mean(axis=1), np.nan) - scene.h0


def robust(y, terms, start=None, scale=8.0):
    """Cauchy fit. Without a start, the best of a grid of offsets and tilts."""
    if start is None:
        starts = [np.r_[a, [t] * (terms.shape[1] > 1), np.zeros(max(0, terms.shape[1] - 2))]
                  for a in range(-100, 121, 20) for t in ((-45, 0) if terms.shape[1] > 1 else (0,))]
        fits = [robust(y, terms, s, scale) for s in starts]
        return min(fits, key=lambda q: np.log1p(((y - terms @ q) / scale) ** 2).sum())
    q = np.asarray(start, float)
    for s in [30, 20, 14] + [scale] * 20:
        w = 1 / (1 + ((y - terms @ q) / s) ** 2)
        q = np.linalg.lstsq(terms * w[:, None] ** 0.5, y * w ** 0.5, rcond=None)[0]
    return q


def predicted_tilt(scene):
    """m of apparent height per km of slant range, from metadata only."""
    f = np.linspace(-0.41, 0.41, 401)
    h = scene.height_phase(f)
    return float(1e3 * (scene.range_defocus(f) @ h) / (h @ h))


def held_out(y, terms, c):
    """Median absolute error, fitting on alternate 800 m azimuth strips and scoring the others."""
    half = np.floor(c / 0.8).astype(int) % 2 == 0
    e = np.empty(y.size)
    for t in (half, ~half):
        e[~t] = (y - terms @ robust(y[t], terms[t]))[~t]
    return float(np.median(np.abs(e)))


def one(item):
    lat, lon, tiles, kind = SCENES[item]
    folder = strip(item, tiles)
    scene, p = Scene(folder), points(folder)
    d = model_heights(scene, lat, lon, p[:, :2])
    r, c = (p[:, 0] - scene.ref[0]) * scene.dr / 1e3, (p[:, 1] - scene.ref[1]) * scene.da / 1e3
    radar = scene.meta["radar"]
    out = dict(set=kind, version=scene.version, lat=lat, lon=lon,
               incidence=round(scene.meta["image"]["center_pixel"]["incidence_angle"], 1),
               bandwidth_mhz=round(radar["time_varying_parameters"][0]["pulse_bandwidth"] / 1e6),
               predicted_tilt=round(predicted_tilt(scene), 1))
    rng = np.random.default_rng(0)
    for name, h, q in (("as_delivered", p[:, 2], p[:, 4]), ("corrected", p[:, 3], p[:, 5])):
        ok = np.isfinite(d) & (q > CONTRAST)
        y, terms = (h - d)[ok], np.stack([np.ones(ok.sum()), r[ok]], axis=1)
        b = robust(y, terms)
        boot = [robust(y[i], terms[i], b)[1] for i in (rng.integers(0, y.size, y.size) for _ in range(200))]
        res = dict(points=int(ok.sum()), offset=round(b[0], 1), tilt=round(b[1], 1), tilt_se=round(float(np.std(boot)), 1))
        if tiles > 20:
            res["held_out_offset_only"] = round(held_out(y, terms[:, :1], c[ok]), 1)
            res["guess_from_range"] = round(held_out(d[ok], terms, c[ok]), 1)
        out[name] = res
    return item, out, p


def main():
    with ProcessPoolExecutor(4) as ex:
        got = {}
        for item, out, _ in ex.map(one, SCENES):
            got[item] = out
            print(item[8:12], json.dumps(out), flush=True)
    (OUT / "height_tilt.json").write_text(json.dumps(got, indent=1))


if __name__ == "__main__":
    main()
