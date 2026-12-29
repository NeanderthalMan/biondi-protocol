"""Do two Capella scans see ground motion of known size? Kilauea summit, August 2025.

    PYTHONPATH=. .venv/bin/python experiments/kilauea.py quiet|episode|during

Ten strips of each scan (kilauea_fetch.py) are aligned one by one with the code used at West Angelas.
The phase predicted from the orbits and the USGS elevation model is removed; the motion predicted
from GPS alone (kilauea_gps.py, committed before any image was fetched) is then fitted to
what is left, with one free plane for orbit error and a constant for each unbroken piece of strip.

`scale` is how much of the predicted motion is there: 1 if all of it, 0 if none.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import west_angelas as wa
from biondi import pair
from biondi.capella import Scene
from blind_height import geoid
from kilauea_fetch import FIRST
from kilauea_gps import LAT0, LON0, OUT, PAIRS, ROOT, SCANS, field, local

STEP = 0.04                                           # km along a strip; phases are averaged over cells this long
KEEP = 0.25                                           # least coherence of a box
# The elevation model predates the 2018 collapse: up to 180 m wrong at GPS stations CALM and CLSO,
# right at NPIT, CRIM, BYRL and UWEV. This ellipse (centre and half-widths, km) is left out.
CRATER = (0.4, 0.1, 1.5, 1.3)


class Part:
    """One strip of a scan, as west_angelas.Strip."""

    def __init__(self, day, first):
        folder = ROOT / "data/strips" / SCANS[day]
        self.scene, self.x, self.first = Scene(folder), np.load(folder / f"part_{first:03d}.npy", mmap_mode="r"), first * 512

    def read(self, r0, r1):
        p = self.x[:, r0:r1].astype(np.float32)
        return p[..., 0] + 1j * p[..., 1]


def ground():
    """Every second point of the 10 m USGS elevation model (2025 edition): lat, lon, ellipsoidal height."""
    import tifffile
    z = tifffile.imread(ROOT / "data/dem/USGS_13_n20w156.tif")
    n = z.shape[0]
    pad = 6 / 10800                                   # the tile overlaps its neighbours by 6 posts
    lat, lon = 20 + pad - (np.arange(n) + 0.5) / 10800, -156 - pad + (np.arange(z.shape[1]) + 0.5) / 10800
    i, j = np.flatnonzero(np.abs(lat - LAT0) < 0.032)[::2], np.flatnonzero(np.abs(lon - LON0) < 0.034)[::2]
    a, o = np.meshgrid(lat[i], lon[j], indexing="ij")
    return a.ravel(), o.ravel(), z[np.ix_(i, j)].ravel().astype(float) + geoid(LAT0, LON0)


def toward(scene):
    """Unit vector from the ground to the radar at mid-aperture: east, north, up."""
    a, b = np.radians([LAT0, LON0])
    u = scene._arp[len(scene._arp) // 2] - scene.srp
    axes = np.array([[-np.sin(b), np.cos(b), 0], [-np.sin(a) * np.cos(b), -np.sin(a) * np.sin(b), np.cos(a)],
                     [np.cos(a) * np.cos(b), np.cos(a) * np.sin(b), np.sin(a)]])
    return axes @ (u / np.linalg.norm(u))


def strip(name, first):
    """Boxes of one strip: east, north (km), cross product, coherence, floor."""
    from scipy.interpolate import LinearNDInterpolator
    one, two = PAIRS[name]
    points = ground()
    a, b = Part(one, first), Part(two, first)
    a, ifg, p, q, floor, topo, c, r, info = wa.run(a, b, points)
    rg, az = a.scene.pixel(*points)
    near = np.abs(az - a.first - len(a.x) / 2) < 3000
    e, n = local(points[0], points[1])
    cc, rr = np.meshgrid(c, r, indexing="ij")
    where = LinearNDInterpolator(np.stack([az, rg], axis=1)[near], np.stack([e, n], axis=1)[near])(np.stack([cc, rr], axis=-1))
    g = pair.coherence(ifg, p, q)
    ok = np.isfinite(topo) & np.isfinite(where[..., 0])
    return dict(e=where[ok, 0], n=where[ok, 1], ifg=ifg[ok], g=g[ok], floor=floor[ok], info=info)


def outside(e, n):
    return ((e - CRATER[0]) / CRATER[2]) ** 2 + ((n - CRATER[1]) / CRATER[3]) ** 2 > 1


def curves(d, look):
    """Motion toward the radar (mm) along each strip, unwrapped, in 40 m steps: east, north, mm, piece.

    Cells need 15 boxes above KEEP whose phases agree (mean vector above 0.6). A gap of more than
    120 m, or the crater, starts a new piece; pieces under 8 cells are dropped. Whole cycles
    between pieces are unknown, so every piece later gets its own constant.
    """
    out, piece, h = [], 0, np.hypot(look[0], look[1])
    ok = (d["g"] > KEEP) & outside(d["e"], d["n"])
    for f in np.unique(d["strip"]):
        m = ok & (d["strip"] == f)
        e, n, w = d["e"][m], d["n"][m], d["ifg"][m] / np.abs(d["ifg"][m])
        t = np.floor((e * look[0] + n * look[1]) / h / STEP).astype(int)
        got = []
        for k in np.unique(t):
            on = t == k
            z = w[on].mean()
            if on.sum() >= 15 and abs(z) > 0.6:
                got.append((k, e[on].mean(), n[on].mean(), np.angle(z)))
        if not got:
            continue
        got = np.array(got)
        for part in np.split(got, np.flatnonzero(np.diff(got[:, 0]) > 0.12 / STEP) + 1):
            if len(part) >= 8:
                out.append(np.column_stack([part[:, 1:3], np.unwrap(part[:, 3]), np.full(len(part), piece)]))
                piece += 1
    return np.concatenate(out)


def fit(c, los):
    """Least squares: mm = scale * los + a plane + one constant per piece.
    Returns the scale, the share of variance it explains beyond plane and constants, and the residual sd (mm)."""
    k = c[:, 3].astype(int)
    level = lambda v: v - (np.bincount(k, v) / np.bincount(k))[k]
    base = np.stack([level(c[:, 0]), level(c[:, 1])], axis=1)
    clean = lambda v: v - base @ np.linalg.lstsq(base, v, rcond=None)[0]
    y, x = clean(level(c[:, 2])), clean(level(los))
    s = float(x @ y / (x @ x))
    return s, float((x @ y) ** 2 / (x @ x) / (y @ y)), float(np.std(y - s * x))


PAIRS = PAIRS | {"skip19": ("0816", "0825")}          # post hoc: leaves out the scan the first two pairs share


def predicted(name, at, shift=(0, 0)):
    """East, north, up motion from GPS at (east, north) km, mm; with the source moved, for the null."""
    if name == "skip19":
        return predicted("quiet", at, shift) + predicted("episode", at, shift)
    j = json.loads((OUT / "kilauea_gps.json").read_text())
    p = np.array(j["episode" if name == "during" else name]["sources_1"]["p"])
    if name == "during":
        p[3] *= j["during"]["share_of_episode"][0]
    p[:2] += shift
    return field(p, at[:, 0], at[:, 1])


def process(name):
    with ProcessPoolExecutor(5) as ex:
        parts = list(ex.map(strip, [name] * len(FIRST), FIRST))
    for f, p in zip(FIRST, parts):
        print(f, "coherence", np.percentile(p["g"], [10, 50, 90]).round(2), "floor", np.percentile(p["floor"], [50, 99]).round(2), p["info"], flush=True)
    np.savez(ROOT / "data" / f"kilauea_{name}.npz", **{k: np.concatenate([p[k] for p in parts]) for k in ("e", "n", "ifg", "g", "floor")}, strip=np.repeat(list(FIRST), [len(p["e"]) for p in parts]))
    return parts


MOVED = [(r * np.cos(t), r * np.sin(t)) for r in (1.5, 2.0, 2.5) for t in np.arange(12) * np.pi / 6]


def planted():
    """The quiet pair with the GPS motion of the other pairs added to its real phase: what the score gives back."""
    d = dict(np.load(ROOT / "data/kilauea_quiet.npz"))
    scene = Scene(ROOT / "data/strips" / SCANS[PAIRS["quiet"][0]])
    look, per_mm, out = toward(scene), 4e-3 * np.pi / scene.wavelength, {}
    clean = d["ifg"]
    for pattern in ("episode", "during"):
        for size in (-1, 0, 0.5, 1):
            d["ifg"] = clean * np.exp(-1j * per_mm * size * (predicted(pattern, np.stack([d["e"], d["n"]], axis=1)) @ look))
            c = curves(d, look)
            c[:, 2] /= -per_mm
            scale, share, left = fit(c, predicted(pattern, c) @ look)
            wrong = [fit(c, predicted(pattern, c, m) @ look)[:2] for m in MOVED]
            out[f"{pattern} x {size}"] = dict(scale=round(scale, 2), variance_explained=round(share, 2),
                                              moved_sources_explaining_more=sum(v * (s > 0) >= share * (scale > 0) for s, v in wrong))
            print(pattern, size, out[f"{pattern} x {size}"])
    path = OUT / "kilauea.json"
    path.write_text(json.dumps(json.loads(path.read_text()) | {"planted in the quiet pair": out}, indent=1))


def score(name, pattern=None):
    """Fit the motion GPS predicts for `pattern` (default: this pair) to the curves of a pair,
    then the same source moved to 36 wrong places."""
    d = np.load(ROOT / "data" / f"kilauea_{name}.npz")
    scene = Scene(ROOT / "data/strips" / SCANS[PAIRS[name][0]])
    look, pattern = toward(scene), pattern or name
    c = curves(d, look)
    c[:, 2] *= -scene.wavelength / (4e-3 * np.pi)          # phase to mm toward the radar
    los = predicted(pattern, c) @ look
    scale, share, left = fit(c, los)
    wrong = np.array([fit(c, predicted(pattern, c, m) @ look)[:2] for m in MOVED])
    out = dict(pattern=pattern, cells=len(c), pieces=int(c[-1, 3]) + 1,
               coherence_10_50_90=np.percentile(d["g"], [10, 50, 90]).round(3).tolist(), floor_50_99=np.percentile(d["floor"], [50, 99]).round(3).tolist(),
               predicted_mm=[round(float(v), 1) for v in (los.min(), los.max())],
               scale=round(scale, 3), variance_explained=round(share, 3), residual_sd_mm=round(left, 1),
               moved_sources_explaining_more=int((wrong[:, 1] * (wrong[:, 0] > 0) >= share * (scale > 0)).sum()), moved_sources=len(MOVED),
               moved_scales_5_50_95=np.percentile(wrong[:, 0], [5, 50, 95]).round(2).tolist(), best_moved=round(float((wrong[:, 1] * (wrong[:, 0] > 0)).max()), 3))
    print(name, json.dumps(out))
    path = OUT / "kilauea.json"
    every = json.loads(path.read_text()) if path.exists() else {}
    path.write_text(json.dumps(every | {name if pattern == name else f"{name}, {pattern} pattern": out}, indent=1))


if __name__ == "__main__":
    if "--score-only" not in sys.argv:
        process(sys.argv[1])
    score(sys.argv[1])
    if sys.argv[1] == "quiet":
        score("quiet", "episode")
        score("quiet", "during")
        planted()
