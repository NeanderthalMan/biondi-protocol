"""Does the ground over the Carlsbad potash mines sink where the government map says the workings are?

    PYTHONPATH=. .venv/bin/python experiments/carlsbad.py develop   # ground more than 5 km from any workings
    PYTHONPATH=. .venv/bin/python experiments/carlsbad.py score     # once, after the rule is committed

Motion: NASA OPERA velocities, looking from two directions (opera.py). Map: Bureau of Land Management outlines of the
workings as of 2007, data/carlsbad/mw.
"""
import json
import struct
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from PIL import Image, ImageDraw
from pyproj import Transformer
from scipy import ndimage as nd

import opera
from giza_heights import OUT, ROOT

MAP = ROOT / "data/carlsbad/mw/CFO_POTASH_Mine_Workings_2007_8_1_2015.shp"
ROWS, COLS = range(1641, 1673), range(851, 884)      # tiles, about 260 km each way
M = float(opera.metres(32.5))                       # metres per pixel
CLOSE, OPEN = 60, 100                              # join gaps up to twice CLOSE; drop tunnels narrower than twice OPEN
RING, BLOCK, STEP = (300, 2000), 4000, 2            # metres; every second pixel is used
LEAST, KEEP = 50, 0.7                               # pixels of each kind per block; part of a copy that needs data
HIDE, REACH, COPIES = 5000, 100000, 2000             # metres, metres, wrong places
SLIDE, NEAR = (6000, 500), 1000                     # metres


def outlines(path):
    """Every line of a shapefile, as arrays of x and y."""
    b, i, out = path.read_bytes(), 100, []
    while i < len(b):
        n = struct.unpack(">i", b[i + 4:i + 8])[0] * 2
        r, i = b[i + 8:i + 8 + n], i + 8 + n
        if struct.unpack("<i", r[:4])[0]:
            a, c = struct.unpack("<ii", r[36:44])
            at = [*struct.unpack(f"<{a}i", r[44:44 + 4 * a]), c]
            xy = np.frombuffer(r, "<f8", 2 * c, 44 + 4 * a).reshape(-1, 2)
            out += [xy[p:q] for p, q in zip(at, at[1:])]
    return out


def workings():
    """The workings on the pixels of the velocity block: lines joined up, holes filled, single tunnels dropped."""
    im = Image.new("1", (256 * len(COLS), 256 * len(ROWS)))
    d, to = ImageDraw.Draw(im), Transformer.from_crs(26913, 4326, always_xy=True)
    for a in outlines(MAP):
        lon, lat = to.transform(a[:, 0], a[:, 1])
        r, c = opera.pixel(lat, lon)
        d.line(list(zip((c - 256 * COLS[0]).tolist(), (r - 256 * ROWS[0]).tolist())), fill=1)
    far = lambda x: nd.distance_transform_edt(x) * M
    w = far(far(~np.array(im)) <= CLOSE) > CLOSE
    w = nd.binary_fill_holes(w)
    return far(~(far(w) > OPEN)) <= OPEN


class Outline:
    """Pixels inside the workings and in the ring round them, in blocks, for one of 8 turns and mirrorings."""

    def __init__(self, w, turn=0):
        i, j = np.nonzero(w)
        self.centre = np.array([(i.min() + i.max()) // 2, (j.min() + j.max()) // 2])
        h = int(max(np.ptp(i), np.ptp(j)) / 2 + RING[1] / M + 5)
        a = w[self.centre[0] - h:self.centre[0] + h + 1, self.centre[1] - h:self.centre[1] + h + 1]
        a = np.rot90(a[:, ::-1] if turn > 3 else a, turn % 4)
        off = nd.distance_transform_edt(~a) * M
        kind = np.where(a, 1, np.where((off >= RING[0]) & (off <= RING[1]), 2, 0))[::STEP, ::STEP]
        r, c = np.nonzero(kind)
        n = int(BLOCK / M / STEP)
        g = (r // n) * 1000 + c // n
        _, g = np.unique(g, return_inverse=True)
        self.kind, self.at = kind[r, c], np.column_stack([r, c]) * STEP - h
        self.key = 2 * g + self.kind - 1
        o = np.argsort(self.key, kind="stable")
        self.kind, self.at, self.key = self.kind[o], self.at[o], self.key[o]
        self.blocks = int(g.max()) + 1

    def values(self, v, centre):
        r, c = (self.at + centre).T
        ok = (r >= 0) & (c >= 0) & (r < v.shape[0]) & (c < v.shape[1])
        x = np.full(len(r), np.nan, "f4")
        x[ok] = v[r[ok], c[ok]]
        return x

    def differences(self, x):
        """Median inside minus median in the ring, for each block with enough of both."""
        ok = np.isfinite(x)
        k, x = self.key[ok], x[ok]
        o = np.lexsort((x, k))
        k, x = k[o], x[o]
        n = np.bincount(k, minlength=2 * self.blocks)
        s = np.cumsum(n) - n
        med = np.full(len(n), np.nan)
        g = n >= LEAST
        med[g] = (x[s[g] + (n[g] - 1) // 2] + x[s[g] + n[g] // 2]) / 2
        d = med[::2] - med[1::2]
        return d[np.isfinite(d)]

    def score(self, v, centre):
        """Mean of the block differences, mm per year; NaN when too little of the outline has data."""
        x = self.values(v, centre)
        if min(np.isfinite(x[self.kind == k]).mean() for k in (1, 2)) < KEEP:
            return np.nan
        return float(self.differences(x).mean())


def hidden(v, w):
    """The velocities with everything near the workings blanked."""
    return np.where(nd.distance_transform_edt(~w) * M < HIDE, np.nan, v)


def _copies(a):
    way, turn, n, seed, plant = a
    w = np.load(ROOT / "data/carlsbad/workings.npy")
    v = hidden(opera.velocity(way, ROWS, COLS), w)
    o, home, rng, out = Outline(w, turn), Outline(w).centre, np.random.default_rng([seed, turn]), []
    for _ in range(40 * n):
        d = rng.uniform(-REACH, REACH, 2)
        if np.hypot(*d) > REACH:
            continue
        at = home + (d / M).astype(int)
        s = o.score(v, at)
        if np.isfinite(s):
            out.append((s, *(d / 1000), *([float(np.median(o.differences(o.values(v, at))))] if plant else [])))
        if len(out) == n:
            break
    return out


def copies(way, n=COPIES, seed=0, plant=False):
    """Scores of the outline laid over wrong places: random shifts in all 8 turns and mirrorings."""
    with ProcessPoolExecutor(6) as ex:
        return np.array([q for r in ex.map(_copies, [(way, t, n // 8, seed, plant) for t in range(8)]) for q in r])


def slide(o, v, centre):
    """Scores with the true outline slid by up to 6 km, and how far the lowest is from no slide, in metres."""
    g = np.arange(-SLIDE[0], SLIDE[0] + 1, SLIDE[1])
    s = np.array([[o.score(v, centre + np.round(np.array([a, b]) / M).astype(int)) for b in g] for a in g])
    i, j = np.unravel_index(np.nanargmin(s), s.shape)
    return s, float(np.hypot(g[i], g[j]))


def judge(s, null, off):
    p = float((1 + (null <= s).sum()) / (1 + len(null)))
    return dict(score=round(s, 3), copies=len(null), copies_median=round(float(np.median(null)), 3), copies_lowest=round(float(null.min()), 3),
                p=p, best_slide_m=round(off), ok=bool(p < 0.01 and s < 0 and off <= NEAR))


def main(what):
    w = workings()
    np.save(ROOT / "data/carlsbad/workings.npy", w)
    o = Outline(w)
    print("workings", round(w.sum() * M * M / 1e6), "km2;", o.blocks, "blocks", flush=True)
    if what == "develop":
        for way in ("asc", "desc"):
            q = copies(way, plant=True)
            for name, s in (("mean", q[:, 0]), ("median", q[:, 3])):
                print(way, name, len(s), "copies; 1, 5, 50, 95 percent", np.percentile(s, [1, 5, 50, 95]).round(2))
        return
    path = OUT / "carlsbad.json"
    if path.exists():
        sys.exit("already scored")
    if subprocess.run(["git", "status", "--porcelain", "experiments/carlsbad.py", "experiments/opera.py", "PREREG.md"], capture_output=True, text=True).stdout:
        sys.exit("commit the rule first")
    out = {}
    for way in ("asc", "desc"):
        v = opera.velocity(way, ROWS, COLS)
        s, off = slide(o, v, o.centre)
        d = o.differences(o.values(v, o.centre))
        out[way] = dict(judge(o.score(v, o.centre), copies(way)[:, 0], off), blocks=len(d), blocks_sinking=int((d < 0).sum()), slide=np.round(s, 2).tolist())
    out["pass"] = out["asc"]["ok"] and out["desc"]["ok"]
    path.write_text(json.dumps(out))
    print(json.dumps({k: {a: b for a, b in q.items() if a != "slide"} if isinstance(q, dict) else q for k, q in out.items()}, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
