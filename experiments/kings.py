"""Is the King's Chamber result specific to the King's Chamber? PREREG.md test 28.

D. Kravtsov (github.com/kravtsovd/giza-radar-check, tools/replay, commit 5db21f0) chose a
recipe on the Capella scan of 16 September 2024 so that the King's Chamber position, labelled
+43 m, scored above 32 nearby positions. On the two other long scans it then beat 32 of 32 and
31 of 32. No other group reports a result that held on scans it was not chosen on.

This file is our own program for the recipe his protocol.json describes; none of his code is
run. `check` compares its measurements with the arrays he published. The test then gives places
inside Khufu where no chamber is known the same treatment: recipe chosen on September for that
place, then the October and June scans. If solid masonry passes as the King's Chamber did, the
result does not point to the chamber.

  looks     193 Hamming looks, each half the dwell long, centres from 0.25 to 0.75 of the dwell
  pairs     adjacent looks, looks 8 apart, or every look against the middle one
  shift     whole-pixel peak of the complex correlation on 128 x 128, then a fine peak on
            24 azimuth x 32 range pixels moved by that whole-pixel shift
  score     share of the shift series (azimuth + i range, in metres, median of a ring 48 m
            out removed) explained by exp(i k(t) h / L) at h = +43 m, plain or whitened
  rank      how many of 32 neighbours (8, 16, 24, 32 m on 8 bearings) score lower

  python experiments/kings.py measure DATE [his]     DATE is 20240916, 20241004 or 20250602
  python experiments/kings.py check | score | heights
"""
import itertools
import json
import os
import pathlib
import sys

import numpy as np
from scipy import fft, signal
from scipy.interpolate import CubicHermiteSpline
from scipy.linalg import cholesky, solve_triangular

from biondi import capella, iceye

ROOT = pathlib.Path(__file__).parent.parent
OUT = pathlib.Path(__file__).parent / "out"
WORK = pathlib.Path(os.environ.get("KINGS_WORK", ROOT / "data/kings"))
THEIRS = pathlib.Path(os.environ.get("KRAVTSOV", "giza-radar-check/tools/replay"))     # his published arrays
FOLDER = {"20240916": "capella-giza-2024-09-16", "20241004": "capella-giza-2024-10-04", "20250602": "iceye-giza-2025-06-02"}
DATES = tuple(FOLDER)                                  # the first is the training scan
C = 299792458.0

# Survey values as in his geography.py: centre of Khufu, pavement height, chamber positions east and north of centre.
CENTRE = (29 + 58 / 60 + 45.05570 / 3600, 31 + 8 / 60 + 3.11209 / 3600)
_X, _Y = (CENTRE[1] + 180) * 4 % 1, (90 - CENTRE[0]) * 4 % 1
PAVEMENT = 60.4 + float(np.array([1 - _Y, _Y]) @ [[15.500015258789062, 15.427773475646973], [15.383954048156738, 15.459442138671875]]
                        @ np.array([1 - _X, _X]))      # geoid height from four grid posts
KNOWN = {"King": ((-2.73558 + 7.74954) / 2, (-13.6398 - 8.39724) / 2), "Queen": ((2.070862 + 7.8232) / 2, (-2.63779 + 2.5908) / 2),
         "Subterranean": (6.58, -5.16)}
NLOOK, MASTER = 193, 96
PAIRS, GEOMETRY, LAMBDAS, FILTERS = ("adjacent", "lag8", "fixed"), ("along", "elevation"), (.24, .30, .48), ("ordinary", "whitened")
HEIGHTS = np.r_[np.arange(-44., 0., .5), np.arange(.5, 44.01, .5)]

# Fixed for test 28, before any of its measurements.
LABEL = 43.                                           # metres above the pavement, the King's label
GRID = np.arange(-81., 82., 27.)                      # east and north of the centre, metres
CLEAR = 48.                                           # at least this far from each known position
NEED = 31                                             # neighbours beaten, of 32; his gate


def ring(radii, count):
    a = np.arange(count) * 2 * np.pi / count
    return np.vstack([r * np.column_stack((np.cos(a), np.sin(a))) for r in radii])


def sites(his=False):
    """Name -> (east, north). The three known positions, then every grid place clear of all three."""
    out = dict(KNOWN)
    if not his:
        for e in GRID:
            for n in GRID:
                if all(np.hypot(e - a, n - b) >= CLEAR for a, b in KNOWN.values()):
                    out[f"E{e:+.0f}N{n:+.0f}"] = (float(e), float(n))
    return out


def stations(his=False):
    """(n, 3) latitude, longitude, height: 33 per site, then the shared ring 48 m from the centre."""
    stencil = np.vstack(([0., 0.], ring((8, 16, 24, 32), 8)))
    en = np.vstack([*[stencil + v for v in sites(his).values()], ring((48,), 32)])
    lat = np.deg2rad(CENTRE[0])
    w = 1 - .0066943799901413165 * np.sin(lat) ** 2
    north = np.pi / 180 * 6378137 * (1 - .0066943799901413165) / w ** 1.5
    east = np.pi / 180 * 6378137 * np.cos(lat) / np.sqrt(w)
    return np.column_stack((CENTRE[0] + en[:, 1] / north, CENTRE[1] + en[:, 0] / east, np.full(len(en), PAVEMENT)))


def rpc(tag, pts):
    """(row, column) from the image file's rational polynomial tag (RPC00B order)."""
    lat, lon, h = np.asarray(pts).T
    d = np.asarray(tag, float)
    x, y, z = (lon - d[5]) / d[10], (lat - d[4]) / d[9], (h - d[6]) / d[11]
    v = np.array([np.ones_like(x), x, y, z, x * y, x * z, y * z, x * x, y * y, z * z, x * y * z, x ** 3, x * y * y, x * z * z,
                  x * x * y, y ** 3, y * z * z, x * x * z, y * y * z, z ** 3])
    f = lambda i: d[i:i + 20] @ v
    return np.column_stack((d[2] + d[7] * f(12) / f(32), d[3] + d[8] * f(52) / f(72)))


class Capella:
    """Rows are azimuth. Look time comes from the polar angle of each spatial frequency."""
    guard = np.array([660, 148])

    def __init__(self, folder):
        import tifffile
        self.s = capella.Scene(folder)
        m = self.s.meta
        with tifffile.TiffFile(next(pathlib.Path(folder).glob("*.tif"))) as t:
            self.tag = t.pages[0].tags[50844].value
        sec = lambda a, b: float((np.datetime64(a[:-1]) - np.datetime64(b[:-1])) / np.timedelta64(1, "s"))
        self.T = sec(m["stop_timestamp"], m["start_timestamp"])
        vec = m["state"]["state_vectors"]
        self.orbit = CubicHermiteSpline([sec(v["time"], m["start_timestamp"]) for v in vec], [v["position"] for v in vec],
                                        [v["velocity"] for v in vec])
        self.spacing = np.array([self.s.da, self.s.dr])

    def pixels(self, pts):
        return rpc(self.tag, pts)

    def read(self, lo, shape):
        x = np.asarray(self.s.slc()[lo[0]:lo[0] + shape[0], lo[1]:lo[1] + shape[1]]).astype(np.float32)
        return x[..., 0] + 1j * x[..., 1]

    def spectrum(self, img):
        n, m = img.shape
        g = self.s.meta["image"]["image_geometry"]
        taper = signal.windows.tukey(n, .075)[:, None] * signal.windows.tukey(m, .12)[None]
        a, r = fft.fftfreq(n, self.s.da)[:, None], fft.fftfreq(m, self.s.dr)[None]
        angle = np.arctan2(a, self.s.k0 + r)
        t = np.linspace(0, self.T, 2049)
        th = np.polynomial.polynomial.polyval(t, g["polar_angle_polynomial"]["coefficients"])
        if th[-1] < th[0]:
            th, t = th[::-1], t[::-1]
        tau = np.interp(angle, th, t, left=np.nan, right=np.nan)
        tau = np.where(np.abs(r) <= self.s.meta["image"]["processed_range_bandwidth"] / C, tau, np.nan)
        return fft.fft2(img * taper.astype("f"), workers=2), tau, lambda x: fft.ifft2(x, workers=2)


class Iceye:
    """Columns are azimuth in the file; turned here so rows are. Look time is linear in azimuth frequency."""
    guard = np.array([660, 148])

    def __init__(self, folder):
        self.s = iceye.Scene(folder)
        p = self.s.meta
        self.tag = None
        sec = lambda a, b: float((np.datetime64(a.rstrip("Z")) - np.datetime64(b.rstrip("Z"))) / np.timedelta64(1, "s"))
        self.T = sec(p["end_datetime"], p["start_datetime"])
        vec = p["iceye:orbit_states"]
        self.orbit = CubicHermiteSpline([sec(v["time"], p["start_datetime"]) for v in vec], [v["position"] for v in vec],
                                        [v["velocity"] for v in vec])
        self.fraction = p["iceye:processing_bandwidth_azimuth"] / p["iceye:processing_prf"]
        self.spacing = np.array([self.s.da, self.s.dr])

    def pixels(self, pts):
        row, col = self.s.pixel(*np.asarray(pts).T)
        return np.column_stack((col, row))                               # azimuth first

    def read(self, lo, shape):
        v = self.s.raw(lo[1], lo[1] + shape[1], lo[0], lo[0] + shape[0]).astype(np.float32)
        return np.ascontiguousarray(((v[..., 0] / 1e4) ** 4 * np.exp(2j * np.pi * v[..., 1] / 65536)).astype(np.complex64).T)

    def spectrum(self, img):
        n = img.shape[0]
        f = fft.fftfreq(n)[:, None]
        tau = np.where(np.abs(f) <= self.fraction / 2, self.T * (.5 + f / self.fraction), np.nan)
        return fft.fft(img * signal.windows.tukey(n, .075)[:, None].astype("f"), axis=0, workers=2), tau, \
            lambda x: fft.ifft(x, axis=0, workers=2)


def fine_shift(a, b):
    """Shift of b against a, (n, 2) pixels, that maximises |sum F(b) conj F(a) exp(2 pi i k.r)|."""
    cross = fft.fft2(b) * fft.fft2(a).conj()
    n, h, w = a.shape
    i = np.abs(fft.ifft2(cross)).reshape(n, -1).argmax(1)
    r = np.column_stack(np.unravel_index(i, (h, w))).astype(float)
    r = (r + [h / 2, w / 2]) % [h, w] - [h / 2, w / 2]
    ky, kx = 2j * np.pi * fft.fftfreq(h), 2j * np.pi * fft.fftfreq(w)
    turned = lambda r: cross * np.exp(r[:, 0, None] * ky)[:, :, None] * np.exp(r[:, 1, None] * kx)[:, None, :]
    off = np.linspace(-1, 1, 11)
    local = np.abs(np.einsum("jy,nyx,kx->njk", np.exp(off[:, None] * ky), turned(r), np.exp(off[:, None] * kx)))
    j, k = np.unravel_index(local.reshape(n, -1).argmax(1), (11, 11))
    r += np.column_stack([off[j], off[k]])
    dot = lambda p, q: (p.conj() * q).real
    for _ in range(6):
        p = turned(r)
        py, px = p * ky[None, :, None], p * kx[None, None, :]
        f, fy, fx = p.sum((1, 2)), py.sum((1, 2)), px.sum((1, 2))
        fyy, fxx, fyx = (py * ky[None, :, None]).sum((1, 2)), (px * kx[None, None, :]).sum((1, 2)), (py * kx[None, None, :]).sum((1, 2))
        gy, gx = dot(f, fy), dot(f, fx)
        yy, xx, yx = dot(f, fyy) + abs(fy) ** 2, dot(f, fxx) + abs(fx) ** 2, dot(f, fyx) + dot(fy, fx)
        det = yy * xx - yx * yx
        ok = (det > 0) & (yy < 0)
        step = -np.stack([xx * gy - yx * gx, yy * gx - yx * gy], 1) / np.where(ok, det, 1)[:, None] * ok[:, None]
        step = np.clip(step, -.45, .45)
        r += step
        if abs(step).max() < 1e-5:
            break
    return r


def geometry(scene, t, pts):
    """Steering phase per metre of height, (pairs, stations), for the two baselines of the protocol."""
    lat, lon = np.deg2rad(pts[:, :2]).T
    up = np.column_stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    xyz = capella.ecef(pts[:, 0], pts[:, 1], pts[:, 2])
    mid = scene.orbit(scene.T / 2)
    los = mid - xyz
    los /= np.linalg.norm(los, axis=1)[:, None]
    cosine = (up * los).sum(1)
    sine = np.sqrt(1 - cosine ** 2)
    pos = scene.orbit(t)
    ranges = np.linalg.norm(pos[:, None] - xyz[None], axis=2)
    v = (scene.orbit(scene.T / 2 + .05) - scene.orbit(scene.T / 2 - .05)) / .1
    axis = v - los * (los @ v)[:, None]
    axis /= np.linalg.norm(axis, axis=1)[:, None]
    elev = (up - cosine[:, None] * los) / sine[:, None]
    return {"along": 4 * np.pi * (pos - mid) @ axis.T / (ranges * sine), "elevation": 4 * np.pi * (pos - mid) @ elev.T / (ranges * sine)}


def measure(date, his=False):
    scene = (Iceye if date == "20250602" else Capella)(ROOT / "data" / FOLDER[date])
    pts = stations(his)
    rc = scene.pixels(pts)
    lo = np.floor(rc.min(0)).astype(int) - scene.guard
    shape = tuple(fft.next_fast_len(int(k)) for k in np.ceil(rc.max(0)).astype(int) + scene.guard - lo)
    img = scene.read(lo, shape)
    az, rg = (np.floor(rc).astype(int) + 1 - lo).T
    spec, tau, back = scene.spectrum(img)
    tau = np.nan_to_num(tau, nan=-2 * scene.T)
    coarse = (az[:, None, None] + np.arange(-64, 64)[None, :, None], rg[:, None, None] + np.arange(-64, 64)[None, None, :])
    fy, fx = az[:, None, None] + np.arange(-12, 12)[None, :, None], rg[:, None, None] + np.arange(-16, 16)[None, None, :]
    power = np.median(np.abs(img[fy, fx]) ** 2, axis=(1, 2))

    def look(t):
        rel = (tau - t) / (scene.T / 4)
        x = back(spec * np.where(np.abs(rel) <= 1, .54 + .46 * np.cos(np.pi * rel), 0).astype("f"))
        return x, fft.fft2(x[coarse], workers=2), x[fy, fx]

    def pair(prev, cur):
        corr = fft.ifft2(cur[1] * prev[1].conj(), workers=2)
        whole = (np.column_stack(np.unravel_index(np.abs(corr).reshape(len(corr), -1).argmax(1), (128, 128))) + 64) % 128 - 64
        return whole + fine_shift(prev[2], cur[0][fy + whole[:, 0, None, None], fx + whole[:, 1, None, None]])

    times = np.linspace(.25, .75, NLOOK) * scene.T
    fixed = look(times[MASTER])[1:]
    res, held = {p: [] for p in PAIRS}, {}
    for i, t in enumerate(times):
        cur = look(t)
        for name, j, prev in (("adjacent", i - 1, held.get(i - 1)), ("lag8", i - 8, held.get(i - 8)),
                              ("fixed", MASTER, (None, *fixed) if i != MASTER else None)):
            if prev is not None:
                res[name].append(((times[j] + t) / 2, pair(prev, cur)))
        held[i] = (None, cur[1], cur[2])
        held.pop(i - 8, None)
        if i % 32 == 0:
            print(date, i, "/", NLOOK - 1, flush=True)
    out = dict(spacing=scene.spacing, power=power, native=rc)
    for name, series in res.items():
        mid, shift = np.array([s[0] for s in series]), np.array([s[1] for s in series])
        out.update({f"{name}_shift": shift, f"{name}_times": mid, **{f"{name}_{k}": v for k, v in geometry(scene, mid, pts).items()}})
    WORK.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(WORK / f"{date}{'_his' if his else ''}.npz", **out)


centre = lambda a: a - a.mean(axis=0, keepdims=True)


class Bank:
    """One pairing of one scan: the complex shift series with the ring's median removed, and its noise weights."""

    def __init__(self, d, pair):
        v = d[pair + "_shift"] * d["spacing"]
        v = v - np.median(v[:, -32:, :], axis=1)[:, None, :]
        y = v[..., 0] + 1j * v[..., 1]
        self.rms = np.sqrt(np.mean(np.abs(y) ** 2, axis=0))
        self.y = centre(y)
        ref = self.y[:, -32:]
        cov = ref @ ref.conj().T / ref.shape[1]
        self.chol = cholesky(.75 * cov + .25 * cov.trace().real / len(cov) * np.eye(len(cov)), lower=True)
        self.yw = solve_triangular(self.chol, self.y, lower=True)
        self.k = {g: d[f"{pair}_{g}"] for g in GEOMETRY}

    def match(self, geo, lam, filt, cols, z):
        a, y = centre(np.exp(1j * self.k[geo][:, cols] * np.asarray(z) / lam)), self.y[:, cols]
        if filt == "whitened":
            a, y = solve_triangular(self.chol, a, lower=True), self.yw[:, cols]
        return np.abs((a.conj() * y).sum(0)) ** 2 / ((np.abs(a) ** 2).sum(0) * (np.abs(y) ** 2).sum(0))


def rank(v):
    c = v[1:]
    med = np.median(c)
    return {"beaten": int((c < v[0]).sum()), "margin": float((v[0] - med) / max(np.median(np.abs(c - med)), 1e-15))}


RECIPES = list(itertools.product(PAIRS, GEOMETRY, LAMBDAS, FILTERS))


def load(path):
    with np.load(path, allow_pickle=False) as d:
        return {p: Bank(d, p) for p in PAIRS}, d["power"]


def treat(data, i, label=LABEL):
    """A site's whole treatment: recipe chosen on the first scan, then ranks and his gate on the others."""
    cols = np.arange(33 * i, 33 * (i + 1))

    def ranks(date, recipe):
        banks, power = data[date]
        b = banks[recipe[0]]
        return rank(b.match(*recipe[1:], cols, label)), rank(b.rms[cols]), rank(power[cols])

    train = [(ranks(DATES[0], r)[0], r) for r in RECIPES]
    best = max(train, key=lambda t: (t[0]["beaten"], t[0]["margin"]))
    row = {"recipe": list(best[1]), "train": best[0]["beaten"]}
    for date in DATES[1:]:
        f, r, p = ranks(date, best[1])
        row[date] = {"beaten": f["beaten"], "rms": r["beaten"], "brightness": p["beaten"],
                     "passes": bool(f["beaten"] >= NEED and f["beaten"] > max(r["beaten"], p["beaten"]))}
    row["both"] = all(row[d]["passes"] for d in DATES[1:])
    return row, lambda date, recipe: ranks(date, recipe)[0]["beaten"]


def check():
    """Our measurements at his 131 stations against the arrays he published."""
    out = {}
    for date in DATES:
        with np.load(WORK / f"{date}_his.npz") as a, np.load(THEIRS / f"{date}.npz", allow_pickle=False) as b:
            out[date] = {p: {"shift_correlation_az_rg": [float(np.corrcoef(a[p + "_shift"][..., k].ravel(), b[p + "_shift"][..., k].ravel())[0, 1])
                                                         for k in (0, 1)],
                             "median_abs_difference_px": float(np.median(np.abs(a[p + "_shift"] - b[p + "_shift"]))),
                             "geometry_max_relative_difference": float(max(np.abs(a[f"{p}_{g}"] / b[f"{p}_{g}"] - 1).max() for g in GEOMETRY))}
                         for p in PAIRS}
    ours = {d: load(WORK / f"{d}_his.npz") for d in DATES}
    his = {d: load(THEIRS / f"{d}.npz") for d in DATES}
    for who, data in (("ours", ours), ("his_arrays_our_scoring", his)):
        out[who] = {name: treat(data, i, h)[0] for i, (name, h) in enumerate(zip(KNOWN, (43., 21., -30.)))}
        king = out[who]["King"]["recipe"]
        out[who]["with_kings_recipe"] = {name: {d: treat(data, i, h)[1](d, tuple(king)) for d in DATES}
                                         for i, (name, h) in enumerate(zip(KNOWN, (43., 21., -30.)))}
    (OUT / "kings_check.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


def score():
    names = list(sites())
    data = {d: load(WORK / f"{d}.npz") for d in DATES}
    rows, fn = {}, {}
    for i, n in enumerate(names):
        rows[n], fn[n] = treat(data, i)
    king = tuple(rows["King"]["recipe"])
    for n in names:                                   # secondary: the King's own recipe everywhere
        rows[n]["kings_recipe"] = {d: fn[n](d, king) for d in DATES}
    places = [n for n in names if n not in KNOWN]
    both = sum(rows[n]["both"] for n in places)
    p = (1 + both) / (1 + len(places))
    res = {"king": rows["King"], "places": len(places), "places_passing_both": int(both), "p": p,
           "verdict": "not reproduced" if not rows["King"]["both"] else "specific" if p < .05 else "not specific",
           "single_scan_pass_rate": float(np.mean([rows[n][d]["passes"] for n in places for d in DATES[1:]])),
           "single_scan_rank_only_rate": float(np.mean([rows[n][d]["beaten"] >= NEED for n in places for d in DATES[1:]])),
           "chance_rank_only_rate": 2 / 33,
           "places_passing_both_ranks_with_kings_recipe": int(sum(all(rows[n]["kings_recipe"][d] >= NEED for d in DATES[1:]) for n in places)),
           "rows": rows}
    (OUT / "kings.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=1))
    for n in names:
        r = rows[n]
        print(f"{n:14s} train {r['train']:2d}  oct {r[DATES[1]]['beaten']:2d}  june {r[DATES[2]]['beaten']:2d}  both {r['both']}")


def heights():
    """Secondary, on his published arrays: at how many wrong height labels does the King's position rank as high?"""
    data = {d: load(THEIRS / f"{d}.npz") for d in DATES}
    recipe = tuple(treat(data, 0)[0]["recipe"])
    out = {"recipe": list(recipe)}
    for d in DATES:
        b = data[d][0][recipe[0]]
        beaten = [rank(b.match(*recipe[1:], np.arange(33), h))["beaten"] for h in HEIGHTS]
        out[d] = {"at_label": rank(b.match(*recipe[1:], np.arange(33), LABEL))["beaten"],
                  "share_of_heights_at_or_above_31": float(np.mean(np.array(beaten) >= NEED)),
                  "median_beaten": float(np.median(beaten)), "beaten": beaten}
    (OUT / "kings_heights.json").write_text(json.dumps(out, indent=1) + "\n")
    print({d: {k: v for k, v in o.items() if k != "beaten"} for d, o in out.items() if d != "recipe"})


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "measure":
        measure(sys.argv[2], his=len(sys.argv) > 3)
    elif what == "sites":
        print(len(sites()) - 3, "places:", [k for k in sites() if k not in KNOWN])
    else:
        {"check": check, "score": score, "heights": heights}[what]()
