"""Adding neighbouring cells' height curves before the peak is read: does it give more lock?

    PYTHONPATH=. .venv/bin/python experiments/height_pooling.py

`giza_terrain.py` and `blind_height.py` read a height from each window alone and keep it if
its own correlation passes 0.22. Two questions about the windows that fail.

weak    Do they hold any height at all? Every window with a peak below 0.08 has its curve
        shifted by the elevation model's height, and all are averaged. `excess` is the height
        of the resulting peak over the same average with the heights dealt out at random, and
        `windows_for_5_sigma` is how many such windows would have to be pooled to see it.
patch   Curves of k x k neighbouring windows, each less its own median, are averaged and the
        peak read. A patch is kept if it beats the 99th percentile of patches whose curves were
        first rolled by random heights, which keeps the noise and destroys the agreement. (For
        single windows that null does nothing, so 0.22 is used.) One offset per scene is
        fitted on alternate 800 m strips and scored on the others against two guesses made
        without the scan. `p` is the share of elevation models slid 1 km or more along azimuth
        that the scan follows at least as well.

The range tilt is removed first with `Scene.range_defocus`, or curves in a patch would not
line up. Exploratory: all four scenes have been scored before. Syria and Morocco are decoded to
about 12 GB of scratch files in data/blind-A and data/blind-B, which can be deleted afterwards.
"""
import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from blind_height import dem_heights, folder
from giza_terrain import COL_STEP, NFFT, OUT, ROOT, SEP, WIDTH, fit, grid
from height_tilt import predicted_tilt, robust
from scipy.ndimage import uniform_filter

from biondi import scan
from biondi.capella import Scene

SCENES = {"giza-sep": (ROOT / "data/capella-giza-2024-09-16", 29.975, 31.131),
          "giza-oct": (ROOT / "data/capella-giza-2024-10-04", 29.975, 31.131),
          "syria": (folder("A"), 33.817, 37.149), "morocco": (folder("B"), 30.529, -9.673)}
OUTPUT = np.arange(-200.0, 201.0, 4.0)              # metres from the reference height
RAW = np.arange(-300.0, 301.0, 4.0)                 # wide enough to hold the tilt as well
WINDOW, N_PAIRS, POOL = (15, 512), 256, (1, 3, 5, 9, 15)


def strip(name, k):
    scene = Scene(SCENES[name][0])
    rows, cols = grid(scene)
    per = (NFFT - 2000) // COL_STEP
    cols = cols[k * per:(k + 1) * per]
    c0 = min(max(0, int(cols.mean()) - NFFT // 2), scene.slc().shape[0] - NFFT)
    pad = WINDOW[0] // 2 + 1
    chip = np.concatenate([scene.chip(r - pad, r + pad, c0, c0 + NFFT) for r in rows])
    r, c = np.meshgrid(np.arange(rows.size) * 2 * pad + pad, cols - c0, indexing="ij")
    cc = scan.heights(chip, np.stack([r.ravel(), c.ravel()], axis=1), scene.height_phase, RAW, N_PAIRS, WIDTH, SEP,
                      WINDOW).reshape(rows.size, cols.size, RAW.size)
    tilt = predicted_tilt(scene) * (rows - scene.ref[0]) * scene.dr / 1e3
    return np.stack([[np.interp(OUTPUT + t, RAW, v) for v in row] for t, row in zip(tilt, cc)]).astype(np.float32)


def response(y, h, full):
    return float(fit(y, np.column_stack([full, h]))[-1])


def weak(name, cc, dem, below=0.08, deals=200):
    h = dem - Scene(SCENES[name][0]).h0
    ok = np.isfinite(dem) & (cc.max(axis=2) < below) & (np.abs(h) < 90)
    curves, h, lag = cc[ok], h[ok], np.arange(-100, 101, 4)
    step = OUTPUT[1] - OUTPUT[0]
    rows, base = np.arange(len(h))[:, None], (lag - OUTPUT[0]) / step

    def aligned(h):
        x = base + h[:, None] / step
        k = np.floor(x).astype(int)
        return curves[rows, k] * (1 - x + k) + curves[rows, k + 1] * (x - k)

    a, rng = aligned(h), np.random.default_rng(0)
    k = int(a.mean(axis=0).argmax())
    dealt = np.array([aligned(rng.permutation(h)).mean(axis=0) for _ in range(deals)])
    excess = float(a.mean(axis=0)[k] - dealt.mean(axis=0)[k])
    return dict(windows=len(h), excess=round(excess, 4), sigma=round(excess / float(dealt.std(axis=0)[k]), 1), at_m=int(lag[k]),
                p=round((1 + int((dealt.max(axis=1) >= a.mean(axis=0).max()).sum())) / (1 + deals), 3),
                windows_for_5_sigma=int((5 * a[:, k].std() / excess) ** 2) if excess > 0 else None)


def evaluate(name, cc, dem):
    scene = Scene(SCENES[name][0])
    rows, cols = grid(scene)
    r, c = np.meshgrid((rows - scene.ref[0]) * scene.dr / 1e3, (cols - scene.ref[1]) * scene.da / 1e3, indexing="ij")
    out, rng = {}, np.random.default_rng(0)
    level = cc - np.median(cc, axis=2, keepdims=True)
    turn = (np.arange(OUTPUT.size) + rng.integers(0, OUTPUT.size, cc.shape[:2])[..., None]) % OUTPUT.size
    rolled = np.take_along_axis(level, turn, axis=2)
    for k in POOL:
        a, b = (uniform_filter(x, (k, k, 1), mode="nearest") for x in (level if k > 1 else cc, rolled))
        i, peak = a.argmax(axis=2), a.max(axis=2)
        cut = float(np.percentile(b.max(axis=2), 99)) if k > 1 else 0.22
        ok = np.isfinite(dem) & (peak > cut) & (i > 0) & (i < OUTPUT.size - 1)
        res = dict(patch_m=[round(k * 200 * scene.dr), round(k * COL_STEP * scene.da)], threshold=round(cut, 3),
                   cells=int(ok.sum()), share=round(float(ok.sum() / np.isfinite(dem).sum()), 3))
        out[k] = res
        if ok.sum() < 60:
            continue
        got = OUTPUT[i]
        y, h, rr, cs = got[ok], dem[ok] - scene.h0, r[ok], c[ok]
        one = np.ones((y.size, 1))
        plane = np.column_stack([one, rr])
        full = np.column_stack([one, rr, cs, rr * cs, rr ** 2, cs ** 2])
        half = np.floor(cs / 0.8).astype(int) % 2 == 0
        e, g1, g2 = np.empty(y.size), np.empty(y.size), np.empty(y.size)
        for t in (half, ~half):
            e[~t] = (y - h)[~t] - robust((y - h)[t], one[t])[0]
            g1[~t] = (h - plane @ fit(h[t], plane[t]))[~t]
            g2[~t] = (h - full @ fit(h[t], full[t]))[~t]
        true, least = response(y, h, full), int(np.ceil(1000 / (COL_STEP * scene.da)))
        slid = []
        for s in range(least, dem.shape[1] - least + 1):
            m = ok & np.isfinite(q := np.roll(dem, s, axis=1))
            slid.append(response(got[m], q[m], np.column_stack([np.ones(m.sum()), r[m], c[m], r[m] * c[m], r[m] ** 2, c[m] ** 2])))
        med = lambda v: round(float(np.median(np.abs(v))), 1)
        res.update(offset=round(float(robust(y - h, one)[0]), 1), error_m=med(e), guess_range_m=med(g1), guess_surface_m=med(g2),
                   metres_per_metre=round(true, 2), p=round((1 + int((np.array(slid) >= true).sum())) / (1 + len(slid)), 3))
    return out


def main(names, cache=None):
    out = {}
    with ProcessPoolExecutor(4) as ex:
        for name in names:
            saved = pathlib.Path(cache) / f"cube_{name}.npz" if cache else None
            if saved and saved.exists():
                cc, dem = (np.load(saved)[k] for k in ("cc", "dem"))
            else:
                scene = Scene(SCENES[name][0])
                scene.slc()                          # decode once, before the workers start
                n = int(np.ceil(grid(scene)[1].size / ((NFFT - 2000) // COL_STEP)))
                cc = np.concatenate(list(ex.map(strip, [name] * n, range(n))), axis=1)
                dem = dem_heights(scene, *SCENES[name][1:])
            out[name] = dict(weak=weak(name, cc, dem), patch=evaluate(name, cc, dem))
            print(name, json.dumps(out[name]["weak"]), flush=True)
            for k, q in out[name]["patch"].items():
                print("  ", k, json.dumps(q), flush=True)
    (OUT / "height_pooling.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(list(SCENES), *sys.argv[1:])
