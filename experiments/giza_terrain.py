"""Scan heights over the whole Capella scenes against the Copernicus 30 m elevation model.

    PYTHONPATH=. .venv/bin/python experiments/giza_terrain.py

An independent check of the height axis. Window and Doppler settings are the ones chosen
on Khafre in giza_heights.py, with 15 range rows per window instead of 5 because terrain is gentle.
The city east of the plateau is about 50 m lower than the focus plane, so agreement there
cannot come from the zero-lag artefact that makes level ground look right by default.

Cells are kept if their peak correlation exceeds 0.22. That threshold and the form of the
calibration (an offset and a tilt with range, found to be needed on a 64-pair run of these
same scenes) were chosen after looking. The calibration is fitted on alternate 800 m strips
and scored on the others. `no_scan` is the error of guessing terrain from range alone, and
`metres_per_metre` the scan's response to terrain after a full quadratic surface in position
is removed: 1 if the axis is right, 0 if the scan only follows position.
Elevation: Copernicus DEM GLO-30 (EGM2008) plus 15.5 m of geoid.
"""
import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from giza_heights import GEOID, NFFT, OUT, PASSES, ROOT, SEP, WIDTH

from biondi import scan
from biondi.capella import Scene

Z = np.arange(-120.0, 341.0, 3.0)
WINDOW, ROW_STEP, COL_STEP, PEAK = (15, 384), 200, 800, 0.22
DEM = ROOT / "data/dem/Copernicus_DSM_COG_10_N29_00_E031_00_DEM.tif"


def grid(scene):
    n_az, n_rg, _ = scene.slc().shape
    return np.arange(300, n_rg - 300, ROW_STEP), np.arange(1200, n_az - 1200, COL_STEP)


def strip(date, k, n_pairs, shuffle):
    scene = Scene(ROOT / "data" / PASSES[date])
    rows, cols = grid(scene)
    per = (NFFT - 2000) // COL_STEP
    cols = cols[k * per:(k + 1) * per]
    c0 = min(max(0, int(cols.mean()) - NFFT // 2), scene.slc().shape[0] - NFFT)
    pad = WINDOW[0] // 2 + 1                               # only the rows the windows use are loaded
    chip = np.concatenate([scene.chip(r - pad, r + pad, c0, c0 + NFFT) for r in rows])
    r, c = np.meshgrid(np.arange(rows.size) * 2 * pad + pad, cols - c0, indexing="ij")
    cc = scan.heights(chip, np.stack([r.ravel(), c.ravel()], axis=1), scene.height_phase, Z - scene.h0, n_pairs,
                      WIDTH, SEP, WINDOW, shuffle=shuffle)
    return cc.reshape(rows.size, cols.size, Z.size)


def dem_heights(scene):
    """Mean model height over each grid cell, by projecting the elevation model into the image."""
    import tifffile
    z = tifffile.imread(DEM).astype(float)
    lat, lon = 30 - (np.arange(z.shape[0]) + 0.5) / z.shape[0], 31 + (np.arange(z.shape[1]) + 0.5) / z.shape[1]
    i, j = np.flatnonzero(np.abs(lat - 29.975) < 0.04), np.flatnonzero(np.abs(lon - 31.131) < 0.045)
    la, lo = np.meshgrid(lat[i], lon[j], indexing="ij")
    h = z[np.ix_(i, j)] + GEOID
    r, c = scene.pixel(la.ravel(), lo.ravel(), h.ravel())
    tree = cKDTree(np.stack([r * scene.dr, c * scene.da], axis=1))
    rows, cols = grid(scene)
    rr, cc = np.meshgrid(rows * scene.dr, cols * scene.da, indexing="ij")
    d, k = tree.query(np.stack([rr.ravel(), cc.ravel()], axis=1), k=4)
    return np.where(d.max(axis=1) < 90, h.ravel()[k].mean(axis=1), np.nan).reshape(rr.shape)


def fit(y, terms):
    """Least squares with outliers down-weighted (Cauchy-like, 10 m)."""
    w = np.ones(len(y))
    for _ in range(50):
        c = np.linalg.lstsq(terms * w[:, None], y * w, rcond=None)[0]
        w = 1 / np.sqrt(1 + ((y - terms @ c) / 10) ** 2)
    return c


def evaluate(cc, dem, scene):
    """Calibrate offset and range tilt on one half of the azimuth blocks, score the other, swap."""
    rows, cols = grid(scene)
    r, c = np.meshgrid((rows - scene.ref[0]) * scene.dr / 1000, (cols - scene.ref[1]) * scene.da / 1000, indexing="ij")
    k, peak = cc.argmax(axis=2), cc.max(axis=2)
    ok = np.isfinite(dem) & (peak > PEAK) & (k > 1) & (k < Z.size - 2)
    y, h, r, c = Z[k][ok] - scene.h0, dem[ok] - scene.h0, r[ok], c[ok]
    half = np.floor(c / 0.8).astype(int) % 2 == 0
    plane = np.stack([np.ones(y.size), r], axis=1)
    e, null, coef = np.empty(y.size), np.empty(y.size), []
    for train in (half, ~half):
        q = fit((y - h)[train], plane[train])
        coef.append([round(float(v), 1) for v in q])
        e[~train] = (y - h - plane @ q)[~train]
        null[~train] = (h - plane @ fit(h[train], plane[train]))[~train]     # terrain guessed from range alone
    full = np.stack([np.ones(y.size), r, c, r * c, r ** 2, c ** 2], axis=1)
    slope = lambda i: fit(y[i], np.column_stack([full[i], h[i]]))[-1]
    rng = np.random.default_rng(0)
    boot = [slope(rng.integers(0, y.size, y.size)) for _ in range(200)]
    flat = lambda v: v - full @ np.linalg.lstsq(full, v, rcond=None)[0]
    return dict(cells=int(ok.sum()), of=int(np.isfinite(dem).sum()), offset_and_tilt_per_km=coef,
                raw_median_abs_error_m=float(np.median(np.abs(y - h))),
                held_out_median_abs_error_m=float(np.median(np.abs(e))), held_out_within_15m=float((np.abs(e) < 15).mean()),
                no_scan_median_abs_error_m=float(np.median(np.abs(null))),
                metres_per_metre=float(slope(slice(None))), metres_per_metre_95=[float(v) for v in np.percentile(boot, [2.5, 97.5])],
                spearman_after_removing_position=float(spearmanr(flat(y), flat(h))[0]))


def main(n_pairs=5000):
    out, keep = {}, {}
    with ProcessPoolExecutor(6) as ex:
        jobs = {}
        for d in PASSES:
            blocks = int(np.ceil(grid(Scene(ROOT / "data" / PASSES[d]))[1].size / ((NFFT - 2000) // COL_STEP)))
            for name, shuffle, n in (("real", None, n_pairs), ("shuffled", 1, min(n_pairs, 500))):
                jobs[d, name] = [ex.submit(strip, d, k, n, shuffle) for k in range(blocks)]
        maps = {k: np.concatenate([j.result() for j in v], axis=1) for k, v in jobs.items()}
    for d in PASSES:
        scene = Scene(ROOT / "data" / PASSES[d])
        dem = keep[f"{d}_dem"] = dem_heights(scene)
        for name in ("real", "shuffled"):
            out[f"{d}/{name}"] = q = evaluate(maps[d, name], dem, scene)
            print(d, name, json.dumps(q), flush=True)
            keep[f"{d}_{name}_height"] = Z[maps[d, name].argmax(axis=2)].astype(np.float32)
            keep[f"{d}_{name}_peak"] = maps[d, name].max(axis=2).astype(np.float32)
    return out, keep


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
    out, keep = main(n)
    if n == 5000:
        (OUT / "giza_terrain.json").write_text(json.dumps(out, indent=1))
        np.savez_compressed(OUT / "giza_terrain_maps.npz", **keep)
