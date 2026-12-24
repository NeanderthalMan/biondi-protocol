"""Blind test of scan.heights on two sites it was never tuned on. Register entry 6.

    PYTHONPATH=. .venv/bin/python experiments/blind_height.py plan      # the sites the rule picks
    PYTHONPATH=. .venv/bin/python experiments/blind_height.py check     # Giza, against giza_terrain.json
    PYTHONPATH=. .venv/bin/python experiments/blind_height.py score A   # once per site

Fixed in the commit that adds this file, before either image was downloaded.

Sites   Candidates are Capella's open spotlight SLCs of 25 s or more in polar format.
        blind_height_candidates.csv holds the 60 locations with the most relief for the
        blur of the height peak: relief is the standard deviation of the Copernicus model
        within 2.2 km after removing a quadratic surface, blur is the width of the
        correlation peak in metres of height. `sites()` takes the best two that are at most
        5 % trees and water, at most 10 % steeper than 25 degrees, span at most 400 m, and
        have Giza's pixel spacing. The limits were set after seeing the table of candidates,
        which holds nothing from any image. No image or thumbnail was opened.
        A is the test. B is the replication.

Method  Exactly giza_terrain.py: its windows, grid, peak threshold, offset and range tilt
        fitted on alternate 800 m strips and scored on the others. Two necessary changes:
        heights are searched over the same 460 m span centred on the site's own reference
        height, and the geoid comes from EGM96 at the site. 500 look pairs, not 5000:
        giza_heights.py gives the same answer from 128 upwards.

Marks   1 responds    metres per metre above that for the elevation model slid 1 km or more
                      along azimuth (every offset, wrapping), one-sided p < 0.05
        2 calibrated  metres per metre between 0.75 and 1.25
        3 useful      held-out median absolute error below the better of two guesses made
                      without the scan: height from range alone, and a quadratic surface in
                      position, both fitted on the same training strips
        A site passes if all three hold. The height scan is said to work if both sites pass.
        Fewer than 100 usable cells is a fail, not a reason to change the threshold.
"""
import csv
import json
import math
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))
import giza_terrain as gt
import giza_terrain_null as gn
from scipy.spatial import cKDTree

from biondi import scan
from biondi.capella import Scene

ROOT = pathlib.Path(__file__).parent.parent
OUT = pathlib.Path(__file__).parent / "out"
CSV = pathlib.Path(__file__).parent / "blind_height_candidates.csv"
OFFSETS = np.arange(-231.0, 232.0, 3.0)            # metres from the reference height
N_PAIRS, WORKERS, LEAST_CELLS = 500, 6, 100


def sites():
    """The two locations the rule picks: {'A': row, 'B': row}."""
    rows = [{k: v if k == "item" else float(v) for k, v in r.items()} for r in csv.DictReader(CSV.open())]
    ok = [r for r in rows if r["tree"] + r["water"] <= 0.05 and r["steep"] <= 0.10 and r["height_range_m"] <= 400
          and 0.040 <= r["azimuth_spacing_m"] <= 0.048 and abs(r["lat"] - 29.975) > 0.1]
    ok.sort(key=lambda r: -r["score"])
    second = next(r for r in ok if abs(r["lat"] - ok[0]["lat"]) + abs(r["lon"] - ok[0]["lon"]) > 1)
    return {"A": ok[0], "B": second}


def folder(key):
    return ROOT / "data" / ("capella-giza-2024-10-04" if key == "giza" else f"blind-{key}")


def dem_tile(lat, lon):
    n, e = math.floor(lat), math.floor(lon)
    return f"Copernicus_DSM_COG_10_{'N' if n >= 0 else 'S'}{abs(n):02d}_00_{'E' if e >= 0 else 'W'}{abs(e):03d}_00_DEM"


def geoid(lat, lon):
    """EGM96 height above the ellipsoid, metres (cdn.proj.org/us_nga_egm96_15.tif)."""
    import tifffile
    g = tifffile.imread(ROOT / "data/dem/us_nga_egm96_15.tif")
    return float(g[round((90 - lat) * 4), round((lon + 180) * 4) % 1440])


def strip(key, k, shuffle):
    scene = Scene(folder(key))
    rows, cols = gt.grid(scene)
    per = (gt.NFFT - 2000) // gt.COL_STEP
    cols = cols[k * per:(k + 1) * per]
    c0 = min(max(0, int(cols.mean()) - gt.NFFT // 2), scene.slc().shape[0] - gt.NFFT)
    pad = gt.WINDOW[0] // 2 + 1
    chip = np.concatenate([scene.chip(r - pad, r + pad, c0, c0 + gt.NFFT) for r in rows])
    r, c = np.meshgrid(np.arange(rows.size) * 2 * pad + pad, cols - c0, indexing="ij")
    cc = scan.heights(chip, np.stack([r.ravel(), c.ravel()], axis=1), scene.height_phase, OFFSETS, N_PAIRS,
                      gt.WIDTH, gt.SEP, gt.WINDOW, shuffle=shuffle)
    return cc.reshape(rows.size, cols.size, OFFSETS.size)


def dem_heights(scene, lat0, lon0):
    """Ellipsoidal model height over each grid cell; giza_terrain.dem_heights for any site."""
    import tifffile
    z = tifffile.imread(ROOT / "data/dem" / f"{dem_tile(lat0, lon0)}.tif").astype(float)
    lat = math.floor(lat0) + 1 - (np.arange(z.shape[0]) + 0.5) / z.shape[0]
    lon = math.floor(lon0) + (np.arange(z.shape[1]) + 0.5) / z.shape[1]
    i, j = np.flatnonzero(np.abs(lat - lat0) < 0.04), np.flatnonzero(np.abs(lon - lon0) < 0.045)
    la, lo = np.meshgrid(lat[i], lon[j], indexing="ij")
    h = z[np.ix_(i, j)] + geoid(lat0, lon0)
    r, c = scene.pixel(la.ravel(), lo.ravel(), h.ravel())
    rows, cols = gt.grid(scene)
    rr, cc = np.meshgrid(rows * scene.dr, cols * scene.da, indexing="ij")
    d, k = cKDTree(np.stack([r * scene.dr, c * scene.da], axis=1)).query(np.stack([rr.ravel(), cc.ravel()], axis=1), k=4)
    return np.where(d.max(axis=1) < 90, h.ravel()[k].mean(axis=1), np.nan).reshape(rr.shape)


def surface_guess(got, peak, dem, scene):
    """Held-out error of a quadratic surface in position, on the cells and strips of gt.evaluate."""
    rows, cols = gt.grid(scene)
    r, c = np.meshgrid((rows - scene.ref[0]) * scene.dr / 1000, (cols - scene.ref[1]) * scene.da / 1000, indexing="ij")
    ok = np.isfinite(dem) & (peak > gt.PEAK) & (got > gt.Z[1]) & (got < gt.Z[-2])
    h, r, c = dem[ok] - scene.h0, r[ok], c[ok]
    half = np.floor(c / 0.8).astype(int) % 2 == 0
    full = np.stack([np.ones(h.size), r, c, r * c, r ** 2, c ** 2], axis=1)
    e = np.empty(h.size)
    for train in (half, ~half):
        e[~train] = (h - full @ gt.fit(h[train], full[train]))[~train]
    return float(np.median(np.abs(e)))


def score(key, lat, lon):
    scene = Scene(folder(key))
    gt.Z = gn.Z = scene.h0 + OFFSETS                # evaluate() and response() read the axis from here
    dem = dem_heights(scene, lat, lon)
    blocks = int(np.ceil(gt.grid(scene)[1].size / ((gt.NFFT - 2000) // gt.COL_STEP)))
    scene.slc()                                     # decode once, before the workers start
    with ProcessPoolExecutor(WORKERS) as ex:
        jobs = {n: [ex.submit(strip, key, k, s) for k in range(blocks)] for n, s in (("real", None), ("shuffled", 1))}
        maps = {n: np.concatenate([j.result() for j in v], axis=1) for n, v in jobs.items()}
    out, keep = {}, {"dem": dem.astype(np.float32)}
    for name, cc in maps.items():
        got, peak = gt.Z[cc.argmax(axis=2)], cc.max(axis=2)
        keep[f"{name}_height"], keep[f"{name}_peak"] = got.astype(np.float32), peak.astype(np.float32)
        usable = int((np.isfinite(dem) & (peak > gt.PEAK) & (got > gt.Z[1]) & (got < gt.Z[-2])).sum())
        if usable < LEAST_CELLS:
            out[name] = dict(cells=usable, passed=False)
            continue
        q = gt.evaluate(cc, dem, scene)
        true = gn.response(got, peak, dem, scene)[0]
        least = int(np.ceil(1000 / (gt.COL_STEP * scene.da)))
        null = np.array([gn.response(got, peak, np.roll(dem, k, axis=1), scene)[0] for k in range(least, dem.shape[1] - least + 1)])
        q.update(offsets=len(null), p=(1 + int((null >= true).sum())) / (1 + len(null)),
                 null_95=np.percentile(null, [2.5, 97.5]).tolist(), surface_guess_m=surface_guess(got, peak, dem, scene))
        guess = min(q["surface_guess_m"], q["no_scan_median_abs_error_m"])
        q["marks"] = dict(responds=q["p"] < 0.05, calibrated=0.75 <= true <= 1.25, useful=q["held_out_median_abs_error_m"] < guess)
        q["passed"] = all(q["marks"].values())
        out[name] = q
    return out, keep


def main(verb, key=None):
    pick = sites()
    if verb == "plan":
        print(json.dumps(pick, indent=1))
    elif verb == "check":
        out, _ = score("giza", 29.975, 31.131)
        print(json.dumps(out, indent=1))
    elif verb == "score":
        path = OUT / f"blind_height_{key}.json"
        if path.exists():
            raise SystemExit(f"{path} exists: this site has been scored, and it is scored once")
        out, keep = score(key, pick[key]["lat"], pick[key]["lon"])
        path.write_text(json.dumps(dict(site=pick[key], **out), indent=1))
        np.savez_compressed(OUT / f"blind_height_{key}_maps.npz", **keep)
        print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
