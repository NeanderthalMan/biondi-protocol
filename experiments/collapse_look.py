"""Was there a warning? Motion and coherence at each dated collapse against similar ground nearby. docs/collapse-warning.md

    PYTHONPATH=.:experiments python experiments/collapse_look.py
"""
import glob
import json
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import collapse_pairs as cp
from biondi import local_sag as ls

HALF, APART, ALIKE = 10000, 600, .08      # window half width; controls stay this far off; coherence within this of the site's
RUNS = (18, 8, 4)                         # pairs before the collapse that are added up


def read(folder, a, b, e, n):
    import rasterio
    from pyproj import Transformer
    from rasterio.windows import from_bounds
    hit = glob.glob(os.path.join(folder, f"*_{a.replace('-', '')}_{b.replace('-', '')}_*"))
    out = []
    for kind in ("wrapped_phase", "corr"):
        with rasterio.open(glob.glob(os.path.join(hit[0], f"*_{kind}.tif"))[0]) as src:
            x, y = Transformer.from_crs("EPSG:4326", src.crs, always_xy=True).transform(e["lon"], e["lat"])
            pixel = src.transform.a
            x, y = np.round(x / pixel) * pixel, np.round(y / pixel) * pixel
            w = from_bounds(x - HALF, y - HALF, x + HALF, y + HALF, src.transform)
            w = w.round_offsets().round_lengths()
            m = src.read(1, window=w, boundless=True, fill_value=0).astype("float32")
            out.append(np.where(m == 0, np.nan, m))
    return out[0], out[1], pixel


def one(row):
    e = cp.events()[row["site"]]
    folder = os.path.join(cp.DATA, cp.name(row))
    days = row["before"] + row["after"]
    maps = []
    for a, b in zip(days, days[1:]):
        p, c, pixel = read(folder, a, b, e, 0)
        maps.append(ls.pair_maps(p, c, pixel))
    motion, drop, around = (np.stack([m[i] for m in maps]) for i in range(3))
    before = len(row["before"]) - 1
    reach = max(e["position_error_m"], 30)
    mid = motion.shape[1] // 2, motion.shape[2] // 2
    level = np.nanmean(around[:before] + drop[:before], 0)
    y, x = np.mgrid[:motion.shape[1], :motion.shape[2]]
    far = np.hypot(y - mid[0], x - mid[1]) * pixel > APART + reach
    if not np.isfinite(level[mid]):
        return {"site": row["site"], "name": e["name"], "burst": row["burst"], "size_m": e["size_m"], "no_data": True}
    alike = far & (np.abs(level - level[mid]) < ALIKE)
    others = np.zeros_like(alike)
    others[::3, ::3] = alike[::3, ::3]
    out = {"site": row["site"], "name": e["name"], "burst": row["burst"], "size_m": e["size_m"], "coherence": round(float(level[mid]), 2),
           "controls": int(others.sum()), "pairs": before, "tests": {}}

    def test(name, a, unit):
        s = ls.strongest(a, reach, pixel)
        v = s[others]
        out["tests"][name] = {"here": round(float(s[mid]), 3), "typical": round(float(np.median(v[np.isfinite(v)])), 3),
                              "one_in_100": round(float(np.percentile(v[np.isfinite(v)], 99)), 3), "p": round(float(ls.rank(s[mid], v)), 4), "unit": unit}
    for n in RUNS:
        if n <= before or n == RUNS[0]:
            test(f"motion, last {min(n, before)} pairs", np.abs(np.sum(motion[max(0, before - n):before], 0)), "mm")
    half = max(before // 2, 1)
    test("coherence lost, last 4 pairs", np.nanmean(drop[:half], 0) - np.nanmean(drop[before - 4:before], 0), "")
    test("coherence lost, last pair", np.nanmean(drop[:before - 1], 0) - drop[before - 1], "")
    if len(maps) > before:
        test("ACROSS the collapse: coherence lost", np.nanmean(drop[:before], 0) - drop[before], "")
        test("ACROSS the collapse: motion", np.abs(motion[before]), "mm")
    out["running_total_mm"] = [round(float(v), 1) for v in np.cumsum(motion[:, mid[0], mid[1]])]
    return out


if __name__ == "__main__":
    rows = json.load(open(cp.PLAN))
    with ProcessPoolExecutor(5) as pool:
        out = list(pool.map(one, rows))
    json.dump(out, open(os.path.join(cp.HERE, "out", "collapse_look.json"), "w"), indent=1)
    for r in out:
        if r.get("no_data"):
            print(f"\n{r['site']} {r['name']} {r['burst']}: the site lies outside the usable part of the images")
            continue
        print(f"\n{r['site']} {r['name']} {r['burst']} size {r['size_m']} coherence {r['coherence']} controls {r['controls']}")
        for k, t in r["tests"].items():
            print(f"   {k:42s} here {t['here']:8.2f} typical {t['typical']:7.2f} 1-in-100 {t['one_in_100']:7.2f} {t['unit']:3s} p {t['p']}")
        print("   running total", r["running_total_mm"])
