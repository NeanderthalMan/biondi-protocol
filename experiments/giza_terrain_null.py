"""Is the terrain response in giza_terrain.py tied to the terrain that is really there?

    PYTHONPATH=. .venv/bin/python experiments/giza_terrain_null.py

Shuffling the looks keeps their average separation, so some height information survives it.
This null keeps the scan as it is and slides the elevation model along azimuth instead, by
every offset of at least 1 km (wrapping round), refitting the position surface each time.
"""
import json

import numpy as np
from giza_terrain import OUT, PASSES, PEAK, ROOT, Z, fit, grid
from scipy.stats import spearmanr

from biondi.capella import Scene


def response(got, peak, dem, scene):
    rows, cols = grid(scene)
    r, c = np.meshgrid((rows - scene.ref[0]) * scene.dr / 1000, (cols - scene.ref[1]) * scene.da / 1000, indexing="ij")
    ok = np.isfinite(dem) & (peak > PEAK) & (got > Z[1]) & (got < Z[-2])
    y, h, r, c = got[ok], dem[ok], r[ok], c[ok]
    full = np.stack([np.ones(y.size), r, c, r * c, r ** 2, c ** 2], axis=1)
    flat = lambda v: v - full @ np.linalg.lstsq(full, v, rcond=None)[0]
    return float(fit(y, np.column_stack([full, h]))[-1]), float(spearmanr(flat(y), flat(h))[0])


def main():
    maps, out = np.load(OUT / "giza_terrain_maps.npz"), {}
    for d, folder in PASSES.items():
        scene = Scene(ROOT / "data" / folder)
        dem = maps[f"{d}_dem"].astype(float)
        n, least = dem.shape[1], int(np.ceil(1000 / (800 * scene.da)))
        for name in ("real", "shuffled"):
            got, peak = maps[f"{d}_{name}_height"].astype(float), maps[f"{d}_{name}_peak"]
            true = response(got, peak, dem, scene)
            null = np.array([response(got, peak, np.roll(dem, k, axis=1), scene) for k in range(least, n - least + 1)])
            p = [(1 + int((null[:, i] >= true[i]).sum())) / (1 + len(null)) for i in (0, 1)]
            out[f"{d}/{name}"] = dict(metres_per_metre=true[0], spearman=true[1], offsets=len(null), p_metres=p[0], p_spearman=p[1],
                                      null_metres_95=np.percentile(null[:, 0], [2.5, 97.5]).tolist(),
                                      null_spearman_95=np.percentile(null[:, 1], [2.5, 97.5]).tolist())
            print(d, name, json.dumps(out[f"{d}/{name}"]), flush=True)
    (OUT / "giza_terrain_null.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
