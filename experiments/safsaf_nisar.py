"""Bir Safsaf control, step 3: NISAR images onto the reference grid, then score A.
    PYTHONPATH=.:experiments python experiments/safsaf_nisar.py <folder with reference.npz> <folder of GCOV files>
"""
import glob, json, sys
import h5py, numpy as np
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject, transform_bounds
from safsaf_reference import GRID, NX, NY
from safsaf_score import score, seen

WANT = {"asc": ("158_A", "B", "VVVV"), "desc": ("007_D", "B", "VVVV"), "wide": ("079_D", "A", "HHHH")}


def load(path, freq, pol):
    with h5py.File(path) as h:
        g = h[f"science/LSAR/GCOV/grids/frequency{freq}"]
        x, y, epsg = g["xCoordinates"][:], g["yCoordinates"][:], int(g["projection"][()])
        dx, dy = x[1] - x[0], y[0] - y[1]
        w, s, e, n = transform_bounds("EPSG:32635", f"EPSG:{epsg}", GRID.c - 500, GRID.f - NY * 50 - 500, GRID.c + NX * 50 + 500, GRID.f + 500)
        c, r = np.flatnonzero((x > w) & (x < e)), np.flatnonzero((y < n) & (y > s))
        a = g[pol][r[0]:r[-1] + 1, c[0]:c[-1] + 1]
    out = np.full((NY, NX), np.nan, "f4")
    reproject(a, out, src_transform=from_origin(x[c[0]] - dx / 2, y[r[0]] + dy / 2, dx, dy), src_crs=f"EPSG:{epsg}", dst_transform=GRID,
              dst_crs="EPSG:32635", src_nodata=np.nan, dst_nodata=np.nan, resampling=Resampling.average)
    return 10 * np.log10(np.where(out > 0, out, np.nan))


if __name__ == "__main__":
    ref, src = sys.argv[1:3]
    L = dict(np.load(ref + "/reference.npz"))
    N = {k: load(glob.glob(f"{src}/*GCOV_*_{t}_*.h5")[0], f, p) for k, (t, f, p) in WANT.items()}
    np.savez_compressed(ref + "/nisar.npz", **N)
    print({k: (round(float(np.isnan(v).mean()), 3), np.round(np.nanpercentile(v, [2, 50, 98]), 1).tolist()) for k, v in N.items()})
    out = score(L, N); out["wide_alone"] = seen(L, dict(asc=N["wide"], desc=N["wide"]))
    print(json.dumps(out, indent=1)); json.dump(out, open("experiments/out/safsaf_nisar.json", "w"), indent=1)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 4, figsize=(20, 7))
    for a, (k, z) in zip(ax, dict(PALSAR=L["L_HH"], **N).items()):
        a.imshow(z, cmap="gray", vmin=np.nanpercentile(z, 2), vmax=np.nanpercentile(z, 98)); a.set_title(k)
    plt.tight_layout(); plt.savefig(ref + "/nisar.png", dpi=65)
