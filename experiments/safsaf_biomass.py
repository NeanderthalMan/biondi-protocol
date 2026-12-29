"""Bir Safsaf control, step 4: BIOMASS stacks onto the reference grid, then the full fixed score.
    PYTHONPATH=.:experiments python experiments/safsaf_biomass.py <folder with reference.npz, nisar.npz> <folder of L1c files>
"""
import glob, json, sys
from concurrent.futures import ProcessPoolExecutor
import netCDF4, numpy as np, rasterio
from pyproj import Transformer
from rasterio.windows import Window
from scipy import ndimage as nd
from safsaf_reference import GRID, NX, NY
from safsaf_score import score

STACK = {"asc": "_M03_", "desc": "_M06_"}


def one(path, band=1):
    """HH power summed into 50 m cells, with the count of pixels in each."""
    tf = Transformer.from_crs(4326, 32635, always_xy=True)
    with netCDF4.Dataset(path[:-5] + ".nc") as d:
        g = d["geometry"]
        x, y = tf.transform(np.ma.filled(g["longitude"][:], np.nan), np.ma.filled(g["latitude"][:], np.nan))
        cal = np.ma.filled(d["radiometry"]["sigmaNought"][:], np.nan)
    keep = np.flatnonzero(((y < GRID.f + 3000) & (y > GRID.f - NY * 50 - 3000) & (x > GRID.c - 3000) & (x < GRID.c + NX * 50 + 3000)).any(1))
    with rasterio.open(path) as s:
        r0, r1 = keep[0] * 12, min(keep[-1] * 12 + 12, s.height)
        a = s.read(band, window=Window(0, r0, s.width, r1 - r0)); bad = a == s.nodata
        pts = s.gcps[0]
    at = lambda z, r, c: nd.map_coordinates(z, [r / 12, c / 2], order=1, mode="nearest")
    p = pts[1]; gx, gy = tf.transform(p.x, p.y)
    off = float(np.hypot(at(x, np.array([p.row]), np.array([p.col]))[0] - gx, at(y, np.array([p.row]), np.array([p.col]))[0] - gy))
    rc = np.indices(a.shape).astype("f8"); rc[0] += r0
    px, py = at(x, rc[0], rc[1]), at(y, rc[0], rc[1]); w = (a * at(cal, rc[0], rc[1])) ** 2
    i, j = np.floor((GRID.f - py) / 50), np.floor((px - GRID.c) / 50)
    ok = ~bad & np.isfinite(w) & np.isfinite(i) & np.isfinite(j) & (i >= 0) & (i < NY) & (j >= 0) & (j < NX)
    k = (i[ok] * NX + j[ok]).astype(int)
    return np.bincount(k, w[ok], NX * NY).reshape(NY, NX), np.bincount(k, minlength=NX * NY).reshape(NY, NX), off


if __name__ == "__main__":
    ref, src = sys.argv[1:3]
    L, N = dict(np.load(ref + "/reference.npz")), dict(np.load(ref + "/nisar.npz"))
    files = {k: sorted(glob.glob(f"{src}/*{t}*.tiff")) for k, t in STACK.items()}
    B = {}
    with ProcessPoolExecutor(5) as ex:
        for k, fs in files.items():
            got = list(ex.map(one, fs)); print(k, len(fs), "passes; table against tie points, m:", [round(g[2], 1) for g in got])
            num, cnt = (nd.gaussian_filter(sum(g[i] for g in got).astype("f8"), 0.6) for i in (0, 1))
            B[k] = 10 * np.log10(np.where(cnt > 1, num / np.maximum(cnt, 1e-9), np.nan)).astype("f4")
            B[k + "_each"] = np.stack([nd.gaussian_filter(g[0], 1) / np.maximum(nd.gaussian_filter(g[1].astype("f8"), 1), 1e-9) for g in got]).astype("f4")
    np.savez_compressed(ref + "/biomass.npz", **B)
    B = {k: B[k] for k in STACK}
    print({k: (round(float(np.isnan(v).mean()), 3), np.round(np.nanpercentile(v, [2, 50, 98]), 1).tolist()) for k, v in B.items()})
    out = score(L, N, B); print(json.dumps(out)); json.dump(out, open("experiments/out/safsaf_biomass.json", "w"), indent=1)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 4, figsize=(20, 7))
    for a, (k, z) in zip(ax, {"optical": L["O_B12"], "NISAR": N["desc"], "BIOMASS asc": B["asc"], "BIOMASS desc": B["desc"]}.items()):
        a.imshow(z, cmap="gray", vmin=np.nanpercentile(z, 2), vmax=np.nanpercentile(z, 98)); a.set_title(k)
    plt.tight_layout(); plt.savefig(ref + "/biomass.png", dpi=65)
