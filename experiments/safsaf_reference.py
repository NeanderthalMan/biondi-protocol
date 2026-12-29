"""Bir Safsaf control, step 1: map ground that older long-wave radar sees and nothing else explains.

Uses only PALSAR (L band, 2017-2021), Sentinel-1 (C band), Sentinel-2 (optical) and terrain.
No NISAR or BIOMASS file is read here.
    PYTHONPATH=.:experiments python experiments/safsaf_reference.py <folder>
"""
import json, sys, urllib.request
from concurrent.futures import ThreadPoolExecutor
import numpy as np, rasterio
from rasterio.transform import from_origin
from rasterio.vrt import WarpedVRT
from rasterio.enums import Resampling
from scipy import ndimage as nd
from scipy.spatial import cKDTree

PIX, X0, Y1 = 50.0, 721000.0, 2536000.0      # metres, UTM 35N
NX, NY = 580, 760                            # 29 x 38 km
GRID = from_origin(X0, Y1, PIX, PIX)
API = "https://planetarycomputer.microsoft.com/api/"
BOX = [29.15, 22.57, 29.44, 22.92]


def _json(url, body=None):
    q = urllib.request.Request(url, json.dumps(body).encode() if body else None,
                               {"User-Agent": "ground-motion-research/1.0", "Content-Type": "application/json"})
    return json.load(urllib.request.urlopen(q, timeout=60))


def items(col, when, n=60):
    return _json(API + "stac/v1/search", dict(collections=[col], bbox=BOX, datetime=when, limit=n))["features"]


def read(href, tok, how=Resampling.average):
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_MULTIRANGE="YES", GDAL_HTTP_MAX_RETRY=3):
        with rasterio.open(href + "?" + tok) as s, WarpedVRT(
                s, crs="EPSG:32635", transform=GRID, width=NX, height=NY, resampling=how, nodata=s.nodata or 0) as v:
            a = v.read(1).astype("f4")
            a[a == (v.nodata or 0)] = np.nan
            return a


def smooth(a, s):
    ok = np.isfinite(a)
    return nd.gaussian_filter(np.where(ok, a, 0), s) / np.maximum(nd.gaussian_filter(ok.astype("f4"), s), 1e-3)


def layers():
    tok = {c: _json(API + "sas/v1/token/" + c)["token"] for c in
           ("alos-palsar-mosaic", "sentinel-1-rtc", "sentinel-2-l2a", "cop-dem-glo-30")}
    pal = items("alos-palsar-mosaic", "2017-01-01/2021-12-31")
    s1 = [f for f in items("sentinel-1-rtc", "2026-06-01/2026-12-28", 100) if f["bbox"][3] > 22.95 and f["bbox"][1] < 22.5][:6]
    s2 = [f for f in items("sentinel-2-l2a", "2026-12-18T00:00:00Z/2026-12-18T23:59:59Z")]
    dem = items("cop-dem-glo-30", "2000-01-01/2026-12-28")
    jobs = [("L_" + p, f["assets"][p]["href"], tok["alos-palsar-mosaic"]) for f in pal for p in ("HH", "HV")]
    jobs += [("C_" + p, f["assets"][p]["href"], tok["sentinel-1-rtc"]) for f in s1 for p in ("vv", "vh")]
    jobs += [("O_" + b, f["assets"][b]["href"], tok["sentinel-2-l2a"]) for f in s2 for b in ("B02", "B04", "B08", "B11", "B12")]
    jobs += [("dem", f["assets"]["data"]["href"], tok["cop-dem-glo-30"]) for f in dem]
    with ThreadPoolExecutor(8) as x:
        got = list(x.map(lambda j: (j[0], read(j[1], j[2])), jobs))
    out = {}
    for k in dict(got):
        st = np.stack([a for n, a in got if n == k])
        if k[0] == "L":
            st = st ** 2
        with np.errstate(all="ignore"):
            m = np.nanmean(st, 0)
        out[k] = 10 * np.log10(m) if k[0] in "LC" else m
    print({k: sum(n == k for n, _ in got) for k in out}, "sources; missing", {k: round(float(np.isnan(v).mean()), 3) for k, v in out.items()})
    return out


def residual(y, feats, block=60, k=40):
    """y minus what the features predict, each 3 km block predicted only from the other blocks."""
    ok = np.isfinite(y) & np.all([np.isfinite(f) for f in feats], 0)
    F = np.stack([(f - np.nanmean(f)) / np.nanstd(f) for f in feats], -1)
    r, c = np.indices(y.shape)
    fold = (r // block + 2 * (c // block)) % 5
    res = np.full(y.shape, np.nan, "f4")
    rng = np.random.default_rng(0)
    for i in range(5):
        tr = np.flatnonzero((ok & (fold != i)).ravel()); tr = rng.choice(tr, min(60000, tr.size), False)
        te = np.flatnonzero((ok & (fold == i)).ravel())
        _, j = cKDTree(F.reshape(-1, F.shape[-1])[tr]).query(F.reshape(-1, F.shape[-1])[te], k=k, workers=5)
        res.ravel()[te] = y.ravel()[te] - y.ravel()[tr][j].mean(1)
    return res


def features(L, radar=True):
    d = smooth(L["dem"], 1); gy, gx = np.gradient(d, PIX)
    f = [smooth(L["O_" + b], 1) for b in ("B02", "B04", "B08", "B11", "B12")] + [gy * 20, gx * 20, d - smooth(L["dem"], 20)]
    return f + ([smooth(L["C_vv"], 1), smooth(L["C_vh"], 1)] if radar else [])


if __name__ == "__main__":
    folder = sys.argv[1]
    L = layers()
    y = smooth(L["L_HH"], 1)
    L["hidden_optical"], L["hidden"] = residual(y, features(L, False)), residual(y, features(L))
    v = np.nanvar(y)
    print("PALSAR HH: left unexplained by optical+terrain %.2f, by those and C band %.2f" % tuple(np.nanvar(L[k]) / v for k in ("hidden_optical", "hidden")))
    np.savez_compressed(folder + "/reference.npz", **L)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 5, figsize=(22, 6.5))
    for a, k, cm in zip(ax, ("O_B12", "C_vv", "L_HH", "hidden_optical", "hidden"), ["gray"] * 3 + ["RdBu_r"] * 2):
        z = L[k]; lo, hi = np.nanpercentile(z, (2, 98))
        if cm != "gray": hi = max(hi, -lo); lo = -hi
        a.imshow(z, cmap=cm, vmin=lo, vmax=hi, extent=[0, NX * PIX / 1e3, 0, NY * PIX / 1e3]); a.set_title(k)
    plt.tight_layout(); plt.savefig(folder + "/reference.png", dpi=70)
