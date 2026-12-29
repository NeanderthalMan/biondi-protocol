"""Afterwards, not part of the rule: why does the radar follow the laser at only a fifth of full strength?
    PYTHONPATH=.:experiments python experiments/safsaf_height_doubt.py <folder> data/biomass_safsaf
"""
import json, sys
import numpy as np
from scipy import ndimage as nd
import safsaf_height as h
from safsaf_reference import NX, NY
from safsaf_score import dark


def band(v, w, s):
    """Smoothed by s cells, minus 4 km surroundings; only where laser cells are dense enough."""
    a, b = np.where(w, v, 0), w.astype(float)
    f, F = nd.gaussian_filter(b, s), nd.gaussian_filter(b, h.WIDE)
    return np.where(f > 0.3 * b.mean(), nd.gaussian_filter(a, s) / np.maximum(f, 1e-9) - nd.gaussian_filter(a, h.WIDE) / np.maximum(F, 1e-9), np.nan)


if __name__ == "__main__":
    ref, src = sys.argv[1:3]
    L, P, G = dict(np.load(ref + "/reference.npz")), dict(np.load(ref + "/laser.npz")), h.stacks(src)
    g, tr = h.laser_grid(P); ok = np.isfinite(g); m = dark(L); zone = np.zeros_like(m); zone[h.EDGE:] = True
    H = {k: h.height(v) for k, v in G.items()}; out = dict(laser_minus_map_sd_m=round(float(np.nanstd(g)), 2), cells=int(ok.sum()), rows=[])
    odd, even = ok & (tr % 2 == 0), ok & (tr % 2 == 1)
    for s in (1.5, 3, 6, 12):
        e, e1, e2 = band(g, ok, s), band(g, odd, s), band(g, even, s)
        r = {k: band(v, ok, s) for k, v in H.items()}; both = (r["asc"] + r["desc"]) / 2
        # does laser itself repeat between two halves of the tracks? its covariance is the real part of the map error
        for name, q in (("north", ~zone), ("channels", zone & m), ("rest of zone", zone & ~m)):
            k = q & np.isfinite(e) & np.isfinite(e1) & np.isfinite(e2) & np.isfinite(both); c = lambda a, b: float(np.cov(a[k], b[k])[0, 1])
            out["rows"].append(dict(smooth_m=int(s * 50), where=name, true_error_sd=round(max(c(e1, e2), 0) ** .5, 2), slope=round(c(e1, both) / c(e1, e2), 2), slope_asc=round(c(e1, r["asc"]) / c(e1, e2), 2), slope_desc=round(c(e1, r["desc"]) / c(e1, e2), 2),
                                    corr=round(float(np.corrcoef(e[k], both[k])[0, 1]), 2), directions=round(float(np.corrcoef(r["asc"][k], r["desc"][k])[0, 1]), 2)))
    for r in out["rows"]: print(r)
    print({k: v for k, v in out.items() if k != "rows"}); json.dump(out, open("experiments/out/safsaf_height_doubt.json", "w"), indent=1)
