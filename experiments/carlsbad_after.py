"""Test 15, looked at after the score: is it one mine or all, and how sharp is the edge? Nothing here changes the outcome.

    PYTHONPATH=. .venv/bin/python experiments/carlsbad_after.py
"""
import json

import numpy as np
from scipy import ndimage as nd

import carlsbad as c
import opera
from giza_heights import OUT

w = c.workings()
o = c.Outline(w)
v = {k: opera.velocity(k, c.ROWS, c.COLS) for k in ("asc", "desc")}
d = {k: o.differences(o.values(x, o.centre)) for k, x in v.items()}
out = {k: dict(median_block=round(float(np.median(x)), 2), without_5_strongest=round(float(np.sort(x)[5:].mean()), 2),
               stronger_than_1mm=int((x < -1).sum()), blocks=len(x)) for k, x in d.items()}
i, j = o.centre
s = np.s_[i - 1100:i + 1100, j - 900:j + 900]
W, V = w[s], {k: x[s] for k, x in v.items()}
off = np.where(W, -nd.distance_transform_edt(W), nd.distance_transform_edt(~W)) * c.M
edge = np.arange(-1000, 3001, 200)
out["edge_m"] = ((edge[1:] + edge[:-1]) / 2).tolist()
for k, x in V.items():
    out[k]["by_distance"] = [round(float(np.nanmedian(x[(off >= a) & (off < b)])), 2) for a, b in zip(edge, edge[1:])]
lab, n = nd.label(nd.binary_dilation(W, iterations=10))
big = [q for q in range(1, n + 1) if (W & (lab == q)).sum() * c.M ** 2 > 2e6]
out["patches"] = []
for q in big:
    m = W & (lab == q)
    r = nd.distance_transform_edt(~m) * c.M
    ring = (r >= c.RING[0]) & (r <= c.RING[1]) & (off >= c.RING[0])
    y, x = nd.center_of_mass(m)
    out["patches"].append(dict(km2=round(m.sum() * c.M ** 2 / 1e6, 1), row=int(y), col=int(x), **{k: round(float(np.nanmedian(z[m]) - np.nanmedian(z[ring])), 2) for k, z in V.items()}))
ok = W & np.isfinite(V["asc"]) & np.isfinite(V["desc"])
out["agreement_inside"] = round(float(np.corrcoef(V["asc"][ok], V["desc"][ok])[0, 1]), 2)
(OUT / "carlsbad_after.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out))
