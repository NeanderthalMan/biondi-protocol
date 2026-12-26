"""Narrabri, looked at after the frozen score: when did the coherence fall, and does the strip stand out on a map?

    PYTHONPATH=.:experiments python experiments/longwall_after.py
"""
import json

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import longwall_narrabri as n
from biondi import longwall

C = n.CFG
base, ref = n.load(C["base_dates"])
mine, _ = n.load(C["mine_dates"], ref)
t = ref[0]
cols, rows = np.meshgrid(np.arange(ref[1]) + .5, np.arange(ref[2]) + .5)
east, north = t.c + t.a * cols, t.f + t.e * rows
az, hw, c = C["azimuth_deg"], C["half_width_m"], C["controls"]


def rect(origin, along):
    return longwall.rect_mask(east, north, origin, az, along, hw)


origin, along = C["target"]["origin"], C["along_m"]
target = rect(origin, along)
want, controls = np.nanmean(base[:, target]), []
for at in longwall.control_centres(longwall.rect_centre(origin, az, along), c["step_m"], c["radius_m"], c["exclude_box"]):
    m = rect(longwall.origin_for_centre(at, az, along), along)
    if longwall.area_stats(base, mine, m, c["min_valid"]) and abs(np.nanmean(base[:, m]) - want) <= c["match"][0]:
        controls.append(m)
series = lambda m: np.nanmean(mine[:, m], axis=1) - np.nanmean(base[:, m], axis=1)
s, k = series(target), np.array([series(m) for m in controls])
out = dict(controls=len(controls), pairs=[dict(from_=a, to=b, target=round(float(v), 3), controls_median=round(float(np.median(q)), 3), share_lower=round(float((q <= v).mean()), 3))
                                          for (a, b), v, q in zip(n.pairs(C["mine_dates"]), s, k.T)])
out["along_panel"] = [dict(metres=[a, a + 220], drop=round(float(np.nanmean(series(rect(origin, [a, a + 220])))), 3)) for a in range(60, 3000, 220)]
print(json.dumps(out, indent=0))
fig, (l, r) = plt.subplots(1, 2, figsize=(11, 4.6))
x = [b[5:] for b in C["mine_dates"][1:]]
l.fill_between(x, *np.percentile(k, [5, 95], axis=0), color="0.85", label="matched places, middle 90%")
l.plot(x, np.median(k, axis=0), color="0.45", label="matched places, median")
l.plot(x, s, "o-", color="#c0392b", label="over longwall 204")
l.set_ylabel("coherence, 2025 less 2024"), l.set_xlabel("second pass of each pair, 2025"), l.tick_params(axis="x", rotation=60), l.legend(frameon=False)
d = np.nanmean(mine, axis=0) - np.nanmean(base, axis=0)
im = r.imshow(d, extent=[t.c, t.c + t.a * ref[1], t.f + t.e * ref[2], t.f], cmap="RdBu", vmin=-.3, vmax=.3)
a, w = np.radians(az), 201.4
for key, col in (("target", "k"), ("placebo", "0.5")):
    e, f = C[key]["origin"]
    u, v = np.array([np.sin(a), np.cos(a)]), np.array([np.cos(a), -np.sin(a)])
    p = np.array([np.array([e, f]) + q for q in (-w * v, w * v, w * v + 3230 * u, -w * v + 3230 * u, -w * v)])
    r.plot(*p.T, color=col, lw=1.2, label={"target": "204, being mined", "placebo": "205, not yet mined"}[key])
r.set_xlim(771000, 778500), r.set_ylim(6614500, 6622000), r.legend(loc="upper right", fontsize=8), r.ticklabel_format(style="plain"), r.tick_params(labelsize=7)
fig.colorbar(im, ax=r, shrink=.8, label="coherence, 2025 less 2024")
fig.tight_layout(), fig.savefig(n.OUT.replace(".json", ".png"), dpi=130)
json.dump(out, open(n.OUT.replace(".json", "_after.json"), "w"), indent=1)
