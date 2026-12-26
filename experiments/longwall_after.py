"""Looked at after the frozen scores: when did the coherence fall, and does the strip stand out on a map?

    PYTHONPATH=.:experiments python experiments/longwall_after.py [narrabri|ulan]
"""
import json
import sys
from datetime import date

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt

import longwall_narrabri as n
import longwall_site
from biondi import longwall

SITE = (sys.argv[1:] or ["narrabri"])[0]
# half width and length of the void, map window, labels
HALF, LONG, BOX, MINED, UNMINED = {
    "narrabri": (201.4, 3230, (771000, 778500, 6614500, 6622000), "204", "205"),
    "ulan": (205.4, 2635, (750000, 757500, 6435000, 6442500), "8A", "9A")}[SITE]
C = longwall_site.use(SITE)
# face positions the mine reported inside the window: date, metres from the start
FACE = {"narrabri": [("2025-06-14", 0)], "ulan": [("2024-05-22", 0), ("2024-08-13", 615), ("2024-09-12", 970)]}[SITE]
YEAR, BEFORE = C["mine_dates"][0][:4], C["base_dates"][0][:4]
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
p = rect(C["placebo"]["origin"], along)
out["placebo_pairs"] = [round(float(v), 3) for v in series(p)]
across = (east - origin[0]) * np.cos(np.radians(az)) - (north - origin[1]) * np.sin(np.radians(az))
down = (east - origin[0]) * np.sin(np.radians(az)) + (north - origin[1]) * np.cos(np.radians(az))
out["across_panel"] = [dict(metres=[a, a + 80], drop=round(float(np.nanmean(series((across >= a) & (across < a + 80) & (down >= along[0]) & (down <= along[1])))), 3)) for a in range(-840, 840, 80)]
out["along_panel"] = [dict(metres=[a, a + 220], drop=round(float(np.nanmean(series(rect(origin, [a, a + 220])))), 3)) for a in range(60, LONG - 230, 220)]
step = 100
march = np.array([series(rect(origin, [a, a + step])) for a in range(0, LONG - step, step)])
out["march"] = dict(step_m=step, change=[[round(float(v), 2) for v in row] for row in march])
print(json.dumps({k: v for k, v in out.items() if k != "march"}))
fig, (l, r, g) = plt.subplots(1, 3, figsize=(16, 4.6))
x = [b[5:] for b in C["mine_dates"][1:]]
l.fill_between(x, *np.percentile(k, [5, 95], axis=0), color="0.85", label="matched places, middle 90%")
l.plot(x, np.median(k, axis=0), color="0.45", label="matched places, median")
l.plot(x, s, "o-", color="#c0392b", label="over longwall " + MINED)
l.set_ylabel(f"coherence, {YEAR} less {BEFORE}"), l.set_xlabel("second pass of each pair, " + YEAR), l.tick_params(axis="x", rotation=60), l.legend(frameon=False)
d = np.nanmean(mine, axis=0) - np.nanmean(base, axis=0)
im = r.imshow(d, extent=[t.c, t.c + t.a * ref[1], t.f + t.e * ref[2], t.f], cmap="RdBu", vmin=-.3, vmax=.3)
a, w = np.radians(az), HALF
for key, col in (("target", "k"), ("placebo", "0.5")):
    e, f = C[key]["origin"]
    u, v = np.array([np.sin(a), np.cos(a)]), np.array([np.cos(a), -np.sin(a)])
    p = np.array([np.array([e, f]) + q for q in (-w * v, w * v, w * v + LONG * u, -w * v + LONG * u, -w * v)])
    r.plot(*p.T, color=col, lw=1.2, label={"target": MINED + ", being mined", "placebo": UNMINED + ", not yet mined"}[key])
r.set_xlim(*BOX[:2]), r.set_ylim(*BOX[2:]), r.legend(loc="upper right", fontsize=8), r.ticklabel_format(style="plain"), r.tick_params(labelsize=7)
fig.colorbar(im, ax=r, shrink=.8, label=f"coherence, {YEAR} less {BEFORE}")
when = mdates.date2num([date.fromisoformat(q) for q in C["mine_dates"]])
im = g.pcolormesh(when, np.arange(0, step * len(march) + 1, step), march, cmap="RdBu", vmin=-.6, vmax=.6)
face = [(mdates.date2num(date.fromisoformat(q)), m) for q, m in FACE]
g.plot(*zip(*face), "ko", ms=6, clip_on=False, label="face, as the mine reported it"), g.legend(loc="upper left", fontsize=8)
g.xaxis_date(), g.xaxis.set_major_formatter(mdates.DateFormatter("%d %b")), g.set_ylabel("metres along longwall " + MINED), g.set_xlabel(YEAR)
fig.colorbar(im, ax=g, shrink=.8, label=f"coherence, {YEAR} less {BEFORE}")
fig.tight_layout(), fig.savefig(n.OUT.replace(".json", ".png"), dpi=130)
json.dump(out, open(n.OUT.replace(".json", "_after.json"), "w"), indent=1)
