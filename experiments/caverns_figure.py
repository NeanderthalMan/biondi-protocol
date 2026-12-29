"""Sites and decoys ranked by sinking, and the velocity profile of the detected ones: experiments/out/caverns.png."""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import caverns as c
import ground_motion as gm
from giza_heights import OUT

r = json.loads((OUT / "caverns.json").read_text())
A, B = "#2a78d6", "#8a8a85"
rows = sorted([(s["mm_per_year"], s["name"], s["p"], A) for s in r["caverns"] if s["p"]] + [(s["mm_per_year"], s["name"], s["p"], B) for s in r["pores"] if s["p"]], reverse=True)
fig, (a, b) = plt.subplots(1, 2, figsize=(13, 7.6), layout="constrained", gridspec_kw=dict(width_ratios=[1.15, 1]))
for i, (v, name, p, col) in enumerate(rows):
    a.plot([0, v], [i, i], color=col, lw=2)
    a.scatter(v, i, s=52, zorder=3, color=col if p <= 0.05 else "white", edgecolor=col, linewidth=1.6)
a.set_yticks(range(len(rows)), [q[1] for q in rows])
a.axvline(0, color="0.8", lw=1, zorder=0)
a.set(xlabel="mm per year against ground 3 to 5 km away", title="Sinking at each store")
for col, label in ((A, "salt caverns"), (B, "porous rock, no cavity")):
    a.scatter([], [], color=col, s=52, label=label)
a.scatter([], [], color="white", edgecolor="0.3", s=52, label="hollow: not above chance (p > 0.05)")
a.legend(frameon=False, loc="lower left")


def profile(at):
    lat, lon = np.mean(at, axis=0)
    p = gm.points("vertical", lat, lon, 25)
    k = np.array([111.2, 111.32 * np.cos(np.radians(lat))])
    d = np.min([np.hypot(*((p[:, :2] - q) * k).T) for q in at], axis=0)
    e = np.arange(0, 7.01, 0.5)
    base = np.median(p[(d >= 3) & (d < 5), 2])
    return e[:-1] + 0.25, np.array([np.median(p[(d >= u) & (d < u + 0.5), 2]) - base if ((d >= u) & (d < u + 0.5)).sum() >= 8 else np.nan for u in e[:-1]])


for sites, col in (({k: v[1] for k, v in c.CAVERNS.items()}, A), (c.PORES, B)):
    y = np.array([profile(q)[1] for q in sites.values()])
    x = np.arange(0, 7, 0.5) + 0.25
    b.plot(x, y.T, color=col, lw=0.8, alpha=0.35)
    b.plot(x, np.nanmean(y, axis=0), color=col, lw=2.6)
b.axhline(0, color="0.8", lw=1, zorder=0)
b.set(xlabel="km from the store", ylabel="mm per year against ground 3 to 5 km away", title="Motion against distance (thick: mean of all sites)")
for q in (a, b):
    q.spines[["top", "right"]].set_visible(False)
fig.savefig(OUT / "caverns.png", dpi=110)
