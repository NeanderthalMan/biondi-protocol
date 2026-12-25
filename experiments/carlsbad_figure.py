"""Velocity map with the workings' outline, and velocity against distance from its edge: experiments/out/carlsbad.png."""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

import carlsbad as c
import opera
from giza_heights import OUT

r = json.loads((OUT / "carlsbad_after.json").read_text())
w = c.workings()
i, j = c.Outline(w).centre
s = np.s_[i - 950:i + 950:2, j - 720:j + 720:2]
v = opera.velocity("asc", c.ROWS, c.COLS)[s]
h, k = np.array(v.shape) * c.M * 2 / 2000
box = (-k, k, -h, h)
fig, (a, b) = plt.subplots(1, 2, figsize=(13, 7.8), layout="constrained", gridspec_kw=dict(width_ratios=[1, 1]))
im = a.imshow(v, cmap=LinearSegmentedColormap.from_list("d", ["#dc3c3d", "#efefef", "#257de0"]), vmin=-8, vmax=8, extent=box, interpolation="nearest")
a.contour(w[s], [0.5], colors="#0b0b0b", linewidths=0.9, extent=box, origin="upper")
fig.colorbar(im, ax=a, shrink=0.6, extend="both", label="mm per year along the line of sight (negative: sinking)")
a.set(xlabel="km east", ylabel="km north", title="Ground velocity, ascending passes\nblack: mapped workings, 2007")
x = np.array(r["edge_m"]) / 1000
for n, col, name in (("asc", "#257de0", "ascending"), ("desc", "#f47230", "descending")):
    b.plot(x, r[n]["by_distance"], color=col, lw=2, marker="o", ms=6, label=name)
b.axvline(0, color="0.6", lw=1, zorder=0)
b.text(-0.05, 1.85, "inside", ha="right", color="0.3")
b.text(0.05, 1.85, "outside", color="0.3")
b.set(xlabel="km from the edge of the mapped workings", ylabel="median velocity, mm per year", title="The step is at the mapped edge", ylim=(-0.6, 2))
b.legend(frameon=False, loc="lower right")
for q in (a, b):
    q.spines[["top", "right"]].set_visible(False)
fig.savefig(OUT / "carlsbad.png", dpi=90)
