"""Figure for docs/osiris.md: the published slice, the other slices, a wider filter, and stronger places elsewhere."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from experiments import osiris as o

shaft = o.load("line", 0, 0)
found = sorted(((o.box(o.load("line", a, 0), s), a, s) for a in o.LINES for s in o.STARTS), reverse=True)[:3]
beat = [f for f in found if f[0] >= o.box(shaft)]
print("stronger boxes in the published slice:", [(round(v, 2), round(a * o.SPACING[0]), s) for v, a, s in beat])
print("shaft box by slice:", {s: round(o.box(o.load("line", 0, s)), 3) for s in o.SLICES})
print("lit box share, controls, per slice:", round(float(np.mean([o.box(o.load("line", a, s), t) > 0 for a in o.LINES for t in o.STARTS for s in o.SLICES])), 2))
sl = [o.load("line", 0, s) for s in o.SLICES]
panels = [(shaft, 128, "Shaft line, the published slice"), (np.mean(sl, axis=0), 128, "Shaft line, mean of 8 other slices of the same scan"),
          (o.load("width", 0, 1700), 128, "Shaft line, filter twice as wide")]
v, a, s = beat[0] if beat else found[0]
panels.append((o.load("line", a, 0), s, f"A line {abs(a) * o.SPACING[0]:.0f} m {'further along' if a > 0 else 'back along'} the flight path"))
fig, ax = plt.subplots(2, 2, figsize=(11, 6.4), sharex=True, sharey=True, constrained_layout=True)
for x, (m, start, title) in zip(ax.flat, panels):
    h = x.imshow(m.T, origin="upper", aspect="auto", extent=(-.5, o.NPOS - .5, 50, 1), cmap="magma", vmin=0, vmax=.012)
    x.add_patch(Rectangle((start - .5, o.BOX_Z[0] - .25), 21, 13.5, fill=False, ec="#6fd3ff", lw=1.6))
    x.set_title(title, fontsize=10, loc="left")
for x in ax[1]:
    x.set_xlabel("position along the line, m")
for x in ax[:, 0]:
    x.set_ylabel("labelled depth, m")
fig.colorbar(h, ax=ax, label="fit score (adjusted R²)", shrink=.8)
fig.savefig(o.OUT / "osiris.png", dpi=130)
