"""Height change with the picks and, for the eye only, outlines from a mine map: height_figure.py NAME MAP [--only|--drop rule]"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import height_drop as hd
import height_fetch as hf
import height_score as hs
from giza_heights import OUT

name, path = sys.argv[1:3]
rule = {sys.argv[3][2:]: [sys.argv[4]]} if len(sys.argv) > 4 else {}
q = json.loads((OUT / f"height_{name}.json").read_text())
g, old, new, which, _, _ = hf.fetch(q["box"], hd.WORK)
d = hd.change(old, new, np.where(which[0] >= 0, which[0] * 1000 + which[1], -1))
n, m = d.shape
f, ax = plt.subplots(figsize=(9, 9 * n / m))
im = ax.imshow(d[::3, ::3], cmap="RdBu", vmin=-2, vmax=2, extent=(0, m / 50, n / 50, 0))
for s, _ in hs.workings(path, q["epsg"], **rule):
    for p in getattr(s, "geoms", [s]):
        if p.geom_type == "Polygon":
            x, y = np.array(p.exterior.coords).T
            ax.plot((x - q["x0"]) / 1000, (q["y1"] - y) / 1000, "k", lw=.3)
for k, p in enumerate(q["picks"], 1):
    ax.plot(p["j"] / 50, p["i"] / 50, "o", ms=14, mfc="none", mec="m")
    ax.text(p["j"] / 50 + 1.5, p["i"] / 50 - 1, str(k), color="m", weight="bold")
ax.set(xlim=(0, m / 50), ylim=(n / 50, 0), xlabel="km", ylabel="km")
f.colorbar(im, ax=ax, shrink=.6, label="height change, m")
f.savefig(OUT / f"height_{name}.png", dpi=110, bbox_inches="tight")
