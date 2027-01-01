"""The two scored decks, the preset outline (yellow) and the post hoc parapet strips (red).

    PYTHONPATH=. .venv/bin/python experiments/bridge_figure.py
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import bridge as b
from bridge_posthoc import EDGES, strip
from biondi.capella import Scene

scene = Scene(b.SCAN)
fig, axes = plt.subplots(2, 1, figsize=(11, 10), constrained_layout=True)
for ax, name in zip(axes, b.SCORED):
    r0, c0, m = b.outline(scene, name)
    top, left = r0 - 120, c0 - 600
    p = np.abs(scene.chip(top, r0 + m.shape[0] + 120, left, c0 + m.shape[1] + 600)) ** 2
    n = p.shape[1] // 4
    db = 10 * np.log10(p[:, :4 * n].reshape(len(p), n, 4).mean(axis=2) + 1)
    km = lambda r, c: ((np.asarray(c) - left) * scene.da, (np.asarray(r) - top) * scene.dr)
    ax.imshow(db, cmap="gray", aspect="auto", vmin=np.percentile(db, 20), vmax=np.percentile(db, 99.8),
              extent=[0, 4 * n * scene.da, len(p) * scene.dr, 0])
    for (r, c, mask), colour in [((r0, c0, m), "yellow")] + [(strip(scene, g)[:3], "red") for k, g in EDGES.items() if k.startswith(name)]:
        x, y = km(r + np.arange(len(mask)), c + np.arange(0, mask.shape[1], 8))
        ax.contour(x, y, np.pad(mask[1:-1, ::8], ((1, 1), (0, 0))).astype(float), [0.5], colors=colour, linewidths=0.8)
    ax.set(title=f"{name} bridge", xlabel="azimuth (m)", ylabel="slant range (m)")
fig.savefig(b.OUT / "bridge.png", dpi=110)
