"""The four measured muon maps with the finder's candidates. Looked at after the score. docs/muon-test.md

    PYTHONPATH=. python experiments/muon_after.py
"""
import json

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from biondi import muon
from experiments import muon_blind as blind

WEAK = {"B": [(10.0, 3.9)], "D": [(-21.9, 21.8)]}   # tunnels the finder ranked just under its cut-off
found = json.loads((blind.OUT / "muon_candidates.json").read_text())
fig, axes = plt.subplots(1, 4, figsize=(16, 4.4), layout="constrained")
for ax, (name, fact) in zip(axes, sorted(blind.facts().items())):
    u, v, value, _ = muon.read_map(blind.PACKET / fact["file"])
    zenith = np.hypot(u, v)
    height = value if fact["quantity"] == "rock_height_m" else muon.flux_to_height(value, zenith)[0]
    ring = np.array([np.median(height[np.abs(zenith - z) < 3]) for z in zenith])
    im = ax.scatter(u, v, c=height - ring, s=7, marker="s", cmap="RdBu", vmin=-5, vmax=5)
    for c in found[name]:
        ax.plot(*c, "o", color="k", mfc="none", ms=15, mew=2)
    for c in WEAK.get(name, []):
        ax.plot(*c, "o", color="0.35", mfc="none", ms=15, mew=1.5)
    ax.set(title=f"map {name}", aspect="equal", xlabel="degrees from straight up")
fig.colorbar(im, ax=axes, label="metres of rock, against\nthe same angle from vertical", shrink=.8)
fig.savefig(blind.OUT / "muon_maps.png", dpi=110)
