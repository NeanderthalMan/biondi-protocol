"""Figure for repeat.py, from repeat_results.json.   .venv/bin/python experiments/repeat_figure.py"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = pathlib.Path(__file__).parent / "out"
res = json.loads((OUT / "repeat_results.json").read_text())["areas"]
ROWS = [("khufu", "Khufu, east face"), ("khafre", "Khafre, east face"), ("desert_b", "Open desert B"), ("desert_c", "Open desert C"),
        ("desert_b, 1 mm", "Desert B + planted 1 mm"), ("desert_b, 3 mm", "Desert B + planted 3 mm"),
        ("desert_b, 10 mm", "Desert B + planted 10 mm")]
INK, INK2, BLUE, ORANGE = "#191919", "#666666", "#257de0", "#f47230"
plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2, "axes.edgecolor": INK2,
                     "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.9), sharex=True, sharey=True, constrained_layout=True)
for ax, m, title in zip(axes, ("ours", "seyfzadeh"), ("Our chain", "Seyfzadeh's score")):
    for i, (k, _) in enumerate(ROWS):
        q = res[k][m]["R_depth"]
        y = len(ROWS) - 1 - i
        ax.plot([q["null_mean"], q["null_95"]], [y, y], color="#d0d0d0", lw=9, solid_capstyle="butt", zorder=1)
        ax.scatter(q["r"], y, s=60, color=ORANGE if "mm" in k else BLUE, zorder=3)
        ax.text(q["r"] + 0.025, y + 0.2, f"p = {q['p']:.3f}", fontsize=8, color=INK2, zorder=4)
    ax.axvline(0, color=INK2, lw=0.8, zorder=0)
    ax.set_title(title, loc="left", fontsize=10)
    ax.set_xlabel("agreement between dates (correlation of depth profiles)")
    ax.set_xlim(-0.2, 0.72)
axes[0].set_yticks(range(len(ROWS))[::-1], [r[1] for r in ROWS])
axes[1].plot([], [], color="#d0d0d0", lw=9, label="mismatched positions: mean to 95th percentile")
axes[1].scatter([], [], s=60, color=BLUE, label="matched positions, as recorded")
axes[1].scatter([], [], s=60, color=ORANGE, label="matched positions, vibration planted")
fig.legend(*axes[1].get_legend_handles_labels(), loc="outside lower center", ncols=3, frameon=False, fontsize=8)
fig.suptitle("Does the same ground give the same depth profile 18 days apart?", x=0.01, ha="left", fontsize=11)
fig.savefig(OUT / "repeat.png", dpi=150)
