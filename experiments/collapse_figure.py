"""Figure for docs/collapse-warning.md: the Zacatepec sinkhole before it opened.

    PYTHONPATH=.:experiments python experiments/collapse_figure.py
"""
import json
import os
from datetime import date

import matplotlib
import numpy as np

import collapse_look as look
import collapse_pairs as cp
from biondi import local_sag as ls

matplotlib.use("Agg")
import matplotlib.dates as md  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

INK, COLOURS = "#333333", ("#1f5fa8", "#c8501e")


def total(row, e, n=50, folder=None):
    """Motion of each 30 m disc against the ground 600 to 900 m from the site, mm, added over the pairs."""
    out, days = 0, row["before"]
    for a, b in zip(days, days[1:]):
        p, c, pixel = look.read(os.path.join(cp.DATA, folder or cp.name(row)), a, b, e, 0)
        m = p.shape[0] // 2, p.shape[1] // 2
        z = np.nan_to_num(c * np.exp(1j * p)).astype("complex64")
        small = ls.mean_over(z, ls.kernel(0, 30, pixel), np.isfinite(p))
        y, x = np.mgrid[:p.shape[0], :p.shape[1]]
        r = np.hypot(y - m[0], x - m[1]) * pixel
        out = out + np.angle(small * np.conj(z[(r > 600) & (r < 900)].sum())) * ls.MM_PER_RADIAN
    return out[m[0] - n:m[0] + n + 1, m[1] - n:m[1] + n + 1], n * pixel


def main():
    e = cp.events()["O08"]
    rows = [r for r in json.load(open(cp.PLAN)) if r["site"] == "O08"]
    early = json.load(open(os.path.join(cp.HERE, "collapse_plan_year.json")))
    read = lambda w: json.load(open(os.path.join(cp.HERE, "out", f"collapse_joint_O08_{w}.json")))["totals_mm"]
    now, then = read("before"), read("year")
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.4), gridspec_kw={"width_ratios": [1, 1, 1.5]}, constrained_layout=True)
    for a, row, side in zip(ax, rows, ("seen from the west", "seen from the east")):
        m, half = total(row, e)
        im = a.imshow(m, vmin=-25, vmax=25, cmap="RdBu_r", extent=[-half, half, -half, half])
        a.add_patch(plt.Circle((0, 0), 62, fill=False, color="black", lw=1.4))
        a.set_title(f"{row['before'][0]} to {row['before'][-1]}\n{side}", fontsize=10, color=INK)
        a.set_xlabel("metres")
    fig.colorbar(im, ax=ax[:2], shrink=.75, label="mm away from the satellite (red: sinking)")
    for row, old, c, side in zip(rows, early, COLOURS, ("west", "east")):
        d = [date.fromisoformat(x) for x in row["before"]]
        ax[2].plot(d, [0] + now[row["burst"]], color=c, lw=2, label=f"from the {side}")
        o = [date.fromisoformat(x).replace(year=date.fromisoformat(x).year + 1) for x in old["before"]]
        ax[2].plot(o, [0] + then[row["burst"]], color=c, lw=1.2, ls=":", label=f"from the {side}, a year earlier")
    ax[2].axvline(date.fromisoformat(e["date"]), color=INK, lw=1)
    ax[2].text(date.fromisoformat(e["date"]), 8, "hole opens ", rotation=90, ha="right", va="bottom", fontsize=9, color=INK)
    ax[2].set_ylabel("mm the spot sank more than the ground around it")
    ax[2].xaxis.set_major_formatter(md.DateFormatter("%b\n%Y"))
    ax[2].legend(frameon=False, fontsize=9, loc="upper left")
    for s in ("top", "right"):
        ax[2].spines[s].set_visible(False)
    fig.savefig(os.path.join(cp.HERE, "out", "collapse_zacatepec.png"), dpi=130)


if __name__ == "__main__":
    main()
