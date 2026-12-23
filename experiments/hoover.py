"""Score the Hoover Dam blind test. The lines come from hoover_lines.json, fixed beforehand.

    .venv/bin/python experiments/hoover.py

Data (CC BY 4.0, Umbra Lab Inc.), 565 MB:
  s3://umbra-open-data-catalog/sar-data/tasks/ad hoc/Hoover Dam, NV/
    fefadba9-.../2023-06-14-17-56-46_UMBRA-06/..._SICD.nitf
saved under data/umbra-hoover-2023-06-14/. 2.4 s aperture, 0.39 m x 0.42 m pixels.

For each line: run the chain (same settings as Giza), take per point
  E = sum over depth of |h|^2        C = max|h| / median|h|
and D = mean over void points - mean over clear points. Controls reuse their
crossing line's void/clear mask.
"""
import json
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from realdata import load, process

ROOT = pathlib.Path(__file__).parent.parent
OUT = pathlib.Path(__file__).parent / "out"
PLAN = json.loads((pathlib.Path(__file__).parent / "hoover_lines.json").read_text())["lines"]
SEQ = LinearSegmentedColormap.from_list("seq", ["#ffffff", "#cce3fd", "#519ced", "#1757ac", "#0e3d7e"])
INK, INK2, BLUE, ORANGE = "#191919", "#666666", "#257de0", "#f47230"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False})


def sign_flip_p(d, n=20000, seed=5):
    """Two-sided p for mean(d) != 0 by random sign flips."""
    d = np.asarray(d)
    rng = np.random.default_rng(seed)
    null = np.abs((rng.choice([-1, 1], size=(n, d.size)) * d).mean(axis=1))
    return float((null >= abs(d.mean()) - 1e-15).mean())


def main():
    slc = load(ROOT / "data" / "umbra-hoover-2023-06-14")
    per_line, tomos = {}, {}
    for name, pts in PLAN.items():
        r = process(slc, [(p["row"], p["col"]) for p in pts])
        h = r["tomogram"]                                  # (depth, points)
        E, C = (h ** 2).sum(axis=0), h.max(axis=0) / np.median(h, axis=0)
        cls = np.array([p["cls"] for p in pts])
        v, c = cls == "void", cls == "clear"
        per_line[name] = dict(D_E=float(E[v].mean() - E[c].mean()), D_C=float(C[v].mean() - C[c].mean()),
                              E_void=float(E[v].mean()), E_clear=float(E[c].mean()),
                              C_void=float(C[v].mean()), C_clear=float(C[c].mean()),
                              # post hoc, added after the pre-set scores were seen
                              L_E=float(np.log10(np.median(E[v]) / np.median(E[c]))),
                              B_dB=float(10 * np.log10(r["power"][v].mean() / r["power"][c].mean())),
                              rms_azimuth_px=float(np.std(r["shifts"].imag)),
                              mean_peak_correlation=float(r["quality"].mean()))
        tomos[name] = (h, r["z"], cls, r["power"])
        print(name, {k: round(x, 4) for k, x in per_line[name].items()}, flush=True)

    cross = [n for n in PLAN if not n.endswith("_control")]
    summary = {}
    for stat in ("D_E", "D_C"):
        dx = np.array([per_line[n][stat] for n in cross])
        dc = np.array([per_line[n + "_control"][stat] for n in cross])
        summary[stat] = dict(
            crossing_mean=float(dx.mean()), crossing_sd=float(dx.std(ddof=1)),
            crossing_positive=int((dx > 0).sum()), crossing_p_vs_zero=sign_flip_p(dx),
            control_mean=float(dc.mean()), control_sd=float(dc.std(ddof=1)),
            control_positive=int((dc > 0).sum()), control_p_vs_zero=sign_flip_p(dc),
            paired_difference_mean=float((dx - dc).mean()), paired_p=sign_flip_p(dx - dc))
    from math import comb
    binom = lambda k, n: min(1.0, 2 * sum(comb(n, i) for i in range(max(k, n - k), n + 1)) / 2 ** n)
    lx = np.array([per_line[n]["L_E"] for n in cross])
    lc = np.array([per_line[n + "_control"]["L_E"] for n in cross])
    bx = np.array([per_line[n]["B_dB"] for n in cross])
    bc = np.array([per_line[n + "_control"]["B_dB"] for n in cross])
    summary["post_hoc"] = dict(
        note="Added after seeing the pre-set scores. L_E = log10(median E over void / median E over clear); "
             "B_dB = radar brightness over void minus over clear.",
        L_E_crossing_mean=float(lx.mean()), L_E_crossing_positive=int((lx > 0).sum()),
        L_E_crossing_sign_p=binom(int((lx > 0).sum()), lx.size), L_E_crossing_p_vs_zero=sign_flip_p(lx),
        L_E_control_mean=float(lc.mean()), L_E_control_positive=int((lc > 0).sum()),
        L_E_control_sign_p=binom(int((lc > 0).sum()), lc.size), L_E_control_p_vs_zero=sign_flip_p(lc),
        L_E_crossing_beats_control=int((lx > lc).sum()), L_E_paired_p=sign_flip_p(lx - lc),
        D_E_crossing_sign_p=binom(summary["D_E"]["crossing_positive"], len(cross)),
        D_E_control_sign_p=binom(summary["D_E"]["control_positive"], len(cross)),
        corr_L_E_with_B_dB_all_24_lines=float(np.corrcoef(np.r_[lx, lc], np.r_[bx, bc])[0, 1]),
        B_dB_crossing_mean=float(bx.mean()), B_dB_control_mean=float(bc.mean()))
    print(json.dumps(summary, indent=1))
    (OUT / "hoover_results.json").write_text(json.dumps(dict(summary=summary, lines=per_line), indent=1))

    # figure 1: D per line, crossing against control
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), constrained_layout=True)
    for ax, stat, label in zip(axes, ("D_E", "D_C"), ("E: tomogram energy", "C: peak over median")):
        dx = [per_line[n][stat] for n in cross]
        dc = [per_line[n + "_control"][stat] for n in cross]
        y = np.arange(len(cross))[::-1]
        ax.axvline(0, color=INK2, lw=0.8)
        for yi, a, b in zip(y, dx, dc):
            ax.plot([a, b], [yi, yi], color="#d9d9d9", lw=1.5, zorder=1)
        ax.scatter(dx, y, s=48, color=BLUE, zorder=2, label="over a mapped tunnel")
        ax.scatter(dc, y, s=48, color=ORANGE, zorder=2, label="control, 350 m inland")
        ax.set_yticks(y)
        ax.set_yticklabels([n.replace("_", " ") for n in cross] if stat == "D_E" else [])
        ax.set_xlabel("void points minus clear points" + (" (log scale beyond 0.001)" if stat == "D_E" else ""))
        if stat == "D_E":
            ax.set_xscale("symlog", linthresh=1e-3)
        ax.set_title(label, loc="left", fontsize=10)
    axes[1].legend(frameon=False, loc="upper left", fontsize=8)
    fig.suptitle("Hoover Dam, Umbra SICD 14 Jun 2023. Does the tomogram differ over mapped tunnels?",
                 x=0.01, ha="left", fontsize=10)
    fig.savefig(OUT / "hoover_scores.png", dpi=160)
    plt.close(fig)

    # figure 2: tomograms for one line per site with its control
    show = ["nv_penstock_1", "az_penstock_1", "nv_outer_1", "az_outer_1"]
    fig, axes = plt.subplots(2, 4, figsize=(12.5, 5.6), sharex=True, sharey=True, constrained_layout=True)
    for j, name in enumerate(show):
        for i, key in enumerate((name, name + "_control")):
            h, z, cls, _ = tomos[key]
            ax = axes[i, j]
            ax.imshow(h / h.max(), cmap=SEQ, vmin=0, vmax=1, aspect="auto",
                      extent=[0, h.shape[1], z[-1] + z[1], 0], interpolation="nearest")
            idx = np.flatnonzero(cls == "void")
            ax.plot([idx.min(), idx.max() + 1], [-1.5, -1.5], color=ORANGE, lw=4, clip_on=False, solid_capstyle="butt")
            ax.set_title(name.replace("_", " ") + (", control" if i else ""), loc="left", fontsize=9, pad=10)
            if i:
                ax.set_xlabel("point on line (3 m apart)")
        axes[0, 0].set_ylabel('"depth" from Eq. 24 (m)')
        axes[1, 0].set_ylabel('"depth" from Eq. 24 (m)')
    fig.suptitle("Hoover Dam tomograms. Orange bar: points within 25 m of a mapped tunnel (same mask reused on the control)",
                 x=0.01, ha="left", fontsize=10)
    fig.savefig(OUT / "hoover_tomograms.png", dpi=160)
    plt.close(fig)

    # figure 3: where the lines fall in the image
    r0, r1, c0, c1 = 1500, 3300, 4200, 7700
    p = np.abs(np.asarray(slc[r0:r1, c0:c1])) ** 2
    p = p.reshape(p.shape[0] // 4, 4, p.shape[1] // 4, 4).mean(axis=(1, 3))
    db = 10 * np.log10(p + 1e-9)
    fig, ax = plt.subplots(figsize=(11, 6), constrained_layout=True)
    ax.imshow(db, cmap="gray", vmin=np.percentile(db, 10), vmax=np.percentile(db, 99.8),
              extent=[c0, c1, r1, r0], interpolation="nearest")
    for name, pts in PLAN.items():
        ctrl = name.endswith("_control")
        ax.plot([q["col"] for q in pts], [q["row"] for q in pts], color=ORANGE if ctrl else BLUE, lw=1.6)
    ax.plot([], [], color=BLUE, lw=2, label="over a mapped tunnel")
    ax.plot([], [], color=ORANGE, lw=2, label="control")
    ax.legend(loc="lower right", fontsize=8, facecolor="black", labelcolor="white", edgecolor="none")
    ax.set_xlabel("azimuth (pixel)")
    ax.set_ylabel("slant range (pixel)")
    ax.set_title("Hoover Dam in the Umbra image, with the 24 pre-set lines", loc="left", fontsize=10)
    fig.savefig(OUT / "hoover_lines.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    main()
