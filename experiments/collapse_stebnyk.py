"""After test 26: Stebnyk pair by pair, how far it stands out, and the figure. docs/collapse-test.md

    PYTHONPATH=.:experiments python experiments/collapse_stebnyk.py <sealed events.json>

Written after the score, so nothing here is part of the test.
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import date

import numpy as np
from scipy.ndimage import gaussian_filter, uniform_filter

import collapse_figure as fig26
import collapse_look as look
import collapse_pairs as cp
import collapse_sealed as c
from biondi import local_sag as ls

RUNS = {"before": ("collapse_plan_collapses_sealed.json", "collapse26-collapses_sealed-C03-{}"),
        "year": ("collapse_plan_stebnyk-year.json", "collapse26-stebnyk-C03-{}-year")}


def pair(job):
    folder, a, b, e = job
    p, co, pixel = look.read(folder, a, b, e, 0)
    move, drop, ring = ls.pair_maps(p, co, pixel)
    return move.astype("float32"), (drop + ring).astype("float32")


N = 50                                      # pixels of 20 m each side of the hole
AWAY = np.hypot(*np.mgrid[-N:N + 1, -N:N + 1]) * 20


def bowl(folder, a, b, e):
    """One clean pair with its phase unwrapped, mm against ground 600 to 900 m from the hole. Unwrapped in two orders; blank where they differ."""
    p, co, pixel = look.read(folder, a, b, e, 0)
    m, turn = (p.shape[0] // 2, p.shape[1] // 2), 2 * np.pi
    z = np.nan_to_num(co * np.exp(1j * p))
    z = (gaussian_filter(z.real, 1) + 1j * gaussian_filter(z.imag, 1))[m[0] - N:m[0] + N + 1, m[1] - N:m[1] + N + 1]
    f = np.angle(z)
    rows, cols = np.unwrap(f, axis=1), np.unwrap(f, axis=0)
    rows += np.round((np.unwrap(f[:, 0]) - rows[:, 0]) / turn)[:, None] * turn
    cols += np.round((np.unwrap(f[0]) - cols[0]) / turn)[None] * turn
    cols += turn * np.round(np.median(rows - cols) / turn)
    u = np.where(np.abs(rows - cols) < 1, rows, np.nan)
    quiet = (AWAY > 600) & (AWAY < 900)
    u = (u - np.nanmedian(u[quiet])) * ls.MM_PER_RADIAN
    return u, float(np.nanstd(u[quiet]))


def main(path):
    import matplotlib.dates as md
    import matplotlib.pyplot as plt
    e = next(v for v in json.load(open(path))["events"] if v["id"] == "C03")
    out, sums, rows = {}, [], {}
    with ProcessPoolExecutor(5) as pool:
        for run, (plan, folder) in RUNS.items():
            rows[run] = [r for r in json.load(open(os.path.join(cp.HERE, plan))) if r["site"] == "C03"]
            for r in rows[run]:
                r["folder"] = folder.format(r["burst"])
                got = list(pool.map(pair, [(os.path.join(cp.DATA, r["folder"]), a, b, e) for a, b in zip(r["before"], r["before"][1:])]))
                move, coh = (np.stack([g[i] for g in got]) for i in (0, 1))
                m = move.shape[1] // 2, move.shape[2] // 2
                r["mm"], r["coh"] = move[:, m[0], m[1]], coh[:, m[0], m[1]]
                clean = r["coh"] >= .5
                out[f"{run} {r['burst']}"] = {"days": r["before"], "mm": np.round(r["mm"], 1).tolist(), "coherence": np.round(r["coh"], 2).tolist(),
                                              "clean_pairs": int(clean.sum()), "clean_mm_a_pair": round(float(r["mm"][clean].mean()), 1) if clean.any() else None}
                if run == "before":
                    sums.append((move.sum(0), coh.mean(0)))
        h, w = (min(s[0].shape[i] for s in sums) for i in (0, 1))
        s, co = np.min([v[0][:h, :w] for v in sums], 0), np.min([v[1][:h, :w] for v in sums], 0)
    strong = uniform_filter(((co >= c.COHERENT) & (s >= 40)).astype(float), 11) * 121
    y, x = np.mgrid[:h, :w]
    boxes = []
    for _ in range(4):
        i = np.unravel_index(np.argmax(strong), strong.shape)
        boxes.append({"strong_pixels": int(round(strong[i])), "metres_from_hole": int(np.hypot(i[0] - h // 2, i[1] - w // 2) * 20)})
        strong[np.hypot(y - i[0], x - i[1]) * 20 < 500] = 0
    out["pixels sinking 40 mm or more on both tracks, in the fullest 220 m boxes of the 20 km square"] = boxes

    clean = []
    for run in RUNS:
        for r in rows[run]:
            for a, b, coh in zip(r["before"], r["before"][1:], r["coh"]):
                if coh >= .7:
                    u, quiet = bowl(os.path.join(cp.DATA, r["folder"]), a, b, e)
                    clean.append({"run": run, "burst": r["burst"], "from": a, "to": b, "coherence": round(float(coh), 2), "map": u,
                                  "centre_mm": round(float(np.nanmedian(u[AWAY < 45])), 1), "quiet_ground_mm": round(quiet, 1),
                                  "at_100_to_600_m": [round(float(np.nanmedian(u[abs(AWAY - q) < 30])), 1) for q in range(100, 601, 100)]})
    rate = {run: round(float(np.median([v["centre_mm"] for v in clean if v["run"] == run])), 1) for run in RUNS}
    out["clean pairs, centre of the bowl against ground 600 to 900 m away"] = [{k: v for k, v in q.items() if k != "map"} for q in clean]
    out["median centre mm in 12 days"] = rate
    json.dump(out, open(os.path.join(cp.HERE, "out", "collapse_stebnyk.json"), "w"), indent=1)
    print(rate, *[(v["run"], v["burst"][:3], v["from"], v["centre_mm"], v["quiet_ground_mm"]) for v in clean], sep="\n")

    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.4), gridspec_kw={"width_ratios": [1, 1, 1.4]}, constrained_layout=True)
    for a, run in zip(ax, ("year", "before")):
        v = max((q for q in clean if q["run"] == run and q["burst"].startswith("029")), key=lambda q: q["coherence"])
        im = a.imshow(v["map"], vmin=-18, vmax=18, cmap="RdBu_r", extent=[-1000, 1000, -1000, 1000])
        a.add_patch(plt.Circle((0, 0), e["size_m"] / 2, fill=False, color="black", lw=1.4))
        a.set_title(f"{v['from']} to {v['to']}\none pair of passes, track 29", fontsize=10, color=fig26.INK)
        a.set_xlabel("metres")
    fig.colorbar(im, ax=ax[:2], shrink=.75, label="mm in 12 days (red: sinking)")
    for burst, col, side in (("029_060432_IW2", fig26.COLOURS[0], "track 29"), ("080_170467_IW2", fig26.COLOURS[1], "track 80")):
        q = [v for v in clean if v["burst"] == burst]
        ax[2].plot([date.fromisoformat(v["to"]) for v in q], [v["centre_mm"] for v in q], "o", color=col, ms=7, label=side)
    day = date.fromisoformat(e["date"])
    ax[2].axvline(day, color=fig26.INK, lw=1)
    ax[2].text(day, .5, "hole opens ", rotation=90, ha="right", va="bottom", fontsize=9, color=fig26.INK)
    ax[2].set_ylim(0, 20)
    ax[2].set_ylabel("sinking at the centre, mm in 12 days")
    ax[2].set_title("clean pairs only; plants hide the ground in summer", fontsize=10, color=fig26.INK)
    ax[2].xaxis.set_major_locator(md.MonthLocator((1, 4, 7, 10)))
    ax[2].xaxis.set_major_formatter(md.DateFormatter("%b\n%Y"))
    ax[2].legend(frameon=False, fontsize=9, loc="lower center")
    for k in ("top", "right"):
        ax[2].spines[k].set_visible(False)
    fig.savefig(os.path.join(cp.HERE, "out", "collapse_stebnyk.png"), dpi=130)


if __name__ == "__main__":
    main(sys.argv[1])
