"""Signal over floor for each class of site in the void-detection plan.

Writes experiments/out/forward_model.json and forward_model.png. No image data.
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from biondi import forward

OUT = Path(__file__).parent / "out"
BEST = "Phase, 300 points of 45 dB moving together"


def main():
    cases = forward.cases()
    best = forward.FLOORS[BEST]
    rows = []
    for c in cases:
        rows.append({
            "case": c.name, "rung": c.rung, "basis": c.note,
            "signal_um": {k: getattr(c, k) * 1e6 for k in ("low", "typical", "high")},
            "typical_over_measured_floor": c.typical / 4e-4,
            "typical_over_best_floor": c.typical / best,
            "high_over_best_floor": c.high / best,
            "snr_db_needed_for_typical": float(forward.snr_needed(c.typical)),
        })
    result = {"floors_um": {k: v * 1e6 for k, v in forward.FLOORS.items()}, "cases": rows}
    (OUT / "forward_model.json").write_text(json.dumps(result, indent=1))

    fig, ax = plt.subplots(figsize=(9, 5.4))
    y = range(len(cases))[::-1]
    for yi, c in zip(y, cases):
        colour = "#888888" if c.rung == "check" else "#1f5fa8"
        ax.plot([c.low * 1e6, c.high * 1e6], [yi, yi], lw=6, color=colour,
                alpha=0.45, solid_capstyle="butt")
        ax.plot(c.typical * 1e6, yi, "o", color=colour, ms=7)
    styles = [("#b22222", "-"), ("#b22222", "--"), ("#2e7d32", "--"), ("#2e7d32", "-")]
    for (name, v), (col, ls) in zip(forward.FLOORS.items(), styles):
        ax.axvline(v * 1e6, color=col, ls=ls, lw=1.3, label=f"{name}: {v * 1e6:.3g} µm")
    ax.set_yticks(list(y))
    ax.set_yticklabels([("" if c.rung == "check" else f"Rung {c.rung}: ") + c.name
                        for c in cases], fontsize=8)
    ax.set_xscale("log")
    ax.set_xlim(1e-9, 3e4)
    ax.set_xlabel("RMS surface motion, micrometres (bar: low to high, dot: typical)")
    ax.set_title("Expected motion over a void against detection floors", fontsize=10)
    ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.2, -0.16), ncol=2,
              title="Detection floor", title_fontsize=7)
    ax.grid(axis="x", which="major", alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "forward_model.png", dpi=150, bbox_inches="tight")

    for r in rows:
        s = r["signal_um"]
        print(f"{r['case'][:52]:52s} {s['low']:9.2e} {s['typical']:9.2e} {s['high']:9.2e} um"
              f"  x best floor {r['typical_over_best_floor']:8.1e}"
              f"  needs {r['snr_db_needed_for_typical']:5.0f} dB")
    for k, v in result["floors_um"].items():
        print(f"floor {k}: {v:.3g} um")


if __name__ == "__main__":
    main()
