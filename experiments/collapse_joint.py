"""Two radar tracks scored together at one collapse, over any run of passes. docs/collapse-warning.md

    PYTHONPATH=.:experiments python experiments/collapse_joint.py O08          # before the collapse
    PYTHONPATH=.:experiments python experiments/collapse_joint.py O08 year     # the same months a year earlier

A place scores the smaller of its two totals if both have the same sign, else nothing.
"""
import json
import os
import sys

import numpy as np

import collapse_look as look
import collapse_pairs as cp
from biondi import local_sag as ls

PLANS = {"before": cp.PLAN, "year": os.path.join(cp.HERE, "collapse_plan_year.json")}


def stack(row, e, folder):
    days = row["before"]
    maps = []
    for a, b in zip(days, days[1:]):
        p, c, pixel = look.read(folder, a, b, e, 0)
        maps.append(ls.pair_maps(p, c, pixel))
    return np.stack([m[0] for m in maps]), np.nanmean([m[1] + m[2] for m in maps], 0), pixel


def main(site, which):
    e = cp.events()[site]
    rows = [r for r in json.load(open(PLANS[which])) if r["site"] == site]
    got = [stack(r, e, os.path.join(cp.DATA, cp.name(r) + ("-year" if which == "year" else ""))) for r in rows]
    pixel = got[0][2]
    h, w = (min(g[1].shape[i] for g in got) for i in (0, 1))
    reach = max(e["position_error_m"], 30)
    out = {}
    for n in (18, 8, 4):
        s = [g[0][-n:, :h, :w].sum(0) for g in got]
        both = np.where(np.sign(s[0]) == np.sign(s[1]), np.minimum(np.abs(s[0]), np.abs(s[1])), 0)
        both[~np.isfinite(s[0] + s[1])] = np.nan
        a = ls.strongest(both, reach, pixel)
        m = h // 2, w // 2
        y, x = np.mgrid[:h, :w]
        far = np.hypot(y - m[0], x - m[1]) * pixel > look.APART + reach
        for g in got:
            far &= np.abs(g[1][:h, :w] - g[1][m]) < look.ALIKE
        pick = np.zeros_like(far)
        pick[::3, ::3] = far[::3, ::3]
        v = a[pick]
        out[f"last {n} pairs"] = dict(here_mm=round(float(a[m]), 1), typical_mm=round(float(np.median(v[np.isfinite(v)])), 1),
                                      one_in_100_mm=round(float(np.percentile(v[np.isfinite(v)], 99)), 1), controls=int(np.isfinite(v).sum()), p=round(float(ls.rank(a[m], v)), 5))
        print(site, which, f"last {n} pairs", out[f"last {n} pairs"])
    out["totals_mm"] = {r["burst"]: [round(float(v), 1) for v in np.cumsum(g[0][:, m[0], m[1]])] for r, g in zip(rows, got)}
    json.dump(out, open(os.path.join(cp.HERE, "out", f"collapse_joint_{site}_{which}.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "before")
