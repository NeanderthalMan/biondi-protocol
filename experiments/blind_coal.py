"""Search one radar burst for ground being undermined, with no map of the mines. docs/blind-coal.md

    PYTHONPATH=.:experiments python experiments/blind_coal.py tune ulan        # the two known sites, 28 to 44 pairs
    PYTHONPATH=.:experiments python experiments/blind_coal.py find <district>  # the one run

Ordering and downloading the pairs is longwall_site.py's job.
"""
import json
import os
import sys
from datetime import date

import numpy as np

import longwall_site
from biondi import moving_band as mb

run = longwall_site.run


def series(parts):
    """All pairs of one or more site files as one stack with a slot for every 12 days.

    A longer pair that spans a missing pass fills each slot it covers.
    """
    slots, ref = {}, None
    for site in parts:
        cfg = longwall_site.use(site)
        for key in ("base_dates", "mine_dates"):
            if len(cfg[key]) < 2:
                continue
            maps, ref = run.load(cfg[key], ref)
            for (a, b), m in zip(run.pairs(cfg[key]), maps):
                a, b = date.fromisoformat(a).toordinal(), date.fromisoformat(b).toordinal()
                for d in range(a, b, 12):
                    slots[d] = m
    days = sorted(slots)
    if any(q - p != 12 for p, q in zip(days, days[1:])):
        raise SystemExit("the pairs do not join up")
    return np.stack([slots[d] for d in days]), ref, [date.fromordinal(d).isoformat() for d in days]


LEAST_R, LEAST_METRES, MOST = 0.42, 500, 10     # set on the two known sites, docs/blind-coal.md
SAME = 400                                     # metres; a weaker find this close to a stronger one's path is the same


def look(stack, ref, days, count=80):
    """Every find in the scene, strongest first, repeats removed, before the cut-offs."""
    t, cell = ref[0], ref[0].a * mb.CELL
    loss, land, usual = mb.losses(stack)
    best, track = mb.search(loss, cell)
    place = lambda rc: [round(t.c + (rc[1] + .5) * cell), round(t.f - (rc[0] + .5) * cell)]
    out = []
    for c in mb.pick(best, track, cell, apart=800, count=count):
        f = mb.refine(loss, cell, c)
        if f["r"] <= 0:
            continue
        w = mb.follow(loss, cell, f["line"], f["azimuth"])
        a, b = w["whole_pairs"]
        out.append(dict(r=round(f["r"], 3), metres=round(w["metres"]), azimuth=f["azimuth"], width=f["width"],
                        path=[place(q) for q in w["path"]], days=days[a:b + 1]))
    return out


def separate(found):
    """Strongest first; a find that lies along a stronger one's path is dropped."""
    out = []
    for f in sorted(found, key=lambda f: -f["r"]):
        p = np.array(f["path"], float)
        if not any(np.hypot(*(p[:, None] - np.array(o["path"], float)[None]).transpose(2, 0, 1)).min(1).mean() < SAME
                   for o in out):
            out.append(f)
    return out


def listed(found):
    return separate([f for f in found if f["r"] >= LEAST_R and f["metres"] >= LEAST_METRES])[:MOST]


def show(f):
    return "r %.2f  %5d m  %s to %s  %s to %s" % (f["r"], f["metres"], f["path"][0], f["path"][-1], f["days"][0], f["days"][-1])


if __name__ == "__main__":
    what, site = sys.argv[1:3]
    if what == "tune":
        stack, ref, days = series([site, site + "_between"])
        s0, n = (int(x) for x in (sys.argv[3:5] or (0, 28)))
        found = look(stack[s0:s0 + n], ref, days[s0:s0 + n])
        print(site, days[s0], len(found), "finds; listed by the rule:")
        for f in listed(found):
            print("  ", show(f))
        print("all that travel far enough, repeats removed:")
        for f in separate([f for f in found if f["metres"] >= LEAST_METRES])[:8]:
            print("  ", show(f))
    elif what == "find":
        out = os.path.join(run.HERE, "out", f"blind_coal_{site}.json")
        if os.path.exists(out):
            sys.exit("already run: " + out)
        stack, ref, days = series([site])
        if len(days) != 28:
            sys.exit(f"{len(days)} pairs, 28 needed")
        found = look(stack, ref, days)
        keep = listed(found)
        json.dump({"crs": run.CFG["crs"], "burst": run.CFG["burst"], "listed": keep, "all": separate(found)},
                  open(out, "w"), indent=1)
        print(len(keep), "listed")
        for f in keep:
            print("  ", show(f))
