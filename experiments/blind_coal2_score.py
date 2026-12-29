"""Score one search run over several bursts together. docs/blind-coal-2.md

    python experiments/blind_coal2_score.py <truth_1.json> <finds_1.json> [<truth_2.json> <finds_2.json> ...]
        [--neutral <panel id>]     # finds on this panel are left out, neither right nor wrong; its dates are poor
    python experiments/blind_coal2_score.py --reachable <truth_1.json> [<truth_2.json> ...]      # yes or no

A hit is judged exactly as in test 24 (blind_coal_score.py). Panels hit by chance are added up over the bursts.
"""
import json
import sys

import numpy as np
import shapely

import blind_coal_score as one


def score(truths, lists, seed=25, neutral=()):
    rng = np.random.default_rng(seed)
    total = {"listed": 0, "hits": 0, "panels": 0, "false": 0}
    mines, by_chance, each = set(), {"burst": 0, "local": 0}, []
    for truth, finds in zip(truths, lists):
        ps, area = one.panels(truth), one.ring(truth["burst_footprint"])
        owner = lambda f: int(one.owner(np.array(f["path"], float), f["days"][0], f["days"][-1], ps))
        found = len(finds)
        finds = [f for f in finds if owner(f) < 0 or ps[owner(f)][0] not in neutral]
        at = [owner(f) for f in finds]
        got = {i for i in at if i >= 0}
        mines |= {(truth["burst"], ps[i][1]) for i in got}
        for name in by_chance:
            if finds:
                by_chance[name] = by_chance[name] + one.chance(finds, ps, area, rng, name == "local")
        row = {"listed": len(finds), "hits": sum(i >= 0 for i in at), "panels": len(got), "false": sum(i < 0 for i in at)}
        for k in total:
            total[k] += row[k]
        each.append(dict(row, left_out=found - len(finds), which=[ps[i][0] if i >= 0 else None for i in at]))
    p = {name: float((1 + np.sum(np.broadcast_to(v, one.TRIALS) >= max(1, total["panels"]))) / (one.TRIALS + 1)) for name, v in by_chance.items()}
    return dict(total, mines=len(mines), p_burst=p["burst"], p_local=p["local"], bursts=each,
                **{"pass": bool(len(mines) >= 2 and total["hits"] >= total["false"] and p["burst"] <= .01 and p["local"] <= .05)})


def reachable(truths):
    """Two right finds at different mines and one false find: does some such result pass?"""
    where = [(b, p) for b, t in enumerate(truths) for p in t["panels"]]
    for i, (b, p) in enumerate(where):
        for c, q in where[:i]:
            if (b, p["mine"]) == (c, q["mine"]):
                continue
            lists = [[] for _ in truths]
            lists[b].append(one.along(p))
            lists[c].append(one.along(q))
            area = one.ring(truths[b]["burst_footprint"])
            far = max((shapely.Point(x, y) for x in np.linspace(*area.bounds[::2], 9) for y in np.linspace(*area.bounds[1::2], 9)
                       if area.contains(shapely.Point(x, y))),
                      key=lambda z: min(one.ring(r["polygon"]).distance(z) for r in truths[b]["panels"]))
            lists[b].append({"path": [[far.x + 100 * k, far.y] for k in range(10)], "days": [truths[b]["dates"][0], truths[b]["dates"][-1]]})
            if score(truths, lists)["pass"]:
                return True
    return False


if __name__ == "__main__":
    load = lambda f: json.load(open(f))
    if sys.argv[1] == "--reachable":
        print("yes" if reachable([load(f) for f in sys.argv[2:]]) else "no")
    else:
        neutral = sys.argv[sys.argv.index("--neutral") + 1:] if "--neutral" in sys.argv else []
        files = sys.argv[1:sys.argv.index("--neutral")] if neutral else sys.argv[1:]
        print(json.dumps(score([load(f) for f in files[::2]], [load(f)["listed"] for f in files[1::2]], neutral=neutral), indent=1))
