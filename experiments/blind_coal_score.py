"""Score a blind coal search against a sealed list of worked panels. docs/blind-coal.md

    python experiments/blind_coal_score.py <truth.json> <finds.json>           # the one scoring run
    python experiments/blind_coal_score.py <truth.json> --reachable            # yes or no, for the referee

Hit: at least half of a find's path lies within 300 m of one panel, and its dates overlap that panel's.
"""
import json
import sys

import numpy as np
import shapely
from shapely.geometry import Polygon

NEAR, BLOCK, TRIALS = 300, 3000, 5000
LOCAL = 5000


def ring(p):
    return shapely.make_valid(Polygon(p))


def panels(truth):
    return [(p["id"], p["mine"], ring(p["polygon"]), p["start"], p["end"]) for p in truth["panels"]
            if len(p["polygon"]) > 2 and p["start"] and p["end"]]


def owner(path, first, last, ps):
    """Index of the panel this find lies on, or -1. path is (..., point, 2); the answer drops the last two axes."""
    pts = shapely.points(path)
    best, at = np.full(pts.shape[:-1], np.inf), np.full(pts.shape[:-1], -1)
    for i, (_, _, poly, start, end) in enumerate(ps):
        if start <= last and end >= first:
            d = shapely.distance(poly, pts)
            better = ((d <= NEAR).mean(-1) >= 0.5) & (d.mean(-1) < best)      # the nearest panel gets it
            best[better], at[better] = d.mean(-1)[better], i
    return at


def blocks(finds):
    """Finds whose middles are within 3 km of each other, chained, move together."""
    mid = np.array([np.mean(f["path"], 0) for f in finds])
    group = list(range(len(finds)))
    for i in range(len(finds)):
        for j in range(i):
            if np.hypot(*(mid[i] - mid[j])) <= BLOCK:
                group = [group[j] if g == group[i] else g for g in group]
    return [[i for i, g in enumerate(group) if g == k] for k in sorted(set(group))]


def distinct(at):
    """Number of different panels in each row."""
    s = np.sort(at, 1)
    return (s[:, :1] >= 0).sum(1) + ((s[:, 1:] != s[:, :-1]) & (s[:, 1:] >= 0)).sum(1)


def chance(finds, ps, area, rng, local):
    """Panels hit when each block of finds is turned and put somewhere else at random."""
    at = np.full((TRIALS, len(finds)), -1)
    x0, y0, x1, y1 = area.bounds
    for block in blocks(finds):
        c = np.mean([np.mean(finds[i]["path"], 0) for i in block], 0)
        new, todo = np.zeros((TRIALS, 2)), np.ones(TRIALS, bool)
        for _ in range(1000):
            n = todo.sum()
            if not n:
                break
            if local:
                d, a = LOCAL * np.sqrt(rng.uniform(0, 1, n)), rng.uniform(0, 2 * np.pi, n)
                new[todo] = c + np.stack([d * np.cos(a), d * np.sin(a)], 1)
            else:
                new[todo] = np.stack([rng.uniform(x0, x1, n), rng.uniform(y0, y1, n)], 1)
            todo[todo] = ~shapely.contains(area, shapely.points(new[todo]))
        a = rng.uniform(0, 2 * np.pi, TRIALS)
        turn = np.stack([np.stack([np.cos(a), -np.sin(a)], 1), np.stack([np.sin(a), np.cos(a)], 1)], 1)
        for i in block:
            p = np.array(finds[i]["path"], float) - c
            at[:, i] = owner(np.einsum("tij,kj->tki", turn, p) + new[:, None], finds[i]["days"][0], finds[i]["days"][-1], ps)
    return distinct(at)


def score(truth, finds, seed=24):
    ps, area = panels(truth), ring(truth["burst_footprint"])
    if not finds:
        return {"listed": 0, "pass": False}
    at = np.array([owner(np.array(f["path"], float), f["days"][0], f["days"][-1], ps) for f in finds]).ravel()
    got = {int(i) for i in at if i >= 0}
    rng = np.random.default_rng(seed)
    p = {name: float((1 + (chance(finds, ps, area, rng, local) >= max(1, len(got))).sum()) / (TRIALS + 1))
         for name, local in (("burst", False), ("local", True))}
    surface = [ring(s["polygon"]) for s in truth["surface_workings"] if len(s["polygon"]) > 2]
    on_surface = lambda f: any((shapely.distance(s, shapely.points(np.array(f["path"], float))) <= NEAR).mean() >= .5 for s in surface)
    hits, false = int((at >= 0).sum()), int((at < 0).sum())
    return {"listed": len(finds), "hits": hits, "panels": len(got), "mines": len({ps[i][1] for i in got}),
            "false": false, "false_on_surface_workings": sum(on_surface(f) for f, i in zip(finds, at) if i < 0),
            "which": [ps[i][0] if i >= 0 else None for i in at], "p_burst": p["burst"], "p_local": p["local"],
            "pass": bool(len(got) >= 2 and hits >= false and p["burst"] <= 0.01 and p["local"] <= 0.05)}


def along(p, metres=1000):
    """A made-up find on the middle of a panel, right for its dates."""
    q = np.array(p["polygon"], float)
    a, b = (q[0] + q[1]) / 2, (q[2] + q[3]) / 2
    half = min(0.5, metres / 2 / np.hypot(*(b - a)))
    return {"path": [list(a + (b - a) * f) for f in np.linspace(.5 - half, .5 + half, 10)], "days": [p["start"], p["end"]]}


def reachable(truth):
    """Could a search that found just two panels, with one false find, pass? Tries every pair."""
    ps, area = truth["panels"], ring(truth["burst_footprint"])
    far = max((shapely.Point(x, y) for x in np.linspace(*area.bounds[::2], 9) for y in np.linspace(*area.bounds[1::2], 9)
               if area.contains(shapely.Point(x, y))), key=lambda q: min(ring(p["polygon"]).distance(q) for p in ps))
    wrong = {"path": [[far.x + 100 * k, far.y] for k in range(10)], "days": [truth["dates"][0], truth["dates"][-1]]}
    return any(score(truth, [along(a), along(b), wrong])["pass"] for i, a in enumerate(ps) for b in ps[:i])


if __name__ == "__main__":
    truth = json.load(open(sys.argv[1]))
    if sys.argv[2] == "--reachable":
        print("yes" if reachable(truth) else "no")
    else:
        print(json.dumps(score(truth, json.load(open(sys.argv[2]))["listed"]), indent=1))
