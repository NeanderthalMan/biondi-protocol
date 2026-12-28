"""Score the one run of the old-mine search against the sealed maps. docs/old-mines.md

    export PYTHONPATH=.:experiments
    python experiments/old_mines_score.py score <pool_sealed.json> experiments/out/old_mines_finds.json
    python experiments/old_mines_score.py reachable <pool_sealed.json>     # for the referee, before any radar: yes or no

A find is right if it lies within 250 m of a mapped old underground void. If it is not, but lies within 250 m of
workings in use, or of an old working whose position is uncertain, it is left out, neither right nor wrong. Anything else is a false alarm. Finds on one mine count it once, and entries
that overlap are one mine.
"""
import json
import os
import sys

import numpy as np
import shapely
from pyproj import Transformer
from shapely.geometry import Point, shape
from shapely.ops import unary_union

from old_mines import pool, slug

REACH, TRIALS, LOCAL, TOGETHER, LEAST_MINES = 250, 10000, 5000, 1000, 3


def outline(v, to):
    """A void in metres; a point gets its stated radius."""
    g = v.get("polygon_wgs84") or v.get("geometry_wgs84")
    if g:
        g = shape(g) if isinstance(g, dict) else shapely.Polygon(g)
        return shapely.make_valid(shapely.transform(g, to.transform, interleaved=False))
    return Point(*to.transform(*v["point_wgs84"])).buffer(v["radius_m"])


def merged(shapes):
    """Entries that overlap by a tenth of the smaller one are one mine, whatever they are called."""
    group = list(range(len(shapes)))
    tree = shapely.STRtree(shapes)
    for i, j in tree.query(shapes, predicate="intersects").T:
        if i < j and shapes[i].intersection(shapes[j]).area >= .1 * min(shapes[i].area, shapes[j].area):
            a, b = group[i], group[j]
            group = [a if g == b else g for g in group]
    return [[i for i, g in enumerate(group) if g == k] for k in sorted(set(group))]


def ready(region, crs=None):
    """`crs` is the projection of the search, if it has been run."""
    to = Transformer.from_crs("EPSG:4326", crs or f"EPSG:{region['utm_epsg']}", always_xy=True)
    mines = {}
    for v in region["old_voids"]:
        mines.setdefault(v["mine"], []).append(outline(v, to))
    names = sorted(mines)
    shapes = [unary_union(mines[n]) for n in names]
    groups = merged(shapes)
    names = [" / ".join(names[i] for i in g) for g in groups]
    old = [unary_union([shapes[i] for i in g]).buffer(REACH) for g in groups]
    live = [outline(v, to) for v in region.get("active_underground", [])]
    live += [outline(v, to).buffer(v.get("position_error_m") or 0) for v in region.get("uncertain_old_voids", [])]
    live = unary_union(live).buffer(REACH)
    return to, names, old, live


def owners(x, y, old):
    """Which mine each point is on, -1 for none."""
    out = np.full(np.shape(x), -1)
    for i, g in enumerate(old):
        shapely.prepare(g)
        out[(out < 0) & shapely.contains_xy(g, x, y)] = i
    return out


def blocks(x, y):
    """Finds within a kilometre of each other move as one."""
    n = len(x)
    group = np.arange(n)
    for i in range(n):
        for j in range(i):
            if np.hypot(x[i] - x[j], y[i] - y[j]) < TOGETHER:
                group[group == group[i]] = group[j]
    return group


def chance(x, y, old, usable, rng, local):
    """Mines hit when the same finds are dropped at random on usable ground: usable(x, y) says where a find could be."""
    count, group = np.zeros(TRIALS, int), blocks(x, y)
    hit = np.zeros((TRIALS, len(old)), bool)
    for g in np.unique(group):
        k = np.flatnonzero(group == g)
        cx, cy = usable.draw(rng, TRIALS, (x[k].mean(), y[k].mean()) if local else None)
        for i in k:
            o = owners(cx + x[i] - x[k].mean(), cy + y[i] - y[k].mean(), old)
            hit[np.flatnonzero(o >= 0), o[o >= 0]] = True
    return count + hit.sum(1)


class Ground:
    """Places where the search gave a score."""

    def __init__(self, ok, box, pixel=40.):
        r, c = np.nonzero(ok)
        self.x, self.y, self.pixel = box[0] + (c + .5) * pixel, box[3] - (r + .5) * pixel, pixel

    def draw(self, rng, n, near=None):
        x, y = self.x, self.y
        if near is not None:
            m = np.hypot(x - near[0], y - near[1]) <= LOCAL
            x, y = x[m], y[m]
        i = rng.integers(0, len(x), n)
        return x[i], y[i]


def score(regions, lists, grounds, seed=27, crs=None):
    """`lists`, `grounds` and `crs` by region name."""
    rng = np.random.default_rng(seed)
    total, chances, rows = {"right": 0, "false": 0, "left_out": 0, "mines": 0}, {"region": 0, "local": 0}, {}
    for region in regions:
        name = slug(region["region"])
        to, names, old, live = ready(region, (crs or {}).get(name))
        listed = lists[name]
        x, y = (np.array(v, float) for v in to.transform([f["lon"] for f in listed], [f["lat"] for f in listed]))
        own = owners(x, y, old)
        out = (own < 0) & shapely.contains_xy(live, x, y)
        keep = ~out
        rows[name] = [dict(lat=f["lat"], lon=f["lon"], score=f["score"], on=names[o] if o >= 0 else "left out: in use or uncertain" if q else None)
                      for f, o, q in zip(listed, own, out)]
        total["right"] += int((own >= 0).sum())
        total["left_out"] += int(out.sum())
        total["false"] += int(((own < 0) & keep).sum())
        total["mines"] += len(set(own[own >= 0]))
        if keep.any():
            for k in chances:
                chances[k] = chances[k] + chance(x[keep], y[keep], old, grounds[name], rng, k == "local")
    p = {k: float((1 + np.sum(np.broadcast_to(v, TRIALS) >= total["mines"])) / (TRIALS + 1)) for k, v in chances.items()}
    return total | {"p_region": p["region"], "p_local": p["local"], "finds": rows,
                    "pass": bool(total["mines"] >= LEAST_MINES and total["right"] >= total["false"] and p["region"] <= .01 and p["local"] <= .05)}


class Whole(Ground):
    """Before any radar: anywhere in the overlap of the two tracks."""

    def __init__(self, region, to):
        g = shapely.transform(shapely.Polygon(region["overlap_wgs84"]), to.transform, interleaved=False)
        a, b, c, d = g.bounds
        x, y = np.meshgrid(np.arange(a, c, 100), np.arange(b, d, 100))
        m = shapely.contains_xy(g, x, y)
        self.x, self.y, self.area = x[m], y[m], g


def reachable(regions, tries=20, seed=1):
    """Share of random results that pass, for so many right finds on different mines and so many false ones."""
    rng = np.random.default_rng(seed)
    right, wrong, grounds = [], [], {}
    for region in regions:
        name = slug(region["region"])
        to, names, old, live = ready(region)
        w = grounds[name] = Whole(region, to)
        back = Transformer.from_crs(to.target_crs, "EPSG:4326", always_xy=True)
        find = lambda x, y: dict(zip(("lon", "lat"), back.transform(x, y)), score=9)
        for g in old:
            q = g.intersection(w.area)
            if not q.is_empty:
                p = q.representative_point()
                right.append((name, find(p.x, p.y)))
        clear = np.flatnonzero((owners(w.x, w.y, old) < 0) & ~shapely.contains_xy(live, w.x, w.y))
        wrong += [(name, find(w.x[i], w.y[i])) for i in rng.choice(clear, min(len(clear), 50), replace=False)]
    out = {}
    for a, b in ((2, 0), (3, 0), (3, 1), (3, 3), (4, 1), (5, 2)):
        good = 0
        if len(right) < a:
            continue
        for _ in range(tries):
            lists = {n: [] for n in grounds}
            for name, f in [right[i] for i in rng.choice(len(right), a, replace=False)] + [wrong[i] for i in rng.choice(len(wrong), b, replace=False)]:
                lists[name].append(f)
            good += score(regions, lists, grounds)["pass"]
        out[f"{a} right, {b} false"] = good / tries
    return out

if __name__ == "__main__":
    sealed = pool(sys.argv[2])
    if sys.argv[1] == "reachable":
        print("share of random results that would pass:", reachable(sealed))
    else:
        import collapse_pairs as cp
        got = json.load(open(sys.argv[3]))
        grounds = {n: Ground(np.load(os.path.join(cp.DATA, f"old-mines-{n}-usable.npz"))["usable"], v["box"]) for n, v in got.items()}
        res = score(sealed, {n: v["listed"] for n, v in got.items()}, grounds, crs={n: v["crs"] for n, v in got.items()})
        json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "old_mines_score.json"), "w"), indent=1)
        print(json.dumps(res, indent=1))
