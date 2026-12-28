"""Score the one run of the salt search against the sealed maps. docs/salt-search.md

    export PYTHONPATH=.:experiments
    python experiments/salt_score.py rehearse                         # on Carlsbad, which was open from the start
    python experiments/salt_score.py score <sealed.json> experiments/out/salt_finds.json

Each region holds `voids` (mine, outline or point with radius, idle_since or null) and `left_out` (outlines where a find counts neither
way: workings newer than the map, uncertain positions, natural salt sinkholes). Outlines and the joining of overlapping entries are as in
old_mines_score.py. The chance test counts right finds; finds within 5 km of each other move together.
"""
import json
import os
import sys

import numpy as np
from pyproj import Transformer

import old_mines_score as oms
from old_mines import pool, slug

LOCAL, TOGETHER, TRIALS, LEAST_MINES = 10000, 5000, 10000, 3       # the second chance test drops finds this near to where they were (m); finds this near move as one (m)
HERE = os.path.dirname(os.path.abspath(__file__))


def plain(region):
    """The layout old_mines_score.py reads."""
    return region | {"overlap_wgs84": region["area_wgs84"], "old_voids": region["voids"], "active_underground": [], "uncertain_old_voids": region.get("left_out", [])}


class Seen(oms.Ground):
    """Ground where the search had a value."""

    def __init__(self, lon, lat, to):
        self.x, self.y = to.transform(lon, lat)


def idle(regions, result, before=2016):
    """Mines hit whose every void had been idle since before the radar record began."""
    out = set()
    for region in regions:
        since = {}
        for v in region["voids"]:
            since.setdefault(v["mine"], []).append(v.get("idle_since"))
        for f in result["finds"][slug(region["region"])]:
            names = (f["on"] or "").split(" / ")
            if all(n in since and all(s and int(str(s)[:4]) < before for s in since[n]) for n in names):
                out.add(f["on"])
    return sorted(out)


def groups(x, y):
    g = np.arange(len(x))
    for i in range(len(x)):
        for j in range(i):
            if np.hypot(x[i] - x[j], y[i] - y[j]) < TOGETHER:
                g[g == g[i]] = g[j]
    return g


def chance(x, y, old, ground, rng, local):
    """Right finds when each group of finds is dropped at random on ground the search could use."""
    out, g = np.zeros(TRIALS, int), groups(x, y)
    for k in (np.flatnonzero(g == q) for q in np.unique(g)):
        cx, cy = ground.draw(rng, TRIALS, (x[k[0]], y[k[0]]) if local else None)        # the group's strongest find is put on the drawn spot
        for i in k:
            out += oms.owners(cx + x[i] - x[k[0]], cy + y[i] - y[k[0]], old) >= 0
    return out


def score(regions, lists, grounds, seed=29):
    """`lists` and `grounds` by region name."""
    import shapely
    oms.LOCAL = LOCAL
    rng = np.random.default_rng(seed)
    total, chances, rows = {"right": 0, "false": 0, "left_out": 0, "mines": 0}, {"region": 0, "local": 0}, {}
    for region in regions:
        name = slug(region["region"])
        to, names, old, aside = oms.ready(plain(region))
        shapely.prepare(aside)
        listed = lists[name]
        x, y = (np.array(v, float) for v in to.transform([f["lon"] for f in listed], [f["lat"] for f in listed]))
        own = oms.owners(x, y, old)
        out = (own < 0) & shapely.contains_xy(aside, x, y)
        rows[name] = [dict(lat=f["lat"], lon=f["lon"], score=f["score"], on=names[o] if o >= 0 else None, left_out=bool(q)) for f, o, q in zip(listed, own, out)]
        total["right"] += int((own >= 0).sum())
        total["left_out"] += int(out.sum())
        total["false"] += int(((own < 0) & ~out).sum())
        total["mines"] += len(set(own[own >= 0]))
        if (~out).any():
            g = grounds[name]
            ok = (oms.owners(g.x, g.y, old) >= 0) | ~shapely.contains_xy(aside, g.x, g.y)
            g.x, g.y = g.x[ok], g.y[ok]
            for k in chances:
                chances[k] = chances[k] + chance(x[~out], y[~out], old, g, rng, k == "local")
    p = {k: float((1 + np.sum(np.broadcast_to(v, TRIALS) >= total["right"])) / (TRIALS + 1)) for k, v in chances.items()}
    got = total | {"p_region": p["region"], "p_local": p["local"], "finds": rows,
                   "pass": bool(total["mines"] >= LEAST_MINES and total["right"] >= total["false"] and p["region"] <= .01 and p["local"] <= .05)}
    return got | {"idle_since_before_2016": idle(regions, got)}


def to_metres(region):
    return Transformer.from_crs("EPSG:4326", f"EPSG:{region['utm_epsg']}", always_xy=True)


def carlsbad():
    """The opened district in the sealed layout: government outlines as of 2007."""
    import collections
    import struct

    import shapely
    from shapely.geometry import mapping

    from carlsbad import MAP
    from salt_search import OPEN
    b, raw = MAP.with_suffix(".dbf").read_bytes(), MAP.read_bytes()
    n, h, size = struct.unpack("<IHH", b[4:12])
    name = [" ".join(b[h + r * size + 1:h + r * size + 76].decode("latin1").split()) for r in range(n)]
    i, k, lines = 100, 0, collections.defaultdict(list)
    while i < len(raw):
        m = struct.unpack(">i", raw[i + 4:i + 8])[0] * 2
        r, i = raw[i + 8:i + 8 + m], i + 8 + m
        if struct.unpack("<i", r[:4])[0]:
            a, c = struct.unpack("<ii", r[36:44])
            at, xy = [*struct.unpack(f"<{a}i", r[44:44 + 4 * a]), c], np.frombuffer(r, "<f8", 2 * c, 44 + 4 * a).reshape(-1, 2)
            lines[name[k]] += [shapely.LineString(xy[p:q]) for p, q in zip(at, at[1:]) if q - p > 1]
        k += 1
    back = Transformer.from_crs(26913, 4326, always_xy=True)
    voids = [{"mine": m, "idle_since": None, "geometry_wgs84": mapping(shapely.transform(shapely.unary_union(shapely.buffer(np.array(q), 60, quad_segs=2)).simplify(20),
              back.transform, interleaved=False))} for m, q in lines.items()]
    a, b, c, d = OPEN["Carlsbad"]
    return {"region": "Carlsbad", "utm_epsg": 26913, "area_wgs84": [[a, b], [c, b], [c, d], [a, d], [a, b]], "voids": voids}


def rehearse():
    """The opened district scored by the same rule. It was used for tuning, so this is no evidence."""
    import shapely

    import salt_search as ss
    region = carlsbad()
    out = {}
    for label, box in (("whole scene", ss.OPEN["Carlsbad"]), ("one degree around the mines", [-104.4, 32.0, -103.4, 33.0])):
        m, book = ss.search(shapely.box(*box))
        ok = m["usable"]
        g = Seen(m["lon"][ok], m["lat"][ok], to_metres(region))
        out[label] = score([region], {"carlsbad": book["listed"]}, {"carlsbad": g})
        print(label, json.dumps(out[label]))
    json.dump(out, open(os.path.join(HERE, "out", "salt_rehearsal.json"), "w"), indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "rehearse":
        sys.exit(rehearse())
    sealed = pool(sys.argv[2])
    got = json.load(open(sys.argv[3]))
    grounds = {}
    for r in sealed:
        n = slug(r["region"])
        u = np.load(os.path.join(HERE, "..", "data", "opera", f"salt-{n}-usable.npz"))
        grounds[n] = Seen(u["lon"], u["lat"], to_metres(r))
    res = score(sealed, {n: v["listed"] for n, v in got.items()}, grounds)
    json.dump(res, open(os.path.join(HERE, "out", "salt_score.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
