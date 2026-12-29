"""Compare committed picks of height_drop.py with a map of underground workings.

    PYTHONPATH=. .venv/bin/python experiments/height_score.py NAME MAP (--method FIELD=A,B | --no-method) [--mine FIELD] [--years OPEN,CLOSE]
        [--only FIELD=A,B] [--drop FIELD=A,B] [--from FIELD=YEAR] [--to FIELD=YEAR] [--covered MAP2] [--attempt N]

MAP and MAP2 are GeoJSON files or shapefiles.
--method     the methods that bring the roof down; only these outlines count. --no-method: the map does not say; a hit must then be within 250 m.
--mine       the field with the mine's number. Without it, outlines within 500 m of each other are one mine.
--years      the fields with the first and last year; adds a second result for mines worked before, during and after the flights.
--only ...   more limits on the outlines, each may be repeated; an outline must meet them all. An unknown year does not meet --from or --to.
--covered    the ground the map covers; picks and control places elsewhere are left out.
--attempt    the number of sealed attempts so far, this one included.
"""
import argparse
import json
import pathlib
import re
import struct
import subprocess
import sys

import numpy as np
import shapely
from pyproj import CRS, Transformer

from giza_heights import OUT, ROOT

HIT, HIT_BLIND = 1000, 250              # metres from a pick to an outline; the second if the map gives no method
AROUND, COPIES = (2000, 15000), 1000    # metres from the pick to its control places, none within the first of any pick; how many
LEAST, P = 3, 0.01                      # separate mines, and chance level before dividing by the attempts
MINES, SHARE = 5, 0.2                   # fewer counted mines, or more of the ground near one, and the score would mean nothing


def table(path):
    """The rows of a dbf file."""
    b = path.read_bytes()
    n, head, size = struct.unpack("<IHH", b[4:12])
    fields, i = [], 32
    while b[i] != 13:
        fields.append((b[i:i + 11].split(b"\0")[0].decode(), b[i + 16]))
        i += 32
    out = []
    for k in range(n):
        q, row = head + k * size + 1, {}
        for name, w in fields:
            row[name] = b[q:q + w].decode("latin1").strip()
            q += w
        out.append(row)
    return out


def outlines(path):
    """Every area on the map with its fields, holes filled, and the map's coordinates."""
    path = pathlib.Path(path)
    if path.suffix.lower() != ".shp":
        m = json.loads(path.read_text())
        crs = m.get("crs", {}).get("properties", {}).get("name", "EPSG:4326")
        return [(shapely.from_geojson(json.dumps(f["geometry"])), {k: str(v) for k, v in f["properties"].items()}) for f in m["features"] if f["geometry"]], CRS(crs)
    b, i, out = path.read_bytes(), 100, []
    for row in table(path.with_suffix(".dbf")):
        n = struct.unpack(">i", b[i + 4:i + 8])[0] * 2
        r, i = b[i + 8:i + 8 + n], i + 8 + n
        if struct.unpack("<i", r[:4])[0] not in (5, 15, 25):
            continue
        a, c = struct.unpack("<ii", r[36:44])
        at = [*struct.unpack(f"<{a}i", r[44:44 + 4 * a]), c]
        xy = np.frombuffer(r, "<f8", 2 * c, 44 + 4 * a).reshape(-1, 2)
        out.append((shapely.MultiPolygon([shapely.Polygon(xy[p:q]) for p, q in zip(at, at[1:]) if q - p > 3]), row))
    return out, CRS(path.with_suffix(".prj").read_text())


def year(v):
    """A year, or None if the map does not know."""
    v = re.match(r"\d{4}", str(v).strip())
    return int(v[0]) if v and int(v[0]) > 1700 else None


def shapes_on(rows, crs, epsg):
    to = Transformer.from_crs(crs, epsg, always_xy=True)
    return [shapely.make_valid(shapely.transform(g, lambda v: np.column_stack(to.transform(*v.T)))) for g, _ in rows]


def workings(path, epsg, only=(), drop=(), since=(), until=()):
    """Outlines in metres on the picks' grid that meet every rule, with their fields."""
    rows, crs = outlines(path)
    for rules, ok in ((only, lambda v, w: v in w.split(",")), (drop, lambda v, w: v not in w.split(",")),
                      (since, lambda v, w: (year(v) or 0) >= int(w)), (until, lambda v, w: (year(v) or 9999) <= int(w))):
        for field, want in (r.split("=", 1) for r in rules or ()):
            rows = [r for r in rows if ok(r[1][field], want)]
    return [(g, r) for g, (_, r) in zip(shapes_on(rows, crs, epsg), rows) if g.area > 0]


def joined(shapes):
    """A mine number for each outline: those within 500 m of each other share one."""
    if not shapes:
        return []
    groups = shapely.get_parts(shapely.unary_union([g.buffer(250) for g in shapes]))
    return [int(k) for k in shapely.STRtree(groups).query_nearest([shapely.point_on_surface(g) for g in shapes], all_matches=False)[1]]


def near(points, shapes, hit):
    """Which points lie within hit metres of an outline."""
    out = np.zeros(len(points), bool)
    if len(points) and shapes:
        out[shapely.STRtree(shapes).query(shapely.points(points), "dwithin", hit)[0]] = True
    return out


def ground(free, shapes, mines, hit):
    """Share of the searchable ground near a counted outline, and the separate mines it is near to."""
    if not shapes or not len(free):
        return 0.0, 0
    pairs = shapely.STRtree(shapely.points(free)).query(shapes, "dwithin", hit)
    return len(np.unique(pairs[1])) / len(free), len({mines[k] for k in np.unique(pairs[0])})


def flights(q):
    """First year of the old surveys and last year of the new ones, leaving out surveys on under 1 percent of the box."""
    d = {k: [re.findall(r"\d{4}-\d\d-\d\d", t) for t, v in q["surveys"].items() if t.startswith(k) and v >= .01] for k in ("old", "new")}
    return min(int(v[-2][:4]) for v in d["old"] if v), max(int(v[-1][:4]) for v in d["new"] if v)


def when(a, b, first, last):
    """Was a mine open from year a to b worked before, during or after the flights?"""
    if a is None or b is None:
        return "unknown"
    return "before" if b < first else "after" if a > last else "during"


def chance(e, h):
    """Probability of h or more hits when each place has its own chance."""
    q = np.ones(1)
    for v in e:
        q = np.convolve(q, [1 - v, v])
    return float(min(q[h:].sum(), 1))


def score(at, free, shapes, mines, hit=HIT, seed=0):
    """at: picks in metres, strongest first. free: places that could be picked, metres. One hit per mine; repeats are left out."""
    if not len(at) or not shapes:
        rows = [dict(metres=None, hit=False, mine=None, repeat=False, chance=0.0) for _ in at]
        return dict(places=len(at), mines_hit=0, expected=0.0, p=1.0, repeats=0, rows=rows)
    tree, rng, rows, used = shapely.STRtree(shapes), np.random.default_rng(seed), [], set()
    away = shapely.STRtree(shapely.points(at)).query_nearest(shapely.points(free), return_distance=True, all_matches=False)[1]
    free = free[away >= AROUND[0]]
    for x in at:
        (k,), (d,) = tree.query_nearest(shapely.Point(x), return_distance=True, all_matches=False)
        c = free[np.hypot(*(free - x).T) <= AROUND[1]]
        c = c[rng.permutation(len(c))[:COPIES]]
        luck = (1 + near(c, shapes, hit).sum()) / (1 + len(c)) if len(c) >= 50 else 1.0
        on = d <= hit
        rows.append(dict(metres=round(float(d)), hit=bool(on), mine=mines[k] if on else None, repeat=bool(on and mines[k] in used), chance=round(float(luck), 3)))
        if on:
            used.add(mines[k])
    one = [r for r in rows if not r["repeat"]]
    h, e = sum(r["hit"] for r in one), [r["chance"] for r in one]
    return dict(places=len(one), mines_hit=h, expected=round(sum(e), 2), p=chance(e, h), repeats=len(rows) - len(one), rows=rows)


def verdict(s, attempt=1):
    return bool(s["mines_hit"] >= LEAST and 2 * s["mines_hit"] >= s["places"] and s["p"] < P / attempt)


def load(path):
    """Picks in metres, and every searchable 100 m cell that can hold a control."""
    q = json.loads(path.read_text())
    at = np.array([[q["x0"] + (p["j"] + .5) * 20, q["y1"] - (p["i"] + .5) * 20] for p in q["picks"]]).reshape(-1, 2)
    z = np.load(path.with_suffix(".npz"))
    n, m = z["shape"]
    i, j = np.nonzero(np.unpackbits(z["free"])[:n * m].reshape(n, m))
    return q, at, np.column_stack([q["x0"] + (j + .5) * float(z["cell"]), q["y1"] - (i + .5) * float(z["cell"])])


def committed(*paths):
    """True if git has every file exactly as it is on disk."""
    git = lambda *a: subprocess.run(["git", *a, "--", *map(str, paths)], capture_output=True, text=True, cwd=ROOT)
    return git("ls-files", "--error-unmatch").returncode == 0 and git("diff", "HEAD", "--quiet").returncode == 0


def main():
    a = argparse.ArgumentParser(allow_abbrev=False)
    a.add_argument("name"), a.add_argument("map"), a.add_argument("--mine"), a.add_argument("--years"), a.add_argument("--covered")
    how = a.add_mutually_exclusive_group(required=True)
    how.add_argument("--method"), how.add_argument("--no-method", action="store_true")
    for f, d in (("--only", "only"), ("--drop", "drop"), ("--from", "since"), ("--to", "until")):
        a.add_argument(f, dest=d, action="append", default=[])
    a.add_argument("--attempt", type=int, default=1)
    a = a.parse_args()
    path, out = OUT / f"height_{a.name}.json", OUT / f"height_{a.name}_score.json"
    here = ROOT / "experiments"
    if out.exists():
        sys.exit("already scored")
    if not committed(path, path.with_suffix(".npz"), *(here / f for f in ("height_fetch.py", "height_drop.py", "height_score.py")), ROOT / "PREREG.md"):
        sys.exit("commit the picks and the rule first")
    q, at, free = load(path)
    hit = HIT_BLIND if a.no_method else HIT
    rows = workings(a.map, q["epsg"], a.only + ([a.method] if a.method else []), a.drop, a.since, a.until)
    shapes = [g for g, _ in rows]
    inside = np.ones(len(at), bool)
    if a.covered:
        land = shapes_on(*outlines(a.covered), q["epsg"])
        inside, free = near(at, land, 0), free[near(free, land, 0)]
    names = {"mines within 500 m joined": joined(shapes)}
    if a.mine:
        names = {f"mines by {a.mine}": [r[a.mine] for _, r in rows], **names}
    main_count = next(iter(names))
    for k, v in names.items():
        share, n = ground(free, shapes, v, hit)
        print(f"{k}: {n} counted mines in reach; {share:.1%} of {len(free) / 100:.0f} km2 searchable ground lies within {hit} m of one")
        if k == main_count:
            enough = n >= MINES and share <= SHARE
    if not enough:
        sys.exit(f"not scored: at least {MINES} mines and at most {SHARE:.0%} of the ground are needed")
    s = dict(options=vars(a), hit_metres=hit, outside_map=int((~inside).sum()), counted_by=main_count,
             **{k: score(at[inside], free, shapes, v, hit) for k, v in names.items()})
    s["passed"] = verdict(s[main_count], a.attempt)
    if a.years:
        first, last = flights(q)
        f, l = a.years.split(",")
        age = [when(year(r[f]), year(r[l]), first, last) for _, r in rows]
        s["years"] = dict(flights=[first, last])
        for w in ("before", "during", "after", "unknown"):
            pick = [k for k, v in enumerate(age) if v == w]
            v = [names[main_count][k] for k in pick]
            r = score(at[inside], free, [shapes[k] for k in pick], v, hit)
            s["years"][w] = dict(mines_in_reach=ground(free, [shapes[k] for k in pick], v, hit)[1], **{k: r[k] for k in ("places", "mines_hit", "expected", "p")})
    out.write_text(json.dumps(s, indent=1))
    picks = [p for p, ok in zip(q["picks"], inside) if ok]
    for k, (r, p) in enumerate(zip(s[main_count]["rows"], picks), 1):
        print(k, p["lat"], p["lon"], f"drop {p['drop']} m, volume {p['volume']},", r)
    print(s["outside_map"], "picks outside the map")
    for k in names:
        print(k, {a: b for a, b in s[k].items() if a != "rows"})
    print("by year:", json.dumps(s.get("years", "not asked for")))
    print("PASSED" if s["passed"] else "NOT PASSED", "counted by", main_count)


if __name__ == "__main__":
    main()
