"""Compare committed picks of height_drop.py with a map of underground workings.

    PYTHONPATH=. .venv/bin/python experiments/height_score.py NAME MAP [--only FIELD=A,B] [--drop FIELD=A,B] [--mine FIELD] [--attempt N]

MAP is a GeoJSON or a shapefile of outlines. --only and --drop choose outlines by a field, --mine names the field that tells mines apart;
without it, outlines within 500 m of each other are one mine. --attempt is the number of sealed attempts so far, this one included.
"""
import argparse
import json
import pathlib
import struct
import subprocess
import sys

import numpy as np
import shapely
from pyproj import CRS, Transformer

from giza_heights import OUT, ROOT

HIT = 1000                              # metres from a pick to an outline
AROUND, COPIES = (2000, 15000), 1000    # metres from the pick to its control places, none within the first of any pick; how many
LEAST, P = 3, 0.01                      # separate mines, and chance level before dividing by the attempts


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


def workings(path, epsg, only=None, drop=None, mine=None):
    """Outlines in metres on the picks' grid, and a mine name for each."""
    rows, crs = outlines(path)
    for rule, want in ((only, True), (drop, False)):
        if rule:
            field, values = rule.split("=", 1)
            rows = [r for r in rows if (r[1][field] in values.split(",")) == want]
    to = Transformer.from_crs(crs, epsg, always_xy=True)
    shapes = [shapely.make_valid(shapely.transform(g, lambda v: np.column_stack(to.transform(*v.T)))) for g, _ in rows]
    ok = [k for k, g in enumerate(shapes) if g.area > 0]
    shapes = [shapes[k] for k in ok]
    if mine:
        return shapes, [rows[k][1][mine] for k in ok]
    groups = shapely.get_parts(shapely.unary_union([g.buffer(250) for g in shapes]))
    return shapes, [int(k) for k in shapely.STRtree(groups).query_nearest([shapely.point_on_surface(g) for g in shapes], all_matches=False)[1]]


def chance(e, h):
    """Probability of h or more hits when each place has its own chance."""
    q = np.ones(1)
    for v in e:
        q = np.convolve(q, [1 - v, v])
    return float(min(q[h:].sum(), 1))


def score(at, free, shapes, mines, seed=0):
    """at: picks in metres, strongest first. free: places that could be picked, metres. One hit per mine; repeats are left out."""
    tree, rng, rows, used = shapely.STRtree(shapes), np.random.default_rng(seed), [], set()
    away = shapely.STRtree(shapely.points(at)).query_nearest(shapely.points(free), return_distance=True, all_matches=False)[1]
    free = free[away >= AROUND[0]]
    for x in at:
        (k,), (d,) = tree.query_nearest(shapely.Point(x), return_distance=True, all_matches=False)
        c = free[np.hypot(*(free - x).T) <= AROUND[1]]
        c = c[rng.permutation(len(c))[:COPIES]]
        near = (1 + np.unique(tree.query(shapely.points(c), "dwithin", HIT)[0]).size) / (1 + len(c)) if len(c) >= 50 else 1.0
        hit = d <= HIT
        rows.append(dict(metres=round(float(d)), hit=bool(hit), mine=mines[k] if hit else None, repeat=bool(hit and mines[k] in used), chance=round(near, 3)))
        if hit:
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
    a = argparse.ArgumentParser()
    a.add_argument("name"), a.add_argument("map"), a.add_argument("--only"), a.add_argument("--drop"), a.add_argument("--mine")
    a.add_argument("--attempt", type=int, default=1)
    a = a.parse_args()
    path, out = OUT / f"height_{a.name}.json", OUT / f"height_{a.name}_score.json"
    here = ROOT / "experiments"
    if out.exists():
        sys.exit("already scored")
    if not committed(path, path.with_suffix(".npz"), *(here / f for f in ("height_fetch.py", "height_drop.py", "height_score.py")), ROOT / "PREREG.md"):
        sys.exit("commit the picks and the rule first")
    q, at, free = load(path)
    if not len(at):
        s = dict(places=0, mines_hit=0, expected=0, p=1.0, repeats=0, rows=[])
    else:
        s = score(at, free, *workings(a.map, q["epsg"], a.only, a.drop, a.mine))
    s.update(attempt=a.attempt, passed=verdict(s, a.attempt), options=[a.only, a.drop, a.mine])
    out.write_text(json.dumps(s, indent=1))
    for k, (r, p) in enumerate(zip(s["rows"], q["picks"]), 1):
        print(k, p["lat"], p["lon"], f"drop {p['drop']} m, volume {p['volume']},", r)
    print({k: v for k, v in s.items() if k != "rows"})


if __name__ == "__main__":
    main()
