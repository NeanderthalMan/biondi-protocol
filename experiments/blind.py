"""Blind search for voids: pick sinking places from motion alone, then look at the mine map.

    PYTHONPATH=. .venv/bin/python experiments/blind.py develop   # only the areas already seen in test 12
    PYTHONPATH=. .venv/bin/python experiments/blind.py pick      # the rest of Germany, no map used
    PYTHONPATH=. .venv/bin/python experiments/blind.py check     # once, after the picks are committed

Motion: BGR's Ground Motion Service Germany. Map: mine shafts and adits in OpenStreetMap.
"""
import json
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.spatial import cKDTree

import blind_fetch
import caverns as c
import ground_motion as gm
from giza_heights import OUT, ROOT

SEEN = [q for s in (c.DEVELOP, {k: w[1] for k, w in c.CAVERNS.items()}, c.PORES) for w in s.values() for q in w] + c.UNSURE
SEEN_KM, GRID, APART, PICKS = 25.0, 0.5, 10.0, 20
NEAR, AWAY, PLACES = 5.0, (8.0, 20.0), 200            # match distance to a shaft; controls per pick
MAPS = "https://overpass.kumi.systems/api/interpreter", "https://overpass-api.de/api/interpreter"



def dist(a, b):
    """Distances in km of every place of a to every place of b."""
    a, b = np.asarray(a, float).reshape(-1, 2), np.asarray(b, float).reshape(-1, 2)
    m = np.cos(np.radians((a[:, None, 0] + b[None, :, 0]) / 2))
    return np.hypot((a[:, None, 1] - b[None, :, 1]) * 111.32 * m, (a[:, None, 0] - b[None, :, 0]) * 111.2)


def one_tile(t):
    n, (x, y) = 2 ** gm.Z, t
    return np.array([(np.degrees(np.arctan(np.sinh(np.pi * (1 - 2 * (y + v) / n)))), (x + u) / n * 360 - 180, tag["mean_velocity"])
                     for u, v, tag in gm.decode(gm.tile("vertical", x, y)) if 0 <= u < 1 and 0 <= v < 1]).reshape(-1, 3)


def gather(todo, path):
    """Every point of these tiles in one file, sorted by latitude."""
    with ProcessPoolExecutor(6) as ex:
        p = np.concatenate(list(ex.map(one_tile, todo, chunksize=50)))
    np.save(path, p[np.argsort(p[:, 0])])
    return path


def points(path, lat, lon, km):
    """Points within a square of km each way."""
    p = np.load(path, mmap_mode="r")
    a, b = np.searchsorted(p[:, 0], [lat - km / 111.2, lat + km / 111.2])
    q = np.array(p[a:b])
    return q[np.abs(q[:, 1] - lon) * 111.32 * np.cos(np.radians(lat)) < km]


def scores(path, lat, lon, half):
    """Score of test 12 on a grid over a square, half km each way: rows of lat, lon, score."""
    p = points(path, lat, lon, half + c.RING[1])
    if len(p) < sum(c.LEAST):
        return np.empty((0, 3))
    k = np.array([111.2, 111.32 * np.cos(np.radians(lat))])
    xy, v = (p[:, :2] - (lat, lon)) * k, p[:, 2]
    g = np.arange(-half, half, GRID)
    at = np.stack(np.meshgrid(g, g, indexing="ij"), -1).reshape(-1, 2)
    tree, out = cKDTree(xy), []
    n = tree.query_ball_point(at, c.IN, return_length=True)
    for q in at[n >= c.LEAST[0]]:
        i = tree.query_ball_point(q, c.RING[1])
        s = c.score_at(xy[i], v[i], [q])
        if np.isfinite(s):
            out.append((*((q / k) + (lat, lon)), s))
    return np.array(out).reshape(-1, 3)


def block(a):
    return scores(*a)


def grid(path, blocks):
    with ProcessPoolExecutor(6) as ex:
        return np.concatenate(list(ex.map(block, [(path, *b) for b in blocks], chunksize=4)))


def country():
    s, n, w, e = blind_fetch.BOX
    out = []
    for lat in np.arange(s, n + 0.2, 20 / 111.2):
        step = 20 / (111.32 * np.cos(np.radians(lat)))
        out += [(lat, lon, 10.0) for lon in np.arange(w, e + step, step)]
    return out


def choose(s, n):
    """The n strongest sinking places, APART or more from each other."""
    out = []
    for r in s[np.argsort(s[:, 2])]:
        if all(dist(r[:2], q[:2])[0, 0] >= APART for q in out):
            out.append(r)
        if len(out) == n:
            break
    return np.array(out)


def controls(picks, s, seed=0):
    """For each pick, scoreable places 8 to 20 km from it, clear of every pick."""
    rng, out = np.random.default_rng(seed), []
    clear = s[dist(s[:, :2], picks[:, :2]).min(1) >= AWAY[0]]
    for p in picks:
        d = dist(clear[:, :2], p[:2])[:, 0]
        q = clear[d < AWAY[1]]
        out.append(q[rng.choice(len(q), min(PLACES, len(q)), replace=False)][:, :2])
    return out


def shafts(where):
    """Mapped mine shafts, adits and old mines. where: an Overpass area or distance filter."""
    kinds = '["man_made"~"^(mineshaft|adit)$"]', '["disused:man_made"~"^(mineshaft|adit)$"]', '["abandoned:man_made"~"^(mineshaft|adit)$"]', '["historic"~"^(mine|mine_shaft|mine_adit)$"]'
    pre = 'area["ISO3166-1"="DE"][admin_level=2]->.a;' if where == ["(area.a)"] else ""
    q = "[out:json][timeout:170];" + pre + "(" + "".join(f"nwr{k}{w};" for k in kinds for w in where) + ");out center tags;"
    for i in range(8):
        try:
            r = urllib.request.Request(MAPS[i % 2], urllib.parse.urlencode({"data": q}).encode(), {"User-Agent": "ground-motion-research/1.0"})
            got = json.loads(urllib.request.urlopen(r, timeout=180).read())
            if got["elements"] and "remark" not in got:
                return got
        except (OSError, ValueError):
            pass
        time.sleep(10)
    sys.exit("the map service did not answer")


def match(picks, ctrl, mines, near=NEAR, draws=20000):
    """Picks with a mine within near km, against one random control for each pick."""
    at = np.array([(e.get("lat") or e["center"]["lat"], e.get("lon") or e["center"]["lon"]) for e in mines["elements"]])
    d = dist(picks[:, :2], at).min(1)
    rate = np.array([(dist(q, at).min(1) <= near).mean() for q in ctrl])
    hits = int((d <= near).sum())
    draw = (np.random.default_rng(1).random((draws, len(rate))) < rate).sum(1)
    return dict(picks=len(picks), hits=hits, expected=round(float(rate.sum()), 2), p=float((1 + (draw >= hits).sum()) / (1 + draws))), d, rate


def main(what):
    if what == "develop":
        near = {t for a, b in SEEN for t in gm.tiles_near(a, b, 25)}
        s = grid(gather(sorted(near), ROOT / "data/bbd/seen.npy"), [(*q, SEEN_KM / 1.5) for q in SEEN])
        picks = choose(s, PICKS)
        ctrl = controls(picks, s)
        path = ROOT / "data/osm/develop.json"
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(shafts([f"(around:32000,{a},{b})" for a, b in SEEN])))
        mines = json.loads(path.read_text())
        print(len(mines["elements"]), "mines")
        for near in (2.0, 3.0, 5.0):
            r, d, rate = match(picks, ctrl, mines, near)
            print(near, r)
        for p, a in zip(picks, d):
            print(np.round(p, 3).tolist(), round(a, 1))
        return
    path = OUT / "blind_picks.json"
    if what == "pick":
        if path.exists():
            sys.exit("already picked")
        s = grid(gather(blind_fetch.tiles(), ROOT / "data/bbd/germany.npy"), country())
        s = s[dist(s[:, :2], SEEN).min(1) >= SEEN_KM]
        picks = choose(s, PICKS)
        ctrl = controls(picks, s)
        path.write_text(json.dumps(dict(scored_places=len(s), picks=np.round(picks, 4).tolist(), controls=[np.round(q, 4).tolist() for q in ctrl])))
        print(len(s), "places scored;", len(picks), "picks,", round(picks[0, 2], 1), "to", round(picks[-1, 2], 1), "mm per year; controls", [len(q) for q in ctrl])
        return
    result = OUT / "blind_result.json"
    if result.exists():
        sys.exit("already checked")
    if subprocess.run(["git", "diff", "--quiet", "HEAD", "--", str(path)]).returncode or subprocess.run(["git", "ls-files", "--error-unmatch", str(path)], capture_output=True).returncode:
        sys.exit("commit the picks first")
    j = json.loads(path.read_text())
    mines = shafts(["(area.a)"])
    (ROOT / "data/osm/germany.json").write_text(json.dumps(mines))
    picks, ctrl = np.array(j["picks"]), [np.array(q) for q in j["controls"]]
    r, d, rate = match(picks, ctrl, mines)
    r["mines"] = len(mines["elements"])
    r["pass"] = bool(r["p"] < 0.01 and r["hits"] >= len(picks) / 2)
    r["places"] = [dict(lat=p[0], lon=p[1], mm_per_year=round(p[2], 1), km_to_mine=round(float(a), 2), control_rate=round(float(b), 3)) for p, a, b in zip(picks.tolist(), d, rate)]
    result.write_text(json.dumps(r, indent=1))
    print(json.dumps(r, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
