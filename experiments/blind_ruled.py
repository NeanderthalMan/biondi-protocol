"""Second blind search: rule out known other causes of sinking first, then pick from places never checked.

    PYTHONPATH=. .venv/bin/python experiments/blind_ruled.py develop | pick | check

Ruled out: lignite, peat and oil or gas fields (BGR, map of mineral resources 1:1,000,000), pits and quarries
of 1 km2 or more (OpenStreetMap), and the marsh coast north of 53 degrees.
"""
import json
import subprocess
import sys
import urllib.parse
import urllib.request

import numpy as np
from matplotlib.path import Path
from scipy.spatial import cKDTree

import blind
import caverns as c
from giza_heights import OUT, ROOT

BGR = "https://services.bgr.de/arcgis/rest/services/rohstoffe/bsk1000/MapServer/3/query?where=1%3D1&outFields=*&outSR=4326&f=geojson"
PITS = '[out:json][timeout:110];area["ISO3166-1"="DE"][admin_level=2]->.a;(way["landuse"="quarry"](area.a)(if:length()>4000);relation["landuse"="quarry"](area.a););out geom tags;'
CAUSES, CLEAR, PIT, NORTH = {"Braunkohle", "Torf", "Erdöl, Erdgas"}, 3.0, 1.0, 53.0
EARTH = 6371.0


def kept(name, url, data=None):
    path = ROOT / "data/osm" / name
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(urllib.request.urlopen(urllib.request.Request(url, data, {"User-Agent": "ground-motion-research/1.0"}), timeout=180).read())
    return json.loads(path.read_text())


def area(r):
    x, y = (r[:, 0] - r[0, 0]) * 111.32 * np.cos(np.radians(r[:, 1].mean())), (r[:, 1] - r[0, 1]) * 111.2
    return abs(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)) / 2


def outlines():
    """Outer rings, lon and lat, of everything that is ruled out."""
    out = []
    for f in kept("bsk_energy.geojson", BGR)["features"]:
        if f["properties"]["Rohstoff"] in CAUSES:
            g = f["geometry"]
            out += [np.array(p[0])[:, :2] for p in (g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]])]
    for e in kept("pits.json", blind.MAPS[1], urllib.parse.urlencode({"data": PITS}).encode())["elements"]:
        parts = [e] if e["type"] == "way" else [m for m in e.get("members", []) if m.get("role") == "outer" and "geometry" in m]
        for r in (np.array([(q["lon"], q["lat"]) for q in p["geometry"] if q]) for p in parts):
            if len(r) > 2 and area(r) >= PIT:
                out.append(r)
    return out


def ball(p):
    """Lat, lon to points on the globe in km."""
    a, b = np.radians(np.asarray(p, float).reshape(-1, 2)).T
    return EARTH * np.stack([np.cos(a) * np.cos(b), np.cos(a) * np.sin(b), np.sin(a)], -1)


def ruled_out(p, rings):
    """True for places inside one of the rings or within CLEAR km of it."""
    edge, inside = [], np.zeros(len(p), bool)
    for r in rings:
        for a, b in zip(r, np.roll(r, -1, 0)):
            n = max(1, int(np.hypot(*(b - a)) * 111 / 0.3))
            edge.append(a + (b - a) * np.arange(n)[:, None] / n)
        box = np.flatnonzero((p[:, 1] >= r[:, 0].min()) & (p[:, 1] <= r[:, 0].max()) & (p[:, 0] >= r[:, 1].min()) & (p[:, 0] <= r[:, 1].max()))
        if len(box):
            inside[box[Path(r).contains_points(p[box][:, [1, 0]])]] = True
    near = cKDTree(ball(np.concatenate(edge)[:, ::-1])).query(ball(p), distance_upper_bound=CLEAR)[0]
    return inside | np.isfinite(near)


def allowed(s):
    s = s[s[:, 0] < NORTH]
    return s[~ruled_out(s[:, :2], outlines())]


def main(what):
    if what == "develop":
        s = allowed(blind.grid(ROOT / "data/bbd/seen.npy", [(*q, blind.SEEN_KM / 1.5) for q in blind.SEEN]))
        s = s[blind.dist(s[:, :2], [q for w in (*c.DEVELOP.values(), *(v[1] for v in c.CAVERNS.values())) for q in w] + c.UNSURE).min(1) > 3]
        mines = json.loads((ROOT / "data/osm/develop.json").read_text())
        for n in (10, 15, 20):
            picks = blind.choose(s, n)
            print(n, blind.match(picks, blind.controls(picks, s), mines)[0], round(picks[-1, 2], 1))
        return
    path, result = OUT / "blind_ruled_picks.json", OUT / "blind_ruled_result.json"
    if what == "pick":
        if path.exists():
            sys.exit("already picked")
        old = np.array(json.loads((OUT / "blind_picks.json").read_text())["picks"])[:, :2]
        s = blind.grid(ROOT / "data/bbd/germany.npy", blind.country())
        s = allowed(s[(blind.dist(s[:, :2], blind.SEEN).min(1) >= blind.SEEN_KM) & (blind.dist(s[:, :2], old).min(1) >= blind.APART)])
        picks = blind.choose(s, blind.PICKS)
        ctrl = blind.controls(picks, s)
        path.write_text(json.dumps(dict(scored_places=len(s), picks=np.round(picks, 4).tolist(), controls=[np.round(q, 4).tolist() for q in ctrl])))
        print(len(s), "places scored;", len(picks), "picks,", round(picks[0, 2], 1), "to", round(picks[-1, 2], 1), "mm per year; controls", min(map(len, ctrl)), "or more")
        return
    if result.exists():
        sys.exit("already checked")
    if subprocess.run(["git", "diff", "--quiet", "HEAD", "--", str(path)]).returncode or subprocess.run(["git", "ls-files", "--error-unmatch", str(path)], capture_output=True).returncode:
        sys.exit("commit the picks first")
    j = json.loads(path.read_text())
    mines = json.loads((ROOT / "data/osm/germany.json").read_text())
    r, d, rate = blind.match(np.array(j["picks"]), [np.array(q) for q in j["controls"]], mines)
    r["pass"] = bool(r["p"] < 0.01 and r["hits"] >= len(d) / 2)
    r["places"] = [dict(lat=p[0], lon=p[1], mm_per_year=round(p[2], 1), km_to_mine=round(float(a), 2), control_rate=round(float(b), 3)) for p, a, b in zip(j["picks"], d, rate)]
    result.write_text(json.dumps(r, indent=1))
    print({k: v for k, v in r.items() if k != "places"})
    for p in r["places"]:
        print(*p.values())


if __name__ == "__main__":
    main(sys.argv[1])
