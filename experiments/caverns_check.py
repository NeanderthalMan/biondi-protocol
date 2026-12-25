"""After the score: how firm is test 12, and how often does sinking ground mean a cavern? Post hoc.

    PYTHONPATH=. .venv/bin/python experiments/caverns_check.py
"""
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.stats import mannwhitneyu, spearmanr

import caverns as c
import ground_motion as gm
from giza_heights import OUT

KNOWN = {**{k: v[1] for k, v in c.CAVERNS.items()}, **c.DEVELOP}


def other_radius(args):
    name, at, inner = args
    c.IN = inner
    return c.site(name, at)["p"]


def bowls(item):
    """Strongest sinking places on a 0.5 km grid within 20 km of a store, 3 km or more apart."""
    name, at = item
    lat, lon = np.mean(at, axis=0)
    k = np.array([111.2, 111.32 * np.cos(np.radians(lat))])
    p = gm.points("vertical", lat, lon, 25)
    xy, v = (p[:, :2] - (lat, lon)) * k, p[:, 2]
    g = np.arange(-20, 20.1, 0.5)
    got = []
    for y in g:
        near = np.abs(xy[:, 0] - y) < 5
        q, w = xy[near], v[near]
        for x in g:
            if y * y + x * x <= 400:
                s = c.score_at(q, w, [np.array([y, x])])
                if s <= -2:
                    got.append((s, y, x))
    out = []
    for s, y, x in sorted(got):
        if all(np.hypot(y - o[1], x - o[2]) >= 3 for o in out):
            out.append((s, y, x))
    return [(round(s, 1), round(lat + y / k[0], 3), round(lon + x / k[1], 3)) for s, y, x in out]


def main():
    r = json.loads((OUT / "caverns.json").read_text())
    ok = [s for s in r["caverns"] if s["p"]]
    pores = [s["p"] for s in r["pores"] if s["p"]]
    rest = [s["p"] for s in ok if s["name"] != "Stassfurt"]
    out = {"without Stassfurt": dict(fisher=c.fisher(rest), below_pores=round(float(mannwhitneyu(rest, pores, alternative="less").pvalue), 3))}
    n = [c.CAVERNS[s["name"]][0] for s in ok]
    out["number of caverns against velocity, Spearman"] = [round(float(v), 3) for v in spearmanr(n, [s["mm_per_year"] for s in ok])]
    with ProcessPoolExecutor(5) as ex:
        jobs = [(k, a, i) for i in (1.0, 2.0) for k, a in {**{k: v[1] for k, v in c.CAVERNS.items()}, **c.PORES}.items()]
        p = list(ex.map(other_radius, jobs))
        for i in (1.0, 2.0):
            a, b = ([q for (k, _, j), q in zip(jobs, p) if q and j == i and (k in c.PORES) == w] for w in (False, True))
            out[f"radius {i} km"] = dict(sites=len(a), at_5_percent=sum(q <= 0.05 for q in a), fisher=c.fisher(a), pores_at_5_percent=[sum(q <= 0.05 for q in b), len(b)],
                                         below_pores=round(float(mannwhitneyu(a, b, alternative="less").pvalue), 3))
        found = [b for l in ex.map(bowls, KNOWN.items()) for b in l]
    k = np.array([111.2, 111.32 * np.cos(np.radians(52.5))])
    unique = []
    for b in sorted(found):
        if all(np.hypot(*((np.array(b[1:]) - u[1:3]) * k)) >= 3 for u in unique):
            d = {n: min(np.hypot(*((np.array(b[1:]) - q) * k)) for q in at) for n, at in KNOWN.items()}
            m = min(d, key=d.get)
            unique.append((*b, m if d[m] < 3 else None))
    out["sinking places, 2 mm per year or more, within 20 km of a cavern store"] = [list(u) for u in unique]
    for t in (-2, -3, -5, -8):
        s = [u for u in unique if u[0] <= t]
        print(f"at least {-t} mm/yr: {len(s)} places, {sum(u[3] is not None for u in s)} within 3 km of a listed store")
    for key, v in out.items():
        if not key.startswith("sinking"):
            print(key, v)
    for u in unique[:45]:
        print(u)
    (OUT / "caverns_check.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
