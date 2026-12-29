"""Would satellite motion have helped the height search? South Illinois only, ground already seen.

    PYTHONPATH=.:experiments python experiments/height_motion.py

For each place the height rule picked: NASA OPERA velocity inside 500 m, less the median 2 to 4 km out, and how much
of the ground has a value at all. The same for 400 random places in the box.
"""
import json

import numpy as np

import opera
from giza_heights import OUT

d = json.load(open(OUT / "height_south_illinois.json"))
w, s, e, n = d["box"]
r0, r1 = sorted(int(opera.pixel(a, w)[0]) // 256 for a in (n + .05, s - .05))
c0, c1 = sorted(int(opera.pixel(n, a)[1]) // 256 for a in (w - .05, e + .05))
M = float(opera.metres((s + n) / 2))
rng, out = np.random.default_rng(0), {}
for way in ("asc", "desc"):
    try:
        v = opera.velocity(way, range(r0, r1 + 1), range(c0, c1 + 1))
    except OSError as err:
        print(way, err)
        continue
    (top, left), (low, right) = ((int(a) for a in opera.pixel(*q)) for q in ((n, w), (s, e)))
    share = float(np.isfinite(v[top - 256 * r0:low - 256 * r0, left - 256 * c0:right - 256 * c0]).mean())
    yy, xx = np.mgrid[-int(4000 / M):int(4000 / M) + 1, -int(4000 / M):int(4000 / M) + 1]
    far = np.hypot(yy, xx) * M

    def look(lat, lon):
        r, c = opera.pixel(lat, lon)
        r, c, h = int(r) - 256 * r0, int(c) - 256 * c0, far.shape[0] // 2
        q = v[r - h:r + h + 1, c - h:c + h + 1]
        if q.shape != far.shape:
            return np.nan, np.nan
        a, b = q[far < 500], q[(far > 2000)]
        a, b, have = a[np.isfinite(a)], b[np.isfinite(b)], np.isfinite(a).mean()
        return (np.median(a) - np.median(b) if a.size >= 20 and b.size >= 200 else np.nan), have
    picks = [look(p["lat"], p["lon"]) for p in d["picks"]]
    rand = np.array([look(rng.uniform(s, n), rng.uniform(w, e)) for _ in range(400)])
    ok = rand[np.isfinite(rand[:, 0]), 0]
    out[way] = dict(valid_in_box=round(share, 3), tiles_served=sum(opera.fetch(way, x, y).stat().st_size > 0 for y in range(r0, r1 + 1) for x in range(c0, c1 + 1)), picks=[[None if np.isnan(x) else round(float(x), 2) for x in p] for p in picks],
                    random_usable=len(ok), random_percentiles=np.percentile(ok, [1, 5, 50, 95]).round(2).tolist() if len(ok) else [])
    print(json.dumps(out[way]))
(OUT / "height_motion.json").write_text(json.dumps(out, indent=1) + "\n")
