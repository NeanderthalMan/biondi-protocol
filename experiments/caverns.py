"""Does the ground over mapped salt caverns stand out from ground without them? All of Germany.

    PYTHONPATH=. .venv/bin/python experiments/caverns.py develop      # Epe and Etzel only
    PYTHONPATH=. .venv/bin/python experiments/caverns.py score        # once, at the frozen commit

Sites: LBEG, Untertage-Gasspeicherung in Deutschland, 31 December 2024, tables 4, 5a and 6. Positions:
OpenStreetMap objects named as that store or its caverns, read on 24 December 2026.
Motion: vertical velocity of BGR's Ground Motion Service Germany (ground_motion.py).

Score of a place: median velocity within IN km of it, minus the median from RING km. Its rank among
random places 8 to 20 km from the site is the site's p value.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.stats import chi2, mannwhitneyu

import ground_motion as gm
from giza_heights import OUT

DEVELOP = {"Epe": [(52.169, 6.995)], "Etzel": [(53.455, 7.905)]}
CAVERNS = {  # caverns in LBEG's tables, mapped points
    "Bad Lauchstaedt": (17, [(51.427, 11.836), (51.414, 11.808)]),
    "Blexen": (8, [(53.530, 8.522)]),
    "Bremen-Lesum": (7, [(53.161, 8.718)]),
    "Empelde": (5, [(52.340, 9.649)]),
    "Harsefeld and Ohrensen": (4, [(53.440, 9.479), (53.450, 9.468), (53.462, 9.472), (53.472, 9.468)]),
    "Huntorf": (6, [(53.195, 8.400)]),
    "Jemgum and Nuettermoor": (38, [(53.251, 7.388), (53.258, 7.413)]),
    "Katharina": (11, [(51.751, 11.739)]),
    "Kiel-Roenne": (2, [(54.266, 10.200)]),
    "Kraak": (4, [(53.421, 11.367)]),
    "Peckensen": (5, [(52.801, 10.943)]),
    "Reckrod": (3, [(50.758, 9.703)]),
    "Ruedersdorf": (1, [(52.472, 13.807)]),
    "Ruestringen": (38, [(53.563, 8.077)]),
    "Sottorf": (9, [(53.426, 9.898)]),
    "Stassfurt": (9, [(51.892, 11.555)]),
    "Xanten": (8, [(51.666, 6.426)]),
}
PORES = {  # gas stored in porous rock: the same plant and wells, no cavity
    "Allmenhausen": [(51.219, 10.711)], "Breitbrunn": [(47.923, 12.434)], "Frankenthal": [(49.554, 8.405)],
    "Inzenham": [(47.887, 12.103)], "Rehden": [(52.616, 8.493)], "Sandhausen": [(49.331, 8.641)],
    "Schmidhausen": [(47.916, 12.039)], "Stockstadt": [(49.798, 8.506)], "Uelsen": [(52.504, 6.828)],
    "Wolfersberg": [(48.043, 11.818)],
}
# cavern stores whose position could not be confirmed: not scored, only kept out of the random places
UNSURE = [(51.769, 11.627), (51.468, 11.785), (54.191, 9.057)]
IN, RING, AWAY, PLACES = 1.5, (3.0, 5.0), (8.0, 20.0), 500
LEAST = 20, 100                                       # points needed inside and in the ring


def score_at(xy, v, at):
    """Median inside minus median in the ring, for a place given as one or more points (km)."""
    r = np.min([np.hypot(*(xy - p).T) for p in at], axis=0)
    a, b = v[r < IN], v[(r >= RING[0]) & (r < RING[1])]
    return float(np.median(a) - np.median(b)) if len(a) >= LEAST[0] and len(b) >= LEAST[1] else np.nan


def site(name, at):
    lat, lon = np.mean(at, axis=0)
    km = lambda p: np.stack([(np.asarray(p)[..., 1] - lon) * 111.32 * np.cos(np.radians(lat)), (np.asarray(p)[..., 0] - lat) * 111.2], axis=-1)
    p = gm.points("vertical", lat, lon, AWAY[1] + RING[1])
    xy, v = km(p[:, :2]), p[:, 2]
    own = score_at(xy, v, km(at))
    known = km([q for s in (DEVELOP, {k: w[1] for k, w in CAVERNS.items()}, PORES) for w in s.values() for q in w] + UNSURE)
    rng, got = np.random.default_rng(sum(map(ord, name))), []
    for _ in range(20 * PLACES):
        r, t = np.sqrt(rng.uniform(AWAY[0] ** 2, AWAY[1] ** 2)), rng.uniform(0, 2 * np.pi)
        c = np.array([r * np.cos(t), r * np.sin(t)])
        if np.hypot(*(known - c).T).min() < AWAY[0]:
            continue
        s = score_at(xy, v, [c])
        if np.isfinite(s):
            got.append(s)
        if len(got) == PLACES:
            break
    got = np.array(got)
    return dict(name=name, points_inside=int((np.min([np.hypot(*(xy - q).T) for q in km(at)], axis=0) < IN).sum()),
                mm_per_year=None if np.isnan(own) else round(own, 2), places=len(got),
                places_5_50=np.percentile(got, [5, 50]).round(2).tolist() if len(got) else None,
                p=None if np.isnan(own) or len(got) < 200 else round((1 + int((got <= own).sum())) / (1 + len(got)), 4))


def every(sites):
    with ProcessPoolExecutor(4) as ex:
        out = list(ex.map(site, sites, sites.values()))
    for r in out:
        print(r, flush=True)
    return out


def fisher(p):
    return float(chi2.sf(-2 * np.log(p).sum(), 2 * len(p)))


def main(what):
    if what == "develop":
        every(DEVELOP)
        return
    path = OUT / "caverns.json"
    if path.exists():
        sys.exit("already scored")
    caverns, pores = every({k: v[1] for k, v in CAVERNS.items()}), every(PORES)
    a, b = ([r["p"] for r in caverns[i::2] if r["p"]] for i in (0, 1))       # alternate names, alphabetical
    d = [r["p"] for r in pores if r["p"]]
    out = dict(caverns=caverns, pores=pores, half_a=fisher(a), half_b=fisher(b), pores_fisher=fisher(d),
               caverns_below_pores=float(mannwhitneyu(a + b, d, alternative="less").pvalue),
               caverns_at_5_percent=[sum(p <= 0.05 for p in a + b), len(a + b)], pores_at_5_percent=[sum(p <= 0.05 for p in d), len(d)])
    out["pass"] = bool(out["half_a"] < 0.01 and out["half_b"] < 0.01 and out["caverns_below_pores"] < 0.05)
    path.write_text(json.dumps(out, indent=1))
    print({k: v for k, v in out.items() if k not in ("caverns", "pores")})


if __name__ == "__main__":
    main(sys.argv[1])
