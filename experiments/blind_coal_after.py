"""After test 24: what the radar showed at each panel, found or missed. Post hoc; needs the unsealed list, which is not published.

    PYTHONPATH=.:experiments python experiments/blind_coal_after.py
"""
import json
import os
from datetime import date

import numpy as np

import blind_coal as bc
import blind_coal_score as score
from biondi import moving_band as mb

DATA = os.path.join(bc.run.HERE, "..", "data", "longwall", "district_truth", "truth.json")
NAMES = {"A": "Ashton", "I": "Integra", "W": "Wambo"}


def main():
    truth = json.load(open(DATA))
    stack, ref, days = bc.series(["district"])
    t, cell = ref[0], ref[0].a * mb.CELL
    loss, land, usual = mb.losses(stack)
    ps = score.panels(truth)
    every = json.load(open(os.path.join(bc.run.HERE, "out", "blind_coal_district.json")))["all"]
    owned = [int(score.owner(np.array(f["path"], float), f["days"][0], f["days"][-1], ps)) for f in every]
    middle = [(date.fromisoformat(d).toordinal() + 6) for d in days]
    grid = lambda x, y: (np.array((t.f - y) / cell - .5), np.array((x - t.c) / cell - .5))
    rng, out = np.random.default_rng(0), []
    for i, p in enumerate(truth["panels"]):
        q = np.array(p["polygon"], float)
        a, b = (q[0] + q[1]) / 2, (q[2] + q[3]) / 2
        length = np.hypot(*(b - a))
        u = (b - a) / length
        kn = [(date.fromisoformat(k[0]).toordinal(), k[1]) for k in p["knots"]]
        use = [k for k, m in enumerate(middle) if kn[0][0] <= m <= kn[-1][0]]
        face = [np.interp(middle[k], *zip(*kn)) * length for k in use]
        behind = np.array([[a + u * np.clip(f - s, 0, length) for s in (0, 100, 200)] for f in face])

        def band(shift):
            xy = behind + shift
            return np.mean([mb.sample(loss[k:k + 1], *grid(xy[j, :, 0], xy[j, :, 1]))[0].mean() for j, k in enumerate(use)])
        here = band(0)
        turn = rng.uniform(0, 2 * np.pi, 400)
        away = [band(np.array([np.cos(w), np.sin(w)]) * d) for w, d in zip(turn, rng.uniform(1500, 6000, 400))]
        along = np.array([a + u * s for s in np.arange(0, length, 100)])
        level = mb.sample(usual[None], *grid(along[:, 0], along[:, 1]))[0].mean()
        rank = [k for k, o in enumerate(owned) if o == i]
        out.append(dict(panel=p["id"], mine=p["mine"], width_m=round(p["width_m"]), pairs=len(use),
                        metres_mined=round(face[-1] - face[0]), usual_coherence=round(float(level), 2),
                        loss_at_face=round(float(here), 3), places_nearby_with_more=round(float(np.mean(np.array(away) >= here)), 3),
                        listed=any(f["r"] >= bc.LEAST_R and f["metres"] >= bc.LEAST_METRES for f in (every[k] for k in rank)),
                        weaker_finds=[(every[k]["r"], every[k]["metres"]) for k in rank]))
        print(out[-1])
    json.dump(out, open(os.path.join(bc.run.HERE, "out", "blind_coal_after.json"), "w"), indent=1)
    print("next strongest finds:")
    for f, o in list(zip(every, owned))[:9]:
        print("  ", bc.show(f), ps[o][0] if o >= 0 else "-")


main()
