"""After test 25: the loss at each known face, found or missed, month by month. Post hoc; needs the opened lists.

    PYTHONPATH=.:experiments python experiments/blind_coal2_after.py
"""
import json
import os
from datetime import date

import numpy as np

import blind_coal
from biondi import moving_band as mb

HERE = blind_coal.run.HERE


def panel_row(p, loss, usual, level, days, t, cell, rng):
    middle = [date.fromisoformat(d).toordinal() + 6 for d in days]
    grid = lambda xy: ((t.f - xy[..., 1]) / cell - .5, (xy[..., 0] - t.c) / cell - .5)
    q = np.array(p["polygon"], float)
    a, b = (q[0] + q[1]) / 2, (q[2] + q[3]) / 2
    length = np.hypot(*(b - a))
    u = (b - a) / length
    kn = [(date.fromisoformat(k[0]).toordinal(), k[1]) for k in p["knots"]]
    use = [k for k, m in enumerate(middle) if kn[0][0] <= m <= kn[-1][0]]
    face = [np.interp(middle[k], *zip(*kn)) * length for k in use]
    behind = np.array([[a + u * np.clip(f - s, 0, length) for s in (0, 100, 200)] for f in face])
    at = lambda stack, shift: np.array([mb.sample(stack[k:k + 1], *grid(behind[j] + shift))[0].mean() for j, k in enumerate(use)])
    here = at(loss, 0)
    away = [at(loss, np.array([np.cos(w), np.sin(w)]) * d).mean()
            for w, d in zip(rng.uniform(0, 2 * np.pi, 400), rng.uniform(1500, 6000, 400))]
    along = a + u * np.arange(0, length, 100)[:, None]
    return dict(panel=p["id"], mine=p["mine"], pairs=len(use), metres_in_window=round(face[-1] - face[0]),
                usual_coherence=round(float(mb.sample(usual[None], *grid(along))[0].mean()), 2),
                loss_at_face=round(float(here.mean()), 3), places_nearby_with_more=round(float(np.mean(np.array(away) >= here.mean())), 3),
                scene_coherence={days[k]: round(float(level[k]), 2) for k in use})


def main():
    out = []
    for n in (1, 2):
        truth = json.load(open(os.path.join(HERE, "..", "data", "longwall", "sealed_truth", f"truth_{n}.json")))
        stack, ref, days = blind_coal.series([f"sealed_{n}"])
        t = ref[0]
        loss, land, usual = mb.losses(stack)
        level = np.nanmedian(stack[:, ::5, ::5], axis=(1, 2))
        for p in truth["panels"]:
            out.append(panel_row(p, loss, usual, level, days, t, t.a * mb.CELL, np.random.default_rng(0)))
            print(out[-1])
    json.dump(out, open(os.path.join(HERE, "out", "blind_coal2_after.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
