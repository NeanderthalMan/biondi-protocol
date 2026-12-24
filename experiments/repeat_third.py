"""Does Khufu's near miss in repeat.py hold up on a third, independent scan?

    PYTHONPATH=. .venv/bin/python experiments/repeat_third.py

In repeat.py Khufu's east face, scored with our chain, came closest to repeating between
the two Capella scans (r = 0.09, p = 0.050). ICEYE's open archive has a 17.8 s dwell of
Giza, 2 June 2025. PLAN, committed before any score from that scan was computed:

Primary   one test. Our chain, Khufu, the same 96 positions, scores and smoothing. Statistic:
          mean of R_depth(ICEYE, September) and R_depth(ICEYE, October). Null: the same
          slides and mirrors, applied to the ICEYE grid for both terms at once. The
          September to October correlation is not reused. p < 0.05 counts as holding up.
Power     3 mm and 1 mm at 1 Hz planted on a checkerboard at the same Khufu positions in
          all three scans, random phases. If 3 mm fails, the primary says nothing.
Also      the same numbers for Seyfzadeh's score, Khafre and desert_b, reported and not tested.
Position  the metadata places Khufu about 11 m off along the track. OFFSET is the shift that
          makes the east face's outline fit the image best (bright inside, dark outside),
          fitted to brightness before scoring; desert_b borrows Khufu's.
Settings  as repeat.py, in pixels. ICEYE pixels are finer in range (0.10 m against 0.25 to
          0.30 m), so a 32-pixel patch covers 3 m of slant range here and 8 to 10 m there.

ICEYE sees Giza from the east, so the east face leans towards the radar and is laid over:
8 m up the slope is about 3.8 m of slant range, and ground in front of the pyramid shares
its pixels. Capella saw the same face from behind.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from repeat import ALONG, DATES, OUT, UP, analyse, moves, pixels, profile_corr, smooth

THIRD = "2025-06-02"
OFFSET = {"khufu": (-12, -176), "khafre": (36, -80), "desert_b": (-12, -176)}      # rows, columns


def place(area, date):
    return pixels(area, date).reshape(-1, 2) + (np.array(OFFSET[area]) if date == THIRD else 0)


def joint(third, first, second):
    stat = lambda t: (profile_corr(t, first) + profile_corr(t, second)) / 2
    obs, null = stat(third), np.array([stat(third[m]) for m in moves(third.shape[:2])])
    return dict(r=float(obs), each=[float(profile_corr(third, x)) for x in (first, second)], null_mean=float(null.mean()),
                null_95=float(np.percentile(null, 95)), p=float((1 + (null >= obs).sum()) / (1 + null.size)))


def main():
    stored = np.load(OUT / "repeat_profiles.npz")
    rng = np.random.default_rng(17)
    i, j = np.indices((UP.size, ALONG.size))
    block = ((i // 3 + j // 3) % 2 == 0).ravel()
    jobs, runs = [], {}

    def add(key, items):
        runs[key] = (len(jobs), len(items))
        jobs.extend(items)

    for a in ("khufu", "khafre", "desert_b"):
        add((a, THIRD), [(THIRD, x, None, None) for x in place(a, THIRD)])
    for mm in (1, 3):
        for d in (*DATES, THIRD):
            add((f"khufu, {mm} mm", d), [(d, x, None, (1.0, mm / 1000, rng.uniform(0, 6.28)) if b else None)
                                         for x, b in zip(place("khufu", d), block)])
    with ProcessPoolExecutor(8) as ex:
        res = list(ex.map(analyse, jobs, chunksize=4))
    prof = {k: np.array([r[0] for r in res[a:a + n]]) for k, (a, n) in runs.items()}
    out = {}
    for a in dict.fromkeys(k[0] for k in runs):
        out[a] = {}
        for m, name in enumerate(("seyfzadeh", "ours")):
            get = lambda d: smooth((prof[a, d] if (a, d) in prof else stored[f"{a}|{d}"])[:, m].reshape(UP.size, ALONG.size, -1).astype(float))
            out[a][name] = joint(get(THIRD), *(get(d) for d in DATES))
        out[a]["shift_rms_mm"] = float(1000 * np.median([r[1] for r in res[runs[a, THIRD][0]:][:96]]))
        print(a, json.dumps(out[a]), flush=True)
    (OUT / "repeat_third_results.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
