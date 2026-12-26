"""What does the shared ghost detector find, for different shapes of motion planted on real ground?

    PYTHONPATH=. python experiments/motion_shapes.py       # about 5 minutes on 5 cores

Ground: quiet land in the 35 s Capella scan of Cairo, pieces of 64 range by 2,048 azimuth pixels (16 by 86 m).
"""
import concurrent.futures
import json
import pathlib

import numpy as np
from scipy import fft

from biondi import ghosts
from biondi.capella import Scene
from experiments.known_motion import MAP, SCAN

ROWS, COLS, RATES = 60, 2048, np.arange(1, 8, 1 / 16)
SHAPES = ("patches", "patches, own phases", "band", "band, outline known", "everything", "everything, as a wave", "everything, rate drifts 2%")
BAND = np.repeat((np.abs(np.arange(ROWS) - ROWS / 2) < 7).astype(np.float32)[:, None], COLS, axis=1)
AMPS, TRY = (.2e-3, .4e-3, 1e-3), (2., 6.)


def plant(x, t, wave, shape, amp, rate, seed):
    r, c = np.arange(ROWS)[:, None], np.arange(COLS)[None]
    go = lambda **k: ghosts.move(x, t, wave, amp, rate, **k)
    if shape == "patches":                                  # 12 rows by 32 columns, every 128 columns
        return go(where=((r // 12 % 2 == 0) & (c // 32 % 4 == 0)).astype(np.float32))
    if shape == "patches, own phases":
        rng, y = np.random.default_rng(seed), x.copy()
        for i in range(0, ROWS, 24):
            for j in range(0, COLS, 128):
                y += go(where=((r // 12 == i // 12) & (c // 32 == j // 32)).astype(np.float32), phase=rng.uniform(0, 2 * np.pi)) - x
        return y
    if shape.startswith("band"):
        return go(where=BAND)
    if shape == "everything, as a wave":                    # one cycle along 1,024 columns, 43 m
        y = x.copy()
        for k in range(8):                                  # eight strips of 128 columns per cycle, each with its phase
            y += go(where=(c // 128 % 8 == k).astype(np.float32) * np.ones_like(r), phase=2 * np.pi * k / 8) - x
        return y
    return go(wander=.02 if "drifts" in shape else 0., seed=seed)


def job(a):
    place, shape, amp, rate, seed = a
    s = Scene(SCAN)
    x = s.chip(place[0], place[0] + ROWS, place[1], place[1] + COLS).astype(np.complex64)
    t = s.slow_time(np.clip(fft.fftfreq(COLS), -.45, .45))
    if amp:
        x = plant(x, t, s.wavelength, shape, amp, rate, seed)
    far = s.chip(place[0], place[0] + ROWS, (place[1] + 50000) % 100000, (place[1] + 50000) % 100000 + COLS).astype(np.complex64)
    d = ghosts.detect(x, t, RATES, s.wavelength, elsewhere=[far], moving=BAND if "known" in shape else None, group=(5, 2) if "known" in shape else (1, 8))
    right = {k: not amp or abs(d[k]["rate_hz"] - rate) < .1 for k in ("apart", "together")}
    return dict(shape=shape, mm=amp * 1e3, hz=rate, p=min(d["apart"]["p"], d["together"]["p"]), **{k: bool(d[k]["found"] and right[k]) for k in right})


def main():
    land = [tuple(p) for p in MAP["land"] if 4000 < p[1] < 100000]
    quiet, some = land, land[2::24]
    todo = [(p, how, 0., 0., 0) for how in ("", "band, outline known") for p in quiet] + [(p, s, a, f, i) for s in SHAPES for a in AMPS for f in TRY for i, p in enumerate(some)]
    with concurrent.futures.ProcessPoolExecutor(5) as ex:
        got = list(ex.map(job, todo, chunksize=4))
    out = {}
    for name, how in (("quiet", ""), ("quiet, outline known", "band, outline known")):
        still = [g for g in got if g["shape"] == how and not g["mm"]]
        out[name] = dict(pieces=len(still), found=sum(g["apart"] or g["together"] for g in still), below_005=sum(g["p"] < .025 for g in still))
        print(name, out[name])
    for s in SHAPES:
        out[s] = {}
        for a in AMPS:
            for f in TRY:
                q = [g for g in got if g["shape"] == s and g["mm"] == a * 1e3 and g["hz"] == f]
                out[s][f"{a * 1e3:g} mm, {f:g} Hz"] = dict(of=len(q), apart=sum(g["apart"] for g in q), together=sum(g["together"] for g in q), either=sum(g["apart"] or g["together"] for g in q))
        print(f"{s:28s}", {k: (v["apart"], v["together"], v["either"], v["of"]) for k, v in out[s].items()}, flush=True)
    pathlib.Path("experiments/out/motion_shapes.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
