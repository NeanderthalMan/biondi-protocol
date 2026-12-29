"""Test 19 again, planted motion only: what if all the ground moves, not just patches under the boxes?

    PYTHONPATH=.:experiments python experiments/whole_solid.py
"""
import concurrent.futures
import json
import pathlib

import numpy as np
from scipy import fft

from biondi.iceye import Scene
from experiments import whole as w


def solid(args):
    area, amp, rate = args
    x, c = w.cut_out(Scene(w.o.SCENE), w.places(Scene(w.o.SCENE), area))
    turn = np.exp(-4j * np.pi / w.LAMBDA * amp * np.sin(2 * np.pi * rate * w.FREQ * w.SEC_PER_HZ + 1))
    v = w.verdict(w.ghosts(fft.ifft(fft.fft(x, axis=1) * turn, axis=1).astype(np.complex64), centres=c))
    return dict(area=area, planted_mm=amp * 1e3, planted_hz=rate, **v)


if __name__ == "__main__":
    areas = ("shaft", "khufu", "b", "c")
    with concurrent.futures.ProcessPoolExecutor(4) as ex:
        out = list(ex.map(solid, [(a, m, f) for a in areas for m in (.4e-3, 1e-3, 2e-3) for f in (3., 9.)]))
    for r in out:
        print({k: np.round(v, 4).tolist() if isinstance(v, (float, list)) else v for k, v in r.items()})
    pathlib.Path("experiments/out/whole_solid.json").write_text(json.dumps(out, indent=1) + "\n")
