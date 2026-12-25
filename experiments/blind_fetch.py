"""Download the vertical-motion tiles of all Germany. Prints counts only.

    PYTHONPATH=. .venv/bin/python experiments/blind_fetch.py
"""
import math
import time

import ground_motion as gm

BOX = 47.25, 55.07, 5.85, 15.05                       # south, north, west, east


def tiles():
    n = 2 ** gm.Z
    y = [int((1 - math.asinh(math.tan(math.radians(a))) / math.pi) / 2 * n) for a in BOX[:2]]
    x = [int((a + 180) / 360 * n) for a in BOX[2:]]
    return [(i, j) for i in range(x[0], x[1] + 1) for j in range(y[1], y[0] + 1)]


if __name__ == "__main__":
    todo, t = tiles(), time.time()
    for i in range(0, len(todo), 600):
        gm.fetch("vertical", todo[i:i + 600])
        print(i + 600, "of", len(todo), round(time.time() - t), "s", flush=True)
