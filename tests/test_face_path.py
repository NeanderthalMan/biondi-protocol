"""The path search finds a planted face, ignores pits and wet months, and needs the right order in time."""
import numpy as np

import blind_coal2 as b2
from biondi import face_path as fp

CELL = 120.0


def planted(seed=0):
    """A face going east along row 45, one cell a pair, from pair 6 to pair 25; two pairs to recover."""
    loss = np.random.default_rng(seed).normal(0, .05, (28, 90, 90)).astype("float32")
    for i in range(20):
        loss[6 + i, 44:47, 24 + i:26 + i] += .35
    return loss


def best(loss, heading=90):
    found = fp.search_heading(loss, np.ones(loss.shape[1:], bool), CELL, heading)
    return max(found, key=lambda f: f["total"], default=None)


def test_planted_face():
    f = best(planted())
    p = np.array(f["path"])
    assert f["heading"] == 90 and f["total"] > 25 and f["metres"] >= 1500
    assert abs(p[:, 1] - 45).max() < 2.5
    inside = (p[:, 0] >= 6) & (p[:, 0] <= 25)
    assert inside.mean() > .8 and np.abs(p[inside, 2] - (19 + p[inside, 0])).max() < 3.5


def test_order_in_time_matters():
    f = best(planted()[np.random.default_rng(3).permutation(28)])
    assert f is None or f["total"] < 14


def test_pit_and_wet_month():
    loss = np.random.default_rng(1).normal(0, .05, (28, 90, 90)).astype("float32")
    loss[::2, 20:26, 20:26] += .3
    loss[10:13, 50:70, 30:80] += .3
    f = best(loss)
    assert f is None or f["total"] < 14


def test_turned_grid_keeps_places():
    rows, cols = fp.turned((40, 60), CELL, 90)
    s, q = [n // 2 for n in rows.shape]
    assert abs(cols[s + 6, q] - cols[s, q] - 5) < 1e-6 and abs(rows[s + 6, q] - rows[s, q]) < 1e-6   # east is +column
    rows, cols = fp.turned((40, 60), CELL, 0)
    assert rows[20, 5] < rows[10, 5]                                                                 # north is -row


def test_repeats_and_rule():
    line = lambda y, n=10: [[100 * k, y] for k in range(n)]
    a, b, c = (dict(score=s, path=line(y), bare=v) for s, y, v in ((30, 0, 0), (20, 300, 0), (16, 5000, .9)))
    assert b2.separate([b, a, c]) == [a, c]
    assert b2.listed([a, c]) == [a]
