"""The moving-band search finds a planted face and ignores losses that stay put or come all at once."""
import numpy as np

from biondi import moving_band as mb

CELL = 120.0


def scene(seed=0, pairs=28, shape=(90, 90)):
    return np.random.default_rng(seed).normal(0, 0.05, (pairs,) + shape).astype("float32")


def best(loss):
    score, track = mb.search(loss, CELL)
    c = mb.pick(score, track, CELL, count=1)
    if not c:
        return None, None
    f = mb.refine(loss, CELL, c[0])
    return (f, mb.follow(loss, CELL, f["line"], f["azimuth"])) if f["r"] > 0 else (f, None)


def planted():
    """A face going east along row 45, one cell a pair, from column 25 in pair 6 to column 44 in pair 25."""
    loss = scene()
    for i in range(20):
        loss[6 + i, 44:47, 24 + i:26 + i] += 0.35
    return loss


def test_a_moving_face_is_found_and_followed():
    f, w = best(planted())
    assert f["r"] > 0.42 and w["metres"] >= 1200
    assert abs((f["azimuth"] - 90 + 180) % 360 - 180) <= 15
    rows = np.array(w["path"])[:, 0]
    assert abs(rows - 45).max() < 3


def test_a_pit_and_a_wet_month_do_not_pass_the_rule():
    loss = scene(1)
    loss[:, 20:26, 20:26] += 0.3            # low the whole time
    loss[10:13, 50:70, 40:80] += 0.3        # a wide field, all at once
    f, w = best(loss)
    assert f is None or w is None or f["r"] < 0.42 or w["metres"] < 500


def test_time_order_matters():
    loss = planted()[np.random.default_rng(3).permutation(28)]
    f, w = best(loss)
    assert f is None or w is None or f["r"] < 0.42 or w["metres"] < 500


def test_losses_are_measured_against_the_cells_own_level():
    stack = np.full((10, 60, 60), 0.6, "float32")
    stack[4, 30:33, 30:33] = 0.2
    loss, land, usual = mb.losses(stack)
    assert abs(loss[4, 10, 10] - 0.4) < 1e-5 and abs(loss[3]).max() < 1e-5 and land.all()
