import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parents[1] / "experiments"))
import caverns
import ground_motion as gm


def field(bowl, seed=0):
    rng = np.random.default_rng(seed)
    xy = rng.uniform(-6, 6, (4000, 2))
    return xy, rng.normal(-0.5, 0.7, 4000) + bowl * np.exp(-(xy ** 2).sum(axis=1) / 2 / 1.2 ** 2)


def test_score_reads_a_bowl_and_ignores_a_regional_rate():
    assert abs(caverns.score_at(*field(0), [np.zeros(2)])) < 0.15
    xy, v = field(-10)
    assert -8.5 < caverns.score_at(xy, v, [np.zeros(2)]) < -4
    assert abs(caverns.score_at(xy, v - 5, [np.zeros(2)]) - caverns.score_at(xy, v, [np.zeros(2)])) < 1e-9


def test_too_few_points_gives_no_score():
    xy, v = field(-10)
    assert np.isnan(caverns.score_at(xy[:200], v[:200], [np.zeros(2)]))


def test_fisher_on_uniform_p_values():
    p = np.random.default_rng(1).uniform(size=(2000, 8))
    assert 0.03 < np.mean([caverns.fisher(q) < 0.05 for q in p]) < 0.07


def test_tile_decoder():
    import struct
    text = lambda f, s: bytes([f << 3 | 2, len(s)]) + s
    feat = text(2, bytes([0, 0])) + text(4, bytes([9, 20, 40]))                 # one point at 10, 20
    layer = text(1, b"V") + text(2, feat) + text(3, b"mean_velocity") + text(4, bytes([2 << 3 | 5]) + struct.pack("<f", -3.5)) + bytes([5 << 3, 0x80, 0x20])
    assert gm.decode(text(3, layer)) == [(10 / 4096, 20 / 4096, {"mean_velocity": -3.5})]
