import numpy as np

from experiments import osiris as o
from experiments import osiris_power as q


def test_tone_reads_the_size_of_a_shift_at_the_maps_depth():
    y = np.zeros((o.LOOKS, o.NPOS, 2))
    k = 2 * np.pi * (np.arange(o.LOOKS) - (o.LOOKS - 1) / 2) / o.ZHZ * o.PEAK_Z
    y[:, o.BOX_POS[0]:o.BOX_POS[1] + 1, 0] = 3e-3 * np.cos(k)[:, None]
    assert np.allclose(q.tone(y), [3e-3, 0], atol=2e-4)


def test_the_planted_rate_draws_at_the_published_depth():
    assert abs(q.RATE - 6.08) < .01
    assert abs(o.ZHZ * q.RATE * q.SEC_PER_HZ - o.PEAK_Z) < 1e-9


def test_soft_edge_is_one_inside_and_small_at_the_ends():
    w = q.soft(100)
    assert w[50] > .999 and w[0] < .05 and w[-1] < .05
