import numpy as np

from biondi import local_sag as ls


def pairs(mm_per_pair, n=10, seed=0, noise=.4):
    """A 40 m patch at the middle of a 20 m grid moving mm_per_pair against its surroundings, with a scene-wide ramp."""
    rng = np.random.default_rng(seed)
    y, x = np.mgrid[-60:61, -60:61] * 20.0
    for k in range(n):
        true = np.where(np.hypot(x, y) <= 40, mm_per_pair / ls.MM_PER_RADIAN, 0) + x / 900 + k
        yield np.angle(np.exp(1j * (true + rng.normal(0, noise, x.shape)))), np.full(x.shape, .7)


def total(mm):
    return sum(ls.pair_maps(p, c, 20.0)[0] for p, c in pairs(mm))


def test_total_motion_is_recovered():
    s = total(3.0)
    assert abs(s[60, 60] - 30) < 6
    far = s[15:45, 15:45]
    assert abs(far).max() < 12


def test_still_ground_ranks_like_the_rest():
    s = ls.strongest(np.abs(total(0.0)), 40, 20.0)
    assert ls.rank(s[60, 60], s[15:105, 15:105].ravel()) > .01
    s = ls.strongest(np.abs(total(3.0)), 40, 20.0)
    assert ls.rank(s[60, 60], s[15:45, 15:45].ravel()) < .01


def test_missing_ground_is_not_scored():
    p, c = next(pairs(0))
    p[:40] = np.nan
    assert np.isnan(ls.pair_maps(p, c, 20.0)[0][10, 60])
