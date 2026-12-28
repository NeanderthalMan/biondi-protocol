import sys

import numpy as np

sys.path.insert(0, "experiments")
import collapse_sealed as c  # noqa: E402


def event(**k):
    return dict(id="a", group="g", lat=1., lon=2., position_error_m=50, date_error_days=1, size_m=40, date="2020-01-01") | k


def test_one_event_a_group_largest_first():
    got = c.eligible([event(), event(id="b", size_m=90), event(id="c", group="h", position_error_m=900), event(id="d", group="i", size_m=None)])
    assert [e["id"] for e in got] == ["b"]


def field(sink, seed, n=300):
    from scipy.ndimage import gaussian_filter
    rng = np.random.default_rng(seed)
    s = gaussian_filter(rng.normal(size=(n, n)), 2)
    s = s / s.std() * 3
    s[n // 2 - 3:n // 2 + 4, n // 2 - 3:n // 2 + 4] += sink
    return s, np.full((n, n), .8), 20.


def test_sinking_counts_and_rising_does_not():
    down = c.judge(event(), [field(20, 1), field(20, 2)])
    up = c.judge(event(), [field(-20, 1), field(-20, 2)])
    one = c.judge(event(), [field(20, 1), field(-20, 2)])
    assert down["p"] < .002 and up["p"] > .5 and one["p"] > .5


def test_poor_ground_is_not_measured():
    s, coh, px = field(20, 1)
    assert not c.judge(event(), [(s, coh * .3, px)])["measured"]


def test_verdict_pays_for_the_number_of_sites():
    assert abs(c.verdict([.01, .5, .9]) - (1 - .99 ** 3)) < 1e-12
    assert c.verdict([]) is None
