import numpy as np

from experiments import basics


def test_one_scan_is_blind_when_everything_shakes_and_two_are_not():
    rng = np.random.default_rng(0)
    still = np.mean([basics.ghosts(0.0, 20, rng) for _ in range(5)], axis=0)
    shaken = np.mean([basics.ghosts(0.03, 20, rng) for _ in range(5)], axis=0)
    assert abs(shaken[0] - still[0]) < 0.004
    assert abs(shaken[1] - 0.03) < 0.003


def test_floor_falls_with_the_root_of_the_area():
    assert np.isclose(basics.noise_floor(400, 0.04, 10) * 2, basics.noise_floor(100, 0.04, 10))


def test_far_field_term_dominates_at_high_rate():
    near = basics.scattered(0.1, 4, 60, 2000) / 0.1
    assert basics.scattered(50, 4, 60, 2000) / 50 > 5 * near
