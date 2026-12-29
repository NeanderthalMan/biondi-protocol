import sys

import numpy as np

sys.path.insert(0, "experiments")
import pushed_voids as p


def test_cavern_uplift_matches_the_volume_form_of_mogi():
    # dV = pi a^3 P / G and uz = (1 - nu) dV / (pi z^2) straight above
    v, z, q, g = 4e5, 1000, 5e6, 10e9
    dv = np.pi * (3 * v / (4 * np.pi)) * q / g
    assert np.isclose(p.cavern_uplift(v, z, q, shear=g), 0.75 * dv / (np.pi * z ** 2))


def test_fields_add_up_and_fade_with_distance():
    one = p.cavern_uplift(4e5, 1000, 5e6)
    assert np.isclose(p.field_uplift(1, 300, 4e5, 1000, 5e6), one)
    assert one < p.field_uplift(9, 300, 4e5, 1000, 5e6) < 9 * one


def test_known_timing_recovers_the_stated_floor():
    rng = np.random.default_rng(1)
    t = np.arange(300); s = np.sin(2 * np.pi * t / 30.0)
    fits = [np.dot(rng.normal(0, 2, 300), s) / np.dot(s, s) for _ in range(4000)]
    assert abs(3 * np.std(fits) / p.floor(2, 300) - 1) < 0.05
