import numpy as np

from experiments import osiris as o


def test_peak_recovers_a_small_shift():
    rng = np.random.default_rng(0)
    f = (rng.normal(size=(3, 128, 128)) + 1j * rng.normal(size=(3, 128, 128))).astype(np.complex64)
    d = np.array([[.004, -.01], [0, .02], [-.008, .003]])
    ramp = np.exp(-o.RAMP * d[:, 0, None])[:, :, None] * np.exp(-o.RAMP * d[:, 1, None])[:, None, :]
    assert np.allclose(o.peak(f * ramp * f.conj(), o.WIDE), d, atol=2e-4)


def test_planted_shift_lights_its_own_depth():
    y = np.random.default_rng(1).normal(size=(o.LOOKS, o.NPOS + 2 * o.NFLANK, 2)) * 1e-3
    m = o.tomogram(o.plant(y, 60, r2=.2))
    assert abs(o.peak_depth(m, 60) - o.PEAK_Z) < 2
    assert o.box(m, 60) > 10 * o.box(m, 0)


def test_persistence_needs_ten_neighbours():
    m = np.zeros((30, 2))
    m[5:15, 0] = 1
    m[5:14, 1] = 1
    k = o.persist(m)
    assert k[:, 0].sum() == 10 and k[:, 1].sum() == 0
