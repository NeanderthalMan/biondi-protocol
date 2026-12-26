import numpy as np

from experiments import whole as w


def scene(seed=0):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(860, 2 * w.HALF_AZ)) + 1j * rng.normal(size=(860, 2 * w.HALF_AZ))
    return np.fft.ifft(np.fft.fft(x, axis=1) * (abs(w.FREQ) < 43000), axis=1).astype(np.complex64)


def test_planted_motion_has_its_rate_and_size():
    v = w.verdict(w.ghosts(w.rock(scene(), w.CENTRES, 2e-3, 5.)))
    assert v["rate_hz"] == 5 and abs(v["size_mm"] - 2) < .3 and v["p"] < .002


def test_still_neighbours_are_not_motion():
    x = scene(1)
    for r, c in w.CENTRES:                       # a bright point with a still companion on one side
        x[r, c] += 300
        x[r, c + 100] += 150
    pm, am = w.ghost_score(w.ghosts(x))
    i = np.abs(w.RATES - 100 / (w.SEC_PER_HZ * w.o.PRF)).argmin()
    assert am.mean(axis=0)[i - 1:i + 2].max() > 3
    assert .5 < pm.mean(axis=0)[i] / am.mean(axis=0)[i] < 2
