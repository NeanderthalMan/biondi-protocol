import numpy as np
import pytest

from biondi import pair


def speckle(rng, n, m, band=0.82):
    s = rng.normal(size=(n, m)) + 1j * rng.normal(size=(n, m))
    s *= (np.abs(np.fft.fftfreq(n)) < band / 2)[:, None] & (np.abs(np.fft.fftfreq(m)) < band / 2)
    x = np.fft.ifft2(s)
    return x / x.std()


def scans(gamma, d=(7.3, -2.4), phase=1.0, seed=0):
    rng = np.random.default_rng(seed)
    a, noise = speckle(rng, 2048, 256), speckle(rng, 2048, 256)
    same = gamma * a * np.exp(-1j * phase) + np.sqrt(1 - gamma ** 2) * noise
    return a, pair.shifted(same, -d[0], -d[1])                       # b shows the ground d pixels later


def test_offset_and_sign():
    a, b = scans(0.9)
    az, rg, c = pair.offset(a, b)
    assert abs(az - 7.3) < 1.5 and abs(rg + 2.4) < 0.2 and c > 0.5


@pytest.mark.parametrize("gamma", [0.0, 0.4, 0.8])
def test_coherence_and_phase(gamma):
    a, b = scans(gamma)
    centres = np.arange(-0.35, 0.36, 0.1)
    x, p, q = pair.interferogram(a, pair.shifted(b, 7.3, -2.4), centres, 0.1, (10, 16))
    g = pair.coherence(x.sum(axis=0), p.sum(axis=0), q.sum(axis=0))
    assert abs(np.sqrt(max(0, np.mean(g ** 2) - 1 / 700)) - gamma) < 0.05
    if gamma:
        assert abs(np.angle(x.sum()) - 1.0) < 0.02


def test_stretch():
    n, e = 2048, 5e-4
    f = np.array([-0.3, 0.0, 0.21])                                  # tones: on a stretched grid they stay tones
    m = np.arange(n)[:, None]
    x = np.exp(2j * np.pi * np.round(f * n) / n * m)
    y = pair.shifted(x, 1.5, 0, e)
    assert np.abs(y - np.exp(2j * np.pi * np.round(f * n) / n * (m + 1.5 + e * (m - n / 2)))).max() < 1e-3


def test_bend_undoes_a_focus_difference():
    a, _ = scans(1.0)
    b = pair.shifted(a, 0, 0, bend=-8.0)
    centres = np.arange(-0.35, 0.36, 0.1)
    for bend, lo, hi in ((0.0, 0.0, 0.8), (8.0, 0.99, 1.01)):
        x, p, q = pair.interferogram(a, pair.shifted(b, 0, 0, bend=bend), centres, 0.1, (10, 16))
        assert lo < pair.coherence(x.sum(axis=0), p.sum(axis=0), q.sum(axis=0)).mean() < hi


def test_line_by_line_shift():
    a, _ = scans(1.0)
    d = np.linspace(-1, 1, a.shape[1])
    b = pair.shifted(a, -d, 0)
    assert np.abs(pair.shifted(b, d, 0) - a).max() < 1e-3 * np.abs(a).max()
