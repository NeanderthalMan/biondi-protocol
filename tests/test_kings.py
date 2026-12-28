import numpy as np
from scipy import fft

from experiments import kings as k


def test_fine_shift_recovers_a_known_shift():
    rng = np.random.default_rng(0)
    a = (rng.normal(size=(4, 24, 32)) + 1j * rng.normal(size=(4, 24, 32))).astype(np.complex64)
    d = np.array([[.3, -.2], [-.004, .01], [1.25, 0], [0, -2.6]])
    ky, kx = 2j * np.pi * fft.fftfreq(24), 2j * np.pi * fft.fftfreq(32)
    b = fft.ifft2(fft.fft2(a) * np.exp(-d[:, 0, None] * ky)[:, :, None] * np.exp(-d[:, 1, None] * kx)[:, None, :])
    assert np.allclose(k.fine_shift(a, b), d, atol=1e-4)


def test_stations_are_33_per_site_plus_the_ring():
    assert len(k.sites(his=True)) == 3 and len(k.stations(his=True)) == 131
    places = [v for n, v in k.sites().items() if n not in k.KNOWN]
    assert len(places) == 38
    assert all(np.hypot(e - a, n - b) >= k.CLEAR for e, n in places for a, b in k.KNOWN.values())


def test_a_planted_oscillation_ranks_first():
    rng = np.random.default_rng(1)
    n = 33 + 32
    kz = np.linspace(-.2, .2, 192)[:, None] * np.ones((1, n))
    shift = rng.normal(size=(192, n, 2)) * 1e-3
    wave = np.exp(1j * kz[:, 0] * k.LABEL / .48) * 2e-3
    shift[:, 0, 0] += wave.real
    shift[:, 0, 1] += wave.imag
    d = {"spacing": np.ones(2)}
    for p in k.PAIRS:
        d.update({p + "_shift": shift, p + "_along": kz, p + "_elevation": kz})
    b = k.Bank(d, "adjacent")
    assert k.rank(b.match("along", .48, "ordinary", np.arange(33), k.LABEL))["beaten"] == 32
