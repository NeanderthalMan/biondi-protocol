import sys
import numpy as np
sys.path.insert(0, "experiments")
import sweep
from biondi.scan import displacement


def test_fast_tracker_agrees_with_the_library_one():
    rng = np.random.default_rng(1)
    n = 6
    f = (np.abs(np.fft.fftfreq(32)) < .35)[:, None] * (np.abs(np.fft.fftfreq(24)) < .35)
    a = np.fft.fft2(rng.normal(size=(n, 32, 24)) + 1j * rng.normal(size=(n, 32, 24))) * f
    d = rng.uniform(-.8, .8, (n, 2))
    b = a * np.exp(-2j * np.pi * (d[:, :1, None] * np.fft.fftfreq(32)[None, :, None] + d[:, 1:, None] * np.fft.fftfreq(24)[None, None]))
    a, b = np.fft.ifft2(a).astype(np.complex64), np.fft.ifft2(b).astype(np.complex64)
    for bright in (False, True):
        ours = sweep.displacement(a, b, bright)
        assert np.abs(ours - displacement(a, b, bright)).max() < 2e-4
        assert np.abs(ours - d).max() < 2e-3
