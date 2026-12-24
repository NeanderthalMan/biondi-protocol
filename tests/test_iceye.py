import numpy as np

from biondi import iceye


def test_chip_centres_a_wrapped_band():
    rng = np.random.default_rng(0)
    n = 1024
    spec = np.zeros((8, n), complex)
    on = np.arange(700, 700 + 840) % n                       # occupied band, wrapping past the edge
    spec[:, on] = rng.normal(size=(8, 840)) + 1j * rng.normal(size=(8, 840))
    s = np.fft.ifft(spec, axis=1)
    s *= 1 / np.abs(s).max()
    raw = np.stack([1e4 * np.abs(s) ** 0.25, np.angle(s) / (2 * np.pi) % 1 * 65536], axis=-1)
    scene = iceye.Scene.__new__(iceye.Scene)
    scene.bandwidth, scene.prf = 840, 1024
    scene.raw = lambda *a: np.round(raw).astype(int) % 65536
    p = (np.abs(np.fft.fftshift(np.fft.fft(scene.chip(0, 8, 0, n), axis=1), axes=1)) ** 2).mean(axis=0)
    inside = np.abs(np.arange(n) - n // 2) < 415
    assert p[inside].min() > 5 * p[~inside][:80].max()
