import numpy as np

from biondi import seyfzadeh as s
from biondi import subaperture


def _noise(shape, rng):
    spec = np.fft.fftshift(np.fft.fft(rng.normal(size=shape) + 1j * rng.normal(size=shape), axis=1), axes=1)
    spec[:, :100] = 0
    spec[:, -100:] = 0
    return np.fft.ifft(np.fft.ifftshift(spec, axes=1), axis=1)


def test_looks_match_direct_filtering():
    x = _noise((8, 1024), np.random.default_rng(0))
    spec = np.fft.fftshift(np.fft.fft(x, axis=1), axes=1)
    got = list(s.looks(x, (100, 924), n_looks=7, cols=slice(300, 400)))
    starts = np.linspace(100, 924 - 412 - round(s.OFFSET * 824), 7).round().astype(int)
    for (ref, off, _), a in zip(got, starts):
        assert np.allclose(ref, subaperture.sublook(spec, a, 412)[:, 300:400])
        assert np.allclose(off, subaperture.sublook(spec, a + round(s.OFFSET * 824), 412)[:, 300:400])


def test_displacement_recovers_known_shift():
    rng = np.random.default_rng(1)
    n = 128
    f = np.fft.fftfreq(n)
    spec = np.fft.fft2(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    spec *= (np.abs(f)[:, None] < 0.35) & (np.abs(f)[None] < 0.35)
    moved = np.fft.ifft2(spec * np.exp(-2j * np.pi * (0.23 * f[:, None] - 0.41 * f[None])))
    cut = lambda im: np.stack([im[a:a + 32, b:b + 32] for a, b in ((10, 10), (50, 70), (90, 20))])
    d = s.displacement(cut(np.fft.ifft2(spec)), cut(moved))
    assert np.abs(d - [0.23, -0.41]).max() < 0.05


def test_planted_depth_is_recovered():
    k_z = np.linspace(0, 30, s.K) / 20
    z = np.arange(1, 41, 0.5)
    rng = np.random.default_rng(2)
    q = np.stack([np.cos(k_z * 22 + 0.3), 0.5 * np.sin(k_z * 22 + 0.3)], axis=1)[None]
    r2, share = s.depth_scores(q + 0.05 * rng.normal(size=q.shape), k_z, z)
    assert abs(z[np.nanargmax(r2[0])] - 22) <= 1 and np.nanmax(r2) > 0.9 and share[0] > 0.9


def test_white_trajectories_average_zero_without_selection():
    q = np.random.default_rng(3).normal(size=(4000, s.W, 2))
    r2, _ = s.depth_scores(q, np.linspace(0, 15, s.W), np.array([1.0]), select=False)
    assert abs(r2.mean()) < 0.01
