import numpy as np
import pytest

from biondi import scan, seyfzadeh, tomo

N, LAM, T = 16384, 0.031, 32.0


def scene(rng, targets, clutter=0.0, rows=1, phase=None):
    """Azimuth lines of point targets at 0.8 band occupancy; `phase` is applied across the band."""
    f = np.fft.fftfreq(N)
    m = np.abs(f) < 0.4
    s = sum(a * np.exp(-2j * np.pi * f * x) for x, a in targets) * m
    if phase is not None:
        s = s * np.exp(1j * phase(f))
    s = np.tile(s, (rows, 1)).astype(complex)
    s += clutter * m * (rng.normal(size=s.shape) + 1j * rng.normal(size=s.shape))
    return np.fft.ifft(s, axis=1)


def patches(shift, n=128):
    rng = np.random.default_rng(1)
    f = np.fft.fftfreq(n)
    spec = np.fft.fft2(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    spec *= (np.abs(f)[:, None] < 0.35) & (np.abs(f)[None] < 0.35)
    moved = np.fft.ifft2(spec * np.exp(-2j * np.pi * (shift[0] * f[:, None] + shift[1] * f[None])))
    cut = lambda im: np.stack([im[a:a + 32, b:b + 32] for a, b in ((10, 10), (50, 70), (90, 20))])
    return cut(np.fft.ifft2(spec)), cut(moved)


@pytest.mark.parametrize("detected", [True, False])
def test_tracker_has_no_step(detected):
    a, b = patches((0.0004, -0.0007))
    d = scan.displacement(a, b, detected)
    assert np.abs(d - [0.0004, -0.0007]).max() < 1e-4
    a, b = patches((0.23, -0.41))
    assert np.abs(scan.displacement(a, b, detected) - [0.23, -0.41]).max() < 0.05
    assert np.all(seyfzadeh.displacement(*patches((0.0004, -0.0007))) == 0)     # the stepped one sees nothing


def test_5000_looks_run_and_are_distinct():
    rng = np.random.default_rng(0)
    chip = scene(rng, [(8000, 1.0)], clutter=0.3, rows=16)
    y, c = scan.shifts(chip, [(8, 8000)], n_looks=5000)
    assert y.shape == (1, 5000) and np.unique(c).size == 5000
    with pytest.raises(ValueError):
        scan.shifts(chip[:, :8192], [(8, 4000)], n_looks=5000)


def test_eq24_adjoint_equals_pseudo_inverse():
    y = np.random.default_rng(0).normal(size=(3, 64)) + 0j
    k_z = tomo.kz(np.linspace(-0.25, 0.25, 64))
    z = tomo.depth_axis(k_z)
    ref = np.abs(tomo.invert(y - y.mean(axis=1, keepdims=True), k_z, z)).T
    assert np.allclose(scan.eq24(y, k_z, z), ref, atol=1e-9)


@pytest.mark.parametrize("height", [-60, 0, 37])
def test_height_is_recovered(height):
    rng = np.random.default_rng(0)
    per_m = lambda f: 0.2 - 3.0 * np.asarray(f) ** 2
    points = [(8000 + x, 1) for x in rng.uniform(-150, 150, 12)]
    chip = scene(rng, points, clutter=0.02, rows=5, phase=lambda f: height * per_m(f))
    z = np.arange(-100, 101, 1.0)
    out = scan.heights(chip, [(2, 8000)], per_m, z, n_pairs=5000, window=(5, 512))[0]
    assert abs(z[out.argmax()] - height) <= 2 and out.max() > 0.7
    assert out.max() <= 1
    if height:
        null = scan.heights(chip, [(2, 8000)], per_m, z, n_pairs=200, window=(5, 512), shuffle=1)[0]
        assert null.max() < 0.75 * out.max()


@pytest.mark.parametrize("hz", [2.0, 20.0, 70.0])
def test_vibration_is_recovered_from_5000_independent_looks(hz):
    rng = np.random.default_rng(0)
    d = lambda f: 50e-6 * np.sin(2 * np.pi * hz * f / 0.8 * T)
    line = scene(rng, [(8000.3, 1.0)], clutter=0.05, phase=lambda f: 4 * np.pi / LAM * d(f) + 40 * (f / 0.4) ** 2)[0]
    series, ripple, _ = scan.motion(line, 8000, LAM)
    f, a = scan.amplitude_spectrum(series, T)
    i = a[10:].argmax() + 10
    assert abs(f[i] - hz) < 0.05 and abs(a[i] / 50e-6 - 1) < 0.1
    assert scan.amplitude_spectrum(ripple, T)[1][i] < 0.1 * a[i]


def test_pooling_in_phase_finds_what_power_misses():
    rng = np.random.default_rng(0)
    n, t = 100, np.arange(4000) / 4000
    noise = lambda: rng.normal(size=(n, t.size)) * np.linspace(1, 3, n)[:, None]
    ripple = scan.line_spectrum(noise())
    together = 0.03 * np.sin(2 * np.pi * 300 * t)
    apart = 0.03 * np.sin(2 * np.pi * 300 * t + rng.uniform(0, 2 * np.pi, (n, 1)))
    base = noise()
    for motion, seen in ((together, True), (apart, False)):
        d = scan.line_spectrum(base + motion)
        inphase, power = scan.pool_in_phase(d, ripple), scan.pool_power(d, ripple)
        assert (inphase[5:].argmax() + 5 == 300) == seen
        assert power[5:].argmax() + 5 != 300
    null = scan.pool_in_phase(scan.line_spectrum(base), ripple)[5:]
    assert abs(null.mean() - 1) < 0.15 and abs((null > 3).mean() - np.exp(-3)) < 0.02
