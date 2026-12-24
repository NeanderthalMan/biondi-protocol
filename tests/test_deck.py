import numpy as np

from biondi import deck

N, LAM, T = 4096, 0.031, 30.0


def scene(rng, motion=0.0, rows=80):
    """Bright points 10 m apart along rows in clutter; `motion` metres rms shared by all."""
    x = (rng.normal(size=(rows, N)) + 1j * rng.normal(size=(rows, N))) / np.sqrt(2)
    x[np.arange(rows), N // 2 + rng.integers(-200, 200, rows)] += 60 * np.exp(2j * np.pi * rng.random(rows))
    t = np.fft.fftfreq(N) * T / 0.82
    move = motion * np.sqrt(2) * np.sin(2 * np.pi * 1.3 * t)
    s = np.fft.fft(x, axis=1) * np.exp(4j * np.pi * move / LAM)
    s[:, np.abs(np.fft.fftfreq(N)) > 0.42] = 0
    return np.fft.ifft(s, axis=1)


def z(chip):
    pts = deck.pick(chip, np.ones(chip.shape, bool), 200, 10, 200, 80)
    d, r, noise = deck.spectra(chip, pts, LAM, T, (0.5, 4), (5, 10), (0.09, 0.91), n_looks=800)
    return deck.shared(d, r, noise, pts[:, 0], 40)


def test_still_scene_gives_unit_z():
    got = [z(scene(np.random.default_rng(k)))[0] for k in range(30)]
    assert abs(np.mean(got)) < 0.6 and 0.6 < np.std(got) < 1.5


def test_shared_motion_is_found_and_sized():
    got, ms = z(scene(np.random.default_rng(1), motion=2e-4))
    assert got > 6
    assert 0.7 < np.sqrt(ms) / 2e-4 < 1.3


def test_brightness_ripple_is_not_motion():
    chip = scene(np.random.default_rng(2))
    t = np.fft.fftfreq(N) * T / 0.82
    s = np.fft.fft(chip, axis=1) * (1 + 0.2 * np.sin(2 * np.pi * 1.3 * t))
    assert z(np.fft.ifft(s, axis=1))[0] < -3


def test_pick_takes_masked_peaks():
    chip = scene(np.random.default_rng(3))
    mask = np.zeros(chip.shape, bool)
    mask[:40] = True
    pts = deck.pick(chip, mask, 200, 10, 200, 30)
    assert pts[:, 0].max() < 40 and len(pts) == 30
