import numpy as np
import pytest

from biondi import ghosts

N, WAVE = 4096, .031
T = 40 * np.fft.fftfreq(N)                                  # 40 pixels per hertz
RATES = np.arange(1, 4, 1 / 8)


def scene(seed=0):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(48, N)) + 1j * rng.normal(size=(48, N))
    x += 12 * x * (rng.random(x.shape) < .01)
    return np.fft.ifft(np.fft.fft(x, axis=1) * (abs(np.fft.fftfreq(N)) < .42), axis=1).astype(np.complex64)


def patches():
    r, c = np.arange(48)[:, None], np.arange(N)[None]
    return ((r // 12 % 2 == 0) & (c // 32 % 4 == 0)).astype(np.float32)


@pytest.mark.parametrize("where, way", [(patches(), "apart"), (None, "together")])
def test_motion_is_found_at_its_rate(where, way):
    d = ghosts.detect(ghosts.move(scene(), T, WAVE, 1e-3, 2.125, where=where), T, RATES, WAVE)
    assert d["found"] and d[way]["found"] and d[way]["rate_hz"] == 2.125


def test_direction_of_time_does_not_matter():
    d = ghosts.detect(ghosts.move(scene(), -T, WAVE, 1e-3, 2.125), -T, RATES, WAVE)
    assert d["together"]["found"]


def test_still_ground_is_not_motion():
    assert not any(ghosts.detect(scene(s), T, RATES, WAVE)["found"] for s in range(1, 6))


def test_a_still_neighbour_is_not_motion():
    x = scene(7)
    x[::3, 200:3800:200] += 60
    x[::3, 285:3885:200] += 40                               # where a 2.125 Hz ghost would fall
    assert not ghosts.detect(x, T, RATES, WAVE)["found"]


def test_a_still_row_of_posts_is_not_motion():
    x, k = scene(3), np.arange(100, N - 100, 85)              # 85 pixels is where a 2.125 Hz ghost falls
    for r in range(5, 48, 12):                              # gently curved rows, so the phase steps evenly
        x[r, k] += 60 * np.exp(1j * np.pi * np.arange(len(k)) ** 2 / 2)
    d = ghosts.detect(x, T, RATES, WAVE)
    assert d["apart"]["passes"] and not d["found"]


def test_motion_of_the_radar_is_not_motion_of_the_ground():
    here, far = (ghosts.move(scene(s), T, WAVE, 1e-3, 2.125) for s in (4, 5))
    assert ghosts.detect(here, T, RATES, WAVE)["found"]
    assert not ghosts.detect(here, T, RATES, WAVE, elsewhere=[far])["found"]
    assert ghosts.detect(here, T, RATES, WAVE, elsewhere=[scene(5)])["found"]
