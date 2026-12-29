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


def look(x, t=T, **how):
    return ghosts.detect(x, t, RATES, WAVE, **how)


@pytest.mark.parametrize("where, way", [(patches(), "apart"), (None, "together")])
@pytest.mark.parametrize("amp", [1e-3, 3e-3])
def test_motion_is_found_at_its_rate(where, way, amp):
    d = look(ghosts.move(scene(), T, WAVE, amp, 2.125, where=where))
    assert d[way]["candidate"] and d[way]["rate_hz"] == 2.125


def test_direction_of_time_does_not_matter():
    assert look(ghosts.move(scene(), -T, WAVE, 1e-3, 2.125), -T)["together"]["candidate"]


def test_still_ground_is_not_motion():
    assert not any(look(scene(s))["candidate"] for s in range(1, 6))


def test_a_still_neighbour_is_not_motion():
    x = scene(7)
    x[::3, 200:3800:200] += 60
    x[::3, 285:3885:200] += 40                               # where a 2.125 Hz ghost would fall
    assert not look(x)["candidate"]


def test_a_second_scan_tells_posts_from_motion():
    def posts(seed):
        x, k = scene(seed), np.arange(100, N - 100, 85)      # 85 pixels is where a 2.125 Hz ghost falls
        for r in range(5, 48, 12):                          # gently curved rows, so the phase steps evenly
            x[r, k] += 60 * np.exp(1j * np.pi * np.arange(len(k)) ** 2 / 2)
        return x
    other, far = T * 1.18, [scene(8)]                       # a scan with 47 pixels per hertz
    one, two = look(posts(3), elsewhere=far), look(posts(4), other, elsewhere=far)
    assert one["apart"]["candidate"] and one["apart"]["spacing"] > .5          # one scan alone is fooled
    assert ghosts.confirmed(one, two, (1, 1), 1 / 32) is None
    one, two = (look(ghosts.move(scene(s), t, WAVE, 1e-3, 2.125), t, elsewhere=far) for s, t in ((3, T), (4, other)))
    assert ghosts.confirmed(one, two, (1, 1), 1 / 32) == 2.125
    for pixels in ((1.18, 1), (2.36, 1)):                   # the same distance on the ground, and twice it
        with pytest.raises(ValueError):
            ghosts.confirmed(one, two, pixels, 1 / 32)
    one["together"]["shared"] = one["apart"]["shared"] = None
    assert ghosts.confirmed(one, two, (1, 1), 1 / 32) is None


def test_motion_of_the_radar_is_not_motion_of_the_ground():
    here, far = (ghosts.move(scene(s), T, WAVE, 1e-3, 2.125) for s in (4, 5))
    assert look(here)["candidate"]
    assert not look(here, elsewhere=[far])["candidate"]
    assert look(here, elsewhere=[scene(5)])["together"]["shared"] is False


def test_bland_distant_ground_proves_nothing():
    rng = np.random.default_rng(1)
    bland = (rng.normal(size=(48, N)) + 1j * rng.normal(size=(48, N))).astype(np.complex64)
    assert look(ghosts.move(scene(4), T, WAVE, .2e-3, 2.125), elsewhere=[bland])["together"]["shared"] is None
