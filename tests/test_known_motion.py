import numpy as np

from experiments import known_motion as k


class Still:
    """Speckle and bright points, 40 pixels per hertz. Speckle alone will not do: moved as one piece
    it is speckle again, with the same statistics, and no method can tell."""
    wavelength = .031

    def __init__(self, seed=0):
        rng = np.random.default_rng(seed)
        x = rng.normal(size=(120, k.N)) + 1j * rng.normal(size=(120, k.N))
        x += 12 * x * (rng.random(x.shape) < .01)
        self.x = np.fft.ifft(np.fft.fft(x, axis=1) * (abs(np.fft.fftfreq(k.N)) < .42), axis=1)

    def slow_time(self, f):
        return 40 * np.asarray(f)

    def slc(self):
        return np.empty((k.N, 120, 0))

    def chip(self, r0, r1, c0, c1):
        return self.x[r0:r1, c0:c1]


def deck(slope):
    cols = 2200 + 16 * np.arange(200)
    return np.stack([np.rint(60 + slope * (cols - cols.mean())).astype(int), cols], 1)


def test_deck_moving_as_one_piece_is_found_level_or_slanting(monkeypatch):
    monkeypatch.setattr(k, "RATES", np.arange(1.5, 2.75, 1 / 16))
    for slope in (0, .02):
        v = k.verdict(k.ghosts(Still(), deck(slope), (.8e-3, 2.125)), Still.wavelength)
        assert v["rate_hz"] == 2.125 and v["p"] < .005, (slope, v)


def test_still_ground_is_not_motion(monkeypatch):
    monkeypatch.setattr(k, "RATES", np.arange(1.5, 2.75, 1 / 16))
    assert k.verdict(k.ghosts(Still(1), deck(.01)), Still.wavelength)["p"] > .01
