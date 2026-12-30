import numpy as np
import pytest

from biondi import waves


def test_plane_waves_have_the_exact_size_at_the_surface(tmp_path):
    for kind, key, speed in (("P", "vz", waves.VP), ("S", "vx", waves.VS)):
        r = waves.simulate(tmp_path, kind, size=(56, 56, 140), time=.25)
        f = np.array([20., 40., 60.])
        u = np.abs(waves.spectrum(r, key, f))[:, 28, 28] * 2 * np.pi * f * waves.RHO * speed
        assert u == pytest.approx(1, abs=.04)


def test_surface_force_matches_lamb(tmp_path):
    r = waves.simulate(tmp_path, "point", size=(120, 100, 70), time=.14, source=(45., 50.), sponge=20)
    u = np.abs(waves.spectrum(r, "vz", [60., 80.]))
    for d in (10, 20, 30):
        for n, f in enumerate((60., 80.)):
            assert u[n, 45 + d, 50] == pytest.approx(waves.lamb(d, f), rel=.1)


def test_a_room_changes_the_surface_most_above_a_thin_roof(tmp_path):
    kw = dict(size=(70, 70, 60), at=(35., 35.), deep=35., sponge=15, time=.12)
    u = [np.abs(waves.spectrum(waves.simulate(tmp_path, "P", room, **kw), "vz", [40.]))[0] for room in (None, (12, 12, 5, 4), (12, 12, 5, 20))]
    assert np.ptp(u[0]) < 1e-3 * u[0].max()
    assert u[1][35, 35] > 3 * u[0][35, 35] and abs(u[2][35, 35] / u[0][35, 35] - 1) < 1


def test_the_sides_do_not_send_the_rooms_waves_back(tmp_path):
    kw = dict(deep=35., time=.12, sponge=18)
    change = []
    for n in (76, 130):
        size, at = dict(size=(n, n, 65)), (n / 2, n / 2)
        a, b = (waves.simulate(tmp_path, "P", room, at=at, **size, **kw) for room in (None, (12, 12, 5, 10)))
        c = n // 2
        change.append((waves.spectrum(b, "vz", [60.]) - waves.spectrum(a, "vz", [60.]))[0, c - 12:c + 13, c - 12:c + 13])
    assert np.abs(change[0] - change[1]).max() < .1 * np.abs(change[1]).max()
