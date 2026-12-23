import numpy as np
import pytest

from biondi import sim, subaperture, tomo, tracking

RADAR = sim.Radar()


def test_unit_target_peaks_at_one_where_placed():
    slc = sim.simulate(RADAR, [sim.Target(40, 300)], shape=(64, 1024))
    peak = np.unravel_index(np.argmax(np.abs(slc)), slc.shape)
    assert peak == (40, 300)
    assert abs(slc[peak]) == pytest.approx(1.0, rel=1e-6)


def test_clutter_power():
    slc = sim.simulate(RADAR, [], shape=(64, 1024), clutter=2.0)
    assert np.mean(np.abs(slc) ** 2) == pytest.approx(4.0, rel=0.1)


@pytest.mark.parametrize("true", [(0.0, 0.0), (0.37, -1.42), (-2.25, 3.08)])
def test_tracking_recovers_known_shift(true):
    a = sim.simulate(RADAR, [sim.Target(32, 64)], shape=(64, 128))
    b = sim.simulate(RADAR, [sim.Target(32 + true[0], 64 + true[1])], shape=(64, 128))
    dr, da, c = tracking.shift_complex(a, b, upsample=100)
    assert dr == pytest.approx(true[0], abs=0.011)
    assert da == pytest.approx(true[1], abs=0.011)
    assert c > 0.9


def test_split_covers_band_with_half_width_windows():
    slc = sim.simulate(RADAR, [sim.Target(32, 512)], shape=(64, 1024))
    lo, hi = subaperture.occupied_band(slc)
    assert (hi - lo) / 1024 == pytest.approx(1 / RADAR.az_oversample, abs=0.02)
    m, s, c = subaperture.split(slc, n_sub=8, gap=2)
    assert m.shape == s.shape == (8, 64, 1024)
    assert np.all(np.diff(c) > 0) and -0.25 <= c[0] and c[-1] < 0.25
    # a stationary target sits at the same place in every sub-look
    for look in list(m) + list(s):
        assert np.unravel_index(np.argmax(np.abs(look)), look.shape) == (32, 512)


def test_sublook_azimuth_shift_follows_range_velocity():
    """Constant range acceleration: velocity is linear in time, so the azimuth
    shift between sub-looks is linear in sub-aperture centre."""
    acc = 2e-4                                                   # m / s^2
    tgt = sim.Target(32, 1024, motion=lambda t: 0.5 * acc * t ** 2)
    slc = sim.simulate(RADAR, [tgt], shape=(64, 2048))
    m, s, c = subaperture.split(slc, n_sub=8, gap=4)
    sl = (slice(16, 48), slice(1024 - 64, 1024 + 64))
    da = np.array([tracking.shift_complex(a[sl], b[sl])[1] for a, b in zip(m, s)])
    # predicted: shift = (2 v / wavelength) * (T / B) * fs pixels, v = acc * dt
    dt = RADAR.duration * 0.5 * 4 / (8 + 4 - 1)                  # master-slave time offset
    predicted = 2 * acc * dt / RADAR.wavelength * RADAR.duration / RADAR.doppler_bw * RADAR.az_fs
    assert np.allclose(da, predicted, atol=0.02), (da, predicted)


def test_inversion_recovers_a_planted_depth():
    centres = np.linspace(-0.25, 0.25, 32)
    k_z = tomo.kz(centres)
    z = tomo.depth_axis(k_z)
    y = tomo.steering(k_z, z)[:, 5][None, :]                     # one "scatterer" at bin 5
    h = np.abs(tomo.invert(y, k_z, z))[0]
    assert np.argmax(h) == 5 and h[5] == pytest.approx(1.0, abs=1e-6)
    assert np.delete(h, 5).max() < 1e-6


def test_depth_resolution_matches_paper_formula():
    centres = np.linspace(-0.25, 0.25, 33)
    z = tomo.depth_axis(tomo.kz(centres, aperture_m=42_000, wavelength=0.24, slant_range=650_000))
    # paper: delta = lambda R / (2 A)
    assert z[1] - z[0] == pytest.approx(0.24 * 650_000 / (2 * 42_000) * 32 / 33, rel=1e-6)
