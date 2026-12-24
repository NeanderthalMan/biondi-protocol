import json

import numpy as np
import pytest

from biondi import scan
from biondi.capella import Scene


def scene(tmp_path, version):
    """A made-up 32 s pass: straight orbit with a sag, 600 MHz pulse of which 500 is kept."""
    srp = np.array([6378137.0, 0.0, 0.0])
    look = np.array([-1.0, 1.0, 0.0]) / 2 ** 0.5                       # 45 degrees, away from the radar
    along, normal = np.array([0.0, 0.0, 1.0]), np.array([1.0, 1.0, 0.0]) / 2 ** 0.5
    p0 = srp - 8e5 * look
    poly = {k: {"coefficients": [p0[i] - 16 * 7300 * along[i] - 256 * 4.0 * normal[i],
                                 7300 * along[i] + 32 * 4.0 * normal[i], -4.0 * normal[i]]} for i, k in enumerate("xyz")}
    geometry = dict(type="pfa", scene_reference_point_row_col=[0, 0], scene_reference_point_ecef=list(srp),
                    row_sample_spacing=0.3, col_sample_spacing=0.047, row_direction=list(look),
                    col_direction=list(along), slant_plane_normal=list(normal), center_of_aperture={"time": 16.0},
                    polar_angle_polynomial={"coefficients": [0.146, -0.146 / 16]},
                    spatial_frequency_scale_factor_polynomial={"coefficients": [1.0, 0.0, 0.03]},
                    antenna_reference_point_polynomial=poly)
    meta = dict(software_version=version, collect=dict(
        image=dict(image_geometry=geometry, processed_range_bandwidth=5e8),
        radar=dict(center_frequency=9.6e9, time_varying_parameters=[{"pulse_bandwidth": 6e8}])))
    (tmp_path / "x_extended.json").write_text(json.dumps(meta))
    return Scene(tmp_path)


def test_defocus_only_in_the_affected_versions(tmp_path):
    f = np.linspace(-0.4, 0.4, 201)
    for version, affected in (("2.61.0", True), ("3.8.0", True), ("3.10.0", False), ("3.27.0", False)):
        assert np.any(scene(tmp_path, version).range_defocus(f)) == affected


@pytest.mark.parametrize("r", [-1500, 1500])
def test_point_height_with_and_without_the_correction(tmp_path, r):
    s = scene(tmp_path, "2.61.0")
    n, height, z = 4096, 30.0, np.arange(-200.0, 201.0, 4.0)
    f = np.fft.fftfreq(n)
    on = np.abs(f) < 0.41
    h, e = np.zeros(n), np.zeros(n)
    h[on], e[on] = s.height_phase(f[on]), s.range_defocus(f[on])
    line = np.fft.ifft(on * np.exp(1j * (height * h + r * e - 2 * np.pi * f * (n // 2))))
    fixed = scan.point_height(line, n // 2, s.height_phase, z, error=r * e)
    assert abs(fixed[0] - height) < 1 and fixed[1] == n // 2 and fixed[2] > 3
    raw = scan.point_height(line, n // 2, s.height_phase, z)
    assert raw is None or abs(raw[0] - height) > 20
