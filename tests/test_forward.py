import numpy as np
import pytest

from biondi import forward


def test_vdb_reference():
    # 80 VdB re 1 micro-inch/s is 0.01 in/s
    assert forward.vdb_to_velocity(80) == pytest.approx(0.254e-3, rel=1e-6)


def test_ambient_passes_through_anchors():
    assert forward.ambient_asd(1.0, "noisy") == pytest.approx(3.5e-8)
    assert forward.ambient_asd(10.0, "noisy") == pytest.approx(6.7e-9)
    assert forward.ambient_asd(5.0, "quiet") < forward.ambient_asd(5.0, "noisy")


def test_perturbation_falls_with_depth_and_is_capped():
    shallow = forward.perturbation(5.0, 5, 10, 2000)
    deep = forward.perturbation(5.0, 5, 100, 2000)
    assert deep == pytest.approx(shallow / 10)
    assert forward.perturbation(5.0, 5, 100, 2000, dim=3) == pytest.approx(deep / 20)
    assert forward.perturbation(1e4, 5, 5, 2000, cap=1.0) == pytest.approx(1.0)
    assert forward.perturbation(1e4, 5, 1, 2000, cap=1.0) == pytest.approx(1.0)


def test_phase_floor_matches_the_measured_one():
    # The 5,000-look phase test on Khufu had a floor near 0.4 mm. That is what
    # the formula gives for one point at about 28 dB, a normal bright scatterer.
    assert forward.phase_floor(28) == pytest.approx(4e-4, rel=0.15)
    assert forward.phase_floor(48) == pytest.approx(forward.phase_floor(28) / 10)
    assert forward.phase_floor(30, 100) == pytest.approx(forward.phase_floor(50))


def test_snr_needed_inverts_the_floor():
    assert forward.snr_needed(forward.phase_floor(37.0)) == pytest.approx(37.0)


def test_cases_are_ordered_and_passive_voids_sit_far_below_sources():
    cs = {c.rung + c.name[:5]: c for c in forward.cases()}
    for c in cs.values():
        assert c.low <= c.typical <= c.high
    rail = next(c for c in forward.cases() if "rail" in c.name)
    khufu = next(c for c in forward.cases() if "King" in c.name)
    assert rail.typical > 1e2 * khufu.high
    assert np.isfinite(khufu.low) and khufu.low > 0
