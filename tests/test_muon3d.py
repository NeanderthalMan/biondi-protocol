import sys
from pathlib import Path

import numpy as np
import pytest

from biondi import muon, muon3d

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
import muon3d_compare as scenes  # noqa: E402

SHAFT = {"kind": "shaft", "azimuth": 20, "length": 2.4, "width": 2.2, "height": 14, "centre": [3.0, 3.0, 9.5]}
TUNNEL = {"kind": "tunnel", "azimuth": 70, "length": 50, "width": 2.4, "height": 2.4, "centre": [-3.0, -6.0, 11.0]}


def test_path_matches_exact_box():
    """The solid scaled by its height gives the same path as a real box."""
    u, v = np.array([10.0, 4.0, -20.0]), np.array([5.0, -2.0, 0.0])
    d = muon.directions(u, v)
    box = dict(TUNNEL, dip=8.0, centre=[2.0, 1.0, 11.0])
    a, b = muon.box_interval(d, box)
    p = [2 / 11, 1 / 11, 70, 8, *np.log(np.array([50, 2.4, 2.4]) / 11)]
    got = 11 * muon3d.solid_path((d / d[:, 2:])[:, None], p)
    assert (b > a).any()
    assert np.allclose(got, (b - a) * d[:, 2], atol=1e-6)


@pytest.mark.parametrize("quantity", ["flux_per_m2_s_sr", "rock_height_m"])
def test_shaft_is_one_object_and_tunnel_is_seen(quantity):
    sim = muon.simulate(3, quantity=quantity, voids=[SHAFT, TUNNEL])
    found = muon3d.find_voids(*scenes.fields(sim))
    hits, false, _ = muon.score(found, sim)
    assert hits == 2 and false == 0
    assert found[0]["kind"] == "shaft"
    assert sum(c["kind"] == "shaft" for c in found) == 1
    assert found[0]["height_m"]["range"][0] <= found[0]["height_m"]["range"][1]


@pytest.mark.parametrize("bin_deg", [1.0, 3.0])
def test_missing_rock_and_other_bins(bin_deg):
    shafts = false = 0
    for seed in range(2):
        sim = scenes.simulate(seed, "shaft_tunnels", overburden=40.0, quantity="missing_rock_m", bin_deg=bin_deg)
        _, f, which = muon.score(muon3d.find_voids(*scenes.fields(sim)), sim)
        shafts, false = shafts + (0 in which), false + f
    assert shafts >= 1 and false <= 1


def test_empty_maps_usually_give_none():
    maps = [scenes.simulate(s, "empty") for s in range(60, 64)]
    assert sum(bool(muon3d.find_voids(*scenes.fields(m))) for m in maps) <= 1


def test_unknown_quantity_is_refused():
    with pytest.raises(ValueError):
        muon3d.find_voids([0.0, 2.0], [0.0, 2.0], [1.0, 1.0], [0.1, 0.1], "counts", 20.0)
