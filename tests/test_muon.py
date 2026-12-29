import json
import sys
from pathlib import Path

import numpy as np
import pytest

from biondi import muon

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
import muon_blind  # noqa: E402


def search(sim):
    return muon.find_voids(sim["u"], sim["v"], sim["value"], sim["rel_err"], sim["quantity"], sim["overburden"])


CHAMBER = {"kind": "chamber", "azimuth": 30, "length": 7, "width": 6, "height": 4, "centre": [6.0, -5.0, 14.0]}
TUNNEL = {"kind": "tunnel", "azimuth": 70, "length": 60, "width": 2.5, "height": 2.5, "centre": [-3.0, 6.0, 11.0]}


def test_flux_inverts():
    zen = np.array([0.0, 30, 55])
    f = muon.flux(zen, 27.5 * 217 / np.cos(np.deg2rad(zen)))
    height, slope = muon.flux_to_height(f, zen)
    assert np.allclose(height, 27.5, atol=0.05)
    assert (slope < -1).all()


def test_union_counts_overlap_once():
    d = muon.directions(np.array([0.0]), np.array([0.0]))
    box = {"azimuth": 0, "length": 4, "width": 4, "height": 4, "centre": [0, 0, 10]}
    higher = dict(box, centre=[0, 0, 12])
    parts = [muon.box_interval(d, b) for b in (box, higher)]
    assert np.allclose(muon.union_length(parts, np.array([27.0])), 6)


@pytest.mark.parametrize("quantity", ["flux_per_m2_s_sr", "rock_height_m"])
@pytest.mark.parametrize("void", [CHAMBER, TUNNEL])
def test_planted_void_is_found(quantity, void):
    hits = false = 0
    for seed in range(3):
        h, f, _ = muon.score(search(s := muon.simulate(seed, quantity=quantity, voids=[void])), s)
        hits, false = hits + h, false + f
    assert hits >= 2
    assert false <= 1


def test_no_void_usually_gives_none():
    assert sum(bool(search(muon.simulate(s, void_count=0))) for s in range(20, 30)) <= 1


def packet(folder):
    """A made-up packet with four simulated maps."""
    maps = {}
    for i, name in enumerate("ABCD"):
        q = "rock_height_m" if name == "C" else "flux_per_m2_s_sr"
        sim = muon.simulate(40 + i, quantity=q, voids=[CHAMBER])
        muon.write_map(folder / f"map_{name}.csv", sim)
        maps[name] = {"file": f"map_{name}.csv", "quantity": q, "nominal_overburden_m": 27.5}
    (folder / "maps.json").write_text(json.dumps({"maps": maps}))
    return sim


def test_file_round_trip(tmp_path):
    sim = packet(tmp_path)
    back = muon.read_map(tmp_path / "map_D.csv")
    for got, key in zip(back, ("u", "v", "value", "rel_err")):
        assert np.allclose(got, sim[key], rtol=1e-5)
    # Blank cells and shuffled rows change nothing that matters.
    lines = (tmp_path / "map_D.csv").read_text().splitlines()
    (tmp_path / "x.csv").write_text("\n".join([lines[0]] + lines[:0:-1] + ["75,75,,"]))
    a = muon.find_voids(*back, sim["quantity"], 27.5)
    b = muon.find_voids(*muon.read_map(tmp_path / "x.csv"), sim["quantity"], 27.5)
    assert [(c["u"], c["v"]) for c in a] == [(c["u"], c["v"]) for c in b]


def test_find_runs_once(tmp_path):
    packet(tmp_path)
    out = tmp_path / "candidates.json"
    muon_blind.find(tmp_path, out)
    saved = json.loads(out.read_text())
    assert set(saved) == {"A", "B", "C", "D", "details"}
    assert all(len(saved[k]) <= 5 and all(len(c) == 2 for c in saved[k]) for k in "ABCD")
    with pytest.raises(SystemExit):
        muon_blind.find(tmp_path, out)
