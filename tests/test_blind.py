import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
import blind  # noqa: E402


def test_dist():
    assert np.allclose(blind.dist((51.0, 10.0), [(52.0, 10.0), (51.0, 11.0)]), [[111.2, 70.06]], atol=0.05)


def test_scores_finds_a_planted_bowl(tmp_path):
    rng = np.random.default_rng(0)
    p = np.column_stack([rng.uniform(50.7, 51.3, 60000), rng.uniform(9.5, 10.5, 60000), rng.normal(0, 0.5, 60000)])
    r = blind.dist(p[:, :2], (51.03, 10.05))[:, 0]
    p[:, 2] -= 8 * np.exp(-(r / 1.5) ** 2)
    np.save(tmp_path / "p.npy", p[np.argsort(p[:, 0])])
    s = blind.scores(tmp_path / "p.npy", 51.0, 10.0, 10.0)
    best = blind.choose(s, 3)
    assert blind.dist(best[0, :2], (51.03, 10.05))[0, 0] < 0.7 and best[0, 2] < -3
    assert best[1, 2] > -1 and blind.dist(best[0, :2], best[1, :2])[0, 0] >= blind.APART


def test_match_counts_and_controls():
    lat = np.arange(47.5, 54.5, 0.35)
    picks = np.column_stack([lat, np.full(len(lat), 10.0), np.full(len(lat), -5.0)])
    around = np.concatenate([np.column_stack([a + g[:, 0], 10 + g[:, 1], np.zeros(len(g))]) for a in lat
                             for g in [np.random.default_rng(3).uniform(-0.25, 0.25, (400, 2))]])
    ctrl = blind.controls(picks, around)
    assert all((blind.dist(q, picks[:, :2]).min(1) >= 8).all() for q in ctrl)
    at = lambda xs: dict(elements=[dict(lat=a, lon=b) for a, b in xs])
    r, _, _ = blind.match(picks, ctrl, at(picks[:, :2]))
    assert r["hits"] == len(picks) and r["p"] < 1e-3
    far = np.random.default_rng(5).uniform((47.5, 9.7), (54.5, 10.3), (60, 2))
    r, _, _ = blind.match(picks, ctrl, at(far))
    assert r["p"] > 0.01


def test_ruled_out_inside_near_and_far():
    import blind_ruled
    ring = np.array([(10.0, 51.0), (10.2, 51.0), (10.2, 51.1), (10.0, 51.1)])          # lon, lat
    p = np.array([(51.05, 10.1), (50.98, 10.1), (50.96, 10.1), (51.05, 10.3)])
    assert blind_ruled.ruled_out(p, [ring]).tolist() == [True, True, False, False]
    assert abs(blind_ruled.area(ring) - 0.2 * 70.0 * 11.12) < 1
