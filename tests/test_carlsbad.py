import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
import carlsbad as c  # noqa: E402
import opera  # noqa: E402


def scene():
    w = np.zeros((1200, 1200), bool)
    w[450:700, 500:650] = w[600:760, 620:800] = True
    return w, np.random.default_rng(0).normal(0, 1, w.shape).astype("f4") + np.linspace(-3, 3, 1200, dtype="f4")


def test_pixel_is_web_mercator():
    r, k = opera.pixel(32.5, -103.8)
    assert abs(r / 256 - 1656.6317) < 1e-3 and abs(k / 256 - 866.98667) < 1e-4


def test_planted_sinking_is_scored_and_located():
    w, v = scene()
    o = c.Outline(w)
    quiet = o.score(v, o.centre)
    assert abs(quiet) < 0.15                                     # a slope across the scene is not sinking
    v = v - 0.8 * w
    assert abs(o.score(v, o.centre) - quiet + 0.8) < 0.05
    s, off = c.slide(o, v, o.centre)
    assert off <= 500
    moved = np.roll(v, 100, 0)                                  # sinking 3.2 km away from the map
    assert c.slide(o, moved, o.centre)[1] > c.NEAR


def test_turned_outline_does_not_fit_and_missing_data_is_refused():
    w, v = scene()
    v = v - 0.8 * w
    o = c.Outline(w)
    assert c.Outline(w, 1).score(v, o.centre) > o.score(v, o.centre) + 0.2
    h = c.hidden(v, w)
    assert np.isnan(h[w]).all() and np.isfinite(h[0, 0]) and np.isnan(o.score(h, o.centre))


def test_judge_needs_both_rank_and_place():
    null = np.linspace(-0.5, 0.5, 2000)
    assert c.judge(-1.0, null, 500)["ok"] and not c.judge(-1.0, null, 3000)["ok"] and not c.judge(-0.4, null, 0)["ok"]
