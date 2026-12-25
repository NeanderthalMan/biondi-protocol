import json
import pathlib
import sys

import numpy as np
import pytest
import shapely
from scipy import ndimage as nd

sys.path.insert(0, str(pathlib.Path(__file__).parent.parent / "experiments"))
import height_drop as hd
import height_fetch as hf
import height_score as hs

N = 500


@pytest.fixture
def land():
    """Hills of 20 m, seen twice with 5 cm of noise."""
    rng = np.random.default_rng(0)
    z = nd.gaussian_filter(rng.normal(size=(N, N)), 12)
    z = 100 + 20 * z / z.std()
    return z + rng.normal(0, .05, z.shape), z + rng.normal(0, .05, z.shape), np.zeros((N, N), int)


def picks(old, new, group, **kw):
    found, _, lab = hd.patches(old.astype("f4"), new.astype("f4"), group, **kw)
    return hd.places(found, lab)


def panel(z, at, depth=1.2):
    """A sunken strip 300 m wide and 2 km long with soft edges."""
    m = np.zeros(z.shape)
    m[at[0]:at[0] + 15, at[1]:at[1] + 100] = depth
    return z - nd.gaussian_filter(m, 1)


def inside(p, at):
    return at[0] <= p["i"] < at[0] + 15 and at[1] <= p["j"] < at[1] + 100


def test_still_ground_gives_nothing(land):
    assert picks(*land) == []


def test_planted_drop_is_found_and_measured(land):
    old, new, g = land
    p, = picks(old, panel(new, (200, 150)), g)
    assert inside(p, (200, 150)) and abs(p["drop"] - 1.2) < .1 and .4 < p["km2"] < .7


def test_drop_is_found_on_tilted_offset_and_shifted_survey(land):
    old, new, g = land
    i, j = np.mgrid[:N, :N]
    clean = new
    new = nd.shift(panel(clean, (200, 150)), (.2, -.15), order=1, mode="nearest") + .7 + 2 * i / N - 1.5 * j / N
    p, = picks(old, new, g)
    assert inside(p, (200, 150)) and abs(p["drop"] - 1.2) < .15
    assert picks(old, nd.shift(clean, (.2, -.15), order=1, mode="nearest") + .7 + 2 * i / N, g) == []


def test_seam_between_surveys_is_no_drop(land):
    old, new, g = land
    new, g = new.copy(), g.copy()
    new[:, 260:] -= .9
    g[:, 260:] = 1
    assert picks(old, new, g) == []
    p, = picks(old, panel(new, (200, 100)), g)
    assert abs(p["drop"] - 1.2) < .15


def test_lakes_are_left_out(land):
    old, new, g = land
    old, new = old.copy(), new.copy()
    old[200:240, 200:240], new[200:240, 200:240] = 80, 79            # levelled in both
    assert picks(old, new, g) == []
    rng = np.random.default_rng(1)
    old[200:240, 200:240] += rng.normal(0, .05, (40, 40))              # lake surface with noise, then a level bed
    new[200:240, 200:240] += rng.normal(0, .05, (40, 40))
    assert picks(old, new, g) == []


def test_mapped_water_and_bare_ground_are_left_out(land):
    old, new, g = land
    m = np.zeros((N, N), bool)
    m[190:230, 140:260] = True
    assert picks(old, panel(new, (200, 150)), g, water=m) == []
    assert picks(old, panel(new, (200, 150)), g, bare=m) == []


def test_pits_and_cuts_are_left_out(land):
    old, new, g = land
    new = new.copy()
    new[100:160, 100:160] -= 15                                        # pit
    new[300:340, 300:340] -= 1.2 + np.random.default_rng(2).normal(0, .6, (40, 40))      # dug over
    new[400:404, 50:450] -= 1.5                                        # road cut, river
    new[250:290, 100:140] += 1.2                                       # fill
    assert picks(old, new, g) == []


def test_settling_spoil_beside_a_pit_is_left_out_but_collapse_there_is_kept(land):
    old, new, g = land
    new = new.copy()
    new[230:260, 150:200] += 12
    assert picks(old, panel(new, (200, 150), .7), g) == []
    assert len(picks(old, panel(new, (200, 150)), g)) == 1
    assert len(picks(old, panel(new, (400, 150), .7), g)) == 1


def test_missing_ground_is_left_out(land):
    old, new, g = land
    old, g = old.copy(), g.copy()
    old[:, :250], g[:, :250] = np.nan, -1
    p, = picks(old, panel(panel(new, (200, 300)), (300, 50)), g)
    assert inside(p, (200, 300))


def test_near_patches_are_one_place_and_far_ones_two(land):
    old, new, g = land
    new = panel(panel(panel(new, (100, 100)), (130, 100)), (350, 100))
    a, b = picks(old, new, g)
    assert a["patches"] == 2 and b["patches"] == 1


def test_choice_of_editions():
    day = np.zeros((3, 1, 4), int)
    day[0] = [[1000, 1000, 0, 0]]
    day[1] = [[1000, 5000, 5000, 0]]
    day[2] = [[5000, 5000, 5000, 0]]
    assert hf.choose(day, 1).tolist() == [[1, 0, 1, -1]]
    assert hf.choose(day, -1).tolist() == [[2, 2, 2, -1]]


def grid_points(n=300):
    i, j = np.mgrid[:n, :n]
    return np.column_stack([i.ravel(), j.ravel()]) * 100. + 50


def test_score_counts_mines_not_panels():
    mines = [shapely.box(x, 5000, x + 1000, 6000) for x in (3000, 4200, 15000, 25000)]
    at = np.array([[3500, 5500], [4700, 5500], [15500, 5500], [25500, 5500], [10000, 25000]])
    s = hs.score(at, grid_points(), mines, ["a", "a", "b", "c"])
    assert (s["mines_hit"], s["places"], s["repeats"]) == (3, 4, 1)
    assert 0 < s["p"] < .01 and hs.verdict(s) and not hs.verdict(s, attempt=10 ** 7)


def test_score_of_random_places_is_no_better_than_chance():
    rng = np.random.default_rng(3)
    mines = [shapely.box(x, y, x + 1500, y + 1500) for x, y in rng.uniform(0, 28000, (25, 2))]
    p = [hs.score(rng.uniform(3000, 27000, (12, 2)), grid_points(), mines, list(range(25)), seed=k)["p"] for k in range(60)]
    assert np.mean(np.array(p) < .1) < .2


def test_chance():
    assert hs.chance([.5, .5], 2) == pytest.approx(.25)
    assert hs.chance([.1, .2, .3], 0) == pytest.approx(1)


def test_map_without_names_joins_near_outlines(tmp_path):
    box = lambda x: {"type": "Feature", "properties": {"kind": "u"}, "geometry": json.loads(shapely.to_geojson(shapely.box(x, 38, x + .002, 38.002)))}
    p = tmp_path / "m.geojson"
    p.write_text(json.dumps({"type": "FeatureCollection", "features": [box(-88), box(-87.997), box(-87.9)]}))
    shapes, names = hs.workings(p, 26916, only="kind=u,v")
    assert len(shapes) == 3 and names[0] == names[1] != names[2]
    assert hs.workings(p, 26916, drop="kind=u")[0] == []


def test_uncommitted_picks_are_refused(tmp_path):
    root = pathlib.Path(__file__).parent.parent
    assert hs.committed(root / "LICENSE")
    assert not hs.committed(root / "LICENSE", root / "experiments/out/height_nothing.json")
