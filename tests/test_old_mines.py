import sys

import numpy as np
from pyproj import Transformer

sys.path.insert(0, "experiments")
import old_mines_score as s  # noqa: E402
from biondi import sag_field as sf  # noqa: E402

BACK = Transformer.from_crs("EPSG:32634", "EPSG:4326", always_xy=True)


def ll(x, y):
    return list(BACK.transform(500000 + x, 5500000 + y))


def region():
    void = lambda n, x, y: {"id": n, "mine": n, "polygon_wgs84": [ll(x, y), ll(x + 400, y), ll(x + 400, y + 400), ll(x, y + 400)]}
    return {"region": "a", "utm_epsg": 32634, "overlap_wgs84": [ll(0, 0), ll(30000, 0), ll(30000, 20000), ll(0, 20000)],
            "old_voids": [void("one", 5000, 5000), void("two", 20000, 9000), void("three", 25000, 15000)],
            "active_underground": [{"id": "z", "mine": "z", "point_wgs84": ll(12000, 12000), "radius_m": 300}]}


def find(x, y):
    lon, lat = ll(x, y)
    return {"lat": lat, "lon": lon, "score": 10}


class All:
    def draw(self, rng, n, near=None):
        if near is None:
            return 500000 + rng.uniform(0, 30000, n), 5500000 + rng.uniform(0, 20000, n)
        return near[0] + rng.uniform(-5000, 5000, n), near[1] + rng.uniform(-5000, 5000, n)


def test_three_old_mines_and_one_false_pass():
    r = s.score([region()], {"a": [find(5200, 5200), find(20600, 9200), find(25200, 15200), find(15000, 3000)]}, {"a": All()})
    assert (r["right"], r["false"], r["mines"]) == (3, 1, 3) and r["pass"]


def test_same_mine_twice_is_one_and_working_mine_is_left_out():
    r = s.score([region()], {"a": [find(5100, 5100), find(5300, 5300), find(12100, 12100)]}, {"a": All()})
    assert (r["mines"], r["left_out"], r["false"]) == (1, 1, 0) and not r["pass"]


def test_nothing_listed_does_not_pass():
    r = s.score([region()], {"a": []}, {"a": All()})
    assert not r["pass"] and r["p_region"] == 1


def test_reachable():
    got = s.reachable([region()], tries=3)
    assert got["2 right, 0 false"] == 0 and got["3 right, 0 false"] == 1


def test_overlapping_entries_are_one_mine():
    r = region()
    r["old_voids"].append({"id": "x", "mine": "another name", "polygon_wgs84": [ll(5100, 5100), ll(5400, 5100), ll(5400, 5400), ll(5100, 5400)]})
    assert len(s.ready(r)[1]) == 3


def test_uncertain_old_working_is_widened_by_its_error():
    r = region()
    r["uncertain_old_voids"] = [{"id": "u", "geometry_wgs84": {"type": "Polygon", "coordinates": [[ll(9000, 15000), ll(9100, 15000), ll(9100, 15100), ll(9000, 15100), ll(9000, 15000)]]},
                                 "position_error_m": 800}]
    got = s.score([r], {"a": [find(9900, 15000), find(11000, 17000)]}, {"a": All()})
    assert (got["left_out"], got["false"]) == (1, 1)


def test_a_planted_bowl_is_the_strongest_place():
    rng = np.random.default_rng(1)
    y, x = np.mgrid[:200, :200] * 40.
    bowl = 6 * np.exp(-((y - 4000) ** 2 + (x - 4800) ** 2) / (2 * 120 ** 2)) / sf.MM_PER_RADIAN
    pairs = [((.7 * np.exp(1j * (bowl + rng.normal(0, .5, x.shape)))).astype("complex64"), np.full(x.shape, .7, "float32"), np.ones(x.shape, "float32"))
             for _ in range(8)]
    score = np.nanmax([q[1] for q in sf.track(pairs, 40.)], 0)
    top = sf.peaks(score, 40., 500, 5)[0]
    assert abs(top[1] - 100) <= 2 and abs(top[2] - 120) <= 2 and top[0] > 9


def test_only_what_the_search_needs_is_copied(tmp_path):
    import json

    import old_mines as om
    r = region() | {"region": "Some Place", "bursts": {k: {"id": k, "dates": ["2020-01-01", "2020-01-13"], "mines": 9} for k in ("ascending", "descending")}}
    (tmp_path / "in.json").write_text(json.dumps({"regions": [r]}))
    om.strip(tmp_path / "in.json", tmp_path / "out.json")
    got = json.loads((tmp_path / "out.json").read_text())["regions"][0]
    assert set(got) == {"name", "bursts", "overlap_wgs84"} and set(got["bursts"][0]) == {"id", "dates"} and got["name"] == "some-place"


def test_search_area():
    import old_mines as om
    m = {"crs": "EPSG:32634", "box": (500000, 5500000, 508000, 5508000), "score": np.zeros((200, 200))}
    ok = om.inside(m, [ll(0, 0), ll(4000, 0), ll(4000, 8000), ll(0, 8000)])
    assert ok[:, :99].mean() > .97 and ok[:, 101:].sum() == 0
