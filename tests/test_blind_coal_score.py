"""The scorer on an invented district: two mines 20 km apart, two panels each."""
import blind_coal_score as bs


def panel(name, mine, x, y):
    return {"id": name, "mine": mine, "polygon": [[x, y], [x + 300, y], [x + 300, y + 3000], [x, y + 3000]],
            "start": "2020-01-01", "end": "2020-12-01"}


def district():
    return {"burst_footprint": [[0, 0], [80000, 0], [80000, 20000], [0, 20000]], "dates": ["2020-01-01", "2020-12-01"],
            "panels": [panel("a1", "A", 20000, 8000), panel("a2", "A", 20350, 8000),
                       panel("b1", "B", 40000, 8000), panel("b2", "B", 40350, 8000)],
            "surface_workings": [{"polygon": [[60000, 5000], [62000, 5000], [62000, 7000], [60000, 7000]]}]}


def test_two_mines_pass_and_neighbours_count_once():
    t = district()
    p = t["panels"]
    r = bs.score(t, [bs.along(p[0]), bs.along(p[2])])
    assert r["pass"] and r["mines"] == 2 and r["false"] == 0
    assert bs.blocks([bs.along(p[0]), bs.along(p[1]), bs.along(p[2])]) == [[0, 1], [2]]
    one_mine = bs.score(t, [bs.along(p[0]), bs.along(p[1])])
    assert one_mine["panels"] == 2 and one_mine["p_burst"] > r["p_burst"]


def test_wrong_place_wrong_time_and_one_hit_do_not_pass():
    t = district()
    off = bs.along(t["panels"][0])
    assert not bs.score(t, [off])["pass"]
    late = dict(off, days=["2021-02-01", "2021-05-01"])
    assert bs.score(t, [late])["hits"] == 0
    pit = {"path": [[60500 + 100 * k, 6000] for k in range(10)], "days": ["2020-02-01", "2020-05-01"]}
    r = bs.score(t, [pit])
    assert r["false"] == 1 and r["false_on_surface_workings"] == 1
    assert not bs.score(t, [])["pass"]


def test_same_panel_twice_is_one_panel():
    t = district()
    r = bs.score(t, [bs.along(t["panels"][0]), bs.along(t["panels"][0], 500)])
    assert r["panels"] == 1 and not r["pass"]


def test_the_pass_mark_can_be_reached():
    assert bs.reachable(district())
