"""Scoring several bursts together: mines must differ, and an empty burst neither helps nor hurts."""
import blind_coal2_score as many
import blind_coal_score as one
from test_blind_coal_score import district


def two():
    a, b = dict(district(), burst="x"), dict(district(), burst="y")
    b["panels"] = b["panels"][:2]
    return a, b


def test_hits_in_two_bursts_pass():
    a, b = two()
    r = many.score([a, b], [[one.along(a["panels"][0])], [one.along(b["panels"][1])]])
    assert r["pass"] and r["mines"] == 2 and r["panels"] == 2
    assert many.score([a, b, b], [[one.along(a["panels"][0])], [one.along(b["panels"][1])], []])["pass"]


def test_one_mine_or_too_many_false_finds_fail():
    a, b = two()
    assert not many.score([a, b], [[], [one.along(p) for p in b["panels"]]])["pass"]
    wrong = [{"path": [[60000 + 100 * k, 1000 + 5000 * j] for k in range(10)], "days": ["2020-02-01", "2020-05-01"]} for j in range(3)]
    r = many.score([a, b], [[one.along(a["panels"][0])] + wrong, [one.along(b["panels"][1])]])
    assert r["false"] == 3 and not r["pass"]
    assert not many.score([a, b], [[], []])["pass"]


def test_the_pass_mark_can_be_reached():
    assert many.reachable(list(two()))


def test_a_neutral_panel_counts_for_nothing():
    a, b = two()
    lists = [[one.along(a["panels"][0])], [one.along(b["panels"][1])]]
    r = many.score([a, b], lists, neutral=["a2"])
    assert r["hits"] == 1 and r["false"] == 0 and r["bursts"][1]["left_out"] == 1 and not r["pass"]
