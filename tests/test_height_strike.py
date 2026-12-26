import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).parents[1] / "experiments"))

from experiments.height_strike import struck


def row(mine, repeat=False):
    return dict(hit=mine is not None, mine=mine, repeat=repeat, chance=.1)


ROWS = [row("a"), row("b"), row("a", True), row("c"), row(None)]


def test_nothing_struck_is_the_same_score():
    s = struck(ROWS, [])
    assert (s["places"], s["mines_hit"], s["expected"]) == (4, 3, .4)


def test_struck_hits_become_misses_and_a_repeat_steps_in():
    s = struck(ROWS, [1])
    assert (s["places"], s["mines_hit"]) == (5, 3)
    s = struck(ROWS, [2, 4])
    assert (s["places"], s["mines_hit"]) == (4, 1) and s["p"] > .3
