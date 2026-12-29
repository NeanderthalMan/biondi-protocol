"""Verdict of a sealed height test after look-alikes are struck out. Runs after height_score.py, which it does not change.

    PYTHONPATH=.:experiments python experiments/height_strike.py NAME ATTEMPT LOOKALIKES

LOOKALIKES: a GeoJSON file or shapefile of pits, spoil, slides and the like. A hit whose centre lies within 300 m of one becomes a miss.
If a struck pick was the first on its mine, the next pick on that mine, a repeat until then, takes its place.
"""
import json
import sys

import numpy as np

from height_score import OUT, chance, load, near, outlines, shapes_on, verdict

CLOSE = 300                             # metres from a pick to a look-alike


def struck(rows, picks):
    """The score with the given picks, numbered from 1, counted as misses."""
    used, one = set(), []
    for k, r in enumerate(rows, 1):
        hit = r["hit"] and k not in picks
        if hit and r["mine"] in used:
            continue
        if hit:
            used.add(r["mine"])
        one.append((hit, r["chance"]))
    h = sum(a for a, _ in one)
    return dict(places=len(one), mines_hit=h, expected=round(sum(e for _, e in one), 2), p=chance([e for _, e in one], h))


def main(name, attempt, lookalikes):
    path = OUT / f"height_{name}_strike.json"
    if path.exists():
        sys.exit("already done")
    s = json.loads((OUT / f"height_{name}_score.json").read_text())
    rows, attempt = s[s["counted_by"]]["rows"], int(attempt)
    if attempt != s["options"]["attempt"]:
        sys.exit("not the attempt that was scored")
    q, at, _ = load(OUT / f"height_{name}.json")
    if s["options"]["covered"]:
        at = at[near(at, shapes_on(*outlines(s["options"]["covered"]), q["epsg"]), 0)]
    assert len(at) == len(rows)
    close = near(at, shapes_on(*outlines(lookalikes), q["epsg"]), CLOSE) if len(at) else np.zeros(0, bool)
    picks = [k for k, (r, c) in enumerate(zip(rows, close), 1) if r["hit"] and c]
    out = struck(rows, picks)
    out |= dict(struck=picks, attempt=attempt, passed=bool(s["passed"] and verdict(out, attempt)))
    path.write_text(json.dumps(out, indent=1) + "\n")
    print(out)


if __name__ == "__main__":
    main(*sys.argv[1:])
