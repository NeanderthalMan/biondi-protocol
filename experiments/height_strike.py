"""Verdict of a sealed height test after look-alikes are struck out. Runs after height_score.py, which it does not change.

    PYTHONPATH=.:experiments python experiments/height_strike.py NAME ATTEMPT [PICK ...]

PICK: the numbers, as height_score.py prints them, of hits that also lie on a look-alike (pit, spoil, slide). Each becomes a miss.
If a struck pick was the first on its mine, the next pick on that mine, a repeat until then, takes its place.
"""
import json
import sys

from height_score import OUT, chance, verdict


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


def main(name, attempt, *picks):
    path = OUT / f"height_{name}_strike.json"
    if path.exists():
        sys.exit("already done")
    s = json.loads((OUT / f"height_{name}_score.json").read_text())
    picks, attempt = sorted({int(p) for p in picks}), int(attempt)
    rows = s[s["counted_by"]]["rows"]
    if any(not 1 <= p <= len(rows) for p in picks) or attempt != s["options"]["attempt"]:
        sys.exit("no such pick, or not the attempt that was scored")
    out = struck(rows, picks)
    out |= dict(struck=picks, attempt=attempt, passed=bool(s["passed"] and verdict(out, attempt)))
    path.write_text(json.dumps(out, indent=1) + "\n")
    print(out)


if __name__ == "__main__":
    main(*sys.argv[1:])
