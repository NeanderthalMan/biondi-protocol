"""Chance level of test 23 if all four maps are turned together. Worked out after the score. docs/muon-test.md

    PYTHONPATH=. python experiments/muon_joint_chance.py

The frozen rule turned each map by its own random angle. The maps look at the same shaft from different rooms, so that
counts one lucky angle up to four times. Here one angle, and one mirror, is used for all maps in true compass directions.
Needs data/muon/unsealed, which is not in the repository.
"""
import importlib.util
import json
import math

import numpy as np

from experiments import muon_blind as blind

HOME = blind.ROOT / "data" / "muon" / "unsealed"
spec = importlib.util.spec_from_file_location("sealed_score", HOME / "score.py")
sealed = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sealed)


def turned(centres, key, angle, mirror):
    """Turn packet directions by one true angle. A map's own secret mirror flips the sense of the turn."""
    sense = -1 if key["mirror"] else 1
    out = []
    for u, v in centres:
        r, phi = math.hypot(u, v), math.atan2(u, v)
        phi = phi + sense * angle if not mirror else -phi + key["rotation_k"] * math.pi + sense * angle
        out.append((r * math.sin(phi), r * math.cos(phi)))
    return out


def chance(candidates, keys, step=0.5):
    maps = {m: sealed.Map(k) for m, k in keys.items()}
    real = sum(maps[m].score(candidates[m])[1] for m in maps)
    all_hits, kept = [], []
    for mirror in (False, True):
        for angle in np.radians(np.arange(0, 360, step)):
            hits, inside = 0, True
            for m, k in keys.items():
                bins = [sealed.bin_(*c) for c in turned(candidates[m], k, angle, mirror)]
                inside &= all(b in maps[m].lab for b in bins)
                hits += len(maps[m].match(bins))
            all_hits.append(hits)
            if inside:
                kept.append(hits)
    share = lambda h: round((1 + int((np.array(h) >= real).sum())) / (1 + len(h)), 4)
    return {"hits": real, "p_all_turns": share(all_hits), "turns": len(all_hits),
            "p_turns_that_stay_in_view": share(kept), "turns_that_stay_in_view": len(kept)}


if __name__ == "__main__":
    keys = json.loads((HOME / "answer_key_redacted.json").read_text())["maps"]
    found = json.loads((blind.OUT / "muon_candidates.json").read_text())
    out = chance({m: found[m] for m in keys}, keys)
    (blind.OUT / "muon_joint_chance.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))
