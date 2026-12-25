"""After both blind searches: what the picks are, and how firm the counts are. Post hoc.

    PYTHONPATH=. .venv/bin/python experiments/blind_after.py
"""
import json

import numpy as np

import blind
import blind_ruled
from giza_heights import OUT, ROOT

mines = json.loads((ROOT / "data/osm/germany.json").read_text())
at = np.array([(e.get("lat") or e["center"]["lat"], e.get("lon") or e["center"]["lon"]) for e in mines["elements"]])
rings = blind_ruled.outlines()
out, pool = {}, []
for name in ("blind_picks", "blind_ruled_picks"):
    j = json.loads((OUT / f"{name}.json").read_text())
    picks, ctrl = np.array(j["picks"]), [np.array(q) for q in j["controls"]]
    for near in (1.0, 2.0, 3.0, 5.0, 7.0):
        out[f"{name}, mine within {near} km"] = blind.match(picks, ctrl, mines, near)[0]
    out[f"{name}, first 10"] = blind.match(picks[:10], ctrl[:10], mines)[0]
    ok = ~blind_ruled.ruled_out(picks[:, :2], rings) & (picks[:, 0] < blind_ruled.NORTH)
    pool += [(p, q) for p, q, k in zip(picks, ctrl, ok) if k]
    print(name)
    for p, k in zip(picks, ok):
        d = blind.dist(p[:2], at)[0]
        near = [(round(float(d[i]), 1), mines["elements"][i]["tags"]) for i in np.argsort(d)[:40]]
        named = [(a, t.get("name"), t.get("resource") or t.get("mineral")) for a, t in near if t.get("name")][:3]
        print(np.round(p, 3).tolist(), "kept" if k else "ruled out", int((d <= 5).sum()), "mines in 5 km", named)
out["both searches, ruled-out causes removed"] = blind.match(np.array([p for p, _ in pool]), [q for _, q in pool], mines)[0]
for k, v in out.items():
    print(k, v)
(OUT / "blind_after.json").write_text(json.dumps(out, indent=1))
