"""After test 27: how the ground over mapped old workings scores, against ground away from them. docs/old-mines.md

    PYTHONPATH=.:experiments python experiments/old_mines_after.py <pool_sealed.json>

Written after the score, so nothing here is part of the test.
"""
import json
import os
import sys

import numpy as np
import shapely

import old_mines as om
import old_mines_score as oms


def main(path):
    out = {}
    for r, g in zip(om.pool(path), om.regions(os.path.join(om.HERE, "old_mines_regions.json"))):
        m = om.scene([os.path.join(om.cp.DATA, om.label(g["name"], b["id"])) for b in g["bursts"]])
        ok = om.inside(m, g["overlap_wgs84"]) & np.isfinite(m["score"])
        _, names, old, _ = oms.ready(r, m["crs"])
        y, x = np.nonzero(ok)
        x, y, s = m["box"][0] + (x + .5) * om.PIXEL, m["box"][3] - (y + .5) * om.PIXEL, m["score"][ok]
        over = shapely.contains_xy(shapely.unary_union([q.buffer(-oms.REACH) for q in old]), x, y)
        away = ~shapely.contains_xy(shapely.unary_union(old), x, y)
        best = [float(s[shapely.contains_xy(q, x, y)].max(initial=-9)) for q in old]
        out[g["name"]] = {"km2_over_workings": round(float(over.sum() * om.PIXEL ** 2 / 1e6), 1), "km2_away": round(float(away.sum() * om.PIXEL ** 2 / 1e6)),
                          "percent_scoring_over_3": {"over": round(100 * float((s[over] > 3).mean()), 2), "away": round(100 * float((s[away] > 3).mean()), 2)},
                          "mines": len(names), "mines_scoring_5_or_more": sum(b >= 5 for b in best), "strongest_mine": round(max(best), 1)}
        print(g["name"], out[g["name"]], flush=True)
    json.dump(out, open(os.path.join(om.HERE, "out", "old_mines_after.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
