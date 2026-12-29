"""Test 26: did the ground sink before the collapses in the sealed half of the list? docs/collapse-test.md

    export PYTHONPATH=.:experiments
    python experiments/collapse_sealed.py count  <events.json>     # numbers only, no names: can the test be passed?
    python experiments/collapse_sealed.py plan   <events.json>     # choose events and passes by rule
    python experiments/collapse_sealed.py submit <events.json>
    python experiments/collapse_sealed.py fetch  <events.json>
    python experiments/collapse_sealed.py score  <events.json>
    ... add "gaps" to score only if a pair has failed at the processor twice; it is then left out of the sum
    ... add "year" to plan, submit, fetch and score for the same months a year earlier

Every choice is made here, by rule, so none is left once the list is open.
"""
import glob
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from datetime import date, timedelta

import numpy as np

import collapse_look as look
import collapse_pairs as cp
from biondi import local_sag as ls

WHERE, WHEN, SIZE = 150, 7, 30             # position error (m) and date error (days) at most, hole (m) at least
LARGE = 60                                 # holes this wide are also reported apart
PAIRS_LEAST, INSIDE, FRESH = 8, 1000, 30   # pairs needed on a track; metres the site must lie inside the burst; days from the last pass to the collapse, at most
COHERENT, PLACES = .35, 1000               # mean coherence at the site and comparison places needed to count as measured
PASS = .05


def eligible(events):
    """One event a group: the largest hole, then the earliest."""
    best = {}
    for e in events:
        if None in (e["lat"], e["lon"], e["position_error_m"], e["date_error_days"], e["size_m"]):
            continue
        if e["position_error_m"] <= WHERE and e["date_error_days"] <= WHEN and e["size_m"] >= SIZE:
            k = -e["size_m"], e["date"], e["id"]
            if e["group"] not in best or k < best[e["group"]][0]:
                best[e["group"]] = k, e
    return [e for _, e in sorted(best.values(), key=lambda v: v[1]["id"])]


def depth_inside(shape, e):
    """Metres from the site to the edge of a burst's outline, negative outside."""
    from pyproj import Transformer
    from shapely.geometry import Point, shape as outline
    import shapely
    to = Transformer.from_crs("EPSG:4326", f"+proj=aeqd +lat_0={e['lat']} +lon_0={e['lon']}", always_xy=True).transform
    s, o = shapely.transform(outline(shape), to, interleaved=False), Point(0, 0)
    return s.boundary.distance(o) * (1 if s.contains(o) else -1)


def search(e, first, last):
    """Passes over a site. The catalogue now and then answers with nothing or a part, so two answers in a row must agree."""
    import asf_search as asf
    had = None
    for _ in range(8):
        res = asf.search(dataset=asf.DATASET.SLC_BURST, intersectsWith=f"POINT({e['lon']} {e['lat']})", polarization="VV", start=first, end=last)
        ids = sorted(p.properties["fileID"] for p in res)
        if ids == had:
            return res
        had = ids
    raise RuntimeError(f"the catalogue gives no steady answer for {e['id']}")


def tracks(e, back=0):
    """The best burst from each side: most pairs, then the one the site lies deepest in."""
    day, slack = date.fromisoformat(e["date"]) - timedelta(back), int(np.ceil(e["date_error_days"]))
    res = search(e, (day - timedelta(500)).isoformat(), (day + timedelta(40)).isoformat() + "T23:59:59Z")
    found = {}
    for p in res:
        k = p.properties["burst"]["fullBurstID"], p.properties["flightDirection"]
        got = found.setdefault(k, {"days": set(), "depth": depth_inside(p.geometry, e)})
        got["days"].add(p.properties["startTime"][:10])
        got["depth"] = min(got["depth"], depth_inside(p.geometry, e))
    best = {}
    for (burst, side), f in found.items():
        before, after = cp.chain(f["days"], day, slack)
        if f["depth"] >= INSIDE and len(before) - 1 >= PAIRS_LEAST and (day - date.fromisoformat(before[-1])).days <= FRESH + slack:
            k = -len(before), -f["depth"], burst
            if side not in best or k < best[side][0]:
                best[side] = k, {"site": e["id"], "burst": burst, "before": before, "after": after}
    return [r for _, r in best.values()]


def plan(events, back=0):
    use = eligible(events)
    with ThreadPoolExecutor(4) as pool:
        return use, list(pool.map(lambda e: tracks(e, back), use))


def there(folder, a, b):
    return bool(glob.glob(os.path.join(folder, f"*_{a.replace('-', '')}_{b.replace('-', '')}_*")))


def total(job):
    """Sum of sinking (mm) over the pairs before the collapse, and mean coherence, on one track."""
    row, e, folder = job
    maps = []
    for a, b in zip(row["before"], row["before"][1:]):
        if not there(folder, a, b):
            continue                       # main() has already refused unless "gaps" was given
        p, c, pixel = look.read(folder, a, b, e, 0)
        maps.append(ls.pair_maps(p, c, pixel))
    return np.sum([m[0] for m in maps], 0), np.nanmean([m[1] + m[2] for m in maps], 0), pixel


def judge(e, got):
    """Sinking at the site against similar ground within 10 km. Two tracks: a place scores the smaller of the two."""
    pixel = got[0][2]
    h, w = (min(g[1].shape[i] for g in got) for i in (0, 1))
    m = h // 2, w // 2
    got = [g for g in got if np.isfinite(g[1][m]) and g[1][m] >= COHERENT]
    out = {"tracks": len(got)}
    if not got:
        return out | {"measured": False}
    s = np.min([g[0][:h, :w] for g in got], 0)                  # not-a-number on either track stays so
    reach = max(e["position_error_m"], 30)
    a = ls.strongest(s, reach, pixel)
    y, x = np.mgrid[:h, :w]
    pick = np.hypot(y - m[0], x - m[1]) * pixel > look.APART + reach
    for g in got:
        pick &= np.abs(g[1][:h, :w] - g[1][m]) < look.ALIKE
    pick[np.arange(h) % 3 > 0], pick[:, np.arange(w) % 3 > 0] = False, False
    pick &= np.isfinite(s)
    out["places"] = int(pick.sum())
    if out["places"] < PLACES or not np.isfinite(a[m]):
        return out | {"measured": False}
    limit = np.percentile(a[pick], 99)
    return out | {"measured": True, "coherence": [round(float(g[1][m]), 2) for g in got], "here_mm": round(float(a[m]), 1),
                  "each_track_mm": [round(float(g[0][m]), 1) for g in got], "typical_mm": round(float(np.median(a[pick])), 1),
                  "one_in_100_mm": round(float(limit), 1), "findable_mm": round(float(limit - np.percentile(s[pick], 20)), 1),
                  "p": round(float(ls.rank(a[m], a[pick])), 5)}


def verdict(ps):
    """Chance that the best of these would be this good by luck."""
    return 1 - (1 - min(ps)) ** len(ps) if ps else None


def main(what, path, year, gaps):
    events = json.load(open(path))["events"]
    tag = os.path.splitext(os.path.basename(path))[0]
    tail = "-year" if year else ""
    book = os.path.join(cp.HERE, f"collapse_plan_{tag}{tail}.json")
    label = lambda r: f"collapse26-{tag}-{r['site']}-{r['burst']}{tail}"
    if what in ("count", "plan"):
        use, rows = plan(events, 365 if year else 0)
        size = [e["size_m"] for e, r in zip(use, rows) if r]
        print(len(use), "groups eligible;", len(size), "with passes, of them", sum(v >= LARGE for v in size), "with large holes;",
              sum(len(r) == 2 for r in rows), "seen from both sides;", sum(len(r["before"] + r["after"]) - 1 for t in rows for r in t), "pairs")
        if what == "plan":
            json.dump([r for t in rows for r in t], open(book, "w"), indent=1)
            for e, t in zip(use, rows):
                print(e["id"], e["name"], e["size_m"], [(r["burst"], len(r["before"]) - 1, r["before"][-1]) for r in t])
        return
    rows, by = json.load(open(book)), {e["id"]: e for e in events}
    if what == "submit":
        import hyp3_sdk
        hyp3 = hyp3_sdk.HyP3()
        for r in rows:
            if os.path.isdir(os.path.join(cp.DATA, label(r))):
                print("already here", label(r))
                continue
            have = len(hyp3.find_jobs(name=label(r)))
            if have:
                print("already ordered", label(r), have)
                continue
            days = r["before"] + r["after"]
            ids = cp.passes(r["burst"], days[0], days[-1])
            for a, b in zip(days, days[1:]):
                hyp3.submit_insar_isce_burst_job(ids[a], ids[b], name=label(r), looks="5x1", apply_water_mask=False)
            print("ordered", label(r), len(days) - 1, flush=True)
        print("credits left", hyp3.check_credits())
    if what == "fetch":
        cp.collect([(label(r), len(r["before"] + r["after"]) - 1) for r in rows])
    if what == "score":
        for r in rows:
            pairs = list(zip(r["before"], r["before"][1:]))
            lost = [q for q in pairs if not there(os.path.join(cp.DATA, label(r)), *q)]
            if lost:
                print("missing", label(r), lost)
            if lost and not gaps:
                sys.exit('not scored: fetch again, order failed pairs again, and only then add "gaps"')
            if len(pairs) - len(lost) < PAIRS_LEAST:
                sys.exit("not scored: too few pairs on " + label(r))
        with ProcessPoolExecutor(5) as pool:
            got = list(pool.map(total, [(r, by[r["site"]], os.path.join(cp.DATA, label(r))) for r in rows]))
        out = {}
        for site in dict.fromkeys(r["site"] for r in rows):
            e = by[site]
            out[site] = {"name": e["name"], "size_m": e["size_m"]} | judge(e, [g for r, g in zip(rows, got) if r["site"] == site])
            print(site, out[site])
        done = [v for v in out.values() if v["measured"]]
        res = {"sites": out, "measured": len(done)}
        for k, some in (("all", done), ("large", [v for v in done if v["size_m"] >= LARGE]), ("small", [v for v in done if v["size_m"] < LARGE])):
            res[k] = verdict([v["p"] for v in some])
        res["passes"] = res["all"] is not None and res["all"] <= PASS
        json.dump(res, open(os.path.join(cp.HERE, "out", f"collapse_{tag}{tail}.json"), "w"), indent=1)
        print({k: v for k, v in res.items() if k != "sites"})


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], "year" in sys.argv[3:], "gaps" in sys.argv[3:])
