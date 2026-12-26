"""Blind test of the muon void finder.

  simulate   score the frozen finder on fresh simulated maps
  find       run it once on the four measured maps and write the candidates

`find` makes no choices and will not run twice: it stops if the candidate file
exists. Seeds below 100000 were used for tuning; `simulate` starts at 1000000.
"""

import argparse
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from biondi import muon

ROOT = Path(__file__).resolve().parents[1]
PACKET = ROOT / "data" / "muon" / "packet"
OUT = ROOT / "experiments" / "out"
FIRST_SEED = 1_000_000


def facts(packet=PACKET):
    return json.loads((packet / "maps.json").read_text())["maps"]


def one(job):
    """Simulate a map like one of the packet's, search it and score it."""
    seed, name, fact, empty, stress = job
    sim = muon.simulate(seed, fact["nominal_overburden_m"], fact["overburden_uncertainty_m"],
                        fact["quantity"], void_count=0 if empty else None, stress=stress)
    found = muon.find_voids(sim["u"], sim["v"], sim["value"], sim["rel_err"],
                            sim["quantity"], sim["overburden"])
    hits, false, which = muon.score(found, sim)
    # How often a blind guess inside the view would land on a void.
    rng = np.random.default_rng(seed + 7)
    inside = np.flatnonzero((muon.bin_edge_distance(sim["u"], sim["v"]) > muon.SETTINGS["edge_margin"])
                            & (np.hypot(sim["u"], sim["v"]) <= muon.SETTINGS["max_zenith"]))
    guess = [muon.score([{"u": sim["u"][i], "v": sim["v"][i]}], sim)[0] for i in rng.choice(inside, 40)]
    voids = [{"kind": t["kind"], "bins": t["bins"], "metres": t["metres"], "hit": k in which,
              "height": t["centre"][2]}
             for k, t in enumerate(sim["voids"])]
    return {"map": name, "hits": hits, "false": false, "count": len(found),
            "guess": float(np.mean(guess)), "voids": voids}


def summary(rows):
    hits = np.array([r["hits"] for r in rows])
    false = np.array([r["false"] for r in rows])
    out = {"maps": len(rows), "candidates_per_map": round(float(np.mean([r["count"] for r in rows])), 3),
           "hits_per_map": round(float(hits.mean()), 3), "false_per_map": round(float(false.mean()), 3),
           "maps_with_a_false_alarm": round(float((false > 0).mean()), 3)}
    seen = [v for r in rows for v in r["voids"] if v["bins"] >= 1]
    if not seen:
        return out
    out["visible_voids_per_map"] = round(len(seen) / len(rows), 3)
    out["blind_guess_hit_rate"] = round(float(np.mean([r["guess"] for r in rows])), 3)
    out["maps_with_a_hit"] = round(float((hits > 0).mean()), 3)

    def share(group):
        return {"voids": len(group), "found": round(float(np.mean([v["hit"] for v in group])), 3)} if group else None
    out["by_bins"] = {f"{a}-{b}": share([v for v in seen if a <= v["bins"] < b])
                      for a, b in ((1, 20), (20, 60), (60, 150), (150, 400), (400, 9999))}
    out["by_missing_metres"] = {f"{a}-{b}": share([v for v in seen if a <= v["metres"] < b])
                                for a, b in ((0, 1), (1, 1.5), (1.5, 2.5), (2.5, 4), (4, 99))}
    out["by_height_above_detector_m"] = {f"{a}-{b}": share([v for v in seen if a <= v["height"] < b])
                                         for a, b in ((0, 6), (6, 12), (12, 18), (18, 40))}
    out["by_kind"] = {k: share([v for v in seen if v["kind"] == k]) for k in ("tunnel", "chamber", "shaft")}
    return out


def simulate(maps=240, workers=5, out=OUT / "muon_simulated.json"):
    fact = facts()
    names = sorted(fact)
    result = {"settings": muon.SETTINGS, "first_seed": FIRST_SEED}
    seed = FIRST_SEED
    with ProcessPoolExecutor(workers) as pool:
        for stress in (1.0, 2.0):
            for empty in (False, True):
                jobs = [(seed + i, names[i % len(names)], fact[names[i % len(names)]], empty, stress)
                        for i in range(maps)]
                seed += maps
                rows = list(pool.map(one, jobs, chunksize=4))
                part = {"all": summary(rows)}
                for n in names:
                    part[n] = {k: v for k, v in summary([r for r in rows if r["map"] == n]).items()
                               if not k.startswith("by_")}
                key = ("no_voids" if empty else "voids") + ("" if stress == 1 else "_stress_x2")
                result[key] = part
                print(key, json.dumps(part["all"], indent=1), flush=True)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=1) + "\n")


def find(packet=PACKET, out=OUT / "muon_candidates.json"):
    if out.exists():
        raise SystemExit(f"{out} exists: the finder runs once only")
    centres, details = {}, {}
    for name, fact in sorted(facts(packet).items()):
        path = packet / fact["file"]
        u, v, value, rel_err = muon.read_map(path)
        found = muon.find_voids(u, v, value, rel_err, fact["quantity"], fact["nominal_overburden_m"])
        centres[name] = [[c["u"], c["v"]] for c in found]
        details[name] = {"candidates": found, "bins": len(u),
                         "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    code = hashlib.sha256(Path(muon.__file__).read_bytes()).hexdigest()
    result = dict(centres, details={"maps": details, "settings": muon.SETTINGS, "finder_sha256": code})
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "x") as f:
        f.write(json.dumps(result, indent=1) + "\n")
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=["simulate", "find"])
    command = p.parse_args().command
    if command == "simulate":
        simulate()
    else:
        print(json.dumps(find(), indent=1))
