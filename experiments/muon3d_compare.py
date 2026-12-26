"""Compare the flat-patch void finder (biondi/muon.py) with the solid-shape
one (biondi/muon3d.py) on simulated maps only.

The scenes here are drawn by a separate, rougher generator than the shapes
the finder fits: voids are strings of overlapping blocks and ellipsoids with
bends, changing width and rubble, under hillsides, terraces and buildings.

  calibrate   false candidates against threshold on tuning seeds
  compare     the held-out comparison, block given by --block
"""

import argparse
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter

from biondi import muon, muon3d

OUT = Path(__file__).resolve().parents[1] / "experiments" / "out"
HELD_OUT = 2_000_000
SCENES = ("old_voids", "shaft_tunnels", "empty_x1", "empty_x2", "weak_rock")


# ----------------------------------------------------------------- simulator

def _place(az, dip, s):
    a, d = np.deg2rad(az), np.deg2rad(dip)
    return s * np.array([np.sin(a) * np.cos(d), np.cos(a) * np.cos(d), np.sin(d)])


def rough_tunnel(rng, start, az, length, width, height):
    """A passage of short blocks that wanders and changes size."""
    parts, at, dip = [], np.array(start, float), rng.normal(0, 5)
    at = at - _place(az, dip, length / 2)
    done = 0.0
    while done < length:
        piece = min(rng.uniform(2.5, 6), length - done + 0.5)
        az, dip = az + rng.normal(0, 7), 0.8 * dip + rng.normal(0, 2.5)
        mid = at + _place(az, dip, piece / 2)
        parts.append({"centre": mid + rng.normal(0, 0.12, 3), "azimuth": az, "dip": dip, "length": piece * 1.15,
                      "width": width * np.exp(rng.normal(0, 0.2)), "height": height * np.exp(rng.normal(0, 0.15)),
                      "round": bool(rng.random() < 0.25)})
        at = at + _place(az, dip, piece)
        done += piece
    return parts


def rough_shaft(rng, foot, height, width):
    """A steep hole of stacked pieces, some wider than others."""
    parts, at = [], np.array(foot, float)
    lean, az = abs(rng.normal(0, 6)), rng.uniform(0, 360)
    done = 0.0
    while done < height:
        piece = min(rng.uniform(1.5, 5), height - done + 0.3)
        mid = at + _place(az, 90 - lean, piece / 2)
        w = width * np.exp(rng.normal(0, 0.18, 2))
        parts.append({"centre": mid + np.append(rng.normal(0, 0.15, 2), 0), "azimuth": rng.uniform(0, 180),
                      "dip": 90 - lean, "length": piece * 1.1, "width": w[0], "height": w[1], "round": False})
        at = at + _place(az, 90 - lean, piece)
        done += piece
    return parts


def rough_stope(rng, centre, size):
    """An irregular room: a cluster of ellipsoids."""
    return [{"centre": np.array(centre) + rng.normal(0, 0.3, 3) * size * [1, 1, 0.4], "azimuth": rng.uniform(0, 180),
             "dip": rng.normal(0, 15), "length": size * rng.uniform(0.5, 1.2), "width": size * rng.uniform(0.4, 0.9),
             "height": size * rng.uniform(0.25, 0.6), "round": True} for _ in range(rng.integers(5, 11))]


def _fill(rng):
    """Share of the void still empty: mostly all, sometimes partly collapsed."""
    return 1.0 if rng.random() < 0.7 else rng.uniform(0.45, 0.85)


def draw_voids(rng, h, scene):
    """List of voids for a scene, each a list of parts with a fill."""
    out = []

    def add(kind, parts, height):
        out.append({"kind": kind, "parts": parts, "open": _fill(rng), "height_m": float(height)})

    def tunnel():
        z = rng.uniform(4, min(0.8 * h, 32))
        a, r = rng.uniform(0, 2 * np.pi), z * np.tan(np.deg2rad(rng.uniform(5, 48)))
        w = rng.uniform(1, 3)
        add("tunnel", rough_tunnel(rng, [r * np.sin(a), r * np.cos(a), z], rng.uniform(0, 180),
                                   rng.uniform(10, 60), w, rng.uniform(1.5, 3)), z)

    if scene == "shaft_tunnels":
        r, a, foot = rng.uniform(0, 10), rng.uniform(0, 2 * np.pi), rng.uniform(0, 5)
        r = max(r, 2.5) if foot < 2.7 else r
        tall = min(rng.uniform(7, 30), h - foot - 1)
        add("shaft", rough_shaft(rng, [r * np.sin(a), r * np.cos(a), foot], tall, rng.uniform(1.5, 3.5)), foot + tall / 2)
        for _ in range(rng.integers(1, 4)):
            tunnel()
        if rng.random() < 0.3:
            z = rng.uniform(6, min(0.8 * h, 30))
            a, r = rng.uniform(0, 2 * np.pi), z * np.tan(np.deg2rad(rng.uniform(5, 45)))
            add("stope", rough_stope(rng, [r * np.sin(a), r * np.cos(a), z], rng.uniform(3, 9)), z)
    return out


def _view(rng, bin_deg):
    limit = rng.uniform(42, 66)
    g = np.arange(-int(70 / bin_deg), int(70 / bin_deg) + 1) * bin_deg + bin_deg / 2
    u, v = (a.ravel() for a in np.meshgrid(g, g))
    zen = np.hypot(u, v)
    form = rng.choice(["round", "square", "cut"], p=[0.5, 0.3, 0.2])
    if form == "square":
        d = muon.directions(u, v)
        with np.errstate(divide="ignore", invalid="ignore"):
            keep = (zen < 68) & (np.maximum(np.abs(d[:, 0]), np.abs(d[:, 1])) <= np.tan(np.deg2rad(limit - 8)) * d[:, 2])
    else:
        keep = zen <= limit
    if form == "cut":      # part of the view blocked
        a = rng.uniform(0, 2 * np.pi)
        keep &= u * np.sin(a) + v * np.cos(a) < rng.uniform(0.3, 0.8) * limit
    return u[keep], v[keep], zen[keep]


def simulate(seed, scene="shaft_tunnels", overburden=None, quantity=None, stress=1.0, bin_deg=2.0):
    """One map of a rough scene, in the layout muon.simulate returns."""
    rng = np.random.default_rng(seed)
    nominal = float(np.exp(rng.uniform(np.log(15), np.log(80)))) if overburden is None else overburden
    quantity = quantity or str(rng.choice(["flux_per_m2_s_sr", "rock_height_m"], p=[0.7, 0.3]))
    h = nominal * (1 + rng.uniform(-0.05, 0.05))
    voids = draw_voids(rng, h, scene)
    u, v, zen = _view(rng, bin_deg)
    sub = bin_deg * np.array([-0.34, 0, 0.34])
    du, dv = (a.ravel() for a in np.meshgrid(sub, sub))
    us, vs = u[:, None] + du, v[:, None] + dv
    d = muon.directions(us, vs)
    tx, ty = d[..., 0] / d[..., 2], d[..., 1] / d[..., 2]

    # Ground: a hillside in half the scenes, gentle relief, terraces, buildings.
    slope = np.tan(np.deg2rad(rng.uniform(5, 20))) if rng.random() < 0.5 else 0.0
    a = rng.uniform(0, 2 * np.pi)
    top = h / np.maximum(1 - slope * (tx * np.sin(a) + ty * np.cos(a)), 0.3)
    k = rng.normal(0, 0.8, (3, 2))
    rel = sum(rng.normal() * np.sin(q[0] * tx + q[1] * ty + rng.uniform(0, 6.28)) for q in k)
    top = top * (1 + stress * rng.uniform(0.3, 1) * (-0.05 + 0.2 * (rel - rel.min()) / np.ptp(rel)))
    sx, sy = tx * top, ty * top
    for _ in range(rng.integers(0, 3)):
        a = rng.uniform(0, 2 * np.pi)
        top = top + stress * rng.uniform(-1.2, 1.2) * (sx * np.sin(a) + sy * np.cos(a) > rng.uniform(-1, 1) * h)
    extra = np.zeros_like(sx)
    a = rng.uniform(0, np.pi / 2)
    bx, by = sx * np.cos(a) + sy * np.sin(a), sy * np.cos(a) - sx * np.sin(a)
    for _ in range(rng.integers(0, 10)):
        c, w = rng.uniform(-1.7, 1.7, 2) * h, rng.uniform(6, 22, 2)
        extra = np.where((np.abs(bx - c[0]) < w[0] / 2) & (np.abs(by - c[1]) < w[1] / 2),
                         np.maximum(extra, stress * rng.uniform(0.3, 1.8)), extra)

    # The detector's room.
    length, az = np.exp(rng.uniform(np.log(3), np.log(30))), rng.uniform(0, 180)
    room = {"azimuth": az, "length": length, "width": 2.6 * rng.uniform(0.85, 1.15), "height": 2.5 * rng.uniform(0.85, 1.15)}
    room["centre"] = _place(az, 0, rng.uniform(-0.3, 0.3) * length) + [0, 0, room["height"] / 2 - rng.uniform(0.4, 1.1)]
    slant = top / d[..., 2]
    own = muon.union_length([muon.box_interval(d, room)], slant)
    lost = [w["open"] * muon.union_length([muon.box_interval(d, p) for p in w["parts"]], slant) for w in voids]
    missing = np.minimum(sum(lost, np.zeros_like(slant)), 0.9 * slant)

    # Weak rock: bent steep planes, 5-20 % lighter, from below to the surface.
    loose = np.zeros_like(slant)
    count = rng.integers(1, 4) if scene == "weak_rock" else int(scene == "shaft_tunnels" and rng.random() < 0.25)
    for _ in range(count):
        az, lean, off = rng.uniform(0, 180), rng.uniform(-30, 30), rng.uniform(-0.6, 0.6) * h
        thick, light, z0 = rng.uniform(0.5, 3), rng.uniform(0.05, 0.2), 0.0
        for z1 in np.append(np.sort(rng.uniform(0.2, 0.9, 2)) * h, 3 * h):
            a, t = np.deg2rad(az), np.tan(np.deg2rad(lean + rng.normal(0, 6)))
            across = tx * np.cos(a) - ty * np.sin(a)
            # |across*z - off - t*(z - z0)| < thick/2 between z0 and z1
            q = across - t
            q = np.where(np.abs(q) < 1e-6, 1e-6, q)
            lo, hi = (off - t * z0 - thick / 2) / q, (off - t * z0 + thick / 2) / q
            lo, hi = np.maximum(np.minimum(lo, hi), z0), np.minimum(np.minimum(np.maximum(lo, hi), z1), top)
            loose += light * np.maximum(hi - lo, 0) / d[..., 2]
            off, z0 = off + t * (z1 - z0), z1

    density = rng.uniform(2.15, 2.18) * (1 + 0.015 * muon._smooth_field(rng, us, vs, 15))
    rock = np.maximum(slant - own - missing - loose + extra / d[..., 2], 0.5)
    zs = np.hypot(us, vs)
    true = muon.flux(zs, 100 * density * rock).mean(1)

    base = rng.uniform(0.015, 0.05) * (nominal / 27.5) ** 0.5 * (2 / bin_deg)
    rel_err = base * np.cos(np.deg2rad(zen)) ** -rng.uniform(1.5, 3.5)
    rim = muon.bin_edge_distance(u, v, bin_deg)
    worse = np.where(rim < 1.5 * bin_deg, rng.uniform(1.5, 4), np.where(rim < 2.5 * bin_deg, rng.uniform(1, 2), 1.0))
    syst = stress * rng.uniform(0.03, 0.05) * muon._smooth_field(rng, u, v, rng.uniform(12, 35))
    syst += rng.normal(0, 0.04) * (zen / 50) ** 2 + np.where(rim < 1.5 * bin_deg, rng.normal(0, 0.08), 0)
    rows = [np.interp(x, np.linspace(-3, 3, 121), gaussian_filter(rng.normal(size=121), 1.0) * 1.9)
            for x in (tx[:, 4], ty[:, 4])]
    syst += stress * rng.uniform(0, 0.015) * (rows[0] + rows[1])
    noisy = true * np.exp(syst + rel_err * worse * np.exp(rng.normal(0, 0.2)) * rng.normal(size=len(u)))
    value = noisy
    if quantity != "flux_per_m2_s_sr":
        value, power = muon.flux_to_height(noisy, zen, 2.18)
        rel_err = rel_err / np.abs(power)
    if quantity == "missing_rock_m":     # a survey of the ground is taken off
        cos = np.cos(np.deg2rad(zen))
        rel_err = rel_err * value / cos          # metres along the line of sight
        value = ((top + extra).mean(1) - value) / cos

    truth = []
    for w, path in zip(voids, lost):
        seen = (path * d[..., 2]).mean(1)
        mask = seen > 0.3
        truth.append({"kind": w["kind"], "mask": mask, "bins": int(mask.sum()), "height_m": w["height_m"],
                      "metres": float(np.percentile(seen[mask], 75)) if mask.any() else 0.0})
    return {"u": u, "v": v, "value": value, "rel_err": rel_err, "quantity": quantity, "overburden": nominal, "voids": truth}


# ---------------------------------------------------------------- comparison

OLD_FACTS = [(27.5, 1.0, "flux_per_m2_s_sr"), (17.5, 1.5, "flux_per_m2_s_sr"),
             (27.5, 1.0, "rock_height_m"), (27.5, 1.0, "flux_per_m2_s_sr")]


def make(seed, scene):
    if scene == "old_voids":
        h, dh, q = OLD_FACTS[seed % 4]
        return muon.simulate(seed, h, dh, q)
    if scene.startswith("empty"):
        return simulate(seed, "empty", stress=float(scene[-1]))
    return simulate(seed, scene)


def fields(sim):
    return [sim[k] for k in ("u", "v", "value", "rel_err", "quantity", "overburden")]


def one(job):
    """Run both finders on one map."""
    seed, scene = job
    sim = make(seed, scene)
    out = {"scene": scene, "depth": sim["overburden"],
           "voids": [{k: t[k] for k in ("kind", "bins", "metres")} for t in sim["voids"]]}
    for name, finder in (("old", muon), ("new", muon3d)):
        found = finder.find_voids(*fields(sim))
        hits, false, which = muon.score(found, sim)
        out[name] = {"count": len(found), "hits": hits, "false": false, "which": sorted(which)}
    return out


def paired(new, old, rng, draws=2000):
    """Difference of two ratios over the same maps, with a bootstrap error.
    Each argument is (number per map, total per map)."""
    (a, n), (b, m) = (tuple(np.asarray(x, float) for x in p) for p in (new, old))
    pick = rng.integers(0, len(a), (draws, len(a)))
    diff = a[pick].sum(1) / np.maximum(n[pick].sum(1), 1) - b[pick].sum(1) / np.maximum(m[pick].sum(1), 1)
    return {"difference": round(float(a.sum() / max(n.sum(), 1) - b.sum() / max(m.sum(), 1)), 3),
            "one_sigma": round(float(diff.std()), 3)}


def summary(rows, min_bins=10):
    """Rates for both finders. A void counts as visible from min_bins bins."""
    rng, maps = np.random.default_rng(1), np.ones(len(rows))
    out = {"maps": len(rows)}
    for key in ("count", "hits", "false"):
        n, o = ([r[w][key] for r in rows] for w in ("new", "old"))
        out[key + "_per_map"] = {"old": round(float(np.mean(o)), 3), "new": round(float(np.mean(n)), 3),
                                 **paired((n, maps), (o, maps), rng)}
    n, o = ([r[w]["false"] > 0 for r in rows] for w in ("new", "old"))
    out["maps_with_false_alarm"] = {"old": round(float(np.mean(o)), 3), "new": round(float(np.mean(n)), 3),
                                    **paired((n, maps), (o, maps), rng)}
    out["maps_with_false_alarm_by_depth"] = {}
    for a, b in DEPTHS:
        k = [i for i, r in enumerate(rows) if a <= r["depth"] < b]
        if k:
            out["maps_with_false_alarm_by_depth"][f"{a}-{b}"] = {
                "maps": len(k), "old": round(float(np.mean([o[i] for i in k])), 3), "new": round(float(np.mean([n[i] for i in k])), 3)}
    out["recall"] = {}
    for kind in ("all", "tunnel", "chamber", "stope", "shaft"):
        ids = [[k for k, t in enumerate(r["voids"]) if t["bins"] >= min_bins and kind in ("all", t["kind"])] for r in rows]
        total = np.array([len(i) for i in ids])
        if total.sum() == 0:
            continue
        n, o = ([len(set(i) & set(r[w]["which"])) for i, r in zip(ids, rows)] for w in ("new", "old"))
        out["recall"][kind] = {"voids": int(total.sum()), "old": round(sum(o) / int(total.sum()), 3),
                               "new": round(sum(n) / int(total.sum()), 3), **paired((n, total), (o, total), rng)}
    return out


SHIFTS = (-2.0, -1.0, 0.0, 1.0, 2.0, 4.0)     # added to every lead threshold
DEPTHS = ((0, 20), (20, 30), (30, 45), (45, 99))


def sweep(job):
    """False candidates on one empty tuning map at several lead thresholds."""
    sim = make(*job)
    raw = muon3d.raw_candidates(*fields(sim))
    counts = []
    for shift in SHIFTS:
        lead = {k: z + shift for k, z in muon3d.SETTINGS["lead_z"].items()}
        counts.append(len(muon3d.select(raw, sim["overburden"], dict(muon3d.SETTINGS, lead_z=lead))))
    return sim["overburden"], counts


def calibrate(maps=400, workers=5, first=300_000):
    """Share of void-free tuning maps with a false candidate, by threshold."""
    result = {"first_seed": first, "settings": muon3d.SETTINGS, "shifts": SHIFTS}
    with ProcessPoolExecutor(workers) as pool:
        for i, scene in enumerate(("empty_x1", "empty_x2")):
            got = list(pool.map(sweep, [(first + 10_000 * i + k, scene) for k in range(maps)], chunksize=4))
            depth, bad = np.array([g[0] for g in got]), np.array([g[1] for g in got]) > 0
            result[scene] = {"maps": maps, "maps_with_false_candidate": bad.mean(0).round(4).tolist()}
            for a, b in DEPTHS:
                k = (depth >= a) & (depth < b)
                result[scene][f"depth_{a}-{b}"] = {"maps": int(k.sum()), "share": bad[k].mean(0).round(4).tolist()}
            print(scene, json.dumps(result[scene], indent=1), flush=True)
    (OUT / "muon3d_calibration.json").write_text(json.dumps(result, indent=1) + "\n")


def compare(block=0, maps=240, workers=5):
    """Held-out block number `block`; each uses its own seeds."""
    first = HELD_OUT + 100_000 * block
    code = hashlib.sha256(Path(muon3d.__file__).read_bytes()).hexdigest()
    result = {"block": block, "first_seed": first, "settings": muon3d.SETTINGS, "finder_sha256": code}
    with ProcessPoolExecutor(workers) as pool:
        for i, scene in enumerate(SCENES):
            jobs = [(first + 10_000 * i + k, scene) for k in range(maps)]
            result[scene] = summary(list(pool.map(one, jobs, chunksize=4)))
            print(scene, json.dumps(result[scene]), flush=True)
    (OUT / f"muon3d_compare_{block}.json").write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=["calibrate", "compare"])
    p.add_argument("--block", type=int, default=0)
    p.add_argument("--maps", type=int)
    a = p.parse_args()
    if a.command == "compare":
        compare(a.block, a.maps or 240)
    else:
        calibrate(a.maps or 400)
