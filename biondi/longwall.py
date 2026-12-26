"""Preset test for ground over an active longwall panel, from coherence maps.

A longwall face leaves a void a few hundred metres wide. The roof falls in
behind it and the surface drops by metres within weeks. Between two radar
passes 12 days apart that much motion scrambles the phase, so the coherence
of the pair falls over the mined strip. The test asks whether coherence fell
more over the mapped panel than over unmined ground that looked the same the
year before.

Everything here works on plain arrays so it can be tested without any
satellite data. Coordinates are map eastings and northings in metres.
"""

import numpy as np


def rect_mask(east, north, origin, azimuth_deg, along, half_width):
    """Pixels inside a rectangle laid along a panel.

    origin is the midpoint of the panel's starting end. azimuth_deg is the
    direction of mining, clockwise from grid north. along is (near, far)
    distance from the origin in that direction.
    """
    a = np.deg2rad(azimuth_deg)
    de = east - origin[0]
    dn = north - origin[1]
    s = de * np.sin(a) + dn * np.cos(a)
    t = de * np.cos(a) - dn * np.sin(a)
    return (s >= along[0]) & (s <= along[1]) & (np.abs(t) <= half_width)


def rect_centre(origin, azimuth_deg, along):
    a = np.deg2rad(azimuth_deg)
    m = 0.5 * (along[0] + along[1])
    return origin[0] + m * np.sin(a), origin[1] + m * np.cos(a)


def origin_for_centre(centre, azimuth_deg, along):
    a = np.deg2rad(azimuth_deg)
    m = 0.5 * (along[0] + along[1])
    return centre[0] - m * np.sin(a), centre[1] - m * np.cos(a)


def control_centres(target_centre, step, radius, exclude_box):
    """Grid of control centres within radius of the target, outside a box.

    exclude_box is (east_min, east_max, north_min, north_max). The grid is
    anchored on whole multiples of step, so it does not depend on the target.
    """
    e0, n0 = target_centre
    es = np.arange(np.ceil((e0 - radius) / step), np.floor((e0 + radius) / step) + 1) * step
    ns = np.arange(np.ceil((n0 - radius) / step), np.floor((n0 + radius) / step) + 1) * step
    out = []
    for e in es:
        for n in ns:
            if np.hypot(e - e0, n - n0) > radius:
                continue
            if exclude_box[0] <= e <= exclude_box[1] and exclude_box[2] <= n <= exclude_box[3]:
                continue
            out.append((float(e), float(n)))
    return out


def area_stats(base, mine, mask, min_valid=0.9):
    """Mean coherence before and during mining inside one rectangle.

    base and mine are stacks (pair, row, col) with NaN where a pair has no
    data. Returns None when too few pixels are valid in either stack.
    """
    n = int(mask.sum())
    if n == 0:
        return None
    b = base[:, mask]
    m = mine[:, mask]
    if np.isfinite(b).mean() < min_valid or np.isfinite(m).mean() < min_valid:
        return None
    b = float(np.nanmean(b))
    m = float(np.nanmean(m))
    return {"pixels": n, "base": b, "mine": m, "drop": m - b}


def score(target, controls, match=(0.05, 0.10), min_controls=30, alpha=0.05):
    """Rank the target's coherence change among matched controls.

    A control is matched when its coherence before mining is within the
    tolerance of the target's. The first tolerance that gives enough controls
    is used. p is the share of controls whose coherence fell at least as far
    as the target's, counting the target itself.
    """
    for tol in match:
        used = [c for c in controls if abs(c["base"] - target["base"]) <= tol]
        if len(used) >= min_controls:
            break
    else:
        return {"result": "no result", "reason": "too few matched controls",
                "matched": len(used), "tolerance": tol}
    drops = np.array([c["drop"] for c in used])
    p = float((1 + (drops <= target["drop"]).sum()) / (1 + len(drops)))
    passed = bool(p <= alpha and target["drop"] < 0)
    return {"result": "pass" if passed else "fail", "p": p, "tolerance": tol,
            "matched": len(used), "target": target,
            "control_drop_median": float(np.median(drops)),
            "control_drop_5pct": float(np.quantile(drops, 0.05))}
