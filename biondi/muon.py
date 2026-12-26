"""Voids in muon count maps taken from underground: a simulator and a finder.

A map holds one value per 2 x 2 degree bin on equidistant axes: the zenith
angle is hypot(u, v), and u = zenith*sin(phi), v = zenith*cos(phi). The value
is a muon flux (less rock, higher) or a vertical-equivalent rock height (less
rock, lower).

Flux model: Gaisser's formula as modified by Guan and others (2015) for low
energy and large zenith angles, times the usual exp(h / (4900 + 750 E))
altitude factor, integrated above the energy needed to cross the rock. Energy
loss is a(E) + b*E for standard rock with a = 1.9 + 0.08 ln(E) MeV cm2/g and
b = 3.5e-6 cm2/g. All constants are from memory.

The finder turns either quantity into the vertical-equivalent rock height. In
that quantity a horizontal gap of thickness t lowers the map by t wherever it
is seen, so void shapes are flat patches and bands. The smooth ground, the
broad systematic errors and the buildings enter as correlated noise, the
detector's own room as a fitted shape, and candidates are picked one by one.

Everything works on plain arrays. Lengths are metres, angles degrees.
"""

import csv
from functools import lru_cache

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.ndimage import distance_transform_edt, gaussian_filter
from scipy.interpolate import RegularGridInterpolator

ALTITUDE = 400.0
DENSITY = 2.17
ROOM_WIDTH, ROOM_HEIGHT = 2.6, 2.5

# Finder settings, chosen on simulated maps with seeds below 100000.
SETTINGS = {
    "z_min": 6.5,          # least significance of a candidate
    "metres_min": 1.2,     # least missing rock, vertical-equivalent
    "max_candidates": 5,
    "max_zenith": 60.0,
    "edge_margin": 5.0,    # no candidate centre this close to the view edge
    "steps": 12,           # most shapes added to the model
}


# ---------------------------------------------------------------- flux model

def surface_spectrum(energy, zenith_deg, altitude=ALTITUDE):
    """Muon flux per m2, s, sr and GeV at the surface (modified Gaisser)."""
    c = np.cos(np.deg2rad(zenith_deg))
    p1, p2, p3, p4, p5 = 0.102573, -0.068287, 0.958633, 0.0407253, 0.817285
    cs = np.sqrt((c**2 + p1**2 + p2 * c**p3 + p4 * c**p5) / (1 + p1**2 + p2 + p4))
    e = energy
    low = (e * (1 + 3.64 / (e * cs**1.29))) ** -2.7
    kin = 1 / (1 + 1.1 * e * cs / 115) + 0.054 / (1 + 1.1 * e * cs / 850)
    return 1e4 * 0.14 * low * kin * np.exp(altitude / (4900 + 750 * e))


@lru_cache(maxsize=1)
def _flux_table():
    """ln flux on a grid of zenith and ln opacity (g/cm2)."""
    e = np.geomspace(0.15, 2e4, 1500)
    loss = (1.9 + 0.08 * np.log(e)) * 1e-3 + 3.5e-6 * e
    reach = np.concatenate([[0], np.cumsum(0.5 * (1 / loss[1:] + 1 / loss[:-1]) * np.diff(e))])
    zen = np.arange(0, 81, 2.0)
    lx = np.linspace(np.log(200.0), np.log(1e5), 200)
    out = np.empty((len(zen), len(lx)))
    for i, z in enumerate(zen):
        s = surface_spectrum(e, z)
        part = 0.5 * (s[1:] + s[:-1]) * np.diff(e)
        above = np.concatenate([np.cumsum(part[::-1])[::-1], [part[-1] * 0.1]])
        out[i] = np.interp(np.exp(lx), reach, np.log(above))
    return zen, lx, out


@lru_cache(maxsize=1)
def _flux_interp():
    zen, lx, tab = _flux_table()
    return RegularGridInterpolator((zen, lx), tab, bounds_error=False, fill_value=None)


def flux(zenith_deg, opacity):
    """Flux per m2, s and sr behind a given opacity (g/cm2) along the ray."""
    z, x = np.broadcast_arrays(zenith_deg, opacity)
    return np.exp(_flux_interp()((z, np.log(np.maximum(x, 200.0)))))


def flux_to_height(value, zenith_deg, density=DENSITY):
    """Vertical-equivalent rock height, and d ln(flux) / d ln(height)."""
    zen, lx, _ = _flux_table()
    f = _flux_interp()
    ln = np.log(value)
    lo = np.full(ln.shape, lx[0])
    hi = np.full(ln.shape, lx[-1])
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        more = f((zenith_deg, mid)) > ln
        lo = np.where(more, mid, lo)
        hi = np.where(more, hi, mid)
    x = 0.5 * (lo + hi)
    slope = (f((zenith_deg, x + 0.05)) - f((zenith_deg, x - 0.05))) / 0.1
    height = np.exp(x) * np.cos(np.deg2rad(zenith_deg)) / (100 * density)
    return height, slope


# ----------------------------------------------------------------- simulator

def directions(u, v):
    """Unit vectors (x along u, y along v, z up) for map positions."""
    zen = np.deg2rad(np.hypot(u, v))
    phi = np.arctan2(u, v)
    return np.stack([np.sin(zen) * np.sin(phi), np.sin(zen) * np.cos(phi), np.cos(zen)], -1)


def box_interval(d, box):
    """Where rays from the origin enter and leave a turned box or ellipsoid."""
    az, dip = np.deg2rad(box["azimuth"]), np.deg2rad(box.get("dip", 0.0))
    long = np.array([np.sin(az) * np.cos(dip), np.cos(az) * np.cos(dip), np.sin(dip)])
    side = np.array([np.cos(az), -np.sin(az), 0.0])
    axes = np.stack([long, side, np.cross(side, long)])
    half = np.array([box["length"], box["width"], box["height"]]) / 2
    c = axes @ np.asarray(box["centre"], float) / half
    q = d @ axes.T / half
    if box.get("round"):
        a, b, k = (q**2).sum(-1), q @ c, c @ c - 1
        root = np.sqrt(np.maximum(b**2 - a * k, 0))
        t0, t1 = (b - root) / a, (b + root) / a
    else:
        q = np.where(np.abs(q) < 1e-9, 1e-9, q)
        ta, tb = (c - 1) / q, (c + 1) / q
        t0, t1 = np.minimum(ta, tb).max(-1), np.maximum(ta, tb).min(-1)
    t0 = np.maximum(t0, 0)
    return t0, np.maximum(t1, t0)


def union_length(intervals, stop):
    """Length covered by a set of intervals per ray, cut at `stop`."""
    if not intervals:
        return np.zeros_like(stop)
    a = np.minimum(np.stack([i[0] for i in intervals]), stop)
    b = np.minimum(np.stack([i[1] for i in intervals]), stop)
    order = np.argsort(a, axis=0)
    a, b = np.take_along_axis(a, order, 0), np.take_along_axis(b, order, 0)
    total, end = np.zeros_like(stop), np.zeros_like(stop)
    for lo, hi in zip(a, b):
        total += np.maximum(hi - np.maximum(lo, end), 0)
        end = np.maximum(end, hi)
    return total


def random_voids(rng, count, overburden):
    """Tunnels, chambers and shafts at random places above the detector."""
    out = []
    h = overburden
    for _ in range(count):
        kind = rng.choice(["tunnel", "chamber", "shaft"], p=[0.5, 0.35, 0.15])
        z = rng.uniform(3.0, h - 3.0)
        r = z * np.tan(np.deg2rad(rng.uniform(0, 48)))
        a = rng.uniform(0, 2 * np.pi)
        box = {"kind": str(kind), "azimuth": rng.uniform(0, 180), "dip": 0.0,
               "centre": [r * np.sin(a), r * np.cos(a), z]}
        if kind == "tunnel":
            if out and rng.random() < 0.35:   # starts from an earlier void
                box["centre"] = [x + rng.uniform(-1, 1) for x in out[-1]["centre"]]
            box.update(length=rng.uniform(8, 60), width=rng.uniform(1, 3),
                       height=rng.uniform(1.5, 3), dip=rng.normal(0, 6))
            box["centre"][0] += 0.3 * box["length"] * rng.uniform(-1, 1) * np.sin(np.deg2rad(box["azimuth"]))
            box["centre"][1] += 0.3 * box["length"] * rng.uniform(-1, 1) * np.cos(np.deg2rad(box["azimuth"]))
        elif kind == "chamber":
            w = rng.uniform(2, 9)
            up = max(z, min(1.2 * w + 1, h - 3)) / z   # keep wide ones off the detector
            box["centre"] = [x * up for x in box["centre"]]
            box.update(length=w * rng.uniform(1, 1.8), width=w, height=rng.uniform(2, 5),
                       round=bool(rng.random() < 0.4))
        else:
            w = rng.uniform(1, 2.5)
            box.update(length=w, width=w, height=min(rng.uniform(4, 20), 2 * (h - z), 2 * (z - 2.6)))
            box["height"] = max(box["height"], 1.5)
        box["centre"] = [float(x) for x in box["centre"]]
        out.append(box)
    return out


def _smooth_field(rng, u, v, scale):
    """Unit-variance random field over the map, smooth over `scale` degrees."""
    k = rng.normal(0, 1 / scale, (60, 2))
    p = rng.uniform(0, 2 * np.pi, 60)
    return np.sqrt(2 / 60) * np.cos(np.multiply.outer(u, k[:, 0]) + np.multiply.outer(v, k[:, 1]) + p).sum(-1)


def simulate(seed, overburden=27.5, uncertainty=1.0, quantity="flux_per_m2_s_sr",
             voids=None, void_count=None, stress=1.0):
    """One simulated map with its truth.

    voids is a list of boxes, or None for void_count random ones. stress
    multiplies the surface relief, building mass and systematic error.
    """
    rng = np.random.default_rng(seed)
    h0 = overburden + rng.uniform(-1, 1) * uncertainty
    if voids is None:
        voids = random_voids(rng, rng.integers(1, 5) if void_count is None else void_count, h0)

    # Bins: a round view, or the square one of a flat tracking detector.
    limit = rng.uniform(42, 66)
    g = np.arange(-79, 80, 2.0)
    u, v = (a.ravel() for a in np.meshgrid(g, g))
    zen = np.hypot(u, v)
    keep = zen <= limit
    if rng.random() < 0.4:
        d = directions(u, v)
        t = np.tan(np.deg2rad(limit - 8))
        with np.errstate(divide="ignore", invalid="ignore"):
            keep = (zen < 68) & (np.maximum(np.abs(d[:, 0]), np.abs(d[:, 1])) <= t * d[:, 2])
    u, v, zen = u[keep], v[keep], zen[keep]

    sub = np.array([-0.67, 0.0, 0.67])
    du, dv = (a.ravel() for a in np.meshgrid(sub, sub))
    us, vs = u[:, None] + du, v[:, None] + dv
    zs = np.hypot(us, vs)
    d = directions(us, vs)
    tx, ty = d[..., 0] / d[..., 2], d[..., 1] / d[..., 2]

    # Uneven surface: a tilt plus long waves, scaled to -5..+15 % at most.
    tilt, bend = rng.normal(0, 1, 2), rng.normal(0, 0.5, 3)
    wave, phase = rng.uniform(0.4, 1.2, 2) * rng.choice([-1, 1], 2), rng.uniform(0, 6.28)
    rel = (tilt[0] * tx + tilt[1] * ty + bend[0] * tx**2 + bend[1] * tx * ty + bend[2] * ty**2
           + 0.7 * np.sin(wave[0] * tx + wave[1] * ty + phase))
    size = stress * rng.uniform(0.3, 1.0)
    rel = size * (-0.05 + 0.20 * (rel - rel.min()) / np.ptp(rel))
    top = h0 * (1 + rel - rel[np.argmin(zen)].mean())
    sx, sy = tx * top, ty * top
    # Terrace edges or retaining walls: sharp steps in the ground.
    for _ in range(rng.integers(0, 3)):
        a = rng.uniform(0, 2 * np.pi)
        beyond = sx * np.sin(a) + sy * np.cos(a) > rng.uniform(-1, 1) * h0
        top = top + stress * rng.uniform(-1.2, 1.2) * beyond

    # Buildings: areas of extra mass, as metres of rock, with streets between.
    extra = np.zeros_like(sx)
    street = np.deg2rad(rng.uniform(0, 90))
    bx, by = sx * np.cos(street) + sy * np.sin(street), sy * np.cos(street) - sx * np.sin(street)
    for _ in range(rng.integers(0, 10)):
        cx, cy = rng.uniform(-1.7, 1.7, 2) * h0
        wx, wy = rng.uniform(6, 22, 2)
        inside = (np.abs(bx - cx) < wx / 2) & (np.abs(by - cy) < wy / 2)
        extra = np.where(inside, np.maximum(extra, stress * rng.uniform(0.3, 1.8)), extra)

    # The detector's own room.
    length = np.exp(rng.uniform(np.log(3), np.log(30)))
    floor = -rng.uniform(0.4, 1.1)
    turn = rng.uniform(0, 180)
    along, across = rng.uniform(-0.3, 0.3) * length, rng.uniform(-0.5, 0.5)
    a = np.deg2rad(turn)
    room = {"azimuth": turn, "length": length, "width": ROOM_WIDTH * rng.uniform(0.85, 1.15),
            "height": ROOM_HEIGHT * rng.uniform(0.85, 1.15)}
    room["centre"] = [along * np.sin(a) + across * np.cos(a), along * np.cos(a) - across * np.sin(a),
                      floor + room["height"] / 2]

    slant = top / d[..., 2]
    own = box_interval(d, room)
    parts = [box_interval(d, b) for b in voids]
    empty_own = union_length([own], slant)
    empty = union_length([own] + parts, slant)
    rock = (slant - empty + extra / d[..., 2])
    density = rng.uniform(2.15, 2.18) * (1 + 0.015 * _smooth_field(rng, us, vs, 15))
    true = flux(zs, 100 * density * np.maximum(rock, 0.5)).mean(1)

    # Errors: counting noise, smooth systematics and poor edge bins.
    rel_err = rng.uniform(0.015, 0.05) * np.cos(np.deg2rad(zen)) ** -rng.uniform(1.5, 3.5)
    rim = bin_edge_distance(u, v)
    worse = np.where(rim < 3, rng.uniform(1.5, 4), np.where(rim < 5, rng.uniform(1, 2), 1.0))
    syst = stress * rng.uniform(0.03, 0.05) * _smooth_field(rng, u, v, rng.uniform(12, 35))
    syst = syst + rng.normal(0, 0.04) * (zen / 50) ** 2 + np.where(rim < 3, rng.normal(0, 0.08), 0)
    # Detector planes with uneven strips leave rows and columns in the map.
    rows = [np.interp(x, np.linspace(-3, 3, 121), gaussian_filter(rng.normal(size=121), 1.0) * 1.9)
            for x in (tx[:, 4], ty[:, 4])]
    syst = syst + stress * rng.uniform(0, 0.015) * (rows[0] + rows[1])
    actual = rel_err * worse * np.exp(rng.normal(0, 0.2))   # stated errors are estimates
    noisy = true * np.exp(syst + actual * rng.normal(size=len(u)))
    value = noisy
    if quantity == "rock_height_m":
        value, slope = flux_to_height(noisy, zen, 2.18)
        rel_err = rel_err / np.abs(slope)

    truth = []
    for b, p in zip(voids, parts):
        seen = union_length([p], slant) * d[..., 2]
        lost = seen.mean(1)
        mask = lost > 0.3
        truth.append(dict(b, mask=mask, bins=int(mask.sum()),
                          metres=float(np.percentile(lost[mask], 75)) if mask.any() else 0.0))
    return {"u": u, "v": v, "value": value, "rel_err": rel_err, "quantity": quantity,
            "overburden": overburden, "voids": truth, "room": room,
            "missing": ((empty - empty_own) * d[..., 2]).mean(1)}


# -------------------------------------------------------------------- finder

def bin_edge_distance(u, v, bin_deg=2.0):
    """Distance in degrees from each bin to the nearest place with no data."""
    i = np.rint((u - u.min()) / bin_deg).astype(int) + 1
    j = np.rint((v - v.min()) / bin_deg).astype(int) + 1
    grid = np.zeros((i.max() + 2, j.max() + 2), bool)
    grid[i, j] = True
    return bin_deg * distance_transform_edt(grid)[i, j]


def _soft(x, half, blur):
    """Flat top of half-width `half` with sides blurred over `blur`."""
    return 0.5 * (np.tanh((half - x) / blur) + np.tanh((half + x) / blur))


def room_shapes(u, v, height_above=1.75):
    """Vertical-equivalent gap of the detector's room, in metres, for a set
    of axis directions and half-lengths."""
    zen = np.deg2rad(np.hypot(u, v))
    tx, ty = np.tan(zen) * np.sin(np.arctan2(u, v)), np.tan(zen) * np.cos(np.arctan2(u, v))
    out = []
    for az in np.deg2rad(np.arange(0, 180, 10)):
        s = np.abs(tx * np.sin(az) + ty * np.cos(az)) + 1e-6
        t = np.abs(tx * np.cos(az) - ty * np.sin(az)) + 1e-6
        for half in (1.7, 3.0, 6.0, 15.0):
            out.append(np.minimum(height_above, np.minimum(ROOM_WIDTH / 2 / t, half / s)))
    return np.array(out)


def void_shapes(u, v, max_zenith):
    """Library of void outlines: long bands, short bands and round patches."""
    zen = np.deg2rad(np.hypot(u, v))
    phi = np.arctan2(u, v)
    tx, ty = np.tan(zen) * np.sin(phi), np.tan(zen) * np.cos(phi)
    shapes, info = [], []
    # A straight level tunnel at height z covers |x - offset| < width/2 at x/z.
    for az in np.arange(0, 180, 12):
        a = np.deg2rad(az)
        across = np.rad2deg(np.arctan(tx * np.cos(a) - ty * np.sin(a)))
        for mid in np.arange(-50, 51, 4):
            for width in (5, 10, 18):
                shapes.append(_soft(across - mid, width / 2, 1.2))
                info.append(("long", width))
    edge = max_zenith - 4
    for step, half_len, half_wid, turns in ((4, 3, 3, 1), (4, 5.5, 5.5, 1), (6, 9, 9, 1),
                                            (6, 12, 3.5, 6), (8, 18, 6, 6)):
        g = np.arange(-60, 61, step)
        for cu in g:
            for cv in g:
                if np.hypot(cu, cv) > edge:
                    continue
                for k in range(turns):
                    a = np.pi * k / turns
                    s = (u - cu) * np.sin(a) + (v - cv) * np.cos(a)
                    t = (u - cu) * np.cos(a) - (v - cv) * np.sin(a)
                    if turns == 1:
                        shapes.append(_soft(np.hypot(s, t), half_len, 1.2))
                    else:
                        shapes.append(_soft(s, half_len, 1.2) * _soft(t, half_wid, 1.2))
                    info.append(("round" if turns == 1 else "short", 2 * half_wid))
    shapes = np.array(shapes)
    ok = (shapes > 0.5).sum(1) >= 5
    return shapes[ok], [i for i, k in zip(info, ok) if k]


def background_covariance(u, v, overburden):
    """Covariance of ln(height) from ground, systematics and buildings."""
    r2 = (u[:, None] - u) ** 2 + (v[:, None] - v) ** 2
    cov = 0.05**2 * np.exp(-r2 / (2 * 32.0**2)) + 0.015**2 * np.exp(-r2 / (2 * 14.0**2))
    cov += (0.45 / overburden) ** 2 * np.exp(-np.sqrt(r2) / 9.0)
    x, y = u / 50, v / 50
    q = x**2 + y**2
    for sd, f in ((0.3, np.ones_like(x)), (0.1, x), (0.1, y), (0.06, q), (0.06, x * y),
                  (0.06, x**2 - y**2), (0.04, q**2)):
        cov += sd**2 * np.outer(f, f)
    return cov


def _extent(u, v, w):
    """Long and short width and direction of a weighted patch of bins."""
    w = w / w.sum()
    du, dv = u - (w * u).sum(), v - (w * v).sum()
    cov = np.array([[(w * du * du).sum(), (w * du * dv).sum()], [(w * du * dv).sum(), (w * dv * dv).sum()]])
    val, vec = np.linalg.eigh(cov)
    wide = np.sqrt(12 * np.maximum(val, 0.3))
    return {"long_deg": round(float(wide[1]), 1), "short_deg": round(float(wide[0]), 1),
            "direction_deg": round(float(np.rad2deg(np.arctan2(vec[0, 1], vec[1, 1])) % 180), 1)}


def raw_candidates(u, v, value, rel_err, quantity, overburden, settings=SETTINGS):
    """All shapes that lower the rock height, strongest first, unfiltered."""
    s = settings
    u, v, value, rel_err = (np.asarray(a, float) for a in (u, v, value, rel_err))
    ok = np.isfinite(u) & np.isfinite(v) & np.isfinite(value) & (value > 0)
    ok &= np.hypot(u, v) <= s["max_zenith"]
    u, v, value, rel_err = u[ok], v[ok], value[ok], rel_err[ok]
    zen = np.hypot(u, v)
    good = np.isfinite(rel_err) & (rel_err > 0)
    if not good.all():
        order = np.argsort(zen[good])
        rel_err = np.where(good, rel_err, np.interp(zen, zen[good][order], rel_err[good][order]))

    if quantity == "rock_height_m":
        height, err = value, rel_err
    elif quantity == "flux_per_m2_s_sr":
        height, slope = flux_to_height(value, zen)
        err = rel_err / np.abs(slope)
    else:
        raise ValueError(f"unknown quantity {quantity!r}")
    rim = bin_edge_distance(u, v)
    err = np.hypot(err, 0.004) * np.where(rim < 3, 3.5, np.where(rim < 5, 1.6, 1.0))
    # Gross outliers against the neighbours lose weight.
    y = np.log(height / overburden)
    near = (np.abs(u[:, None] - u) < 3) & (np.abs(v[:, None] - v) < 3)
    med = np.array([np.median(y[n]) for n in near])
    err = np.maximum(err, np.abs(y - med) / 4)

    shapes, info = void_shapes(u, v, zen.max())
    rooms = room_shapes(u, v)
    bare = background_covariance(u, v, overburden)
    low = cholesky(bare + np.diag(err**2), lower=True, overwrite_a=True, check_finite=False)

    # One metre of missing vertical rock lowers ln(height) by 1/overburden.
    def white(a):
        return solve_triangular(low, a, lower=True, check_finite=False)

    wy = white(y)
    wt = white(-shapes.T / overburden).T
    wr = white(-rooms.T / overburden).T
    prior = 1 / 0.35   # the room's size is known to about a third

    def fit(chosen):
        """Best room and the joint amplitudes for the chosen shapes."""
        best = None
        cols = wt[chosen]
        for k in range(len(wr)):
            a = np.zeros((len(y) + 1, 1 + len(chosen)))
            a[:-1, 0], a[-1, 0] = wr[k], prior
            a[:-1, 1:] = cols.T
            b = np.append(wy, prior)
            n = a.T @ a
            x = np.linalg.solve(n, a.T @ b)
            chi = b @ b - x @ (a.T @ b)
            if best is None or chi < best[0]:
                best = (chi, k, x, a, b, n)
        return best

    chosen, picks = [], []
    for _ in range(s["steps"]):
        chi, k, x, a, b, n = fit(chosen)
        left = (b - a @ x)[:-1]
        # Each trial shape is scored after refitting the room and earlier shapes.
        cross = wt @ a[:-1]
        power = (wt**2).sum(1) - (cross * np.linalg.solve(n, cross.T).T).sum(1)
        power = np.maximum(power, 1e-3 * (wt**2).sum(1))
        z = (wt @ left) / np.sqrt(power)
        z[chosen] = 0
        j = int(np.argmax(np.abs(z)))
        if abs(z[j]) < 3.5:
            break
        chosen.append(j)
        picks.append((float(z[j]), float(z[j] / np.sqrt(power[j]))))

    # Local significance of missing rock, from the map less all but the voids.
    chi, k, x, a, b, n = fit(chosen)
    voids_only = np.array([m if p[0] > 0 else 0 for p, m in zip(picks, x[1:])])
    others = -x[0] * rooms[k] / overburden
    for p, m, j in zip(picks, x[1:], chosen):
        if p[0] < 0:
            others = others - m * shapes[j] / overburden
    void_part = -(voids_only[:, None] * shapes[chosen]).sum(0) / overburden if chosen else 0 * y
    w = white(y - others - void_part)
    smooth = bare @ solve_triangular(low.T, w, lower=False, check_finite=False)
    drop = (others + smooth - y) * overburden   # metres of missing rock
    i = np.rint((u - u.min()) / 2).astype(int)
    jv = np.rint((v - v.min()) / 2).astype(int)
    num, den = np.zeros((2, i.max() + 1, jv.max() + 1))
    weight = 1 / (err * overburden) ** 2
    num[i, jv], den[i, jv] = drop * weight, weight
    local = (gaussian_filter(num, 1.3) / np.sqrt(gaussian_filter(den, 1.3) + 1e-12))[i, jv]

    out = []
    for (zj, mj), m, j in zip(picks, x[1:], chosen):
        if zj <= 0:
            continue
        inner = (shapes[j] > 0.7) & (rim > s["edge_margin"])
        if not inner.any():
            continue
        at = np.where(inner)[0]
        near = (u[at][:, None] - u[at]) ** 2 + (v[at][:, None] - v[at]) ** 2 < 6.0**2
        score = (near * local[at]).sum(1) / np.sqrt(near.sum(1))
        top = near[int(np.argmax(score))]
        w = np.maximum(local[at], 0.01) * top
        cu, cv = (w * u[at]).sum() / w.sum(), (w * v[at]).sum() / w.sum()
        out.append({"u": round(float(cu), 1), "v": round(float(cv), 1), "significance": round(zj, 2),
                    "missing_rock_m": round(mj, 2), "joint_m": round(float(m), 2),
                    "shape": info[j][0], "bins": int((shapes[j] > 0.5).sum()),
                    "extent": _extent(u, v, shapes[j] * (shapes[j] > 0.5)),
                    "footprint": shapes[j] > 0.3, "_u": u, "_v": v})
    return out


def select(raw, settings=SETTINGS):
    """Filter by strength and keep one candidate per separate void."""
    s = settings
    kept, areas = [], []
    for c in sorted(raw, key=lambda c: -c["significance"]):
        if c["significance"] < s["z_min"] or min(c["missing_rock_m"], c["joint_m"]) < s["metres_min"]:
            continue
        uu, vv = c["_u"], c["_v"]
        same = any((np.hypot(uu[f] - c["u"], vv[f] - c["v"]) < 4.0).any() for f in areas)
        areas.append(c["footprint"])
        if same:
            continue
        kept.append({k: x for k, x in c.items() if k not in ("footprint", "_u", "_v")})
    return kept[: s["max_candidates"]]


def find_voids(u, v, value, rel_err, quantity, overburden, settings=SETTINGS):
    """At most five candidate voids, strongest first."""
    return select(raw_candidates(u, v, value, rel_err, quantity, overburden, settings), settings)


# --------------------------------------------------------- scoring and files

def score(candidates, sim, reach=3.0):
    """Hits on separate voids, false alarms, and which voids were hit."""
    hit, false = set(), 0
    for c in candidates:
        on = [k for k, t in enumerate(sim["voids"]) if t["mask"].any() and
              np.hypot(sim["u"][t["mask"]] - c["u"], sim["v"][t["mask"]] - c["v"]).min() <= reach]
        new = [k for k in on if k not in hit]
        if new:
            hit.add(new[0])
        elif not on:
            false += 1
    return len(hit), false, hit


def read_map(path):
    """u, v, value and rel_err columns of a map file; blanks become NaN."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))

    def num(text):
        try:
            return float(text)
        except (TypeError, ValueError):
            return np.nan
    return tuple(np.array([num(r[c]) for r in rows]) for c in ("u_deg", "v_deg", "value", "rel_err"))


def write_map(path, sim):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["u_deg", "v_deg", "value", "rel_err"])
        for row in zip(sim["u"], sim["v"], sim["value"], sim["rel_err"]):
            w.writerow([f"{x:.6g}" for x in row])
