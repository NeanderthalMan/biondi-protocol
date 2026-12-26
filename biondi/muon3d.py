"""Second muon void finder: fits solid shapes instead of flat patches.

Each void is one solid (a shaft, a tunnel or a chamber) standing in the rock,
and the missing rock in every direction is the ray's path through it. The
shapes have no built-in size: a solid twice as large at twice the distance
looks the same and only lengthens every path by two. So shapes are described
with their centre at height 1, and the fitted amplitude is the real height in
metres if the void is empty. That is also why one map cannot tell an empty
void from a larger, more distant one that is partly filled.

The vertical-equivalent rock height falls linearly with missing rock, so the
fit works on that height, not on its logarithm. Ground, broad errors and
buildings are correlated noise, as in biondi/muon.py, with wider priors for
hillsides. Planes of weak rock and patches of extra mass can be fitted too,
and are never reported as voids.
"""

from functools import lru_cache

import numpy as np
from scipy.linalg import cholesky, solve_triangular

from biondi import muon

SETTINGS = {
    # A map must first show one clear void, the lead. Its bar sets the rate of
    # false candidates on empty maps. Weaker companions are listed only then.
    "lead_z": {"tunnel": 8.5, "shaft": 6.0, "chamber": 6.0},
    "shallow_tunnel_z": 12.0,  # lead bar for tunnels under 20 m of rock or less,
                               # easing to the one above at 30 m: buildings loom larger
    "lead_over_mass": 1.0,   # and it must beat the strongest false mass patch
    "lead_margin": 10.0,     # chi2 by which a lead tunnel must beat a weak plane
    "z_min": 4.5,            # least significance of a companion
    "metres_min": 1.0,       # least peak missing rock, vertical-equivalent
    "max_candidates": 5,
    "max_zenith": 60.0,
    "edge_margin": 5.0,
    "objects": 9,            # most solids in the model
    "add_z": 4.5,            # a solid must gain this much to enter the model
    "shape_error": 0.2,      # misfit allowed near a fitted solid
    "weak_rock_margin": 0.0,  # the same for a companion
    "height_max": 0.9,       # highest middle of a void, as a share of the depth
    "rough": (1.0, 1.4, 2.0, 2.8, 4.0),   # trial strengths of the ground clutter
}
# Solid: tx, ty (tangent of direction to the centre), azimuth, dip, ln length,
# ln width, ln height. The fit may move them by about this much from the library.
SPREAD = np.array([0.06, 0.06, 8.0, 6.0, 0.4, 0.3, 0.3])
STEP = np.array([0.02, 0.02, 1.5, 1.5, 0.08, 0.08, 0.08])


# -------------------------------------------------------------------- shapes

def sub_rays(u, v, bin_deg):
    """Directions of nine rays per bin, spread a little past the bin's edge
    to stand for the detector's blur, scaled to unit height."""
    s = bin_deg * np.array([-0.36, 0.0, 0.36])
    du, dv = (a.ravel() for a in np.meshgrid(s, s))
    d = muon.directions(u[:, None] + du, v[:, None] + dv)
    return d / d[..., 2:]


def solid_path(rays, p, roll=0.0, top=None):
    """Vertical-equivalent path through a solid whose centre is at height 1.

    rays have unit vertical part, so a length along them is already vertical.
    """
    az, dip = np.deg2rad(p[2]), np.deg2rad(p[3])
    along = np.array([np.sin(az) * np.cos(dip), np.cos(az) * np.cos(dip), np.sin(dip)])
    side = np.array([np.cos(az), -np.sin(az), 0.0])
    up = np.cross(side, along)
    if roll:
        r = np.deg2rad(roll)
        side, up = side * np.cos(r) + up * np.sin(r), up * np.cos(r) - side * np.sin(r)
    half = np.exp(np.asarray(p[4:7])) / 2
    axes = np.stack([along, side, up]) / half[:, None]
    c = axes @ np.array([p[0], p[1], 1.0])
    lo, hi = 0.0, np.inf if top is None else top
    for k in range(3):
        q = rays[..., 0] * axes[k, 0] + rays[..., 1] * axes[k, 1] + axes[k, 2]
        q = np.where(np.abs(q) < 1e-6, 1e-6, q)
        a, b = (c[k] - 1) / q, (c[k] + 1) / q
        lo, hi = np.maximum(lo, np.minimum(a, b)), np.minimum(hi, np.maximum(a, b))
    return np.maximum(hi - lo, 0).mean(-1)


def library():
    """Starting solids: (kind, parameters, roll)."""
    out = []
    ln, tan = np.log, lambda a: np.tan(np.deg2rad(a))
    # Tunnels crossing the whole view.
    for az in np.arange(0, 180, 12):
        a = np.deg2rad(az)
        for off in np.arange(-56, 57, 4):
            t = tan(off)
            for w in (0.12, 0.25, 0.5):
                out.append(("tunnel", (t * np.cos(a), -t * np.sin(a), az, 0, ln(40), ln(w), ln(w)), 0))
    # Tunnels that end inside the view, and chambers.
    g = np.arange(-56, 57, 8)
    for cu in g:
        for cv in g:
            zen = np.hypot(cu, cv)
            if zen > 58:
                continue
            tx, ty = (tan(zen) * x for x in (np.sin(np.arctan2(cu, cv)), np.cos(np.arctan2(cu, cv))))
            for az in np.arange(0, 180, 30):
                for length, w in ((0.6, 0.15), (1.2, 0.2), (1.2, 0.4)):
                    out.append(("tunnel", (tx, ty, az, 0, ln(length), ln(w), ln(w)), 0))
    g = np.arange(-56, 57, 5)
    for cu in g:
        for cv in g:
            zen = np.hypot(cu, cv)
            if zen > 58:
                continue
            tx, ty = (tan(zen) * x for x in (np.sin(np.arctan2(cu, cv)), np.cos(np.arctan2(cu, cv))))
            for w in (0.12, 0.25, 0.5):
                out.append(("chamber", (tx, ty, 0, 0, ln(w), ln(w), ln(0.6 * w)), 0))
    # Upright shafts beside the detector: seen from zenith angle `inner` (the
    # top) to `outer` (the foot), a streak pointing at the zenith.
    for az in np.arange(0, 360, 15):
        for inner in (3, 10, 20, 30):
            for outer in (25, 40, 55, 75):
                if outer < inner + 12:
                    continue
                high, low = 1 / tan(inner), 1 / tan(outer)
                mid = (high + low) / 2
                for spread in (8, 16, 30):
                    w = 2 * tan(spread / 2) / mid
                    r = 1 / mid
                    a = np.deg2rad(az)
                    out.append(("shaft", (r * np.sin(a), r * np.cos(a), az, 90, ln((high - low) / mid), ln(w), ln(w)), 0))
    # Shafts more or less overhead.
    for cu in np.arange(-20, 21, 5):
        for cv in np.arange(-20, 21, 5):
            for w in (0.12, 0.25, 0.5):
                for length in (0.7, 1.3, 1.8):
                    out.append(("shaft", (tan(cu), tan(cv), 0, 90, ln(length), ln(w), ln(w)), 0))
    # Planes of weak rock through the full depth; the surface is at height 2.
    for az in np.arange(0, 180, 12):
        a = np.deg2rad(az)
        for lean in (-30, -15, 0, 15, 30):
            for foot in np.arange(-0.8, 0.81, 0.16):   # crossing at detector level
                t = foot + tan(lean)
                for w in (0.05, 0.15):
                    out.append(("weak", (t * np.cos(a), -t * np.sin(a), az, 0, ln(60), ln(w), ln(60)), lean))
    return out


def _path(rays, solid):
    kind, p, roll = solid
    return solid_path(rays, p, roll, 2.0 if kind == "weak" else None)


@lru_cache(maxsize=2)
def _master(bin_deg, u0, v0):
    """Library paths on every bin a map with this grid could have."""
    n = int(62 / bin_deg) + 1
    g = bin_deg * np.arange(-n, n + 1)
    u, v = (a.ravel() for a in np.meshgrid(g + u0, g + v0, indexing="ij"))
    keep = np.hypot(u, v) <= 61
    solids = library()
    rays = sub_rays(u[keep], v[keep], bin_deg).astype(np.float32)[:, [0, 2, 4, 6, 8]]
    table = np.zeros((len(solids), len(u)), np.float32)
    table[:, keep] = np.array([_path(rays, s) for s in solids], np.float32)
    return solids, table, n


def _library_on(u, v, bin_deg):
    u0, v0 = (round(float(np.median((x + bin_deg / 2) % bin_deg - bin_deg / 2)), 3) for x in (u, v))
    solids, table, n = _master(round(bin_deg, 3), u0, v0)
    i, j = np.rint((u - u0) / bin_deg).astype(int) + n, np.rint((v - v0) / bin_deg).astype(int) + n
    return solids, table[:, i * (2 * n + 1) + j]


# --------------------------------------------------------------------- input

def bin_size(u, v):
    steps = np.concatenate([np.diff(np.unique(np.round(x, 3))) for x in (u, v)])
    steps = steps[steps > 0.2]
    return float(np.median(steps))


def _merge(u, v, y, err, bin_deg):
    """Average blocks of 2 x 2 bins."""
    i, j = (np.floor((x - x.min()) / bin_deg / 2 + 0.01).astype(int) for x in (u, v))
    _, inv = np.unique(i * 10000 + j, return_inverse=True)
    w = 1 / err**2
    total = np.bincount(inv, w)
    first = np.zeros(len(total), int)
    first[inv] = np.arange(len(u))
    uu = u.min() + (2 * i[first] + 0.5) * bin_deg
    vv = v.min() + (2 * j[first] + 0.5) * bin_deg
    full = np.bincount(inv) >= 3
    return uu[full], vv[full], (np.bincount(inv, w * y) / total)[full], (1 / np.sqrt(total))[full], 2 * bin_deg


def prepare(u, v, value, err, quantity, overburden, settings=SETTINGS):
    """Turn a map into relative rock height with errors and edge distances.

    err is relative for flux and rock height, and in metres along the line of
    sight for missing_rock_m.
    """
    u, v, value, err = (np.asarray(a, float) for a in (u, v, value, err))
    ok = np.isfinite(u) & np.isfinite(v) & np.isfinite(value) & (np.hypot(u, v) <= settings["max_zenith"])
    if quantity != "missing_rock_m":
        ok &= value > 0
    u, v, value, err = u[ok], v[ok], value[ok], err[ok]
    zen = np.hypot(u, v)
    good = np.isfinite(err) & (err > 0)
    if not good.any():
        raise ValueError("no usable errors in the map")
    order = np.argsort(zen[good])
    err = np.where(good, err, np.interp(zen, zen[good][order], err[good][order]))
    if quantity == "flux_per_m2_s_sr":
        height, slope = muon.flux_to_height(value, zen)
        y, err = height / overburden - 1, np.hypot(err / np.abs(slope), 0.004) * height / overburden
    elif quantity == "rock_height_m":
        y, err = value / overburden - 1, np.hypot(err, 0.004) * value / overburden
    elif quantity == "missing_rock_m":
        c = np.cos(np.deg2rad(zen)) / overburden
        y, err = -value * c, np.hypot(err * c, 0.004)
    else:
        raise ValueError(f"unknown quantity {quantity!r}")
    size = bin_size(u, v)
    if size < 1.6:
        u, v, y, err, size = _merge(u, v, y, err, size)
    rim = muon.bin_edge_distance(u, v, size)
    err = err * np.where(rim < 1.5 * size, 3.5, np.where(rim < 2.5 * size, 1.6, 1.0))
    med = np.array([np.median(y[(np.abs(u - a) < 1.5 * size) & (np.abs(v - b) < 1.5 * size)]) for a, b in zip(u, v)])
    return u, v, y, np.maximum(err, np.abs(y - med) / 4), rim, size


def background(u, v, overburden):
    """Covariance of the relative rock height without voids, in two parts:
    broad ground and systematics, and clutter (buildings, terraces, detector)."""
    r2 = (u[:, None] - u) ** 2 + (v[:, None] - v) ** 2
    clutter = 0.015**2 * np.exp(-r2 / (2 * 14.0**2)) + (0.45 / overburden) ** 2 * np.exp(-np.sqrt(r2) / 9.0)
    cov = 0.05**2 * np.exp(-r2 / (2 * 32.0**2))
    x, y = u / 50, v / 50
    q = x**2 + y**2
    for sd, f in ((0.4, np.ones_like(x)), (0.4, x), (0.4, y), (0.2, q), (0.2, x * y), (0.2, x**2 - y**2),
                  (0.1, x * q), (0.1, y * q), (0.1, x**3 - 3 * x * y**2), (0.1, 3 * x**2 * y - y**3), (0.05, q**2)):
        cov += sd**2 * np.outer(f, f)
    return cov, clutter, np.sqrt(r2)


# ----------------------------------------------------------------------- fit

class _Fit:
    """A map, its library and the solids chosen so far."""

    def __init__(self, u, v, y, err, rim, size, overburden, quantity, settings):
        self.u, self.v, self.y, self.err, self.rim, self.h, self.s = u, v, y, err, rim, overburden, settings
        self.rays = sub_rays(u, v, size)
        self.solids, self.table = _library_on(u, v, size)
        seen = (self.table > 0.3 * self.table.max(1, keepdims=True) + 1e-9).sum(1) * size**2 >= 20
        self.solids, self.table = [s for s, k in zip(self.solids, seen) if k], self.table[seen]
        self.kind = np.array([s[0] for s in self.solids])
        self.rooms = muon.room_shapes(u, v)
        self.room_mean, self.room_sd = (0.5, 0.5) if quantity == "missing_rock_m" else (1.0, 0.35)
        self.broad, self.clutter, self.dist = background(u, v, overburden)
        self.rough = 1.0
        self.cov = self.broad + self.clutter
        self.near = np.exp(-self.dist**2 / (2 * 2.5**2))
        self.near /= self.near.sum(1, keepdims=True)
        self.objects = []      # [kind, parameters, roll, library parameters]
        self.amps = np.zeros(0)
        self.room = 0
        self.factor()

    def shape(self, o):
        return _path(self.rays, (o[0], o[1], o[2]))

    def factor(self, skip=None):
        """Noise model, with extra noise around the solids fitted so far."""
        cov = self.cov + np.diag(self.err**2)
        for k, (o, a) in enumerate(zip(self.objects, self.amps)):
            if k != skip:
                d = self.s["shape_error"] * np.abs(a) / self.h * (self.near @ self.shape(o))
                cov += d[:, None] * d * np.exp(-self.dist / 6.0)
        low = cholesky(cov, lower=True, overwrite_a=True, check_finite=False)
        if skip is None:
            self.low = low
        return low

    def white(self, a, low=None):
        return solve_triangular(self.low if low is None else low, a, lower=True, check_finite=False)

    def linear(self, shapes, low=None, pick_room=True):
        """Joint amplitudes of room and solids. Returns chi2, amplitudes,
        their covariance, and the design matrix and data with the room prior."""
        w = self.white(np.column_stack([self.y, *(-s / self.h for s in shapes)]), low)
        rooms = self.white(-self.rooms.T / self.h, low) if pick_room else self.white(-self.rooms[[self.room]].T / self.h, low)
        b = np.append(w[:, 0], self.room_mean / self.room_sd)
        best = None
        for k in range(rooms.shape[1]):
            a = np.zeros((len(b), 1 + len(shapes)))
            a[:-1, 0], a[-1, 0], a[:-1, 1:] = rooms[:, k], 1 / self.room_sd, w[:, 1:]
            n = a.T @ a + 1e-9 * np.eye(a.shape[1])
            x = np.linalg.solve(n, a.T @ b)
            chi = b @ b - x @ (a.T @ b)
            if best is None or chi < best[0]:
                best = (chi, x, n, a, b, k)
        if pick_room:
            self.room = best[5]
        return best

    def refine(self, rounds=3):
        """Move all solids together towards the best fit (damped Gauss-Newton
        with a pull back to the library shape)."""
        shapes = [self.shape(o) for o in self.objects]
        chi, x, *_ = self.linear(shapes)
        best = chi + self.pull(self.objects)
        damp = 1.0
        for _ in range(rounds):
            cols, sizes = [], []
            for o, s, a in zip(self.objects, shapes, x[1:]):
                for k in range(7):
                    q = np.array(o[1], float)
                    q[k] += STEP[k]
                    d = (self.shape([o[0], q, o[2]]) - s) / STEP[k] * SPREAD[k]
                    cols.append(-a * d / self.h)
                    sizes.append((np.asarray(o[1])[k] - o[3][k]) / SPREAD[k])
            _, _, _, a, b, _ = self.linear(shapes, pick_room=False)
            j = np.zeros((len(b), a.shape[1] + len(cols)))
            j[:, : a.shape[1]] = a
            j[:-1, a.shape[1]:] = self.white(np.column_stack(cols))
            left = b - a @ x
            n, g = j.T @ j, j.T @ left
            lead = a.shape[1]
            idx = np.arange(lead, len(g))
            n[idx, idx] += damp
            g[idx] -= np.array(sizes)
            n[np.diag_indices_from(n)] += 1e-9
            move = np.clip(np.linalg.solve(n, g)[lead:], -1.5, 1.5).reshape(-1, 7) * SPREAD
            for shrink in (1.0, 0.3):
                trial = [[o[0], self.legal(o[0], o[1] + shrink * m), o[2], o[3]] for o, m in zip(self.objects, move)]
                ts = [self.shape(o) for o in trial]
                if min(t.max() for t in ts) <= 0:
                    continue
                chi, tx, *_ = self.linear(ts, pick_room=False)
                cost = chi + self.pull(trial)
                if cost < best - 0.1:
                    best, self.objects, shapes, x = cost, trial, ts, tx
                    break
            else:
                break
        self.amps = x[1:]
        return shapes

    def judge_clutter(self):
        """Set the clutter strength to the likeliest for this map. Fitted
        patches of extra mass are clutter themselves, so they are let go."""
        self.mass = self.excess_mass()
        keep = [k for k, o in enumerate(self.objects) if o[0] != "extra" and self.amps[k] > 0]
        self.objects, self.amps = [self.objects[k] for k in keep], self.amps[keep]
        shapes, best = [self.shape(o) for o in self.objects], None
        for rough in self.s["rough"]:
            self.cov = self.broad + rough**2 * self.clutter
            low = self.factor()
            chi = self.linear(shapes, low, pick_room=False)[0]
            cost = chi + 2 * np.log(np.diag(low)).sum()
            if best is None or cost < best[0]:
                best = (cost, rough)
        self.rough = best[1]
        self.cov = self.broad + self.rough**2 * self.clutter
        self.amps = self.linear(shapes, self.factor(), pick_room=False)[1][1:]
        return shapes

    def excess_mass(self):
        """Significance of each fitted patch of extra mass, strongest first.
        Only the ground makes these, so they show how large its false
        features are on this map."""
        shapes = [self.shape(o) for o in self.objects]
        if not shapes:
            return []
        chi, x, n, *_ = self.linear(shapes, pick_room=False)
        z = x / np.sqrt(np.diag(np.linalg.inv(n)))
        return sorted((float(-q) for q, o in zip(z[1:], self.objects) if q < 0), reverse=True)

    def weak_margin(self, k, shapes, low):
        """How much worse (chi2) a plane of weak rock fits than void k, when
        both are free to move from their library shapes."""
        rest = [s for i, s in enumerate(shapes) if i != k]
        chi, x, n, a, b, _ = self.linear(rest, low, pick_room=False)
        left = (b - a @ x)[:-1]
        weak = np.flatnonzero(self.kind == "weak")
        wt = self.white(-self.table[weak].T / self.h, low)
        cross = wt.T @ a[:-1]
        full = (wt**2).sum(0)
        power = np.maximum(full - (cross * np.linalg.solve(n, cross.T).T).sum(1), 0.02 * full + 1e-20)
        z = left @ wt / np.sqrt(power)
        best = np.inf
        for j in np.argsort(-z)[:2]:
            kind, p, roll = self.solids[weak[j]]
            trial = _Swap(self, rest, low, [kind, np.array(p, float), roll, np.array(p, float)])
            best = min(best, trial.cost)
        own = _Swap(self, rest, low, self.objects[k])
        return float(best - own.cost)

    @staticmethod
    def pull(objects):
        return sum((((np.asarray(o[1]) - o[3]) / SPREAD) ** 2).sum() for o in objects)

    @staticmethod
    def legal(kind, p):
        p = np.array(p, float)
        if kind == "shaft":     # the foot stays above the detector's level
            p[4] = min(p[4], np.log(1.94))
        if kind == "weak":
            p[4], p[6] = np.log(60), np.log(60)
        return p

    def grow(self):
        """Add solids one at a time while they pay for themselves."""
        negative_ok = (self.kind == "chamber") | (self.kind == "tunnel")
        for _ in range(self.s["objects"]):
            shapes = [self.shape(o) for o in self.objects]
            chi, x, n, a, b, _ = self.linear(shapes)
            left = (b - a @ x)[:-1]
            wt = solve_triangular(self.low.astype(np.float32), -self.table.T / np.float32(self.h),
                                  lower=True, check_finite=False)
            cross = wt.T @ a[:-1].astype(np.float32)
            full = (wt**2).sum(0)
            power = full - (cross * np.linalg.solve(n, cross.T).T).sum(1)
            z = (left.astype(np.float32) @ wt) / np.sqrt(np.maximum(power, 0.02 * full + 1e-20))
            z = np.where((z < 0) & ~negative_ok, 0, z)
            j = int(np.argmax(np.abs(z)))
            if abs(z[j]) < self.s["add_z"]:
                break
            kind, p, roll = self.solids[j]
            if z[j] < 0:
                kind = "extra"
            p = np.array(p, float)
            self.objects = self.objects + [[kind, p, roll, p.copy()]]
            self.refine()
            self.factor()
        return self


class _Swap:
    """One solid refined with all others held in shape, for a fixed noise."""

    def __init__(self, fit, rest, low, o, rounds=3):
        def cost(q):
            s = fit.shape(q)
            chi, x, *more = fit.linear(rest + [s], low, pick_room=False)
            return chi + fit.pull([q]) + (1e6 if x[-1] <= 0 else 0), s, x, more
        self.cost, s, x, more = cost(o)
        for _ in range(rounds):
            cols = []
            for k in range(7):
                p = np.array(o[1], float)
                p[k] += STEP[k]
                cols.append(-x[-1] * (fit.shape([o[0], p, o[2]]) - s) / STEP[k] * SPREAD[k] / fit.h)
            a, b = more[1], more[2]
            j = np.zeros((len(b), a.shape[1] + 7))
            j[:, :-7] = a
            j[:-1, -7:] = fit.white(np.column_stack(cols), low)
            n, g = j.T @ j + 1e-9 * np.eye(j.shape[1]), j.T @ (b - a @ x)
            n[np.arange(-7, 0), np.arange(-7, 0)] += 1.0
            g[-7:] -= (np.asarray(o[1]) - o[3]) / SPREAD
            move = np.clip(np.linalg.solve(n, g)[-7:], -1.5, 1.5) * SPREAD
            for shrink in (1.0, 0.3):
                q = [o[0], fit.legal(o[0], o[1] + shrink * move), o[2], o[3]]
                got = cost(q)
                if got[0] < self.cost - 0.1:
                    o = q
                    self.cost, s, x, more = got
                    break
            else:
                break


def _axis(o):
    """Points along a solid's axis as map positions."""
    p = o[1]
    if o[0] == "chamber":
        s = np.zeros(1)
    else:
        s = np.linspace(-0.5, 0.5, 161) * min(np.exp(p[4]), 8.0)
    az, dip = np.deg2rad(p[2]), np.deg2rad(p[3])
    x = p[0] + s * np.sin(az) * np.cos(dip)
    y = p[1] + s * np.cos(az) * np.cos(dip)
    z = 1 + s * np.sin(dip)
    ok = z > 0.05
    zen = np.rad2deg(np.arctan2(np.hypot(x, y), z))[ok]
    phi = np.arctan2(x, y)[ok]
    return zen * np.sin(phi), zen * np.cos(phi)


def raw_candidates(u, v, value, err, quantity, overburden, settings=SETTINGS):
    """Every fitted void with its joint significance, strongest first."""
    f = _Fit(*prepare(u, v, value, err, quantity, overburden, settings), overburden, quantity, settings).grow()
    if not f.objects:
        return []
    shapes = f.judge_clutter()
    out = []
    for k, o in enumerate(f.objects):
        if o[0] == "weak" or f.amps[k] <= 0:
            continue
        # Its own allowance for shape error must not count against it.
        low = f.factor(skip=k)
        chi, x, n, a, b, _ = f.linear(shapes, low, pick_room=False)
        sd = np.sqrt(np.linalg.inv(n)[k + 1, k + 1])
        z, amp = x[k + 1] / sd, x[k + 1]
        if z < 3 or shapes[k].max() <= 0:
            continue
        margin = f.weak_margin(k, shapes, low) if o[0] == "tunnel" else np.inf
        # Where along the axis is the loss clearest? Take off all but this solid.
        others = -x[0] * f.rooms[f.room] / f.h - sum((m * s / f.h for i, (m, s) in enumerate(zip(x[1:], shapes)) if i != k), 0 * f.y)
        whole = f.white(f.y - others + amp * shapes[k] / f.h, low)
        smooth = f.cov @ solve_triangular(low.T, whole, lower=False, check_finite=False)
        drop = others + smooth - f.y
        noise = f.err**2 + sum(((f.s["shape_error"] * f.amps[i] / f.h * shapes[i]) ** 2 for i in range(len(shapes)) if i != k), 0 * f.y)
        own = shapes[k] > 0.4 * shapes[k].max()
        au, av = _axis(o)
        if o[0] == "chamber":
            w = own * np.maximum(shapes[k], 0)
            au, av = np.array([(w * f.u).sum() / w.sum()]), np.array([(w * f.v).sum() / w.sum()])
        r2 = (au[:, None] - f.u) ** 2 + (av[:, None] - f.v) ** 2
        near = (r2 < 5.0**2) * own / noise
        local = (near * drop).sum(1) / np.sqrt(near.sum(1) + 1e-12)
        nearest = r2.argmin(1)
        inside = (f.rim[nearest] > f.s["edge_margin"]) & (r2.min(1) < 9)
        out.append({"kind": o[0], "significance": float(z), "weak_margin": margin, "clutter": f.rough, "mass_z": f.mass[0] if f.mass else 0.0, "peak_m": float(amp * shapes[k].max()),
                    "amp": float(amp), "amp_sd": float(sd), "solid": o[1], "axis": (au, av), "local": local,
                    "inside": inside, "footprint": own, "map": (f.u, f.v), "shape": shapes[k]})
    return sorted(out, key=lambda c: -c["significance"])


def _height(c, overburden):
    """Height above the detector, if the void is empty and roughly as tall as
    it is wide, and a range that allows filling and other proportions."""
    slack = {"shaft": 1.5, "tunnel": 2.0, "chamber": 2.2}[c["kind"]]
    err = 2 * c["amp_sd"] / c["amp"]
    lo = c["amp"] * max(1 - err, 0.3) / slack
    hi = min(c["amp"] * (1 + err) * slack, overburden)
    return {"best": round(float(min(c["amp"], overburden)), 1), "range": [round(float(min(lo, hi)), 1), round(float(hi), 1)],
            "constrained": bool(hi / max(lo, 0.1) < 3),
            "note": "height of the solid's middle; near and small looks like far and large if partly filled"}


def _is_lead(c, s, overburden):
    bar = s["lead_z"][c["kind"]]
    if c["kind"] == "tunnel":
        bar += (s["shallow_tunnel_z"] - 8.5) * np.clip((30 - overburden) / 10, 0, 1)
    return (c["significance"] >= max(bar, s["lead_over_mass"] * c["mass_z"])
            and c["weak_margin"] >= s["lead_margin"])


def select(raw, overburden, settings=SETTINGS):
    """Filter by strength, drop likely weak rock and repeats, place centres.
    Returns nothing unless at least one candidate passes as a lead."""
    s, kept, taken = settings, [], []
    for c in raw:
        z = c["significance"]
        if z < s["z_min"] or c["peak_m"] < s["metres_min"] or not c["inside"].any():
            continue
        # No void is higher than the surface, whatever its size.
        if c["amp"] - 2 * c["amp_sd"] > s["height_max"] * overburden or c["weak_margin"] < s["weak_rock_margin"]:
            continue
        u, v = c["map"]
        au, av = c["axis"]
        free = c["inside"].copy()
        for f in taken:     # stay clear of stronger voids already listed
            free &= ((au[:, None] - u[f]) ** 2 + (av[:, None] - v[f]) ** 2).min(1) > 3.0**2
        if not free.any():
            continue
        best = int(np.argmax(np.where(free, c["local"], -np.inf)))
        if taken and c["local"][best] < 2.5:
            continue
        taken.append(c["footprint"])
        kept.append({"u": round(float(au[best]), 1), "v": round(float(av[best]), 1), "significance": round(z, 2),
                     "kind": c["kind"], "lead": bool(_is_lead(c, s, overburden)), "missing_rock_m": round(c["peak_m"], 2), "height_m": _height(c, overburden),
                     "extent": muon._extent(u, v, c["shape"] * c["footprint"]),
                     "clutter": c["clutter"],
                     "weak_rock_margin": round(min(c["weak_margin"], 999.0), 1)})
    return kept[: s["max_candidates"]] if any(c["lead"] for c in kept) else []


def find_voids(u, v, value, err, quantity, overburden, settings=SETTINGS):
    """At most five candidate voids, strongest first."""
    return select(raw_candidates(u, v, value, err, quantity, overburden, settings), overburden, settings)
