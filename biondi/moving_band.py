"""Find ground where lost coherence moves steadily along a line, as it does over a working longwall.

Input is a stack of coherence maps from consecutive passes. Rain, crops and
ploughing lower coherence over whole fields at once, and an open pit keeps it
low in one place. A coal face moves a few metres a day along a straight panel,
so each stretch of ground is disturbed in turn and then recovers.

For a trial start, direction and speed, let M[i, k] be the loss at the i-th
place along the line in the k-th pair. The score is the mean of the diagonal
(the place the face has reached) less the mean of the far corners (the same
places well before and well after). Nothing here needs a map of the mines.
"""

import numpy as np
from scipy.ndimage import median_filter, uniform_filter

CELL = 3            # pixels averaged into one cell, 120 m for 40 m pixels
STEPS = 8           # pairs in a track, about three months
GAP = 3             # pairs away from the diagonal before a corner counts
AZIMUTHS = np.arange(0, 360, 15)
SPEEDS = np.array([50, 80, 110, 145, 185, 230])   # metres per pair of 12 days


def block_mean(a, n=CELL):
    """Mean of n x n blocks, NaN when over half a block is missing."""
    h, w = a.shape[-2] // n * n, a.shape[-1] // n * n
    b = a[..., :h, :w].reshape(*a.shape[:-2], h // n, n, w // n, n)
    ok = np.isfinite(b)
    count = ok.sum((-3, -1))
    total = np.where(ok, b, 0).sum((-3, -1))
    return np.where(count * 2 > n * n, total / np.maximum(count, 1), np.nan)


def losses(stack, wide=41):
    """Loss of coherence per cell and pair, against the cell's own usual level and the pair's level nearby."""
    c = block_mean(np.asarray(stack, "float32"))
    land = np.isfinite(c).all(0)
    c = np.where(land, c, np.nan)
    usual = np.nanpercentile(np.where(land, c, 0), 75, axis=0)
    drop = np.where(land, usual - c, 0).astype("float32")
    # The level nearby: a wide median, on every fourth cell for speed.
    out = np.empty_like(drop)
    for k, d in enumerate(drop):
        small = median_filter(d[::4, ::4], size=max(3, wide // 4))
        near = np.kron(small, np.ones((4, 4), "float32"))[: d.shape[0], : d.shape[1]]
        out[k] = d - near
    return np.where(land, out, 0), land, usual


def shifted(a, dr, dc):
    """a moved so that out[r, c] = a[r + dr, c + dc]; zero outside."""
    out = np.zeros_like(a)
    h, w = a.shape
    if abs(dr) >= h or abs(dc) >= w:
        return out
    out[max(0, -dr): h - max(0, dr), max(0, -dc): w - max(0, dc)] = \
        a[max(0, dr): h - max(0, -dr), max(0, dc): w - max(0, -dc)]
    return out


def path(azimuth, speed, cell_m, steps=STEPS):
    """Cell offsets (row, column) of the face at each pair. Rows run south."""
    a = np.deg2rad(azimuth)
    s = speed * np.arange(steps) / cell_m
    return np.rint(-s * np.cos(a)).astype(int), np.rint(s * np.sin(a)).astype(int)


def search(loss, cell_m, steps=STEPS, azimuths=AZIMUTHS, speeds=SPEEDS, least=0.12, order=None):
    """Best score per cell over all tracks that start there, with the track that gave it.

    A track counts only if at least three quarters of its steps lost `least`.
    order, if given, shuffles the pairs; used to see what chance gives.
    """
    x = np.stack([uniform_filter(a, 3) for a in loss])      # about the width of a panel
    if order is not None:
        x = x[order]
    n, shape = len(x), x.shape[1:]
    best = np.full(shape, -1.0, "float32")
    track = np.zeros(shape + (3,), "int16")
    total = np.concatenate([np.zeros((1,) + shape, "float32"), np.cumsum(x, 0)])
    for ia, az in enumerate(azimuths):
        for iv, speed in enumerate(speeds):
            dr, dc = path(az, speed, cell_m, steps)
            for start in range(n - steps + 1):
                on = np.zeros(shape, "float32")
                deep = np.zeros(shape, "int8")
                off = np.zeros(shape, "float32")
                many = 0
                for i in range(steps):
                    here = shifted(x[start + i], dr[i], dc[i])
                    on += here
                    deep += here > least
                    lo, hi = max(0, i - GAP + 1), min(steps, i + GAP)   # pairs close to the diagonal
                    rest = (total[start + lo] - total[start]) + (total[start + steps] - total[start + hi])
                    off += shifted(rest, dr[i], dc[i])
                    many += lo + steps - hi
                score = on / steps - off / many
                score[deep * 4 < 3 * steps] = -1
                better = score > best
                best[better] = score[better]
                track[better] = ia, iv, start
    return best, track


def pick(best, track, cell_m, apart=1500, count=20, floor=0.0, azimuths=AZIMUTHS, speeds=SPEEDS, steps=STEPS):
    """Strongest tracks first, none within `apart` metres of a stronger one, measured between track middles."""
    order = np.argsort(best, axis=None)[::-1]
    out = []
    for j in order[:20000]:
        r, c = np.unravel_index(j, best.shape)
        if best[r, c] <= floor or len(out) >= count:
            break
        ia, iv, start = track[r, c]
        dr, dc = path(azimuths[ia], speeds[iv], cell_m, steps)
        mid = np.array([r + dr[-1] / 2, c + dc[-1] / 2])
        if any(np.hypot(*(mid - o["mid"])) * cell_m < apart for o in out):
            continue
        out.append({"score": float(best[r, c]), "mid": mid, "start_cell": (int(r), int(c)),
                    "end_cell": (int(r + dr[-1]), int(c + dc[-1])), "azimuth": int(azimuths[ia]),
                    "metres_per_pair": int(speeds[iv]), "first_pair": int(start)})
    return out


# ---------------------------------------------------------------- second look

def sample(loss, rows, cols):
    """Loss at fractional cell positions for every pair, bilinear. Shape (pair,) + rows.shape."""
    r0, c0 = np.floor(rows).astype(int), np.floor(cols).astype(int)
    fr, fc = (rows - r0).astype("float32"), (cols - c0).astype("float32")
    h, w = loss.shape[1:]
    inside = (r0 >= 0) & (c0 >= 0) & (r0 < h - 1) & (c0 < w - 1)
    r, c = np.clip(r0, 0, h - 2), np.clip(c0, 0, w - 2)
    v = (loss[:, r, c] * (1 - fr) * (1 - fc) + loss[:, r + 1, c] * fr * (1 - fc)
         + loss[:, r, c + 1] * (1 - fr) * fc + loss[:, r + 1, c + 1] * fr * fc)
    return np.where(inside, v, 0), inside


def band_fit(loss, cell_m, origin, azimuth, speeds, shifts, widths, tails, first, last, margin=3):
    """Correlation between what happened around a line and a moving band, for each trial band.

    The patch reaches 700 m to either side of the line and past both ends, and
    `margin` pairs before and after, so still or wide or repeated losses count
    against the band. origin is the face (row, column) at the middle of pair
    `first` for a band of the first trial speed's start.
    """
    a = np.deg2rad(azimuth)
    lo, hi = max(0, first - margin), min(len(loss), last + 1 + margin)
    run = max(speeds) * (last - first)
    s = np.arange(-600, run + 601, 100.0)
    q = np.arange(-700, 701, 100.0)
    S, Q = np.meshgrid(s, q, indexing="ij")
    rows = origin[0] - (S * np.cos(a) - Q * np.sin(a)) / cell_m
    cols = origin[1] + (S * np.sin(a) + Q * np.cos(a)) / cell_m
    m, inside = sample(loss[lo:hi], rows, cols)
    if inside.mean() < 0.9:
        return -1.0, None, 0.0
    m = np.clip(m, -0.1, None)
    t = np.arange(lo, hi)[:, None, None]
    z = (m - m.mean()).ravel()
    norm = np.linalg.norm(z)
    best = (-1.0, None, 0.0)
    live = (t >= first) & (t <= last)
    for speed in speeds:
        for shift in shifts:
            face = speed * (t - first) + shift
            for tail in tails:
                along = (S <= face + speed / 2) & (S >= face - tail)
                for width in widths:
                    b = (along & live & (np.abs(Q) <= width / 2)).astype("float32")
                    y = (b - b.mean()).ravel()
                    d = np.linalg.norm(y)
                    if d == 0:
                        continue
                    r = float(z @ y / (d * norm))
                    if r > best[0]:
                        best = (r, (speed, shift, width, tail), float(m[b > 0].mean() - m[b == 0].mean()))
    return best


def refine(loss, cell_m, cand, steps=STEPS, azimuths=AZIMUTHS):
    """Improve one candidate and lengthen it in time while the band keeps explaining the patch."""
    n = len(loss)
    first, last = cand["first_pair"], cand["first_pair"] + steps - 1
    r0, c0 = cand["start_cell"]
    v0, az0 = cand["metres_per_pair"], cand["azimuth"]
    grid = dict(shifts=(-150, 0, 150, 300), widths=(250, 350, 450), tails=(150, 300, 450))
    best = None
    for side in (-240, -120, 0, 120, 240):
        for turn in (-10, -5, 0, 5, 10):
            a = np.deg2rad(az0 + turn)
            o = (r0 + side * np.sin(a) / cell_m, c0 + side * np.cos(a) / cell_m)
            r, p, depth = band_fit(loss, cell_m, o, az0 + turn, [v0 * f for f in (.5, .7, .85, 1, 1.15, 1.3)],
                                   first=first, last=last, **grid)
            if best is None or r > best["r"]:
                best = {"r": r, "origin": o, "azimuth": az0 + turn, "fit": p, "depth": depth}
    if best["fit"] is None:
        return dict(cand, r=-1.0)
    speed, shift, width, tail = best["fit"]
    a = np.deg2rad(best["azimuth"])
    o = (best["origin"][0] - shift * np.cos(a) / cell_m, best["origin"][1] + shift * np.sin(a) / cell_m)
    return dict(cand, r=best["r"], depth=best["depth"], azimuth=float(best["azimuth"] % 360), width=width, tail=tail,
                metres_per_pair=float(speed), pairs=(int(first), int(last)),
                line=[[float(x) for x in o],
                      [float(o[0] - speed * (last - first) * np.cos(a) / cell_m),
                       float(o[1] + speed * (last - first) * np.sin(a) / cell_m)]])


# ----------------------------------------------------------------- following

def follow(loss, cell_m, line, azimuth, reach=4000, cost=0.12, tail=3, fastest=3, step=100.0):
    """Follow a band along its line for as long as it lasts, pauses and changes of pace allowed.

    The face may stand still or advance up to `fastest` steps a pair, never
    back. Each pair on the path earns the loss in the `tail` steps behind the
    face, less that of the ground on both sides and less `cost`. The best path
    is found exactly. Returns the total earned, the distance covered, the pairs
    it lasted, and r: the correlation of the whole patch with that path.
    """
    a = np.deg2rad(azimuth)
    mid = np.mean(line, axis=0)
    s = np.arange(-reach, reach + 1, step)
    q = np.arange(-700, 701, 100.0)
    S, Q = np.meshgrid(s, q, indexing="ij")
    m, inside = sample(loss, mid[0] - (S * np.cos(a) - Q * np.sin(a)) / cell_m,
                       mid[1] + (S * np.sin(a) + Q * np.cos(a)) / cell_m)
    m = np.clip(m, -0.1, None)
    centre, sides = np.abs(q) <= 200, np.abs(q) >= 500
    d = m[:, :, centre].mean(2) - np.maximum(m[:, :, sides].mean(2), 0)
    d[:, ~inside[:, centre].all(1)] = -1
    run = np.cumsum(np.pad(d, ((0, 0), (tail, 0))), axis=1)
    gain = (run[:, tail:] - run[:, :-tail]) / tail - cost        # (pair, place of the face)
    n, w = gain.shape
    total, back = np.zeros((n, w)), np.full((n, w), -1)
    total[0] = gain[0]
    for k in range(1, n):
        ways = np.full((fastest + 1, w), -np.inf)
        for j in range(fastest + 1):
            ways[j, j:] = total[k - 1, : w - j]
        go = ways.argmax(0)
        prior = ways.max(0)
        total[k] = gain[k] + np.maximum(prior, 0)
        back[k] = np.where(prior > 0, go, -1)
    k, i = np.unravel_index(total.argmax(), total.shape)
    earned, faces = float(total[k, i]), {}
    while True:
        faces[int(k)] = int(i)
        if k == 0 or back[k, i] < 0:
            break
        i, k = i - back[k, i], k - 1
    ks = sorted(faces)
    lo, hi = max(0, ks[0] - 3), min(n, ks[-1] + 4)
    near = (s >= s[faces[ks[0]]] - 900) & (s <= s[faces[ks[-1]]] + 600)
    b = np.zeros((hi - lo, w, len(q)))
    for k in ks:
        b[k - lo][max(0, faces[k] - tail): faces[k] + 1] = (np.abs(q) <= 200)
    x, y = m[lo:hi][:, near].ravel(), b[:, near].ravel()
    x, y = x - x.mean(), y - y.mean()
    r = float(x @ y / (np.linalg.norm(x) * np.linalg.norm(y) + 1e-9))
    at = lambda j: [float(mid[0] - s[j] * np.cos(a) / cell_m), float(mid[1] + s[j] * np.sin(a) / cell_m)]
    return {"earned": earned, "metres": float(s[faces[ks[-1]]] - s[faces[ks[0]]]), "lasted": len(ks),
            "whole_r": r, "whole_pairs": (ks[0], ks[-1]), "path": [at(faces[k]) for k in ks]}
