"""Find working longwall faces by scoring every path a face could take across a stack of coherence losses.

Second search, written after test 24. moving_band.py keeps 80 promising starts and
improves them; here nothing is dropped early. The scene is turned to each heading, each
pair is scored for a panel-sized patch that lost more than the ground beside, ahead and
behind it, and the best path through time is found exactly by dynamic programming.
"""
import numpy as np
from scipy.ndimage import uniform_filter

from biondi.moving_band import sample

STEP = 100.0                       # metres between places on the turned grid
HEADINGS = np.arange(0, 180, 10)   # each is also run backwards
FASTEST = 3                        # steps a pair, 300 m in 12 days; two pauses in a row are not allowed
COST = 1.5                         # what a pair must earn, in units of the noise nearby
TOP, BOTTOM = 4.0, -2.0            # no single pair decides
REST, SPREAD = 1.0, 2.0            # weight of what the same place loses at other times
AROUND = 41                        # places across the window that sets the noise, about 4 km


def turned(shape, cell_m, heading):
    """Fractional rows and columns of a grid whose first axis runs along the heading."""
    a = np.deg2rad(heading)
    h, w = shape[0] * cell_m / 2, shape[1] * cell_m / 2
    along = abs(h * np.cos(a)) + abs(w * np.sin(a))
    across = abs(h * np.sin(a)) + abs(w * np.cos(a))
    S, Q = np.meshgrid(np.arange(-along, along, STEP), np.arange(-across, across, STEP), indexing="ij")
    return (shape[0] / 2 - .5 - (S * np.cos(a) - Q * np.sin(a)) / cell_m,
            shape[1] / 2 - .5 + (S * np.sin(a) + Q * np.cos(a)) / cell_m)


def moved(a, ds, dq=0):
    """out[s, q] = a[s + ds, q + dq], edges repeated."""
    n, m = a.shape
    return a[np.clip(np.arange(n) + ds, 0, n - 1)][:, np.clip(np.arange(m) + dq, 0, m - 1)]


def contrast(m, ok, usual_loss=0, spread=0):
    """How far the 300 m behind the face stands out from its surroundings, in noise units, for each place of the face."""
    box = uniform_filter(m, (3, 3), mode="nearest")
    patch = moved(box, -1)
    beside = np.maximum(moved(patch, 0, 5), 0) + np.maximum(moved(patch, 0, -5), 0)
    ahead, behind = np.maximum(moved(box, 4), 0), np.maximum(moved(box, -7), 0)
    c = np.where(ok, patch - .25 * beside - .25 * ahead - .25 * behind - REST * usual_loss - SPREAD * spread, 0)
    many = np.maximum(uniform_filter(ok.astype("float32"), AROUND, mode="constant"), .05)
    mean = uniform_filter(c, AROUND, mode="constant") / many
    var = uniform_filter(c * c, AROUND, mode="constant") / many - mean ** 2
    z = (c - mean) / np.sqrt(np.maximum(var, 1e-4))
    return np.where(ok, np.clip(z, BOTTOM, TOP), BOTTOM).astype("float32")


def unrest(m, apart=4):
    """Mean and spread of a place's losses at pairs at least `apart` away from each pair: quiet over a panel, not at a pit."""
    n = len(m)
    box = np.stack([moved(uniform_filter(a, (3, 3), mode="nearest"), -1) for a in m])
    mean, spread = np.empty_like(box), np.empty_like(box)
    for k in range(n):
        far = [j for j in range(n) if abs(j - k) >= apart]
        mean[k], spread[k] = box[far].mean(0), box[far].std(0)
    return np.maximum(mean, 0), spread


def best_paths(z):
    """Best total for a path ending at each pair and place. Returns total, step taken (-1 starts here), and layer."""
    n, h, w = z.shape
    gain = z - COST
    low = np.float32(-1e6)
    total = np.full((n, 2, h, w), low)              # layer 1: the last step was a pause
    back = np.full((n, 2, h, w), -1, "int8")         # step * 2 + layer it came from
    total[0, 0] = gain[0]
    for k in range(1, n):
        best, frm = np.zeros((h, w), "float32"), np.full((h, w), -1, "int8")
        for step in range(1, FASTEST + 1):
            for layer in (0, 1):
                came = np.full((h, w), low)
                came[step:] = total[k - 1, layer, :-step]
                better = came > best
                best[better], frm[better] = came[better], step * 2 + layer
        total[k, 0], back[k, 0] = gain[k] + best, frm
        total[k, 1], back[k, 1] = gain[k] + total[k - 1, 0], 0
    return total, back


def trace(back, k, layer, s):
    """Places of the face from first to last pair, as (pair, s)."""
    out = [(k, s)]
    while back[k, layer][out[-1][1:] + (trace.q,)] >= 0:
        code = int(back[k, layer][out[-1][1:] + (trace.q,)])
        layer, step, k = code % 2, code // 2, k - 1
        out.append((k, out[-1][1] - step))
    return out[::-1]


def search_heading(loss, land, cell_m, heading, least=6.0, shortest=6, keep=60):
    """Strongest separate paths for one heading and its reverse, as lists of (pair, row, column)."""
    rows, cols = turned(loss.shape[1:], cell_m, heading)
    m, inside = sample(loss, rows, cols)
    ok = inside & (sample(land[None].astype("float32"), rows, cols)[0][0] > .99)
    m = np.clip(m, -.1, .5).astype("float32")
    out = []
    for flip in (False, True):
        a, o, r, c = (m[:, ::-1], ok[::-1], rows[::-1], cols[::-1]) if flip else (m, ok, rows, cols)
        mean, spread = unrest(a)
        z = np.stack([contrast(x, o, u, v) for x, u, v in zip(a, mean, spread)])
        total, back = best_paths(z)
        top = total.max(1).max(0)
        taken = np.zeros(top.shape, bool)
        for j in np.argsort(top, axis=None)[::-1][:20000]:
            s, q = np.unravel_index(j, top.shape)
            if top[s, q] < least or len(out) >= keep * (1 + flip):
                break
            if taken[s, q]:
                continue
            k, layer = np.unravel_index(total[:, :, s, q].argmax(), total.shape[:2])
            trace.q = q
            p = trace(back, k, layer, s)
            taken[max(0, p[0][1] - 4): s + 5, max(0, q - 4): q + 5] = True
            if len(p) >= shortest:
                out.append({"total": float(top[s, q]), "heading": int(heading + 180 * flip),
                            "path": [(int(k), float(r[i, q]), float(c[i, q])) for k, i in p],
                            "metres": float((s - p[0][1]) * STEP)})
    return out
