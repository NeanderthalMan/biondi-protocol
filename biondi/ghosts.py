"""The ghost detector: does something in a scan shake at a steady rate, and how much?

Motion A sin(2 pi f t) along the line of sight puts two faint ghosts of every point beside it, f
seconds-per-hertz to either side, in opposite phase. `spectra` measures them in two ways:

  apart      small patches move and the ground a ghost's distance away is still. The two sides are
             compared: opposite phase is motion, a still neighbour splits evenly between opposite and same.
  together   the ground moves as one piece. The ghost of a on b and that of b on a then cancel in a plain
             sum, so each pair is weighted by the difference in brightness. The null is the same pairs with
             the sign of the weight dropped. Featureless speckle moving as one piece cannot be seen by any method.

Both return a motion channel and a still channel with equal power when nothing moves. `verdict` swaps
the channels at random to get p, which assumes that the phase between a point and its still neighbour is random
from place to place. Two things break that, and `detect` checks for both:

  even spacing      a still row of posts or railings whose spacing equals the ghost distance (`spacing`)
  the whole scene   the radar or its timing shakes, not the ground: the rate is there in distant ground too (`elsewhere`)

x is a complex image (range, azimuth), t the slow time in seconds of each
azimuth frequency in numpy.fft order.
"""
import numpy as np
from scipy import fft
from scipy.ndimage import uniform_filter

EVEN = .5                                                   # excess share of bright points with a partner that counts as even spacing
EDGE = .40                                                  # cycles per pixel used either side of the band centre


def _sum(v, box):
    r, c = v.shape[0] // box[0], v.shape[1] // box[1]
    return v[:r * box[0], :c * box[1]].reshape(r, box[0], c, box[1]).sum(axis=(1, 3))


def per_hertz(t):
    """Pixels a ghost moves per hertz, with its sign."""
    nu = fft.fftfreq(len(t))
    mid = np.abs(nu) < .1
    return np.polyfit(nu[mid], t[mid], 1)[0]


def spacing(x, lag):
    """Are the bright points of any row evenly spaced at `lag` pixels? Share of them with a partner there, less the
    share at nearby distances, greatest over rows. A partner is at least 0.35 times as bright: a ghost never is,
    whatever the motion, because J1 squared stays below 0.34.
    """
    v, lag = uniform_filter(np.abs(x) ** 2, (1, 3)), abs(int(round(lag)))
    near = [k for k in range(lag - 16, lag + 17) if abs(k - lag) >= 6 and k > 5]
    best = 0.
    for row in v:
        at = np.flatnonzero(row > 8 * np.median(row))
        if at.size < 12:
            continue

        def share(k):
            some = [np.where((at + e >= 0) & (at + e < row.size), row[np.clip(at + e, 0, row.size - 1)], 0) for e in (-k, k)]
            return (np.maximum(*some) >= .35 * row[at]).mean()
        best = max(best, max(share(k) for k in range(lag - 2, lag + 3)) - float(np.mean([share(k) for k in near])))
    return best


def spectra(x, t, rates, box=(12, 32), group=(1, 8), edge=EDGE, moving=None):
    """{"apart" or "together": (2 channels, 2 halves of the scan, rates, places)}, as ghost height J1.

    apart is summed over `box` pixels, together over `group` boxes, because it needs more pairs.
    `moving` is a mask of the ground that may move, a bridge deck say. It sharpens together: a pair with one end
    off the mask no longer cancels.
    """
    nu, spec = fft.fftfreq(x.shape[1]), fft.fft(x, axis=1).astype(np.complex64)
    big = box[0] * group[0], box[1] * group[1]
    out = {"apart": [], "together": []}
    m = np.ones(x.shape, np.float32) if moving is None else np.asarray(moving, np.float32)
    shift = per_hertz(t)
    for s in (-1, 1):
        win = np.where((s * nu > 0) & (s * nu < edge), np.sin(np.pi * np.clip(s * nu / edge, 0, 1)) ** 2, 0).astype(np.float32)
        z0 = fft.ifft(spec * win, axis=1)
        a2 = np.abs(z0) ** 2
        fa = a2 + uniform_filter(a2, (5, 33)) + 1e-12 * a2.mean()
        for f in rates:
            turn, side = np.exp(2j * np.pi * f * t).astype(np.complex64), []
            for k, u in enumerate((turn, turn.conj())):
                y = fft.ifft(spec * win * u, axis=1)
                b2, z = np.abs(y) ** 2, y * z0.conj()
                w = 1 / (uniform_filter(b2, (5, 9)) + 1e-12 * a2.mean())
                side.append(_sum(w * z, box) / _sum(w * a2, box))
                if k == 0:
                    gain = a2 * m - b2 * np.roll(m, -int(round(f * shift)), axis=1)
                    v = gain / fa / (b2 + uniform_filter(b2, (5, 33)) + 1e-12 * a2.mean())
                    e = _sum(v * gain, big) + 1e-12
                    out["together"].append([(_sum(v * z, big) / e).ravel(), (_sum(np.abs(v) * z, big) / e).ravel()])
            out["apart"].append([((side[0] - side[1].conj()) / 2).ravel(), ((side[0] + side[1].conj()) / 2).ravel()])
    return {k: np.array(v).reshape(2, len(rates), 2, -1).transpose(2, 0, 1, 3) for k, v in out.items()}


def scores(g):
    """Power of both channels over each place's own level across rates: (2, rates, places). 1 is noise."""
    q = np.abs(g.sum(axis=1)) ** 2
    return q / (np.median(q.mean(axis=0), axis=0) / .839)      # median of the mean of two unit exponentials


def verdict(g, rates, wavelength, draws=2000, seed=0):
    """Greatest mean motion score over rates, against swapping the channels at random in each place."""
    q, rng = scores(g), np.random.default_rng(seed)
    top = q[0].mean(axis=1)
    i = int(top.argmax())
    swap = rng.random((draws, q.shape[2])) < .5
    null = (q[1].sum(axis=1)[None] + swap @ (q[0] - q[1]).T).max(axis=1) / q.shape[2]
    halves = []
    for h in (0, 1):                                        # the same rate again, in each half by itself
        a, b = np.abs(g[:, h, i]) ** 2 / (np.median((np.abs(g[:, h]) ** 2).mean(axis=0), axis=0) + 1e-30)
        halves.append(float((1 + (b.sum() + swap @ (a - b) >= a.sum()).sum()) / (1 + draws)))
    a, b = np.median(np.abs(g.mean(axis=1)[:, i]) ** 2, axis=1)
    return dict(p=float((1 + (null >= top[i]).sum()) / (1 + draws)), half_p=halves, rate_hz=float(rates[i]), score=float(top[i]),
                size_mm=float(np.sqrt(max(0, a - b)) * wavelength / 2 / np.pi * 1e3))


def at_rate(g, i, draws=2000, seed=0):
    """p of the motion channel at one given rate."""
    a, b = scores(g)[:, i]
    swap = np.random.default_rng(seed).random((draws, a.size)) < .5
    return float((1 + (b.sum() + swap @ (a - b) >= a.sum()).sum()) / (1 + draws))


def detect(x, t, rates, wavelength, limit=.002, elsewhere=(), **how):
    """Both ways of looking. Found needs all of: p < limit / 2, because there are two ways; p < 0.05 in each half of the
    scan; no even spacing at the ghost distance; and p >= 0.05 at that rate in every piece of `elsewhere`, images of
    ground far away in the same scan. Without `elsewhere` a find may be the radar's own motion.
    """
    out = {k: verdict(g, rates, wavelength) for k, g in spectra(x, t, rates, **how).items()}
    for k, v in out.items():
        v["passes"] = v["p"] < limit / 2 and max(v["half_p"]) < .05
        v["spacing"] = v["shared"] = None
        if v["passes"]:
            v["spacing"] = spacing(x, v["rate_hz"] * per_hertz(t))
            v["shared"] = any(at_rate(spectra(y, t, [f for f in rates if abs(f - v["rate_hz"]) < 1])[k],
                                      [f for f in rates if abs(f - v["rate_hz"]) < 1].index(v["rate_hz"])) < .05 for y in elsewhere)
        v["found"] = bool(v["passes"] and v["spacing"] < EVEN and not v["shared"])
    return out | {"found": any(v["found"] for v in out.values())}


def move(x, t, wavelength, amp, rate, where=None, phase=1., wander=0., seed=0):
    """Shake the pixels in the mask `where` (all if None) by amp metres. `wander` is the relative drift of the rate, at random."""
    angle = 2 * np.pi * rate * t
    if wander:
        order, n = np.argsort(t), 12
        knots = np.random.default_rng(seed).normal(size=n)
        slow = np.interp(np.linspace(0, n - 1, len(t)), np.arange(n), knots - knots.mean())
        extra = np.empty(len(t))
        extra[order] = np.cumsum(slow * np.gradient(t[order])) * 2 * np.pi * rate * wander
        angle = angle + extra
    part = x if where is None else x * where
    turn = np.exp(-4j * np.pi / wavelength * amp * np.sin(angle + phase))
    return x + fft.ifft(fft.fft(part, axis=1) * turn, axis=1) - part
