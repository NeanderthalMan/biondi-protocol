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
from place to place. Two things break that:

  even spacing      a still row of posts whose spacing equals the ghost distance. One scan cannot tell it from motion, because
                    strong motion makes evenly spaced copies too. `spacing` only warns.
  the whole scene   the radar or its timing shakes, not the ground. The rate is then in distant ground too (`elsewhere`).

So one scan gives a candidate at most. `confirmed` needs the same rate in a second scan whose ghosts move a different distance
on the ground per hertz: the false rate of a row of posts changes with that distance and a real one does not.

x is a complex image (range, azimuth), t the slow time in seconds of each
azimuth frequency in numpy.fft order.
"""
import numpy as np
from scipy import fft
from scipy.ndimage import uniform_filter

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
    """Warning sign, 0 to 1: are the bright points of some row evenly spaced at `lag` pixels? The share of them with a partner
    there at least 0.35 times as bright, less the share at nearby distances, greatest over rows. On quiet land in Cairo it
    stays under 0.5 at 98 percent of places. Other bright points in the row hide a real row of posts, and real motion raises it, so it decides nothing.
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


def shared(way, rate, mm, t, rates, wavelength, elsewhere, **how):
    """Is the rate in distant ground too? True, False, or None if no piece there could have shown it.

    A piece counts only if the measured motion, planted in all of it, comes out at p < 0.05 divided by the number of pieces. Plain ground often cannot show it.
    """
    near = [f for f in rates if abs(f - rate) < 1]
    i, able, limit = near.index(rate), 0, .05 / len(elsewhere)
    for y in elsewhere:
        if at_rate(spectra(y, t, near, **how)[way], i) < limit:
            return True
        able += at_rate(spectra(move(y, t, wavelength, max(mm, .05) * 1e-3, rate), t, near, **how)[way], i) < limit
    return False if able else None


def detect(x, t, rates, wavelength, limit=.002, elsewhere=(), **how):
    """Both ways of looking. A candidate needs p < limit / 2, because there are two ways, p < 0.05 in each half of the scan,
    and must not be `shared` with distant ground, given as images in `elsewhere`. shared None means not known.
    """
    rates = [float(f) for f in rates]
    out = {k: verdict(g, rates, wavelength) for k, g in spectra(x, t, rates, **how).items()}
    size = {k: v for k, v in how.items() if k != "moving"}
    for k, v in out.items():
        v["passes"] = v["p"] < limit / 2 and max(v["half_p"]) < .05
        v["spacing"] = spacing(x, v["rate_hz"] * per_hertz(t)) if v["passes"] else None
        v["shared"] = shared(k, v["rate_hz"], v["size_mm"], t, rates, wavelength, elsewhere, **size) if v["passes"] and elsewhere else None
        v["candidate"] = bool(v["passes"] and not v["shared"])
    return out | {"candidate": any(v["candidate"] for v in out.values()), "per_hertz": float(per_hertz(t))}


def confirmed(one, two, pixels, step):
    """The rate that two scans of the same place agree on within `step` hertz, or None. `one` and `two` come from `detect`,
    `pixels` holds their azimuth pixel sizes in metres.

    Both must have been checked against distant ground that could show the rate: shared False, not None. A still row of posts
    has a fixed spacing in metres and gives false rates at that spacing and its multiples. If the ghost distances
    in metres per hertz are such that posts could agree in both scans, up to 4 spacings, this raises ValueError.
    """
    ratio = abs(one["per_hertz"] * pixels[0] / (two["per_hertz"] * pixels[1]))
    for k in ("apart", "together"):
        a, b = one[k], two[k]
        if a["candidate"] and b["candidate"] and a["shared"] is False and b["shared"] is False and abs(a["rate_hz"] - b["rate_hz"]) <= step:
            f = (a["rate_hz"] + b["rate_hz"]) / 2
            if any(abs(f * ratio * n / m - f) <= 2 * step for m in range(1, 5) for n in range(1, 5)):
                raise ValueError("the two scans cannot tell motion from even spacing at this rate")
            return f
    return None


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
