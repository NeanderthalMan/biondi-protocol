"""Find small bowls of steadily sinking ground anywhere in a scene, from a run of wrapped 12-day radar pairs.

For each pair and place, the phase of a disc is set against the ring around it, at several sizes. Each pair
is weighted by how quiet the same measure is over ground of the same coherence in that pair, so noisy pairs and noisy
ground count for little. No unwrapping: the disc is small enough that its middle rarely wraps against its ring.
"""
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.signal import fftconvolve

from biondi.local_sag import MM_PER_RADIAN, kernel

SIZES = ((60, 120, 240), (120, 200, 400), (200, 320, 600))    # disc radius, ring from, ring to (m)
BINS = np.array([0, .2, .25, .3, .35, .4, .45, .5, .6, .7, .8, .9, 1.01])


def coarse(phase, corr, n=2):
    """Average n by n pixels as complex numbers."""
    ok = np.isfinite(phase) & np.isfinite(corr) & (corr > 0)
    z = np.where(ok, corr * np.exp(1j * np.where(ok, phase, 0)), 0).astype("complex64")
    h, w = (s // n * n for s in z.shape)
    cut = lambda a: a[:h, :w].reshape(h // n, n, w // n, n).mean((1, 3))
    return cut(z), cut(np.where(ok, corr, 0).astype("float32")), cut(ok.astype("float32"))


def one_pair(z, corr, ok, pixel):
    """For each size: motion of the disc against the ring in mm, and its variance in this pair at this coherence."""
    out = []
    for disc, near, far in SIZES:
        a, b = kernel(0, disc, pixel), kernel(near, far, pixel)
        put = lambda v, k: fftconvolve(v, k / k.sum(), mode="same")
        full = (put(ok, a) > .8) & (put(ok, b) > .6)
        d = np.angle(put(z, a) * np.conj(put(z, b))) * MM_PER_RADIAN
        c = np.minimum(put(corr, a), put(corr, b))
        var = np.full(d.shape, np.inf, "float32")
        which = np.digitize(c, BINS)
        for k in range(1, len(BINS)):
            m = full & (which == k)
            if m.sum() > 500:
                q = np.percentile(d[m][::max(1, m.sum() // 20000)], [16, 84])
                var[m] = max((q[1] - q[0]) / 2, .3) ** 2
        out.append((np.where(full, d, 0).astype("float32"), np.where(full, 1 / var, 0).astype("float32")))
    return out


def track(pairs, pixel):
    """Weighted mean sinking per pair (mm) and its score, for each size; score is scaled to spread 1 over the scene."""
    top = [0] * len(SIZES)
    low = [0] * len(SIZES)
    for z, corr, ok in pairs:
        for i, (d, w) in enumerate(one_pair(z, corr, ok, pixel)):
            top[i] = top[i] + w * d
            low[i] = low[i] + w
    out = []
    for t, l in zip(top, low):
        good = l > 0
        rate = np.where(good, t / np.where(good, l, 1), np.nan)
        s = np.where(good, t / np.sqrt(np.where(good, l, 1)), np.nan)
        q = np.nanpercentile(s, [16, 50, 84])
        out.append((rate, (s - q[1]) / ((q[2] - q[0]) / 2)))
    return out


def peaks(score, pixel, apart, least):
    """Local maxima at least `apart` metres from a higher one, strongest first: (score, row, column)."""
    s = np.where(np.isfinite(score), score, -np.inf)
    top = maximum_filter(s, footprint=kernel(0, apart, pixel) > 0)
    r, c = np.nonzero((s == top) & (s >= least))
    i = np.argsort(-s[r, c])
    return [(float(s[r[k], c[k]]), int(r[k]), int(c[k])) for k in i]
