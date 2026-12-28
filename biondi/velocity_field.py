"""Find small bowls of sinking ground in maps of yearly ground velocity seen from two directions."""
import numpy as np
from scipy.signal import fftconvolve

from biondi.local_sag import kernel

SIZES = ((150, 300, 600), (300, 600, 1200), (600, 1200, 2400), (1200, 2000, 4000))     # disc radius, ring from, ring to (m)


def against_ring(v, pixel, size, least=(.5, .3)):
    """Mean of a disc less the mean of the ring round it, everywhere; NaN where too little is measured."""
    ok = np.isfinite(v)
    z, n = np.where(ok, v, 0).astype("f4"), ok.astype("f4")
    out = []
    for k, need in zip((kernel(0, size[0], pixel), kernel(size[1], size[2], pixel)), least):
        k = k / k.sum()
        w = fftconvolve(n, k, mode="same")
        out.append(np.where(w >= need, fftconvolve(z, k, mode="same") / np.maximum(w, need), np.nan))
    return out[0] - out[1]


def sinking(views, pixel):
    """For each size, how fast a place sinks against its ring, mm per year: the smaller of the two directions, positive down."""
    return np.array([np.min([-against_ring(v, pixel, s) for v in views], 0) for s in SIZES])


def scaled(sink):
    """Each size divided by its own spread over the scene."""
    q = np.nanpercentile(sink, [16, 50, 84], axis=(1, 2))
    return (sink - q[1][:, None, None]) / ((q[2] - q[0]) / 2)[:, None, None]


def coarse(v, n):
    """Mean of n by n pixels where at least a quarter are measured."""
    h, w = (s // n * n for s in v.shape)
    a = v[:h, :w].reshape(h // n, n, w // n, n)
    k = np.isfinite(a).sum((1, 3))
    return np.where(k >= n * n / 4, np.nansum(a, (1, 3)) / np.maximum(k, 1), np.nan).astype("f4")
