"""Does a small disc of ground move, or lose coherence, relative to the ring around it, over a run of radar pairs?

Works on wrapped phase, so nothing has to be unwrapped: the disc and ring are averaged
as complex numbers and only their difference is added up over pairs. That holds while
the disc moves less than a quarter wavelength (14 mm) per pair against the ring.
"""
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.signal import fftconvolve

MM_PER_RADIAN = 55.466 / (4 * np.pi)       # Sentinel-1


def kernel(inner, outer, pixel):
    n = int(np.ceil(outer / pixel))
    y, x = np.mgrid[-n:n + 1, -n:n + 1] * pixel
    d = np.hypot(x, y)
    return ((d >= inner) & (d <= outer)).astype("float32")


def mean_over(a, k, ok):
    many = fftconvolve(ok.astype("float32"), k, mode="same")
    out = fftconvolve(np.where(ok, a, 0), k, mode="same") / np.maximum(many, .5)
    return np.where(many > .6 * k.sum(), out, np.nan)


def pair_maps(phase, corr, pixel, disc=30, ring=(100, 300)):
    """Relative motion in mm (disc less ring) and relative coherence for one pair, at every pixel."""
    ok = np.isfinite(phase) & np.isfinite(corr) & (corr > 0)
    z = np.where(ok, corr * np.exp(1j * np.where(ok, phase, 0)), 0).astype("complex64")
    a, b = kernel(0, disc, pixel), kernel(*ring, pixel)
    motion = np.angle(mean_over(z, a, ok) * np.conj(mean_over(z, b, ok))) * MM_PER_RADIAN
    c = np.where(ok, corr, 0)
    return motion, mean_over(c, a, ok) - mean_over(c, b, ok), mean_over(c, b, ok)


def strongest(a, reach, pixel):
    """Largest value within `reach` metres; the collapse is not placed exactly."""
    k = kernel(0, max(reach, pixel / 2), pixel) > 0
    return maximum_filter(np.where(np.isfinite(a), a, -np.inf), footprint=k)


def rank(value, others):
    others = others[np.isfinite(others)]
    return (1 + np.sum(others >= value)) / (len(others) + 1)
