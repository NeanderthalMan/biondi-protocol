"""The scan at thousands of sub-apertures.

Three measurements share one band-slicing step:

  shifts()    the protocol: overlapping sub-look pairs, tracked shifts, Eq. 24.
  heights()   the same sliding pairs and cross-correlation, with the lag axis scaled to
              metres by the real orbit instead of an assumed acoustic wavelength.
  motion()    non-overlapping sub-apertures of one bright scatterer, read as phase:
              line-of-sight displacement against time.
"""
import numpy as np
import scipy.fft as sfft
from scipy.ndimage import uniform_filter1d

from . import seyfzadeh
from .tracking import detect


def band_edges(chip):
    """(lo, hi) of the azimuth band on an fftshifted axis, at half the in-band power.

    subaperture.occupied_band runs about 1.5 percent wide, which would stretch slow time.
    """
    p = np.fft.fftshift(np.mean(np.abs(np.fft.fft(chip, axis=1)) ** 2, axis=0))
    k = max(3, p.size // 64) | 1
    p = np.convolve(p, np.ones(k) / k, mode="same")
    on = np.flatnonzero(p > 0.5 * np.median(p[p > 0.1 * p.max()]))
    return int(on[0]), int(on[-1]) + 1


def refine(cross, start, iters=8):
    """Peak of |sum cross * exp(2 pi j f.d)|^2 from `start` by damped Newton. No step grid.

    cross: (n, p, q) cross spectra; start: (n, 2) shifts in pixels.
    """
    f0, f1 = np.fft.fftfreq(cross.shape[1]), np.fft.fftfreq(cross.shape[2])
    w0, w1 = 2j * np.pi * f0, 2j * np.pi * f1
    d = start.astype(float).copy()

    def terms(d, order):
        e0 = np.exp(d[:, :1] * w0)
        e1 = np.exp(d[:, 1:] * w1)
        a = np.stack([e0 * w0 ** k for k in range(order)], axis=1)
        b = np.stack([e1 * w1 ** k for k in range(order)], axis=2)
        return a @ cross @ b                                   # (n, order, order)

    for _ in range(iters):
        g = terms(d, 3)
        c = np.conj(g[:, 0, 0])
        g0, g1 = 2 * (g[:, 1, 0] * c).real, 2 * (g[:, 0, 1] * c).real
        h00 = 2 * (g[:, 2, 0] * c).real + 2 * np.abs(g[:, 1, 0]) ** 2
        h11 = 2 * (g[:, 0, 2] * c).real + 2 * np.abs(g[:, 0, 1]) ** 2
        h01 = 2 * (g[:, 1, 1] * c).real + 2 * (g[:, 1, 0] * np.conj(g[:, 0, 1])).real
        det = h00 * h11 - h01 ** 2
        ok = (h00 < 0) & (det > 0)
        safe = np.where(ok, det, 1)
        step = np.stack([-(h11 * g0 - h01 * g1) / safe, -(h00 * g1 - h01 * g0) / safe], axis=1)
        d += np.clip(np.where(ok[:, None], step, 0), -0.25, 0.25)
    return d


def displacement(a, b, detected=True):
    """Continuous shift of b against a, (n, 2) pixels, for complex patches (n, p, q)."""
    factor = 1
    if detected:
        a, b = (np.stack([detect(x) for x in s]) for s in (a, b))
        a = a - a.mean(axis=(1, 2), keepdims=True)
        b = b - b.mean(axis=(1, 2), keepdims=True)
        factor = 2
    cross = np.fft.fft2(b) * np.conj(np.fft.fft2(a))
    n, p, q = cross.shape
    peak = np.abs(np.fft.ifft2(cross)).reshape(n, -1).argmax(axis=1)
    start = np.stack(np.unravel_index(peak, (p, q)), axis=1).astype(float)
    start -= np.where(start > np.array([p, q]) // 2, [p, q], 0)
    return refine(cross, start) / factor


def shifts(chip, line, n_looks=5000, keep=0.5, offset=0.02, window=(16, 32), band=None, detected=True):
    """Tracked shift series (n_pixels, n_looks) as range + 1j azimuth, and look centres."""
    line = np.asarray(line)
    h0, h1 = window[0] // 2, window[1] // 2
    band = band or band_edges(chip)
    free = (1 - keep - offset) * (band[1] - band[0])
    if n_looks > free:
        raise ValueError(f"{n_looks} looks but only {free:.0f} distinct positions; use a longer chip")
    c0, c1 = line[:, 1].min() - h1, line[:, 1].max() + h1
    r0, r1 = line[:, 0].min() - h0, line[:, 0].max() + h0
    ri = (line[:, 0] - r0)[:, None, None] + np.arange(-h0, h0)[None, :, None]
    ci = (line[:, 1] - c0)[:, None, None] + np.arange(-h1, h1)[None, None, :]
    y, centres = [], []
    for ref, off, centre in seyfzadeh.looks(chip[r0:r1], band, n_looks, keep=keep, offset=offset, cols=slice(c0, c1)):
        d = displacement(ref[ri, ci], off[ri, ci], detected)
        y.append(d[:, 0] + 1j * d[:, 1])
        centres.append(centre)
    return np.stack(y, axis=1), np.array(centres)


def eq24(y, k_z, z):
    """|h(z)| of Eq. 24 for many looks: the adjoint, which equals the pseudo-inverse on the DFT grid."""
    y = y - y.mean(axis=1, keepdims=True)
    return np.abs(y @ np.exp(-1j * np.outer(k_z, z))).T / y.shape[1]


def heights(chip, centres, phase_per_m, z, n_pairs=5000, width=1 / 8, sep=1 / 4, window=(5, 256), smooth=8, band=None,
            shuffle=None):
    """Correlation against height for windows at `centres`: array (n_centres, len(z)).

    The protocol's step 2-5 with its lag axis calibrated. A pair of Doppler windows,
    `width` of the band each and `sep` apart, slides over the band in `n_pairs` steps.
    The two detected images are cross-correlated along azimuth. A scatterer h metres
    above the focus plane carries phase h * phase_per_m(f), so sub-look images centred
    at f1 and f2 are displaced by

        lag = -h * (phase'(f2) - phase'(f1)) / (2 pi)     pixels

    and every pair gives the same lag for the same h, because the phase is close to
    quadratic. The correlation functions are therefore averaged before the peak is
    read, instead of tracking each noisy pair and inverting the result.

    Broad brightness changes would correlate at zero lag through the fixed window whatever
    the height, so each image first has its running mean over `smooth` sub-look resolution
    cells removed and is divided by it, and the fall-off of window overlap with lag is
    divided out.

    centres: (n, 2) range, azimuth pixels. z: heights in metres from the focus plane.
    shuffle: a seed; pairs each first look with a second look from an unrelated position
    in the slide, a null that keeps the images and destroys the geometry. (At h = 0 there
    is no geometry to destroy: a scatterer in the focus plane lines up in every pair.)
    """
    centres = np.asarray(centres, float)
    n = chip.shape[1]
    lo, hi = band or band_edges(chip)
    bw = hi - lo
    w, d = int(width * bw), int(sep * bw)
    free = bw - w - d
    if n_pairs > free:
        raise ValueError(f"{n_pairs} pairs but only {free} distinct positions; use a longer chip")
    m = sfft.next_fast_len(int(2.2 * w))                         # grid that holds the detected image
    dec = n / m
    h0, nb = window[0] // 2, 2 * int(round(window[1] / dec / 2))
    ri = np.round(centres[:, 0]).astype(int)[:, None] + np.arange(-h0, h0 + 1)
    ci = np.round(centres[:, 1] / dec).astype(int)[:, None] + np.arange(-nb // 2, nb // 2)
    rows, ri = np.unique(ri, return_inverse=True)
    spec = np.fft.fftshift(np.fft.fft(chip[rows], axis=1), axes=1)[:, lo:hi].astype(np.complex64)
    f = (np.arange(lo, hi) - n // 2) / n
    slope = np.gradient(phase_per_m(f), f) / (2 * np.pi)
    taper = np.hanning(w).astype(np.float32)
    win = np.hanning(nb).astype(np.float32)
    ri = ri.reshape(len(centres), -1)

    box = 2 * int(round(smooth * m / w / 2)) + 1

    def look(a):
        buf = np.zeros((len(rows), m), np.complex64)
        buf[:, :w] = spec[:, a:a + w] * taper
        p = np.abs(sfft.ifft(buf, axis=1)) ** 2
        mean = uniform_filter1d(p, box, axis=1, mode="wrap")
        p = (p / mean)[ri[:, :, None], ci[:, None, :]]
        return sfft.rfft((p - p.mean(axis=2, keepdims=True)) * win, n=2 * nb, axis=2)

    starts = np.linspace(0, free - 1, n_pairs).astype(int)
    second = starts + d
    if shuffle is not None:
        second = np.random.default_rng(shuffle).permutation(second)
    cross, e1, e2 = 0, 0, 0
    for a, b in zip(starts, second):
        x, y = look(a), look(b)
        cross = cross + (np.conj(x) * y).sum(axis=1)
        e1, e2 = e1 + (np.abs(x) ** 2).sum(axis=(1, 2)), e2 + (np.abs(y) ** 2).sum(axis=(1, 2))
    lag = -np.mean(slope[starts + d + w // 2] - slope[starts + w // 2])          # pixels per metre
    nu = np.arange(nb + 1) / (2 * nb) / dec
    steer = np.exp(2j * np.pi * np.outer(nu, np.asarray(z) * lag))
    overlap = (np.abs(sfft.rfft(win, n=2 * nb)) ** 2 @ steer).real
    overlap = overlap / (np.abs(sfft.rfft(win, n=2 * nb)) ** 2).sum()
    if overlap.min() < 0.3:
        raise ValueError("window too short in azimuth for this range of heights")
    return (cross @ steer).real / np.sqrt(e1 * e2)[:, None] / overlap


def motion(line, peak, wavelength, n_looks=5000, band=None, order=8):
    """Line-of-sight displacement (metres) of the scatterer at `peak` in one azimuth line.

    Each of `n_looks` abutting sub-apertures gives one complex sample; its phase is
    4 pi d / wavelength. A polynomial of degree `order` takes out position, height and
    focus error, so motion slower than a few cycles per aperture is not measured.
    Returns (displacement, ripple, quality). `ripple` is the in-phase part in the same units:
    clutter and neighbouring scatterers feed both equally, motion only the displacement.
    `quality` is the coherent share of the samples.
    """
    n = line.size
    lo, hi = band or band_edges(line[None])
    f = (np.arange(lo, hi) - n // 2) / n
    s = np.fft.fftshift(np.fft.fft(line))[lo:hi] * np.exp(2j * np.pi * f * peak)
    look = np.arange(hi - lo) * n_looks // (hi - lo)
    s = (np.bincount(look, s.real) + 1j * np.bincount(look, s.imag)) / np.bincount(look)
    x = np.linspace(-1, 1, n_looks)
    k = max(1, n_looks // 100)
    for _ in range(3):                                          # coarse phase, then what is left of it
        m = n_looks // k
        block = s[:m * k].reshape(m, k).mean(axis=1)
        xb = x[:m * k].reshape(m, k).mean(axis=1)
        c = np.polynomial.legendre.legfit(xb, np.unwrap(np.angle(block)), order, w=np.abs(block))
        s = s * np.exp(-1j * np.polynomial.legendre.legval(x, c))
    mean = s.mean()
    q = (s / mean - 1) * wavelength / (4 * np.pi)
    return q.imag, q.real, float(np.abs(mean) / np.sqrt((np.abs(s) ** 2).mean()))


def amplitude_spectrum(d, duration):
    """(frequency Hz, amplitude m) of a displacement series; a sinusoid reads its own amplitude.

    Each sample is an average over its sub-aperture, which damps motion near the top of
    the band by up to 0.64; that is divided out.
    """
    w = np.hanning(d.shape[-1])
    a = 2 * np.abs(np.fft.rfft((d - d.mean(axis=-1, keepdims=True)) * w, axis=-1)) / w.sum()
    f = np.arange(a.shape[-1])
    return f / duration, a / np.sinc(f / d.shape[-1])
