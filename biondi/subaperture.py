"""Blocks 2 and 3 of the paper's Fig. 9: Doppler sub-aperture pairs from one SLC.

Paper, Sec. 3.1: take the 2-D DFT, keep the full range band and a Doppler band
of width B - B_DL with B_DL = B / 2, and slide that window across the unused
half in N_D equal steps. A master and a slave band are shifted together.

Not given in the paper: N_D, the master-slave offset, any taper. They are
parameters here (`n_sub`, `gap`, `taper`).
"""
import numpy as np


def occupied_band(slc, threshold=0.1):
    """(lo, hi) indices of the occupied azimuth band on an fftshifted axis."""
    p = np.fft.fftshift(np.mean(np.abs(np.fft.fft(slc, axis=1)) ** 2, axis=0))
    k = max(3, p.size // 64)
    p = np.convolve(p, np.ones(k) / k, mode="same")
    on = np.flatnonzero(p > threshold * p.max())
    return int(on[0]), int(on[-1]) + 1


def sublook(spec_shifted, start, width, taper=False):
    """Inverse transform of one Doppler window. `spec_shifted` is fftshifted in azimuth."""
    out = np.zeros_like(spec_shifted)
    w = np.hanning(width) if taper else np.ones(width)
    out[:, start:start + width] = spec_shifted[:, start:start + width] * w
    return np.fft.ifft(np.fft.ifftshift(out, axes=1), axis=1)


def split(slc, n_sub=32, keep=0.5, gap=1, taper=False, band=None):
    """Return (masters, slaves, centres).

    masters, slaves: arrays (n_sub, range, azimuth) of complex sub-look images.
    centres: Doppler centre of each master window as a fraction of the band,
             in [-0.5, 0.5]; multiply by the aperture duration for slow time.
    `gap` is the master-slave offset in steps. The slide uses n_sub + gap
    positions so every master has a slave.
    """
    lo, hi = band if band is not None else occupied_band(slc)
    bw = hi - lo
    width = int(round(keep * bw))
    starts = np.linspace(lo, hi - width, n_sub + gap).round().astype(int)
    spec = np.fft.fftshift(np.fft.fft(slc, axis=1), axes=1)
    looks = np.stack([sublook(spec, s, width, taper) for s in starts])
    centres = (starts[:n_sub] + width / 2 - (lo + hi) / 2) / bw
    return looks[:n_sub], looks[gap:], centres
