"""Blocks 4 and 5: sub-pixel shift between master and slave sub-looks.

The paper gives no equation for this step ("pixel tracking" with "sub-pixel
coregistration"). Biondi et al. 2019 (Remote Sens. 11, 1637) describes it as
2-D normalised cross-correlation of small amplitude patches with the
correlation oversampled 64x to 200x. That is what this does: integer peak by
FFT cross-correlation, then the peak neighbourhood is resampled by a
matrix-multiply inverse DFT (Guizar-Sicairos et al. 2008) to 1/upsample pixel.
"""
import numpy as np


def _fine_grid(cross, coarse, upsample, half):
    """Cross-correlation resampled at 1/upsample pixel around `coarse`."""
    lags = np.arange(-half, half + 1) / upsample
    kernels = []
    for axis, n in enumerate(cross.shape):
        u = coarse[axis] + lags
        kernels.append(np.exp(2j * np.pi * np.outer(u, np.fft.fftfreq(n))))
    return (kernels[0] @ cross @ kernels[1].T).real / cross.size, lags


def shift(master, slave, upsample=100):
    """Shift (d_range, d_azimuth) in pixels that maps master onto slave, and peak correlation.

    Inputs are real detected patches of equal shape (see `detect`).
    """
    a = master - master.mean()
    b = slave - slave.mean()
    norm = np.sqrt((a ** 2).sum() * (b ** 2).sum())
    if norm == 0:
        return 0.0, 0.0, 0.0
    cross = np.fft.fft2(b) * np.conj(np.fft.fft2(a))
    cc = np.fft.ifft2(cross).real
    peak = np.unravel_index(np.argmax(cc), cc.shape)
    coarse = np.array([p if p <= s // 2 else p - s for p, s in zip(peak, cc.shape)], float)
    if upsample <= 1:
        return coarse[0], coarse[1], cc[peak] / norm
    fine, lags = _fine_grid(cross, coarse, upsample, int(np.ceil(upsample * 0.75)))
    fp = np.unravel_index(np.argmax(fine), fine.shape)
    return coarse[0] + lags[fp[0]], coarse[1] + lags[fp[1]], fine[fp] / norm


def detect(patch, factor=2):
    """Intensity of a complex patch after FFT oversampling.

    |s|^2 has twice the bandwidth of s, so detecting at the SLC sample rate
    aliases it and biases the sub-pixel peak by about 0.1 pixel. Oversampling
    by 2 before detection removes that.
    """
    n0, n1 = patch.shape
    spec = np.fft.fftshift(np.fft.fft2(patch))
    pad = np.zeros((n0 * factor, n1 * factor), complex)
    o0, o1 = (pad.shape[0] - n0) // 2, (pad.shape[1] - n1) // 2
    pad[o0:o0 + n0, o1:o1 + n1] = spec
    return np.abs(np.fft.ifft2(np.fft.ifftshift(pad))) ** 2


def shift_complex(master, slave, upsample=100, factor=2):
    """`shift` for complex patches: oversample, detect, correlate. Result in SLC pixels."""
    dr, da, c = shift(detect(master, factor), detect(slave, factor), upsample)
    return dr / factor, da / factor, c


def track_line(masters, slaves, line, window=(16, 32), upsample=100):
    """Shift series for every pixel on a tomographic line.

    line: sequence of (range, azimuth) pixel centres.
    Returns complex array (n_pixels, n_sub) holding d_range + 1j * d_azimuth,
    and the peak correlations (same shape, real).
    """
    hr, ha = window[0] // 2, window[1] // 2
    n_sub = masters.shape[0]
    y = np.zeros((len(line), n_sub), complex)
    q = np.zeros((len(line), n_sub))
    for p, (r, a) in enumerate(line):
        sl = (slice(r - hr, r + hr), slice(a - ha, a + ha))
        for i in range(n_sub):
            dr, da, c = shift_complex(masters[i][sl], slaves[i][sl], upsample)
            y[p, i] = dr + 1j * da
            q[p, i] = c
    return y, q
