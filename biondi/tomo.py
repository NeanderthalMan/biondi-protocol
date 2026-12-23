"""Block 6: Eqs. 21-24, the "tomographic" inversion.

    Y = A(K_z, z) h(z)          (23)
    h(z) = pinv(A) Y            (24)
    A[i, f] = exp(j K_z[i] z[f]),   K_z[i] = 4 pi B_perp[i] / (lambda r sin(theta))

Y is the per-pixel series of k tracked shifts. The paper leaves open:

* how the complex Y is built from the range and azimuth shifts. Here
  Y = d_range + 1j * d_azimuth, following the "complex" shift vector of
  Biondi et al. 2019.
* where B_perp comes from in a single pass. Here the sub-aperture centres are
  spread evenly along the orbit aperture, the only baseline a single pass has.
* which wavelength enters K_z. The resolution formula uses the acoustic
  wavelength (0.24 m in the paper), so that is the default.

With evenly spaced K_z, A is a DFT matrix and Eq. 24 is a Fourier transform of
the shift series with the frequency axis relabelled as depth. The printed K_z
carries 4 pi and the printed exponent a further 2 pi; the 2 pi is dropped here
so the depth resolution matches the paper's own delta = lambda R / (2 A).
"""
import numpy as np


def kz(centres, aperture_m=42_000.0, wavelength=0.24, slant_range=650_000.0, sin_theta=1.0):
    """K_z per look. `centres` are sub-aperture centres as a fraction of the band."""
    b_perp = (np.asarray(centres) - np.min(centres)) / np.ptp(centres) * aperture_m
    return 4 * np.pi * b_perp / (wavelength * slant_range * sin_theta)


def steering(k_z, z):
    return np.exp(1j * np.outer(k_z, z))            # (k, F)


def invert(y, k_z, z, rcond=1e-6):
    """h(z) for a (n_pixels, k) shift series. Returns (n_pixels, F) complex."""
    a_pinv = np.linalg.pinv(steering(k_z, z), rcond=rcond)   # (F, k)
    return y @ a_pinv.T


def depth_axis(k_z, n_bins=None):
    """Unambiguous depth axis implied by the K_z sampling."""
    dk = np.ptp(k_z) / (len(k_z) - 1)
    span = 2 * np.pi / dk
    n_bins = n_bins or len(k_z)
    return np.arange(n_bins) * span / n_bins


def tomogram(y, centres, n_bins=None, detrend=True, **geom):
    """|h(z)| for each pixel on the line: array (F, n_pixels), plus z."""
    k_z = kz(centres, **geom)
    z = depth_axis(k_z, n_bins)
    if detrend:
        y = y - y.mean(axis=1, keepdims=True)
    return np.abs(invert(y, k_z, z)).T, z
