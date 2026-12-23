"""Simulated spotlight SLC with point scatterers that move during the aperture.

Everything is in pixel and hertz units. The paper's Table 1 is internally
inconsistent (PRF 2 kHz against a 22 kHz Doppler band), so the simulator is
defined by the two numbers the method actually depends on: the processed
Doppler bandwidth B and the aperture duration T.

Model. For a spotlight SLC the azimuth spectrum of a point target is its
slow-time phase history laid out along Doppler frequency (stationary phase):
frequency f inside the band was collected at time t(f) = T * f / B. A target
whose slant range changes by d(t) therefore has azimuth spectrum

    W(f) * exp(-j 2 pi f x0 / fs) * exp(-j 4 pi d(t(f)) / wavelength)

and the same d(t) shifts the range envelope. Range is a band-limited sinc.
"""
from dataclasses import dataclass, field

import numpy as np


@dataclass
class Radar:
    wavelength: float = 0.0312     # m, 9.6 GHz
    doppler_bw: float = 22_000.0   # Hz, paper Table 1
    duration: float = 15.0         # s, paper Table 1
    az_oversample: float = 1.2     # azimuth sample rate / doppler_bw
    rg_oversample: float = 1.2     # range sample rate / chirp bandwidth
    rg_pixel: float = 0.31         # m, slant range pixel (c / 2B / oversample)

    @property
    def az_fs(self):
        return self.doppler_bw * self.az_oversample


@dataclass
class Target:
    rg: float                      # range position, pixels
    az: float                      # azimuth position, pixels
    amp: complex = 1.0
    # slant-range displacement d(t) in metres, t in seconds from mid-aperture
    motion: callable = field(default=lambda t: np.zeros_like(t))


def sinusoid(amp_m, freq_hz, phase=0.0):
    return lambda t: amp_m * np.sin(2 * np.pi * freq_hz * t + phase)


def band_mask(n, oversample):
    """Boolean mask of the occupied band on an fftfreq axis of length n."""
    f = np.fft.fftfreq(n)
    return np.abs(f) <= 0.5 / oversample


def simulate(radar, targets, shape=(128, 2048), clutter=0.0, noise=0.0, seed=0):
    """Return a complex SLC of shape (range, azimuth)."""
    rng = np.random.default_rng(seed)
    n_rg, n_az = shape
    f_rg = np.fft.fftfreq(n_rg)                      # cycles / pixel
    f_az = np.fft.fftfreq(n_az)                      # cycles / pixel
    m_rg = band_mask(n_rg, radar.rg_oversample)
    m_az = band_mask(n_az, radar.az_oversample)
    # slow time at which each azimuth frequency bin was collected
    t = radar.duration * (f_az * radar.az_fs) / radar.doppler_bw

    spec = np.zeros(shape, complex)
    for tg in targets:
        d = tg.motion(t)                             # metres, per azimuth bin
        az = m_az * np.exp(-2j * np.pi * f_az * tg.az) \
                  * np.exp(-4j * np.pi * d / radar.wavelength)
        # range envelope follows the moving target: (n_rg, n_az) linear phase
        rg_pos = tg.rg + d / radar.rg_pixel
        rg = m_rg[:, None] * np.exp(-2j * np.pi * f_rg[:, None] * rg_pos[None, :])
        spec += tg.amp * rg * az[None, :]

    band = m_rg[:, None] & m_az[None, :]
    if clutter:
        g = rng.normal(size=shape) + 1j * rng.normal(size=shape)
        spec += clutter * np.sqrt(0.5 * band.sum()) * band * g
    # a unit-amplitude target peaks at 1; clutter has per-pixel power clutter**2
    slc = np.fft.ifft2(spec) * (n_rg * n_az) / band.sum()
    if noise:
        slc += noise * np.sqrt(0.5) * (rng.normal(size=shape) + 1j * rng.normal(size=shape))
    return slc
