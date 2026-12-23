"""Shared real-data processing. Settings are fixed here so every site is run the same way."""
import pathlib

import numpy as np

from biondi import subaperture, tomo, tracking

N_SUB, WINDOW, PAD = 32, (16, 32), 24


def load(data_dir):
    """Complex image from a directory holding one Umbra *_SICD.nitf (cached as slc.npy)."""
    data_dir = pathlib.Path(data_dir)
    npy = data_dir / "slc.npy"
    if npy.exists():
        return np.load(npy, mmap_mode="r")
    from sarpy.io.complex.converter import open_complex
    slc = open_complex(str(next(data_dir.glob("*_SICD.nitf"))))[:, :].astype(np.complex64)
    np.save(npy, slc)
    return np.load(npy, mmap_mode="r")


CPAD = 1024


def process(slc, line, shuffle=False):
    """Chain on one line. Works on a chip around the line: PAD rows and CPAD columns each side."""
    rows = [r for r, _ in line]
    cols = [c for _, c in line]
    r0, r1 = min(rows) - PAD, max(rows) + PAD
    c0, c1 = max(0, min(cols) - CPAD), min(slc.shape[1], max(cols) + CPAD)
    strip = np.asarray(slc[r0:r1, c0:c1])
    masters, slaves, centres = subaperture.split(strip, n_sub=N_SUB)
    local = [(r - r0, c - c0) for r, c in line]
    y, q = tracking.track_line(masters, slaves, local, window=WINDOW)
    if shuffle:
        y = y[:, np.random.default_rng(3).permutation(N_SUB)]
    img, z = tomo.tomogram(y, centres)
    hr, ha = WINDOW[0] // 2, WINDOW[1] // 2
    power = np.array([np.mean(np.abs(strip[r - hr:r + hr, c - ha:c + ha]) ** 2) for r, c in local])
    return dict(tomogram=img, z=z, shifts=y, quality=q, power=power)


def band_limited_noise(slc, shape, seed=11):
    """White noise given the azimuth band of `slc`, as a stand-in image with no scene."""
    lo, hi = subaperture.occupied_band(np.asarray(slc[slc.shape[0] // 2:slc.shape[0] // 2 + 256]))
    lo, hi = int(lo * shape[1] / slc.shape[1]), int(hi * shape[1] / slc.shape[1])
    rng = np.random.default_rng(seed)
    spec = np.fft.fftshift(np.fft.fft(rng.normal(size=shape) + 1j * rng.normal(size=shape), axis=1), axes=1)
    spec[:, :lo] = 0
    spec[:, hi:] = 0
    return np.fft.ifft(np.fft.ifftshift(spec, axes=1), axis=1)


def summary(res):
    y, img = res["shifts"], res["tomogram"]
    per_pixel = np.sqrt(np.mean(np.abs(y - y.mean(axis=1, keepdims=True)) ** 2, axis=1))
    return dict(rms_range_px=float(np.std(y.real)), rms_azimuth_px=float(np.std(y.imag)),
                mean_peak_correlation=float(res["quality"].mean()),
                tomogram_contrast=float(img.max() / np.median(img)),
                corr_shift_noise_vs_backscatter_db=float(
                    np.corrcoef(np.log10(per_pixel), 10 * np.log10(res["power"]))[0, 1]))


