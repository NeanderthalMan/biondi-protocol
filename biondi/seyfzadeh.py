"""Manu Seyfzadeh's derivative of the Biondi protocol, from his public description.

Source: his Facebook post "The Great Pyramid Experiment. Part III: Results"
(facebook.com/manu.seyfzadeh.2025, read 23 Dec 2026) and the posts around it.
No code was available. Values he states:

  50 Reference/Offset pairs, each filter half the Doppler band, offset 88.424 Hz
  32 x 32 pixel complex cross-correlation, not normalised, 100x oversampled
  geometric median of two flanking arcs, averaged, subtracted from the target
  every contiguous window of W = 25 looks tested for an ellipse, modes m = 1..6
  per depth, least squares on [cos(Kz z), sin(Kz z)], scored by adjusted R^2
  best window kept for each pixel; b/a > 0.1 (from his later 3-D models)

Not stated, chosen here:

  Doppler band: taken as his 3030 samples / 0.7 s = 4329 Hz, so the offset is
    2.04 % of the band. It is applied as that fraction.
  arcs: radius 48 px, five patches each, spread over +-40 degrees
  mode test: the strongest of modes 1..12 must be 6 or lower
  the window mean is removed before the depth fit; both displacement
    components are fitted together, in metres
"""
import numpy as np

K, W, KEEP, OFFSET = 50, 25, 0.5, 88.424 / (3030 / 0.7)
WAVELENGTH = 0.0807481657
MODES, MODES_TESTED, BA_MIN = 6, 12, 0.1
ARC_RADIUS, ARC_ANGLES = 48, np.deg2rad([-40, -20, 0, 20, 40])
PATCH = 32


def looks(chip, band, n_looks=K, keep=KEEP, offset=OFFSET, cols=None):
    """Yield (reference, offset image, centre) per look. `centre` is a fraction of the band.

    Only columns `cols` (a slice) are formed. Windows slide, so each image is
    updated from the previous one by the Doppler bins that enter and leave.
    """
    n = chip.shape[1]
    lo, hi = band
    bw = hi - lo
    width, shift = int(round(keep * bw)), max(1, int(round(offset * bw)))
    starts = np.linspace(lo, hi - width - shift, n_looks).round().astype(int)
    spec = np.fft.fftshift(np.fft.fft(chip, axis=1), axes=1)
    x = np.arange(n)[cols or slice(None)]

    def part(a, b):
        f = np.arange(a, b) - n // 2
        return spec[:, a:b] @ np.exp(2j * np.pi * np.outer(f, x) / n) / n

    ref, off, prev = part(starts[0], starts[0] + width), None, starts[0]
    off = part(starts[0] + shift, starts[0] + shift + width)
    for s in starts:
        if s > prev:
            ref = ref + part(prev + width, s + width) - part(prev, s)
            off = off + part(prev + shift + width, s + shift + width) - part(prev + shift, s + shift)
            prev = s
        yield ref, off, (s + width / 2 - (lo + hi) / 2) / bw


def displacement(a, b, upsample=100, half=0.75):
    """Shift of b against a, (n, 2) pixels, for stacks of complex patches (n, p, p).

    Peak of the magnitude of the complex, unnormalised cross-correlation.
    """
    n, p, _ = a.shape
    cross = np.fft.fft2(b) * np.conj(np.fft.fft2(a))
    cc = np.abs(np.fft.ifft2(cross)).reshape(n, -1).argmax(axis=1)
    coarse = np.stack(np.unravel_index(cc, (p, p)), axis=1).astype(float)
    coarse[coarse > p // 2] -= p
    h = int(round(half * upsample))
    lags, f = np.arange(-h, h + 1) / upsample, np.fft.fftfreq(p)
    base = np.exp(2j * np.pi * np.outer(lags, f))
    k0 = base[None] * np.exp(2j * np.pi * coarse[:, 0, None] * f)[:, None, :]
    k1 = base[None] * np.exp(2j * np.pi * coarse[:, 1, None] * f)[:, None, :]
    fine = np.abs(k0 @ cross @ k1.transpose(0, 2, 1)).reshape(n, -1).argmax(axis=1)
    i, j = np.unravel_index(fine, (lags.size, lags.size))
    return coarse + np.stack([lags[i], lags[j]], axis=1)


def geometric_median(p, iters=30):
    """Weiszfeld over axis -2 of (..., n, 2)."""
    m = p.mean(axis=-2, keepdims=True)
    for _ in range(iters):
        w = 1 / np.maximum(np.linalg.norm(p - m, axis=-1, keepdims=True), 1e-9)
        m = (p * w).sum(axis=-2, keepdims=True) / w.sum(axis=-2, keepdims=True)
    return m[..., 0, :]


def patch_centres(line):
    """(n, 1 + 2 * arcs, 2) integer centres: target, then the two flanking arcs."""
    line = np.asarray(line, float)
    d = line[-1] - line[0]
    theta = np.arctan2(d[1], d[0]) + np.pi / 2
    ang = np.r_[theta + ARC_ANGLES, theta + np.pi + ARC_ANGLES]
    ring = ARC_RADIUS * np.stack([np.cos(ang), np.sin(ang)], axis=1)
    return np.round(line[:, None] + np.r_[[[0, 0]], ring]).astype(int)


def trajectories(slc, line, spacing, band=None, n_looks=K, offset=OFFSET, cpad=1024, half=0.75):
    """Residual displacement q (n_pixels, n_looks, 2) in metres, and look centres."""
    from .subaperture import occupied_band
    c = patch_centres(line)
    h = PATCH // 2
    r0, r1 = c[..., 0].min() - h, c[..., 0].max() + h
    lo, hi = c[..., 1].min() - h, c[..., 1].max() + h
    c0, c1 = max(0, lo - cpad), min(slc.shape[1], hi + cpad)
    if r0 < 0 or r1 > slc.shape[0] or lo < 0 or hi > slc.shape[1]:
        raise ValueError("line too close to the image edge")
    chip = np.asarray(slc[r0:r1, c0:c1])
    band = band or occupied_band(chip)
    flat = c.reshape(-1, 2) - [r0, lo]
    ri = flat[:, 0, None, None] + np.arange(-h, h)[None, :, None]
    ci = flat[:, 1, None, None] + np.arange(-h, h)[None, None, :]
    y, centres = [], []
    for ref, off, centre in looks(chip, band, n_looks, offset=offset, cols=slice(lo - c0, hi - c0)):
        y.append(displacement(ref[ri, ci], off[ri, ci], half=half).reshape(c.shape))
        centres.append(centre)
    y = np.stack(y, axis=2) * np.asarray(spacing)           # (pixel, patch, look, 2)
    n = len(ARC_ANGLES)
    arcs = [geometric_median(np.moveaxis(y[:, s], 1, 2)) for s in (slice(1, 1 + n), slice(1 + n, None))]
    return y[:, 0] - (arcs[0] + arcs[1]) / 2, np.array(centres)


def mode_ok(win):
    """Ellipse test on centred windows (..., W, 2): strongest mode <= 6 and b/a > 0.1."""
    w = win.shape[-2]
    t = 2 * np.pi * np.outer(np.arange(1, MODES_TESTED + 1), np.arange(w)) / w
    u, v = (2 / w) * np.cos(t) @ win, (2 / w) * np.sin(t) @ win         # (..., mode, 2)
    m = ((u ** 2 + v ** 2).sum(axis=-1)).argmax(axis=-1)
    pick = lambda a: np.take_along_axis(a, m[..., None, None], axis=-2)[..., 0, :]
    s = np.linalg.svd(np.stack([pick(u), pick(v)], axis=-1), compute_uv=False)
    return (m < MODES) & (s[..., 1] > BA_MIN * np.maximum(s[..., 0], 1e-15))


def kz(centres, aperture_m, slant_range, wavelength=WAVELENGTH, sin_theta=1.0):
    return 4 * np.pi * np.asarray(centres) * aperture_m / (wavelength * slant_range * sin_theta)


def depth_scores(q, k_z, z, w=W, step=1, select=True):
    """Adjusted R^2 per pixel and depth, best window kept. Also the share of windows passing.

    Windows failing the ellipse test score NaN, so a pixel with none left is NaN.
    """
    best = np.full((q.shape[0], z.size), -np.inf)
    passed = []
    for s in range(0, q.shape[1] - w + 1, step):
        win = q[:, s:s + w] - q[:, s:s + w].mean(axis=1, keepdims=True)
        ok = mode_ok(win) if select else np.ones(len(q), bool)
        passed.append(ok)
        total = (win ** 2).sum(axis=(1, 2))
        ok = ok & (total > 0)
        if not ok.any():
            continue
        for j, depth in enumerate(z):
            x = np.stack([np.cos(k_z[s:s + w] * depth), np.sin(k_z[s:s + w] * depth)], axis=1)
            basis, _ = np.linalg.qr(x)
            r2 = ((basis.T @ win[ok]) ** 2).sum(axis=(1, 2)) / total[ok]
            n, p = 2 * w, 4
            best[ok, j] = np.maximum(best[ok, j], 1 - (1 - r2) * (n - 1) / (n - p - 1))
    return np.where(np.isfinite(best), best, np.nan), np.array(passed).mean(axis=0)
