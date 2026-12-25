"""Two scans from nearly the same orbit position: interferogram and coherence.

A single scan can only follow points that look the same from every angle, because the
speckle of bare ground differs between Doppler bands. A second scan from the same place sees
the same speckle again, so all undisturbed ground can be followed, and the phase between the
scans measures motion along the line of sight: one cycle is half a wavelength, 15.5 mm.

A polar-format image is demodulated at K = k (range axis), k = 2 / wavelength, so a target at
r metres from the reference point has phase -2 pi K . r. Between two scans that leaves

    phase(a conj(b)) = -2 pi (K_a - K_b) . r  +  4 pi / wavelength * (range_b - range_a)

The first term is known from the orbits and an elevation model; `geometry` computes it. The
second is what moved, plus atmosphere and orbit error. Range that grows between a and b gives
positive phase.

Image columns are azimuth, rows are slant range, as in capella.Scene. Arrays here are
[azimuth, range], the order in the files.
"""
import numpy as np
import scipy.fft as sfft
from scipy.signal import czt

from .capella import C, ecef


def carrier(scene):
    """Demodulation wave vector in cycles per metre, earth-fixed axes."""
    pulse = scene.meta["radar"]["time_varying_parameters"][0]["pulse_bandwidth"]
    trimmed = (pulse - scene.meta["image"]["processed_range_bandwidth"]) / C
    return (scene.k0 - trimmed) * scene.axes[0]


def geometry(a, b, lat, lon, h):
    """For ground points: (range, azimuth) pixel in a, the same in b, and the phase of a conj(b)."""
    p = ecef(np.asarray(lat), np.asarray(lon), np.asarray(h))
    phase = -2 * np.pi * ((p - a.srp) @ carrier(a) - (p - b.srp) @ carrier(b))
    return np.stack(a.pixel(lat, lon, h), axis=-1), np.stack(b.pixel(lat, lon, h), axis=-1), phase


def shifted(x, d_az, d_rg, stretch=0.0, bend=0.0):
    """x displaced so that what was at pixel + d is at pixel. d_az may differ per range
    line, d_rg per azimuth line (a rotation between the scans does both).

    stretch: extra azimuth displacement per azimuth pixel from the middle, for scans whose
    pixel sizes differ (a few parts in 10,000 is several pixels over a strip).
    bend: focus difference; azimuth frequency f (cycles per pixel) moves 2 * bend * f pixels more.
    """
    d_az = np.broadcast_to(np.asarray(d_az, float), x.shape[1:])
    n = len(x)
    f = sfft.fftfreq(n)
    d_rg = np.broadcast_to(np.asarray(d_rg, float), (n,))
    x = sfft.ifft(sfft.fft(x, axis=1) * np.exp(2j * np.pi * np.outer(d_rg, sfft.fftfreq(x.shape[1]))), axis=1)
    s = sfft.fft(x, axis=0) * np.exp(2j * np.pi * (np.outer(f, d_az - stretch * n / 2) + bend * f[:, None] ** 2))
    if not stretch:
        return sfft.ifft(s, axis=0).astype(np.complex64)
    m = np.arange(n)
    y = czt(sfft.fftshift(s, axes=0), n, np.exp(2j * np.pi * (1 + stretch) / n), axis=0) / n
    return (y * np.exp(-2j * np.pi * (n // 2) / n * (1 + stretch) * m)[:, None]).astype(np.complex64)


def looks(x, centres, width):
    """Azimuth sub-looks [look, azimuth, range]; azimuth pixels grow by about 1 / width."""
    n = len(x)
    w = int(round(width * n))
    s = sfft.fft(x, axis=0)
    taper = np.hanning(w + 2)[1:-1, None]
    i = np.arange(w) - w // 2
    return np.stack([sfft.ifft(sfft.ifftshift(s[(i + int(round(c * n))) % n] * taper, axes=0), axis=0) for c in centres])


def boxes(x, size):
    """Sums over size[0] x size[1] boxes of the last two axes; any remainder is dropped."""
    m, n = x.shape[-2] // size[0], x.shape[-1] // size[1]
    x = x[..., :m * size[0], :n * size[1]]
    return x.reshape(*x.shape[:-2], m, size[0], n, size[1]).sum(axis=(-3, -1))


def offset(a, b, centre=0.0, width=0.1, clip=4.0):
    """Coarse (azimuth, range) displacement of b against a in pixels, from brightness, and its correlation."""
    u, v = (np.abs(looks(x, [centre], width)[0]) for x in (a, b))
    u, v = (np.minimum(x, clip * np.median(x)) for x in (u, v))
    u, v = u - u.mean(), v - v.mean()
    c = sfft.ifft2(np.conj(sfft.fft2(u)) * sfft.fft2(v)).real / np.sqrt((u ** 2).sum() * (v ** 2).sum())
    i = np.unravel_index(c.argmax(), c.shape)
    d = []
    for ax in (0, 1):
        n = c.shape[ax]
        near = [c[tuple((i[k] + s) % c.shape[k] if k == ax else i[k] for k in (0, 1))] for s in (-1, 0, 1)]
        d.append((i[ax] + n // 2) % n - n // 2 + 0.5 * (near[0] - near[2]) / (near[0] - 2 * near[1] + near[2]))
    return d[0] * a.shape[0] / u.shape[0], d[1], float(c.max())


def coherence(cross, power_a, power_b):
    return np.abs(cross) / np.sqrt(power_a * power_b)


def interferogram(a, b, centres, width, size):
    """Per look, box sums of a conj(b), |a|^2, |b|^2. size: (azimuth sub-look pixels, range pixels)."""
    u, v = looks(a, centres, width), looks(b, centres, width)
    return boxes(u * np.conj(v), size), boxes(np.abs(u) ** 2, size), boxes(np.abs(v) ** 2, size)
