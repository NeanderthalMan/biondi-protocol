"""Does a structure move? In-band motion of a patch of bright points, one spotlight pass.

scan.motion gives each bright point two series in metres: displacement (the part of the
echo in quadrature with the mean) and ripple (the part in phase). Clutter feeds both
equally. Motion feeds only displacement, so

    excess = sum over the band of |displacement|^2 - |ripple|^2

has zero mean without motion, whatever the clutter, and needs no steady frequency.
A bridge deck also moves as one body over tens of metres, so the cross-products of points
in different range rows carry the same excess with no noise power in them at all.
"""
import numpy as np

from . import scan


def pick(chip, mask, block, inner, outer, most):
    """The `most` cleanest bright pixels: (n, 2) row, column.

    One candidate per range row and azimuth block of `block` pixels, the brightest under the
    mask. They are ranked by peak power over the power `inner` to `outer` pixels to either
    side, where slow motion puts its paired echoes. Power alone cannot tell motion from
    clutter, so the ranking cannot create an excess.
    """
    full = np.abs(chip) ** 2
    p = np.where(mask, full, 0)
    p[:, :outer] = p[:, -outer:] = 0
    n = p.shape[1] // block
    q = p[:, :n * block].reshape(len(p), n, block)
    r, b = np.nonzero(q.max(axis=2) > 0)
    c = b * block + q[r, b].argmax(axis=1)
    s = np.concatenate([np.zeros((len(p), 1)), np.cumsum(full, axis=1)], axis=1)
    side = s[r, c - inner] - s[r, c - outer] + s[r, c + outer + 1] - s[r, c + inner + 1]
    best = np.argsort(-full[r, c] / side)[:most]
    return np.stack([r, c], axis=1)[np.sort(best)]


def spectra(chip, points, wavelength, duration, band, noise_band, edges, n_looks=1500):
    """In-band displacement and ripple spectra (metres) of each point, and its noise power.

    noise: mean of both powers over `noise_band`, where no motion is expected. It treats the
    two alike, so weighting or selecting on it cannot create an excess.
    edges: fraction of the azimuth spectrum used, as (lo, hi).
    duration: seconds spanned by those edges.
    """
    n = chip.shape[1]
    cut = int(edges[0] * n), int(edges[1] * n)
    f = np.arange(n_looks // 2 + 1) / duration
    use, off = (f >= band[0]) & (f <= band[1]), (f >= noise_band[0]) & (f <= noise_band[1])
    d, r, noise = [], [], []
    for row, col in points:
        x, y, _ = scan.motion(chip[row], col, wavelength, n_looks, band=cut)
        w = np.hanning(n_looks)
        w /= np.sqrt((w ** 2).sum() * n_looks / 2)              # sum over bins of |.|^2 is mean square
        a, b = np.fft.rfft((x - x.mean()) * w), np.fft.rfft((y - y.mean()) * w)
        d.append(a[use])
        r.append(b[use])
        noise.append(((np.abs(a[off]) ** 2 + np.abs(b[off]) ** 2) / 2).mean())
    return np.array(d), np.array(r), np.array(noise)


def shared(d, r, noise, rows, reach, apart=2, turns=400, seed=0):
    """(z, mean square in m^2) of the motion that neighbouring points have in common.

    Sum over pairs of points `apart` to `reach` rows from each other of the cross-product
    of their displacements minus that of their ripples, weighted by 1 / noise. z divides it
    by its spread when every point's echo is turned by a random phase: that mixes
    displacement with ripple, keeps the clutter, and cancels motion on average.
    """
    gap = np.abs(rows[:, None] - rows[None, :])
    near = ((gap >= apart) & (gap <= reach)).astype(float)
    w = 1 / noise
    a, b = d * w[:, None], r * w[:, None]
    # e^{i phi} (r + i d): the pair sum is -Re(e^{i(phi_i + phi_j)} * q_ij)
    q = near * ((np.conj(a) @ a.T).real - (np.conj(b) @ b.T).real + 1j * 2 * (np.conj(a) @ b.T).real)
    q = (q + q.T) / 2
    u = np.exp(2j * np.pi * np.random.default_rng(seed).random((turns, len(w))))
    null = ((u @ q) * u).sum(axis=1).real
    value = q.sum().real
    return float(value / null.std()), float(value / (w @ near @ w))
