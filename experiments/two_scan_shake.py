"""Does a second scan from the same place reveal ground shaking that one scan cannot? Exploratory, not a preset test.

    PYTHONPATH=.:experiments .venv/bin/python experiments/two_scan_shake.py

A still pair over West Angelas (25 July and 5 August 2024, 28 m apart in orbit) is aligned. Ground is then shaken by a
known amount in both scans, at the same rate with unrelated timing. Shaking puts a faint copy of the ground, a ghost, a fixed distance away
along the track. `one` looks for it inside the first scan. `two` looks for the first scan's ground in what is
left of the second after the still part is subtracted.
"""
import json

import numpy as np
import scipy.fft as sfft
import west_angelas as wa

from biondi import pair

RATE_PX = np.arange(150, 1900)      # ghost distances searched, azimuth pixels
AT = 700                            # where the planted ghost falls
RG = 512


def aligned(days):
    a, b = wa.Strip(days[0]), wa.Strip(days[1])
    kept, make = [], wa.make

    def spy(*args, slide=0, **kw):
        if not slide:
            kept.append(args)
        return make(*args, slide=slide, **kw)
    wa.make = spy
    try:
        wa.run(a, b, wa.ground())
    finally:
        wa.make = make
    return kept[-1]


def block(args, r0):
    a, b, az, rg, shear, stretch, bend, flat = args
    pad = wa.PAD
    r = np.arange(r0 - pad, r0 + RG + pad)
    tilt = np.arange(len(a.x)) - len(a.x) / 2
    u, v = a.read(r[0], r[-1] + 1), b.read(r[0], r[-1] + 1)
    v = pair.shifted(v, np.polyval(az, r), np.polyval(rg, r0 + RG / 2) + shear * tilt, stretch, bend)
    v = v * np.exp(1j * flat(a.first + np.arange(len(a.x))[:, None], r))
    return u[:, pad:-pad].astype(np.complex64), v[:, pad:-pad].astype(np.complex64)


def smooth(x, size):
    from scipy.ndimage import uniform_filter
    return uniform_filter(x.real, size) + 1j * uniform_filter(x.imag, size)


def even(x):
    """Divide out local brightness so a few bright points do not decide the answer."""
    from scipy.ndimage import uniform_filter
    x = x / np.sqrt(uniform_filter(np.abs(x) ** 2, (301, 31)) + 1e-9)
    return x * np.minimum(1, 3 / np.maximum(np.abs(x), 1e-9))


def shaken(x, beta, phase, rows):
    """x with the azimuth rows given moving by beta radians of phase along the line of sight."""
    part = np.zeros_like(x)
    part[rows] = x[rows]
    s = sfft.fft(part, axis=0, workers=4)
    turn = np.exp(1j * beta * np.sin(2 * np.pi * AT * sfft.fftfreq(len(x)) + phase)) - 1
    return x + sfft.ifft(s * turn[:, None], axis=0, workers=4).astype(np.complex64)


def score(x, y, rows):
    """Antisymmetric ghost strength at every distance: a still scene gives only the symmetric part."""
    p = np.zeros_like(x)
    p[rows] = x[rows]
    n = sfft.next_fast_len(2 * len(x))
    c = sfft.ifft((np.conj(sfft.fft(p, n, axis=0, workers=4)) * sfft.fft(y, n, axis=0, workers=4)).sum(axis=1))
    c = c / (np.abs(p) ** 2).sum()
    return np.abs(c[RATE_PX] - np.conj(c[-RATE_PX]))


def one_block(args, r0, rng, betas, areas):
    u, v = block(args, r0)
    out = []
    phases = rng.uniform(0, 2 * np.pi, 2)
    for name, rows in areas.items():
        for beta in betas:
            a, b = (shaken(x, beta, q, rows) for x, q in zip((u, v), phases))
            a, b = even(a), even(b)
            still = smooth(np.conj(a) * b, (301, 31)) / smooth(np.abs(a) ** 2 + 0j, (301, 31)).real
            left = b - still * a
            swing = abs(np.exp(1j * phases[1]) - np.exp(1j * phases[0]))
            res = dict(area=name, beta=beta, r0=int(r0), coherence=float(np.abs(still).mean()), swing=float(swing))
            for k, s in (("one", score(a, a, rows)), ("two", score(a, left, rows))):
                i = AT - RATE_PX[0]
                near = np.r_[s[:i - 20], s[i + 21:]]
                res[k] = [float(s[i - 2:i + 3].max()), float(np.median(near)), float(near.max())]
            out.append(res)
    return out


def main():
    rng = np.random.default_rng(5)
    args = aligned(("0725", "0805"))
    n, dr = len(args[0].x), args[0].scene.dr
    mid = n // 2
    areas = {"patch": slice(mid - 300, mid + 300), "whole strip": slice(0, n)}
    betas = (0.0, 0.01, 0.03, 0.1, 0.3)
    rows = []
    for r0 in np.linspace(600, args[0].x.shape[1] - 1300, 12).astype(int):
        rows += one_block(args, r0, rng, betas, areas)
    info = dict(azimuth_pixels=n, strip_m=478, slant_range_m=round(RG * dr, 1), rows=rows)
    (wa.OUT / "two_scan_shake.json").write_text(json.dumps(info))
    print(n, dr, "median coherence", np.median([r["coherence"] for r in rows if r["beta"] == 0]))
    for name in areas:
        for beta in betas:
            q = [r for r in rows if r["area"] == name and r["beta"] == beta]
            print(f"{name:12s} {beta * args[0].scene.wavelength / 4 / np.pi * 1e6:7.1f} um", *(
                f"{k}: found {sum(r[k][0] > r[k][2] for r in q)}/12, ghost {np.median([r[k][0] for r in q]):.4f}, background {np.median([r[k][1] for r in q]):.4f}, its max {np.median([r[k][2] for r in q]):.4f} |" for k in ("one", "two")))


if __name__ == "__main__":
    main()
