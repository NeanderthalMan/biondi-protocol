"""The map beside the Osiris Shaft: rebuilt, then asked whether it is the shaft.

M. Seyfzadeh showed a bright cluster over the Osiris Shaft at Giza. P. Canini rebuilt that
figure from the open ICEYE scan of 2 June 2025 (github.com/pietro3d/giza-sar-open-check,
tests/pozzo_12dic). This file is a separate implementation of the settings Canini documents:

  line      149 points, 1 m apart, between two pixels Seyfzadeh published
  looks     1,701 pairs of images, each from 850 Hz of the Doppler band, 2 Hz apart, 1 Hz steps
  shift     peak of the cross-correlation on 128 x 128 pixels, then on the central 24 x 32
  flanks    median shift of two parallel lines 5 m away, subtracted
  score     best adjusted R2 of a sine and cosine over 1,300 looks, axis ratio over 0.30
  filter    a cell stays only if 10 neighbouring positions are lit at the same depth

"Depth" is the number of cycles the shift makes per hertz of look centre, times 10,621 m Hz.

  python experiments/osiris.py spectrum | gate REF.npz | run | score
"""
import argparse
import concurrent.futures
import json
import pathlib
import time

import numpy as np
from scipy import fft

from biondi.iceye import Scene
from biondi.seyfzadeh import geometric_median

SCENE = pathlib.Path("data/iceye-giza-2025-06-02")
WORK = pathlib.Path("data/osiris")
OUT = pathlib.Path("experiments/out")

END_A, END_B = np.array([40164., 14140.]), np.array([40359., 13381.])     # azimuth, range pixels
GEO_A, GEO_B = (29.97589267, 31.13380073, 75.855), (29.97554280, 31.13527728, 61.905)
LENGTH, NPOS, FLANK_M, NFLANK = 147.685, 149, 5.0, 10
PRF, SPACING, EDGE = 105899.339, (0.065632, 0.09762), 44000
ZHZ = 10621.0
Z = np.arange(1.25, 50., .5)
LOOKS, WIDTH, GAP, WINDOW, RATIO, PERSIST = 1701, 850, 2, 1300, .30, 10

# Frozen for the tests. The box is the extent of the published cluster.
BOX_POS, BOX_Z, PEAK_Z = (128, 148), (9.25, 22.25), 13.25
SLICES = [5200 * k for k in (-7, -5, -3, -1, 1, 3, 5, 7)]     # look centres, Hz; the published slice is 0
LINES = [2100 * k for k in range(-10, 11) if k]       # control lines, azimuth pixels (138 m apart)
STARTS = range(1, 128, 21)                            # box starts along a line, no overlap
WIDTHS = (425, 1700)
WIDTH_LINES = LINES[::2]
COPIES = 20
PLANT_R2 = .01


def centres(scene, shift=0):
    """(149 + 20, 2) integer pixels, azimuth then range: the line, then its two flanks."""
    line = np.rint(END_A + np.arange(NPOS)[:, None] / LENGTH * (END_B - END_A)).astype(int)
    f = np.linspace(0, NPOS - 1, NFLANK) / LENGTH
    lat, lon, h = [a + f * (b - a) for a, b in zip(GEO_A, GEO_B)]
    north, east = 110850., 111320 * np.cos(np.deg2rad(GEO_A[0]))
    d = np.array([(GEO_B[1] - GEO_A[1]) * east, (GEO_B[0] - GEO_A[0]) * north])
    d /= np.linalg.norm(d)
    r0, c0 = scene.pixel(lat, lon, h)
    sides = []
    for s in (FLANK_M, -FLANK_M):
        r, c = scene.pixel(lat + s * d[0] / north, lon - s * d[1] / east, h)
        sides.append(np.rint(END_A + f[:, None] * (END_B - END_A) + np.stack([c - c0, r - r0], 1)).astype(int))
    return np.vstack([line, *sides]) + [shift, 0]


def rows(scene):
    c = centres(scene)[:, 1]
    return int(c.min()) - 80, int(c.max()) + 80


def spectrum(scene, path):
    """Azimuth spectrum of the strip at 1 Hz, from -44 to 44 kHz: (hertz, range row)."""
    r0, r1 = rows(scene)
    out = np.lib.format.open_memmap(path, "w+", np.complex64, (2 * EDGE, r1 - r0))
    n, keep = int(round(PRF)), np.arange(-EDGE, EDGE)
    for a in range(r0, r1, 64):
        b = min(a + 64, r1)
        v = scene.raw(a, b, 0, scene.meta["proj:shape"][1]).astype(np.float32)
        s = ((v[..., 0] / 1e4) ** 4 * np.exp(2j * np.pi * v[..., 1] / 65536)).astype(np.complex64)
        out[:, a - r0:b - r0] = fft.fft(s, n, axis=1, workers=2)[:, keep].T / n
    out.flush()


def brightness_copy(sp, c, r0, seed, pad=20000):
    """Spectrum of a scene of still points: the strip's own brightness with random phases."""
    n = int(round(PRF))
    full = np.zeros((n, sp.shape[1]), np.complex64)
    full[np.arange(-EDGE, EDGE)] = sp
    img = fft.ifft(full, axis=0, workers=1, overwrite_x=True) * n
    a, b = c[:, 0].min() - pad, c[:, 0].max() + pad
    turn = np.random.default_rng(seed).random((b - a, sp.shape[1]), dtype=np.float32)
    still = np.zeros_like(img)
    still[a:b] = np.abs(img[a:b]) * np.exp(2j * np.pi * turn).astype(np.complex64)
    return fft.fft(still, axis=0, workers=1, overwrite_x=True)[np.arange(-EDGE, EDGE)] / n


def _basis(n, m):
    ky, kx = np.meshgrid(2 * np.pi * fft.fftfreq(n), 2 * np.pi * fft.fftfreq(m), indexing="ij")
    return np.stack([np.ones_like(ky), ky, kx, ky * ky, ky * kx, kx * kx]).reshape(6, -1).T.astype(np.float32)


WIDE, CORE = _basis(128, 128), _basis(24, 32)
RAMP = 2j * np.pi * fft.fftfreq(128)


def peak(cross, basis):
    """Shift that maximises |sum cross exp(i k d)|: one Newton step from zero, in pixels."""
    x = cross.reshape(len(cross), -1)
    f, my, mx, myy, myx, mxx = (x.real @ basis + 1j * (x.imag @ basis)).T.astype(complex)
    fy, fx, fyy, fyx, fxx = 1j * my, 1j * mx, -myy, -myx, -mxx
    dot = lambda p, q: (p * q.conj()).real
    gy, gx = dot(fy, f), dot(fx, f)
    hyy, hxx = dot(fyy, f) + abs(fy) ** 2, dot(fxx, f) + abs(fx) ** 2
    hyx = dot(fyx, f) + dot(fy, fx)
    det = hyy * hxx - hyx ** 2
    ok = (det > 0) & (hyy < 0)
    d = -np.stack([hxx * gy - hyx * gx, hyy * gx - hyx * gy], 1) / np.where(ok, det, 1)[:, None]
    return np.clip(d * ok[:, None], -.75, .75)


def register(a, fa, fb):
    """Shift of b against a, given a (patches, 128, 128) and both transforms."""
    d = peak(fb * fa.conj(), WIDE)
    ramp = np.exp(RAMP * d[:, 0, None])[:, :, None] * np.exp(RAMP * d[:, 1, None])[:, None, :]
    b = fft.ifft2(fb * ramp.astype(np.complex64))
    core = (slice(None), slice(52, 76), slice(48, 80))
    return d + peak(fft.fft2(b[core]) * fft.fft2(a[core]).conj(), CORE)


def track(sp, r0, c, centre=0, width=WIDTH, n=LOOKS):
    """(n, points, 2) shifts in pixels between images GAP Hz apart, look centres 1 Hz apart."""
    a0, a1 = c[:, 0].min() - 64, c[:, 0].max() + 64
    c0, c1 = c[:, 1].min() - 64, c[:, 1].max() + 64
    total = width + n + GAP
    lo = int(round(centre - (n - 1 + width) / 2)) + EDGE - GAP // 2
    if lo < 0 or lo + total > len(sp):
        raise ValueError("slice outside the band")
    s = np.asarray(sp[lo:lo + total, c0 - r0:c1 - r0])
    e = np.exp(2j * np.pi * np.outer(np.arange(a0, a1), np.arange(lo, lo + total) - EDGE) / PRF).astype(np.complex64)
    x, held, y = e[:, :width] @ s[:width], [], np.empty((n, len(c), 2))
    for k in range(n + GAP):
        if k:
            x = x + np.outer(e[:, k + width - 1], s[k + width - 1]) - np.outer(e[:, k - 1], s[k - 1])
        p = np.stack([x[a - 64 - a0:a + 64 - a0, b - 64 - c0:b + 64 - c0] for a, b in c])
        held.append((p, fft.fft2(p)))
        if k >= GAP:
            (a, fa), (_, fb) = held.pop(0), held[-1]
            y[k - GAP] = register(a, fa, fb)
    return y


def residual(y):
    """Metres, with the median shift of the flanks taken off."""
    side = np.mean([geometric_median(y[:, NPOS + i * NFLANK:NPOS + (i + 1) * NFLANK]) for i in (0, 1)], axis=0)
    return (y[:, :NPOS] - side[:, None]) * SPACING


def focus(q, z=Z):
    """Best adjusted R2 per position and depth; zero where no window passes the axis ratio."""
    n, w = len(q), WINDOW
    k = 2 * np.pi * (np.arange(n) - (n - 1) / 2) / ZHZ
    q = q / np.maximum(np.abs(q).max(axis=(0, 2), keepdims=True), 1e-30)

    def win(v):
        v = np.concatenate([np.zeros((1,) + v.shape[1:]), np.cumsum(v, axis=0)])
        return v[w:] - v[:-w]

    energy = win((q ** 2).sum(axis=2))
    sst = np.maximum(energy - (win(q) ** 2).sum(axis=2) / w, 1e-30)
    out = np.zeros((q.shape[1], z.size))
    for j, depth in enumerate(z):
        c, s = np.cos(k * depth), np.sin(k * depth)
        a, b, g = (win(v)[:, None, None] for v in (c * c, s * s, c * s))
        pc, ps = win(c[:, None, None] * q), win(s[:, None, None] * q)
        det = a * b - g * g
        bc, bs = (b * pc - g * ps) / det, (a * ps - g * pc) / det
        sse = np.maximum(0, energy - (bc * pc + bs * ps).sum(axis=2))
        r2 = 1 - sse / sst * (2 * w - 1) / (2 * w - 5)
        norm = np.maximum((bc ** 2 + bs ** 2).sum(axis=2), 1e-30)
        m = np.clip(abs(bc[..., 0] * bs[..., 1] - bs[..., 0] * bc[..., 1]) / norm, 1e-12, .5)
        ratio = (1 - np.sqrt(1 - 4 * m * m)) / (2 * m)
        out[:, j] = np.where(ratio > RATIO, r2, 0).max(axis=0, initial=0)
    return out


def persist(m, p=PERSIST):
    on, keep = m > 0, np.zeros(m.shape, bool)
    for i in range(len(m) - p + 1):
        keep[i:i + p] |= on[i:i + p].all(axis=0)
    return np.where(keep, m, 0)


def tomogram(y):
    return persist(focus(residual(y)))


def box(m, start=BOX_POS[0]):
    """Summed score in the box of the published cluster, moved to begin at `start`."""
    z = (Z >= BOX_Z[0]) & (Z <= BOX_Z[1])
    return float(m[start:start + BOX_POS[1] - BOX_POS[0] + 1, z].sum())


def peak_depth(m, start=BOX_POS[0]):
    """Depth of the greatest summed score over the box's positions, or None if empty."""
    p = m[start:start + BOX_POS[1] - BOX_POS[0] + 1].sum(axis=0)
    return float(Z[p.argmax()]) if p.max() > 0 else None


def plant(y, start, r2=PLANT_R2, depth=PEAK_Z):
    """Add to 21 positions an elliptical shift at `depth` that explains a share r2 of their variance."""
    y = y.copy()
    k = 2 * np.pi * (np.arange(len(y)) - (len(y) - 1) / 2) / ZHZ
    p = slice(start, start + BOX_POS[1] - BOX_POS[0] + 1)
    size = np.sqrt((y[:, p] * SPACING).var(axis=0).sum(axis=-1) * r2)
    wave = np.stack([.5 * np.sin(k * depth), np.cos(k * depth)], axis=1) / np.sqrt(.625)
    y[:, p] += wave[:, None] * size[None, :, None] / SPACING
    return y


def job(args):
    """One map. kind: 'line' (azimuth shift, slice), 'width' (shift, width), 'copy' (seed)."""
    kind, a, b = args
    path = WORK / f"{kind}_{a}_{b}.npz"
    if not path.exists():
        scene = Scene(SCENE)
        sp, r0 = np.load(WORK / "spectrum.npy", mmap_mode="r"), rows(scene)[0]
        c = centres(scene, a if kind != "copy" else 0)
        if kind == "copy":
            sp = brightness_copy(sp, c, r0, a)
        y = track(sp, r0, c, centre=b if kind == "line" else 0, width=b if kind == "width" else WIDTH)
        tmp = path.with_suffix(".tmp.npz")
        np.savez(tmp, y=y.astype(np.float32), m=tomogram(y).astype(np.float32))
        tmp.replace(path)
    return path.name


def jobs():
    lines = [0] + LINES
    return ([("copy", s, 0) for s in range(COPIES)] + [("width", a, w) for w in WIDTHS for a in [0] + WIDTH_LINES]
            + [("line", a, 0) for a in lines] + [("line", a, s) for s in SLICES for a in lines])


def load(kind, a, b, key="m"):
    with np.load(WORK / f"{kind}_{a}_{b}.npz") as f:
        return f[key]


def rank_p(value, null):
    return (1 + sum(v >= value for v in null)) / (1 + len(null))


def score():
    maps = {a: [load("line", a, s) for s in SLICES] for a in [0] + LINES}
    mean = lambda ms, start: float(np.mean([box(m, start) for m in ms]))
    shaft = mean(maps[0], BOX_POS[0])
    null = [mean(maps[a], s) for a in LINES for s in STARTS]
    # Would a source like the published one have been found? Plant one at each control line's box.
    planted = []
    for a in LINES:
        ms = [tomogram(plant(load("line", a, s, "y").astype(float), BOX_POS[0])) for s in SLICES]
        others = [float(np.mean([box(m, s) for m in maps[b]])) for b in LINES if b != a for s in STARTS]
        planted.append(rank_p(mean(ms, BOX_POS[0]), others))
    first = load("line", 0, 0)
    copies = [box(load("copy", s, 0)) for s in range(COPIES)]
    centre_null = [box(load("line", a, 0), s) for a in LINES for s in STARTS]
    result = {
        "repeat": {"shaft": shaft, "control_median": float(np.median(null)), "control_max": max(null),
                   "p": rank_p(shaft, null), "controls": len(null),
                   "slices_lit": int(sum(box(m) > 0 for m in maps[0])), "slices": len(SLICES),
                   "planted_found": float(np.mean([p < .05 for p in planted]))},
        "width": {str(w): {"shaft_peak_m": peak_depth(load("width", 0, w)),
                           "still_points_predict_m": PEAK_Z * WIDTH / w,
                           "control_peaks_m": [peak_depth(load("width", a, w)) for a in WIDTH_LINES]} for w in WIDTHS},
        "published_slice": {"shaft": box(first), "peak_m": peak_depth(first), "p": rank_p(box(first), centre_null),
                            "control_peaks_m": [peak_depth(load("line", a, 0)) for a in LINES]},
        "copies": {"values": copies, "at_least_shaft": int(sum(v >= box(first) for v in copies))},
    }
    (OUT / "osiris.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps(result, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["spectrum", "gate", "run", "score"])
    ap.add_argument("ref", nargs="?")
    ap.add_argument("--workers", type=int, default=5)
    a = ap.parse_args()
    WORK.mkdir(exist_ok=True)
    if a.what == "spectrum":
        spectrum(Scene(SCENE), WORK / "spectrum.npy")
    elif a.what == "gate":
        from scipy.stats import spearmanr
        job(("line", 0, 0))
        m = load("line", 0, 0)
        with np.load(a.ref) as f:
            theirs, figure = f["replica"], f["sua"]
        i, j = np.unravel_index(m[101:].argmax(), m[101:].shape)
        g = {"rho_canini": spearmanr(m.ravel(), theirs.ravel())[0],
             "rho_seyfzadeh": spearmanr(m[:, 5:98].ravel(), figure[:, :93].ravel())[0],
             "cells": [int((m > 0).sum()), int((theirs > 0).sum()), int(((m > 0) & (theirs > 0)).sum())],
             "peak_past_100": [int(i + 101), float(Z[j]), float(m[101:].max())], "box": box(m)}
        (OUT / "osiris_gate.json").write_text(json.dumps(g, indent=1) + "\n")
        print(json.dumps(g, indent=1))
    elif a.what == "run":
        todo, t = jobs(), time.time()
        with concurrent.futures.ProcessPoolExecutor(a.workers) as pool:
            for i, name in enumerate(pool.map(job, todo), 1):
                if i % 20 == 0:
                    print(f"{i}/{len(todo)} {time.time() - t:.0f} s", flush=True)
    else:
        score()


if __name__ == "__main__":
    main()
