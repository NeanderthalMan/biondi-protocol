"""Biondi's own look spacing, from his patent (WO2024008365A1) and Morandi bridge paper. Exploratory.

    PYTHONPATH=.:experiments .venv/bin/python experiments/stated_offset.py

800 pairs of half-band looks, 1.9 Hz of Doppler apart and stepped by 1.9 Hz, 20 x 20 pixel windows, tracked with
no step size (his oversampling is 600). 1.9 Hz is about 0.4 ms of flight, which is where his 1,250 Hz comes from.
Asks whether Khufu differs from desert, from noise and from motionless copies of itself, and whether motion planted in the ground comes out.
"""
import json
import os
import pathlib
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np
import giza_5000 as g5
from giza_heights import OUT, PASSES, ROOT

from biondi import scan
from biondi.capella import Scene

N, PAIRS, STEP_HZ, WINDOW, POINTS = 1 << 16, 800, 1.9, (20, 20), 24

CACHE = pathlib.Path(os.environ.get("TILE_CACHE", "."))


def load(kind):
    g5.NFFT = N
    Scene.chip = lambda self, *box: tiles(*map(int, box))      # chip_and_line opens the scan itself
    scene = Scene(ROOT / "data" / PASSES[g5.DATE])
    _, chip, line = g5.chip_and_line(kind)
    line = line[np.linspace(0, len(line) - 1, POINTS).astype(int)]
    return scene, chip, line


def tiles(r0, r1, c0, c1):
    """Scene.chip, read tile by tile from the original file and kept in a local folder: the data drive is slow."""
    keep = CACHE / f"{r0}_{r1}_{c0}_{c1}.npy"
    if not keep.exists():
        import tifffile
        path = next((ROOT / "data" / PASSES[g5.DATE]).glob("*.tif"))
        with tifffile.TiffFile(path) as f:
            page = f.pages[0]
            high, wide = page.tilelength, page.tilewidth
            across = -(-page.shape[1] // wide)
            want = [(i, j) for i in range(c0 // high, (c1 - 1) // high + 1) for j in range(r0 // wide, (r1 - 1) // wide + 1)]
            x = np.zeros((c1 - c0, r1 - r0), np.complex64)

            def one(ij):
                i, j = ij
                k = i * across + j
                with open(path, "rb") as g:
                    g.seek(page.dataoffsets[k])
                    raw = g.read(page.databytecounts[k])
                part = np.squeeze(page.decode(raw, k)[0])
                top, left = i * high, j * wide
                a0, a1, b0, b1 = max(c0, top), min(c1, top + part.shape[0]), max(r0, left), min(r1, left + part.shape[1])
                x[a0 - c0:a1 - c0, b0 - r0:b1 - r0] = part[a0 - top:a1 - top, b0 - left:b1 - left]
            with ThreadPoolExecutor(8) as ex:
                list(ex.map(one, want))
        np.save(keep, x.T)
    return np.load(keep)


def series(chip, line, step, detected):
    """Shift of each pair, (points, PAIRS), for half-band looks `step` bins apart, from the middle of the slide."""
    lo, hi = scan.band_edges(chip)
    keep, h = (hi - lo) // 2, WINDOW[0] // 2
    first = lo + (hi - lo - keep - PAIRS * step) // 2
    rows = (line[:, 0, None] + np.arange(-h, h))
    cols = (line[:, 1, None] + np.arange(-h, h))
    used, ri = np.unique(rows, return_inverse=True)
    spec = np.fft.fftshift(np.fft.fft(chip[used], axis=1), axes=1)
    ri = ri.reshape(rows.shape)
    # each look is a sum over its band; only the samples entering and leaving change from one look to the next
    k = np.arange(lo, hi) - N // 2
    base = np.unique(cols)
    turn = np.exp(2j * np.pi * np.outer(k, base) / N)
    s = spec[:, lo:hi]
    at = first - lo
    now = s[:, at:at + keep] @ turn[at:at + keep]
    ci = np.searchsorted(base, cols)
    cut = lambda x: x[ri[:, :, None], ci[:, None, :]]
    out, before = [], cut(now)
    for i in range(PAIRS):
        a = at + i * step
        now = now + s[:, a + keep:a + keep + step] @ turn[a + keep:a + keep + step] - s[:, a:a + step] @ turn[a:a + step]
        after = cut(now)
        d = scan.displacement(before, after, detected)
        out.append(d[:, 0] + 1j * d[:, 1])
        before = after
    return np.stack(out, axis=1)


def job(kind, hz, detected, amplitude=1e-3, local=False):
    scene, chip, line = load(kind)
    # seconds of flight per spectral bin
    rate = np.ptp(scene.slow_time(np.array([-0.4, 0.4]))) / 0.8 / N
    doppler = 2 * 7000 ** 2 / (scene.wavelength * 6.5e5)  # Hz per second, his figures
    step = max(1, round(STEP_HZ / doppler / rate))
    if hz:
        moved = g5.shake(scene, chip, hz, amplitude)
        if local:                                     # only 400 columns round the line move, the rest stays still
            mask = np.zeros(N)
            c = int(line[:, 1].mean())
            mask[c - 200:c + 200] = 1
            moved = chip + g5.shake(scene, chip * mask, hz, amplitude) - chip * mask
        chip = moved
    return series(chip, line, step, detected), step * rate


def lookalike(seed, blur):
    """Contrast of a motionless scene with Khufu's brightness, blurred over `blur` pixels, and random detail."""
    from scipy.ndimage import uniform_filter
    scene, chip, line = load("khufu")
    rng = np.random.default_rng(seed)
    x = np.sqrt(uniform_filter(np.abs(chip) ** 2, blur)) * (rng.normal(size=chip.shape) + 1j * rng.normal(size=chip.shape))
    lo, hi = scan.band_edges(chip)
    spec = np.fft.fftshift(np.fft.fft(x, axis=1), axes=1)
    spec[:, :lo] = spec[:, hi:] = 0
    x = np.fft.ifft(np.fft.ifftshift(spec, axes=1), axis=1)
    return float(np.median(contrasts(series(x, line, 1, True))))


def contrasts(y):
    s = np.abs(np.fft.rfft(y.imag - y.imag.mean(axis=1, keepdims=True), axis=1))[:, 1:]
    return s.max(axis=1) / np.median(s, axis=1)


def main():
    for kind in ("khufu", "desert"):              # read once, before the workers start
        load(kind)
    jobs = {}
    with ProcessPoolExecutor(4) as ex:
        for detected in (True, False):
            for kind in ("khufu", "desert", "noise"):
                jobs[kind, 0, detected, False] = ex.submit(job, kind, 0, detected)
            for hz in (30.0, 300.0, 700.0):
                for local in (True, False):
                    jobs["khufu", hz, detected, local] = ex.submit(job, "khufu", hz, detected, 1e-3, local)
        copies = {blur: ex.map(lookalike, range(8), [blur] * 8) for blur in (1, 3, 5)}
        jobs = {k: v.result() for k, v in jobs.items()}
        copies = {f"blur {b} pixels": [round(v, 2) for v in q] for b, q in copies.items()}
    out = [dict(input="motionless copies of Khufu's brightness", detected=True, contrast=copies)]
    print(out[0], flush=True)
    for (kind, hz, detected, local), (y, dt) in jobs.items():
        d = y - y.mean(axis=1, keepdims=True)
        t = np.arange(PAIRS) * dt
        row = dict(input=kind, hz=hz, detected=detected, only_a_patch_moves=local, step_ms=round(float(1e3 * dt), 3), nyquist_hz=round(0.5 / float(dt)),
                   rms_shift_px=float(np.sqrt((d.imag ** 2).mean())),
                   contrast=float(np.median(contrasts(y))))
        if hz:
            still = jobs["khufu", 0, detected, False][0].imag
            wave = np.exp(-2j * np.pi * hz * t) * np.hanning(PAIRS)
            power = lambda q: np.abs((q - q.mean(axis=1, keepdims=True)) @ wave) ** 2
            near = np.exp(-2j * np.pi * np.outer(t, hz + np.r_[-60:-15:6, 21:66:6][np.r_[-60:-15:6, 21:66:6] + hz > 12])) * np.hanning(PAIRS)[:, None]
            base = np.median(np.abs((y.imag - y.imag.mean(axis=1, keepdims=True)) @ near) ** 2, axis=1)
            row.update(planted_mm=1.0, power_over_background=float(np.median(power(y.imag) / base)),
                       same_without_motion=float(np.median(power(still) / base)))
        out.append(row)
        print(row, flush=True)
    (OUT / "stated_offset.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
