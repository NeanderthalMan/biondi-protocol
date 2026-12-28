"""Would the Osiris map have shown real ground motion? Test 18's power check, redone in the image.

Test 18 planted its signal on the measured shifts (`osiris.plant`). That shows the scoring finds
a shift of that size. It does not show that moving ground makes such a shift. Here the ground
itself is moved, in the scan's own phase history, before any image is formed:

  gain    one image of a pair is shifted by a known amount before the patches are cut,
          and the tracker's answer is compared with it
  plant   a patch of ground on a control line moves along the line of sight by
          A sin(2 pi f t), with f the rate that the map would draw at 13.25 m; then the
          frozen chain and the frozen box score of test 18(a) are run on it

  python experiments/osiris_power.py gain | pilot | run | score
"""
import argparse
import concurrent.futures
import json
import os
import pathlib
import time

import numpy as np
from scipy import fft

from biondi.iceye import Scene
from experiments import osiris as o

SPECTRUM = pathlib.Path(os.environ.get("OSIRIS_SPECTRUM", o.WORK / "spectrum.npy"))   # a local copy is faster
SEC_PER_HZ = 17.835 / 86879.553                 # slow time per hertz of Doppler, as in whole.py
LAMBDA = 299792458 / 9.8e9
RATE = o.PEAK_Z / o.ZHZ / SEC_PER_HZ            # 6.08 Hz: one cycle of shift per 801.6 Hz of look centre

# Fixed before the run (commit that adds this file).
AMPS = (.1e-3, 1e-3, 3e-3, 10e-3)               # metres along the line of sight
PLANT_LINES = o.WIDTH_LINES                     # 10 of the 20 control lines
MARGIN, SOFT = 64, 4.                           # moving ground: the box's patch centres plus 64 pixels
GAIN_SHIFTS = (.001, .01, .1, 1.)               # pixels
GAIN_LOOKS = 40


def region(c, start=o.BOX_POS[0]):
    """Azimuth and range pixel limits of the ground that moves."""
    p = c[start:start + o.BOX_POS[1] - o.BOX_POS[0] + 1]
    return (p[:, 0].min() - MARGIN, p[:, 0].max() + MARGIN), (p[:, 1].min() - MARGIN, p[:, 1].max() + MARGIN)


def soft(n):
    k = np.arange(n) + .5
    return (.5 * (1 + np.tanh((k - SOFT) / (SOFT / 2))) * .5 * (1 + np.tanh((n - k - SOFT) / (SOFT / 2)))).astype(np.float32)


def moved(sp, r0, c, amp, rate=RATE, phase=1.):
    """Copy of the spectrum in which the ground in `region(c)` moves by amp sin(2 pi rate t + phase)."""
    (a0, a1), (b0, b1) = region(c)
    a0, a1 = a0 - 8, a1 + 8
    f = np.arange(-o.EDGE, o.EDGE)
    e = np.exp(2j * np.pi * np.outer(np.arange(a0, a1), f) / o.PRF).astype(np.complex64)
    cols = slice(b0 - r0, b1 - r0)
    part = (e @ np.asarray(sp[:, cols])) * soft(a1 - a0)[:, None] * soft(b1 - b0)[None]
    turn = np.exp(-4j * np.pi / LAMBDA * amp * np.sin(2 * np.pi * rate * f * SEC_PER_HZ + phase)) - 1
    out = np.array(sp)
    out[:, cols] += (e.conj().T @ part) * (turn[:, None] / round(o.PRF)).astype(np.complex64)
    return out


def tone(y, start=o.BOX_POS[0], depth=o.PEAK_Z):
    """Amplitude (pixels, azimuth and range) of the shift series at the map's `depth`, mean over the box."""
    k = 2 * np.pi * (np.arange(len(y)) - (len(y) - 1) / 2) / o.ZHZ * depth
    p = y[:, start:start + o.BOX_POS[1] - o.BOX_POS[0] + 1]
    return 2 * np.abs(np.tensordot(np.exp(-1j * k), p, 1) / len(y)).mean(axis=0)


def job(args):
    line, slc, amp = args
    path = o.WORK / f"moved_{line}_{slc}_{amp * 1e3:g}mm.npz"
    if not path.exists():
        scene = Scene(o.SCENE)
        sp, r0 = np.load(SPECTRUM, mmap_mode="r"), o.rows(scene)[0]
        c = o.centres(scene, line)
        y = o.track(moved(sp, r0, c, amp), r0, c, centre=slc)
        tmp = path.with_suffix(".tmp.npz")
        np.savez(tmp, y=y.astype(np.float32), m=o.tomogram(y).astype(np.float32))
        tmp.replace(path)
    return path.name


def gain():
    """Tracker's answer to a known shift of the second image, applied before the patches are cut."""
    scene = Scene(o.SCENE)
    sp, r0 = np.load(SPECTRUM, mmap_mode="r"), o.rows(scene)[0]
    c = o.centres(scene)[:o.NPOS:8]
    a0, a1 = c[:, 0].min() - 96, c[:, 0].max() + 96
    c0, c1 = c[:, 1].min() - 72, c[:, 1].max() + 72
    ka = 2j * np.pi * fft.fftfreq(a1 - a0)[:, None]
    kr = 2j * np.pi * fft.fftfreq(c1 - c0)[None]
    cut = lambda x: np.stack([x[a - 64 - a0:a + 64 - a0, b - 64 - c0:b + 64 - c0] for a, b in c])
    out = {}
    los = np.linspace(-o.EDGE + o.WIDTH, o.EDGE - 2 * o.WIDTH, GAIN_LOOKS).astype(int) + o.EDGE
    az = np.arange(a0, a1)
    got = {(axis, d): [] for axis in (0, 1) for d in GAIN_SHIFTS}
    for lo in los:
        f = np.arange(lo, lo + o.WIDTH + o.GAP) - o.EDGE
        e = np.exp(2j * np.pi * np.outer(az, f) / o.PRF).astype(np.complex64)
        s = np.asarray(sp[lo:lo + o.WIDTH + o.GAP, c0 - r0:c1 - r0])
        xa, xb = e[:, :o.WIDTH] @ s[:o.WIDTH], e[:, o.GAP:] @ s[o.GAP:]
        pa = cut(xa)
        fa = fft.fft2(pa)
        base = o.register(pa, fa, fft.fft2(cut(xb)))
        fb = fft.fft2(xb)
        for axis in (0, 1):
            for d in GAIN_SHIFTS:
                ramp = np.exp(-(ka if axis == 0 else kr) * d)
                pb = cut(fft.ifft2(fb * ramp).astype(np.complex64))
                got[axis, d].append((o.register(pa, fa, fft.fft2(pb)) - base)[:, axis] / d)
    for (axis, d), v in got.items():
        v = np.concatenate(v)
        out[f"{'azimuth' if axis == 0 else 'range'}_{d:g}px"] = {
            "median_gain": float(np.median(v)), "quartiles": [float(q) for q in np.percentile(v, [25, 75])],
            "pairs": int(v.size)}
    (o.OUT / "osiris_gain.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


def score():
    maps = {a: [o.load("line", a, s) for s in o.SLICES] for a in o.LINES}
    still = {a: float(np.mean([o.box(m) for m in maps[a]])) for a in PLANT_LINES}
    res = {"rate_hz": RATE, "lines": len(PLANT_LINES), "slices": len(o.SLICES), "amps": {}}
    for amp in AMPS:
        ps, boxes, tones, quiet, share = [], [], [], [], []
        for a in PLANT_LINES:
            ms, t1, t0, sh = [], [], [], []
            for s in o.SLICES:
                with np.load(o.WORK / f"moved_{a}_{s}_{amp * 1e3:g}mm.npz") as f:
                    ms.append(f["m"])
                    y1 = f["y"].astype(float)
                y0 = o.load("line", a, s, "y").astype(float)
                t1.append(tone(y1 - y0))
                t0.append(tone(y0))
                p = slice(o.BOX_POS[0], o.BOX_POS[1] + 1)
                sh.append((((y1 - y0)[:, p] * o.SPACING).var(axis=0).sum(axis=-1)
                           / (y0[:, p] * o.SPACING).var(axis=0).sum(axis=-1)).mean())
            mean = float(np.mean([o.box(m) for m in ms]))
            others = [float(np.mean([o.box(m, st) for m in maps[b]])) for b in o.LINES if b != a for st in o.STARTS]
            ps.append(o.rank_p(mean, others))
            boxes.append(mean)
            tones.append(np.mean(t1, axis=0))
            quiet.append(np.mean(t0, axis=0))
            share.append(float(np.mean(sh)))
        res["amps"][f"{amp * 1e3:g}mm"] = {
            "found": float(np.mean([p < .05 for p in ps])), "p": ps, "box": boxes,
            "box_without_motion": [still[a] for a in PLANT_LINES],
            "tone_added_px_az_rg": [float(v) for v in np.median(tones, axis=0)],
            "tone_still_px_az_rg": [float(v) for v in np.median(quiet, axis=0)],
            "added_variance_share": float(np.median(share))}
    (o.OUT / "osiris_power.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["gain", "pilot", "run", "score"])
    ap.add_argument("--workers", type=int, default=5)
    a = ap.parse_args()
    if a.what == "gain":
        gain()
    elif a.what == "score":
        score()
    else:
        todo = [(line, s, amp) for amp in AMPS for line in PLANT_LINES for s in o.SLICES]
        if a.what == "pilot":
            todo = [(PLANT_LINES[0], o.SLICES[4], amp) for amp in (1e-3, 10e-3)]
        t = time.time()
        with concurrent.futures.ProcessPoolExecutor(a.workers) as pool:
            for i, name in enumerate(pool.map(job, todo), 1):
                if i % 10 == 0 or a.what == "pilot":
                    print(f"{i}/{len(todo)} {name} {time.time() - t:.0f} s", flush=True)


if __name__ == "__main__":
    main()
