"""Vibration of many bright points pooled in phase, against averaging their powers.

    PYTHONPATH=. .venv/bin/python experiments/pooling.py

Capella, Giza, 4 October 2024, 32.9 s. A site is 120 range rows by 2400 azimuth lines (about
60 x 110 m on the ground) and its 40 steadiest bright points, at least 3 rows apart. Sixty sites
lie in the city east of the plateau, twenty in the desert. A sinusoid is planted in the raw phase
history of every line, all points together, and both detectors look for the largest line
from 0.5 Hz up without being told the frequency.

Threshold: for each detector, the 95th percentile over all sites of the same statistic with
motion and ripple swapped, which has the noise and no motion. The false-alarm rate is then
counted on the sites as they are. A detection is the largest line lying within 0.1 Hz of
the planted one and over the threshold.

big_pool() applies the in-phase detector to the 150 points of giza_5000.vibration on Khufu.

Exploratory: the image was used before, and no plan was committed beforehand.
"""
import json
import sys
import pathlib
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))
import giza_heights as g
from giza_5000 import DESERT
from giza_heights import OUT, PASSES, ROOT

from biondi import scan
from biondi.capella import Scene

NFFT, ROWS, LINES, POINTS, LOOKS = 16384, 120, 2400, 40, 5000
BAND = (int(0.09 * NFFT), int(0.91 * NFFT))
HZ = (2.0, 7.0, 30.0)
MICRONS = (30, 60, 120, 240, 480, 960)
DETECTORS = {"in_phase": scan.pool_in_phase, "power": scan.pool_power}


def sites():
    rng = np.random.default_rng(0)
    draw = lambda n, r, c: [(int(a), int(b)) for a, b in zip(rng.integers(*r, n), rng.integers(*c, n))]
    return ([("city", *s) for s in draw(60, (9000, 12000), (12000, 105000))]
            + [("desert", *s) for s in draw(20, (800, 3000), (12000, 105000))])


def spectra(scene, lines, peaks, wave=None):
    """Complex spectra of motion and ripple for each point, with an optional planted phase history."""
    d, b, q = [], [], []
    for i, (line, peak) in enumerate(zip(lines, peaks)):
        if wave is not None:
            line = np.fft.ifft(np.fft.fft(line) * wave[i if len(wave) > 1 else 0])
        m, ripple, quality = scan.motion(line, peak, scene.wavelength, LOOKS, band=BAND)
        d.append(m)
        b.append(ripple)
        q.append(quality)
    return scan.line_spectrum(np.array(d)), scan.line_spectrum(np.array(b)), np.array(q)


def wave(scene, hz, amplitude, phases=(0.0,)):
    f = np.fft.fftfreq(NFFT)
    t = scene.slow_time(np.clip(f, -0.42, 0.42))
    x = amplitude * np.sin(2 * np.pi * hz * t + np.asarray(phases)[:, None])
    return np.exp(4j * np.pi * x / scene.wavelength)


def peak_of(stat, hz, duration):
    f = np.arange(stat.size) / duration
    use = f > 0.5
    k = np.flatnonzero(use)[stat[use].argmax()]
    return float(stat[k]), bool(hz and abs(f[k] - hz) < 0.1)


def site(args):
    kind, r0, c0 = args
    scene = Scene(ROOT / "data" / PASSES["2024-10-04"])
    duration = float(np.ptp(scene.slow_time(np.array([-0.41, 0.41]))))
    chip = scene.chip(r0, r0 + ROWS, c0 - NFFT // 2, c0 + NFFT // 2).astype(np.complex64)
    core = np.abs(chip[:, NFFT // 2 - LINES // 2:NFFT // 2 + LINES // 2])
    peaks = NFFT // 2 - LINES // 2 + core.argmax(axis=1)
    _, _, q = spectra(scene, chip, peaks)
    keep = []
    for i in np.argsort(-q):                                 # no two points from one scatterer's sidelobes
        if len(keep) < POINTS and all(abs(i - j) >= 3 or abs(peaks[i] - peaks[j]) > 100 for j in keep):
            keep.append(i)
    lines, peaks = chip[keep], peaks[keep]
    out = dict(kind=kind, snr_db=float(10 * np.log10(np.median(LOOKS * q[keep] ** 2 / (1 - q[keep] ** 2)))), trials=[])
    d, b, _ = spectra(scene, lines, peaks)
    for name, detect in DETECTORS.items():
        out[name] = dict(null=peak_of(detect(b, d), None, duration)[0], quiet=peak_of(detect(d, b), None, duration)[0])
    rng = np.random.default_rng([r0, c0])
    cases = [(hz, a, "together") for hz in HZ for a in MICRONS] + [(7.0, a, "random phase") for a in MICRONS]
    for hz, a, how in cases:
        ph = (0.0,) if how == "together" else rng.uniform(0, 2 * np.pi, len(peaks))
        d, b, _ = spectra(scene, lines, peaks, wave(scene, hz, a * 1e-6, ph))
        out["trials"].append((hz, a, how, {n: peak_of(f(d, b), hz, duration) for n, f in DETECTORS.items()}))
    return out


def big_pool(kind):
    """150 points over one area, as in giza_5000.vibration, pooled in phase."""
    scene = Scene(ROOT / "data" / PASSES["2024-10-04"])
    duration = float(np.ptp(scene.slow_time(np.array([-0.41, 0.41]))))
    if kind == "khufu":
        x, h, _ = g.path("Khufu", "west")
        p = g.pixels(scene, "Khufu", "west", x, h, 0)[x > 0]
        rows = np.arange(int(p[:, 0].min()), int(p[:, 0].max()))
        cols = np.interp(rows, *p[np.argsort(p[:, 0])].T).astype(int)
    else:
        r0, c0 = {"desert": DESERT, "city": (10500, 60000)}[kind]
        rows, cols = np.arange(r0, r0 + 220), np.full(220, c0)
    lo = int(cols.min()) - NFFT // 2
    chip = scene.chip(int(rows[0]), int(rows[-1]) + 1, lo, int(cols.max()) + NFFT // 2).astype(np.complex64)
    lines = np.array([chip[i, c - NFFT // 2 - lo:c + NFFT // 2 - lo] for i, c in enumerate(cols)])
    peaks = NFFT // 2 - 500 + np.abs(lines[:, NFFT // 2 - 500:NFFT // 2 + 500]).argmax(axis=1)
    keep = np.argsort(-spectra(scene, lines, peaks)[2])[:150]
    lines, peaks = lines[keep], peaks[keep]
    d, b, _ = spectra(scene, lines, peaks)
    f = np.arange(d.shape[1]) / duration
    stat = scan.pool_in_phase(d, b)
    k = np.flatnonzero(f > 0.5)[stat[f > 0.5].argmax()]
    out = dict(points=len(keep), largest=float(stat[k]), at_hz=float(f[k]),
               null_largest=peak_of(scan.pool_in_phase(b, d), None, duration)[0], planted_7hz={})
    for a in (30, 60, 120, 240, 480):
        d, b, _ = spectra(scene, lines, peaks, wave(scene, 7.0, a * 1e-6))
        out["planted_7hz"][a] = peak_of(scan.pool_in_phase(d, b), 7.0, duration)
    return out


def main():
    with ProcessPoolExecutor(6) as ex:
        got = list(ex.map(site, sites()))
        big = dict(zip(("khufu", "city", "desert"), ex.map(big_pool, ("khufu", "city", "desert"))))
    out = {}
    for name in DETECTORS:
        limit = float(np.percentile([q[name]["null"] for q in got], 95))
        res = out[name] = dict(threshold=limit)
        for kind in ("city", "desert"):
            s = [q for q in got if q["kind"] == kind]
            res[kind] = dict(sites=len(s), median_point_snr_db=float(np.median([q["snr_db"] for q in s])),
                             false_alarms=sum(q[name]["quiet"] > limit for q in s), found={})
            for i, (hz, a, how, _) in enumerate(got[0]["trials"]):
                hits = [q["trials"][i][3][name] for q in s]
                res[kind]["found"].setdefault(f"{hz:g} Hz, {how}", {})[a] = float(np.mean([v > limit and at for v, at in hits]))
        print(name, json.dumps(res), flush=True)
    out["150 points"] = big
    print(json.dumps(big))
    (OUT / "pooling.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
