"""The protocol as published, and a direct vibration measurement, both with 5000 looks.

    PYTHONPATH=. .venv/bin/python experiments/giza_5000.py

Capella, 4 October 2024, 32.9 s aperture (the paper's was 15 s).

protocol  5000 master/slave pairs, each half the Doppler band, 2 % apart, tracked without a
          step size; Eq. 24 with the paper's 0.24 m acoustic wavelength and this orbit.
          Khufu's west face, level desert, band-limited noise, and Khufu with looks shuffled.
response  the same after making the whole Khufu chip vibrate with 1 mm amplitude, to see
          which frequencies the tracked shifts can carry at all.
vibration 5000 abutting looks of single bright scatterers read as phase, 0.5 to 76 Hz.
          For each frequency, power of displacement minus power of ripple (scan.motion),
          averaged over scatterers. Real motion makes it positive; clutter gives zero mean.
"""
import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))
import giza_heights as g
from giza_heights import OUT, PASSES, ROOT

from biondi import scan
from biondi.capella import Scene

DATE, N_LOOKS, NFFT, KEEP = "2024-10-04", 5000, 16384, 0.5
DESERT = (4300, 45000)                       # row, column: open ground south-west of the pyramids


def chip_and_line(kind):
    scene = Scene(ROOT / "data" / PASSES[DATE])
    x, h, _ = g.path("Khufu", "west")
    line = np.round(g.pixels(scene, "Khufu", "west", x, h, 0)[x > 0]).astype(int)
    if kind == "desert":
        line = line - line[0] + DESERT
    r0, c0 = line[:, 0].min() - 16, int(line[:, 1].mean()) - NFFT // 2
    chip = scene.chip(r0, line[:, 0].max() + 16, c0, c0 + NFFT)
    if kind == "noise":
        rng = np.random.default_rng(3)
        lo, hi = scan.band_edges(chip)
        spec = np.zeros(chip.shape, complex)
        spec[:, lo:hi] = rng.normal(size=(len(chip), hi - lo)) + 1j * rng.normal(size=(len(chip), hi - lo))
        chip = np.fft.ifft(np.fft.ifftshift(spec, axes=1), axis=1)
    return scene, chip, line - [r0, c0]


def shake(scene, chip, hz, amplitude):
    f = np.fft.fftfreq(chip.shape[1])
    d = amplitude * np.sin(2 * np.pi * hz * scene.slow_time(np.clip(f, -0.42, 0.42)))
    return np.fft.ifft(np.fft.fft(chip, axis=1) * np.exp(4j * np.pi * d / scene.wavelength), axis=1)


def protocol(kind, hz=None, keep=KEEP):
    scene, chip, line = chip_and_line(kind)
    if hz:
        chip = shake(scene, chip, hz, 1e-3)
    y, centres = scan.shifts(chip, line, N_LOOKS, keep=keep)
    return y, centres


def depth_image(y, centres, scene):
    r = np.linalg.norm(scene._arp[len(scene._arp) // 2] - scene.srp)
    aperture = 2 * r * np.tan(np.abs(scene._theta[0]))
    k_z = 4 * np.pi * centres * aperture / (0.24 * r)
    dz = 0.24 * r / (2 * aperture * np.ptp(centres))
    z = np.arange(1, 129) * dz
    return scan.eq24(y, k_z, z), z


def vibration(kind, inject=None, n_points=150):
    scene = Scene(ROOT / "data" / PASSES[DATE])
    if kind == "khufu":
        x, h, _ = g.path("Khufu", "west")
        p = g.pixels(scene, "Khufu", "west", x, h, 0)[x > 0]
        r0, r1, mid = int(p[:, 0].min()), int(p[:, 0].max()), int(p[:, 1].mean())
        near = lambda r: np.interp(r, *(p[np.argsort(p[:, 0])].T))
    else:
        r0, mid = {"desert": DESERT, "city": (10500, 60000)}[kind]
        r1, near = r0 + 220, lambda r: mid
    spectra = []
    for r in range(r0, r1):
        c = int(near(r))
        line = scene.chip(r, r + 1, c - NFFT // 2, c + NFFT // 2)
        if inject:
            line = shake(scene, line, *inject)
        line = line[0]
        lo, hi = 1500 // 2, NFFT - 1500 // 2
        window = np.abs(line[NFFT // 2 - 500:NFFT // 2 + 500])
        peak = NFFT // 2 - 500 + int(window.argmax())
        d, ripple, q = scan.motion(line, peak, scene.wavelength, N_LOOKS, band=(int(0.09 * NFFT), int(0.91 * NFFT)))
        spectra.append((q, scan.amplitude_spectrum(d, 1)[1], scan.amplitude_spectrum(ripple, 1)[1]))
    spectra.sort(key=lambda s: -s[0])
    q, a, b = (np.array(v) for v in zip(*spectra[:n_points]))
    f_edge = 0.41
    duration = float(np.ptp(scene.slow_time(np.array([-f_edge, f_edge]))))
    return np.arange(a.shape[1]) / duration, a, b, q


def line_test(f, a, b):
    w = 1 / np.median(b, axis=1) ** 2
    diff = (a ** 2 - b ** 2) * w[:, None]
    z = diff.mean(axis=0) / (diff.std(axis=0) / np.sqrt(len(a)))
    use = f > 0.5
    k = np.flatnonzero(use)[z[use].argmax()]
    floor = np.sqrt(np.median(1 / w))
    return dict(points=len(a), noise_floor_um=float(1e6 * floor), best_z=float(z[k]), at_hz=float(f[k]),
                frequencies_tested=int(use.sum()), limit_common_motion_um=float(1e6 * np.sqrt(5 * np.median(diff.std(axis=0)[use]) / np.sqrt(len(a)) / np.mean(w))))


def main():
    rates = (0.02, 0.05, 0.1, 0.2, 0.5, 1, 3, 10, 30)
    with ProcessPoolExecutor(6) as ex:
        base = {k: ex.submit(protocol, k) for k in ("khufu", "desert", "noise")}
        resp = {(keep, hz): ex.submit(protocol, "khufu", hz, keep) for keep in (0.5, 0.05) for hz in rates}
        still = {keep: ex.submit(protocol, "khufu", None, keep) for keep in (0.5, 0.05)}
        vib = {k: ex.submit(vibration, k) for k in ("khufu", "desert", "city")}
        vib["khufu, 30 um at 7 Hz added"] = ex.submit(vibration, "khufu", (7.0, 30e-6))
        base, resp, still, vib = ({k: j.result() for k, j in d.items()} for d in (base, resp, still, vib))
    scene = Scene(ROOT / "data" / PASSES[DATE])
    y, c = base["khufu"]
    base["shuffled"] = y[:, np.random.default_rng(3).permutation(N_LOOKS)], c
    out, images = {"protocol": {}, "response_px_per_mm": {}, "vibration": {}}, {}
    for k, (y, c) in base.items():
        im, z = depth_image(y, c, scene)
        images[k] = im.astype(np.float32)
        d = y - y.mean(axis=1, keepdims=True)
        out["protocol"][k] = dict(looks=y.shape[1], exactly_zero=float((y == 0).mean()), rms_az_px=float(np.sqrt((d.imag ** 2).mean())),
                                  rms_rg_px=float(np.sqrt((d.real ** 2).mean())), contrast=float(np.median(im.max(axis=0) / np.median(im, axis=0))),
                                  energy_in_first_5_bins=float((im[:5] ** 2).sum() / (im ** 2).sum()), depth_step_m=float(z[0]))
        print(k, out["protocol"][k], flush=True)
    for (keep, hz), (y, c) in resp.items():
        t = c * scene.duration
        e = np.median((y - still[keep][0]).imag, axis=0)
        basis = np.stack([np.cos(2 * np.pi * hz * t), np.sin(2 * np.pi * hz * t), np.ones(t.size)], axis=1)
        amp = float(np.hypot(*np.linalg.lstsq(basis, e, rcond=None)[0][:2]))
        out["response_px_per_mm"][f"keep {keep}, {hz} Hz"] = amp
        print("response", keep, hz, "Hz", round(amp, 6), "px", flush=True)
    for k, (f, a, b, q) in vib.items():
        out["vibration"][k] = line_test(f, a, b)
        out["vibration"][k]["median_quality"] = float(np.median(q))
        print("vibration", k, out["vibration"][k], flush=True)
    (OUT / "giza_5000.json").write_text(json.dumps(out, indent=1))
    np.savez_compressed(OUT / "giza_5000_images.npz", z=z, **images)


if __name__ == "__main__":
    main()
