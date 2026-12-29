"""First-principles check of the limits in docs/forward-model.md. No image is opened.

Three questions: what is the smallest vibration any method could take from the data,
can a single scan get there, and is the void formula missing a term?
"""
import json
from pathlib import Path

import numpy as np

from biondi import forward as fw

OUT = Path("experiments/out/basics.json")
RAD = fw.X_BAND / (4 * np.pi)            # metres of motion per radian of phase


def noise_floor(area, cell, snr_db, factor=3.0):
    """Smallest amplitude (m) when every cell of a patch moves together and only thermal noise is in the way."""
    return factor * RAD * np.sqrt(2 / (area / cell * 10 ** (snr_db / 10)))


def scattered(f, radius, depth, speed, volume=None):
    """Motion a small void adds at the surface over the motion beside it: near-field strain term and far-field term.

    A void is missing stiffness and missing mass. The first radiates as a force couple, whose near field
    falls as 1/depth^2; both have a far field k^2 V / depth, which forward.perturbation leaves out.
    Constants are good to a factor of about three. The formula holds for a void smaller than the wave, so it is capped at 1.
    """
    k = 2 * np.pi * np.asarray(f, float) / speed
    v = 4 / 3 * np.pi * radius ** 3 if volume is None else volume
    return np.minimum(2 * (2 * k * v / (np.pi * depth ** 2) + k ** 2 * v / (np.pi * depth)), 1.0)


def rms(site, response=None, band=(1.0, 50.0)):
    f = np.geomspace(*band, 800)
    a = fw.ambient_asd(f, site) * (1 if response is None else response(f))
    return float(np.sqrt(np.trapezoid(a ** 2, f)))


def ghosts(beta, snr_db, rng, ranges=400, n=1024, shift=37):
    """Ghost strength, radians, when all the ground shakes by beta: read within one scan, and across two.

    A pure phase wobble leaves the correlation of an image with itself unchanged, so the first is blind.
    The second scan is the same speckle shaken at another phase, with its own thermal noise.
    """
    def cn():
        return (rng.standard_normal((ranges, n)) + 1j * rng.standard_normal((ranges, n))) / np.sqrt(2)
    history, t = np.fft.ifft(cn(), axis=1), np.arange(n) * 2 * np.pi * shift / n
    one, two = (np.fft.fft(history * np.exp(1j * beta * np.sin(t + q)), axis=1) + cn() * 10 ** (-snr_db / 20)
                for q in (0.0, np.pi))

    def ghost(b):
        return np.abs(np.mean(np.conj(one) * np.roll(b, -shift, axis=1)))
    return 2 * ghost(one), ghost(two - one)


def passes(signal, floor):
    """Scans to average, by power because the timing differs between scans, before `signal` reaches the one-scan `floor`."""
    return (floor / signal) ** 4


def main():
    rng = np.random.default_rng(1)
    out = {}
    out["noise floor um"] = {
        f"{name}, {snr} dB": round(1e6 * noise_floor(a, 0.04, snr), 2)
        for name, a in (("10 x 10 m", 100), ("50 x 50 m", 2500), ("whole face of Khufu", 230 * 150),
                        ("street 100 x 1000 m", 1e5))
        for snr in (10, 20)}
    out["all ambient motion um, 1 to 50 Hz"] = {s: round(1e6 * rms(s), 4) for s in ("quiet", "noisy", "urban")}
    rows = {}
    for name, a, d, c in (("King's Chamber", 4, 60, 2000), ("room 10 m, 20 m down", 10, 20, 1000),
                          ("a 'city' 80 m wide, 600 m down", 40, 600, 3000)):
        rows[name] = {s: [1e6 * fw.passive_signal(a, d, c, s, dim=3),
                          1e6 * rms(s, lambda f: scattered(f, a, d, c))] for s in ("quiet", "noisy", "urban")}
    out["void adds um: old formula, with far field"] = rows
    king = rows["King's Chamber"]["urban"][1] * 1e-6
    out["scans to average for the King's Chamber, best case"] = f"{passes(king, noise_floor(230 * 150, 0.04, 20)):.0e}"
    trials = 40
    out["ghost score, radians: one scan, two scans"] = {}
    for beta in (0.0, 0.003, 0.01, 0.03):
        s = np.array([ghosts(beta, 20, rng) for _ in range(trials)])
        out["ghost score, radians: one scan, two scans"][f"shaken {beta} rad = {beta * RAD * 1e6:.1f} um"] = [
            [round(float(x), 5) for x in (np.median(s[:, i]), np.quantile(s[:, i], 0.95))] for i in (0, 1)]
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
