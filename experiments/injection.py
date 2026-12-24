"""How small a ground vibration can each version of the method detect?

    .venv/bin/python experiments/injection.py

At desert sites in the 5 s Giza image, a disc of ground 20 pixels in radius is made to
move by A sin(2 pi f t + phase) along the line of sight. This is done to the disc's
own phase history: slow time t runs linearly across the Doppler band of a spotlight
image, so its spectrum is multiplied by exp(-4 pi j d(t) / wavelength).

Scores, fixed before the run:
  ours        peak of the tomogram, max |h|
  seyfzadeh   highest adjusted R^2 over depth, 0 if no window passes the ellipse test
  motion      rms of Seyfzadeh's flank-corrected shift series, before any depth fit
A site counts as detected if its score exceeds the 95th percentile of untouched
desert sites, so 5 % is the rate for no sensitivity at all.

Surrogate scenes: white noise given the local brightness of the real image (smoothed
over 5 or 15 pixels) and its Doppler band. They have the scene's contrast but no motion.
"""
import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from realdata import N_SUB, WINDOW, load
from seyfzadeh import OUT, ROOT, SITES

from biondi import seyfzadeh as sz
from biondi import subaperture, tomo, tracking

S, LAMBDA = SITES["giza_5s"], 0.0312
FREQS = [0.1, 0.2, 0.4, 0.8, 1.6, 5, 20, 100]
AMPS_MM = [0.01, 0.03, 0.1, 0.3, 1, 3, 10]
HALF_R, HALF_C, RADIUS = 72, 1024, 20
Z = np.linspace(1, 33, 65)


def sites(n, seed):
    """Random desert sites: the open ground around the desert lines of seyfzadeh.py."""
    rng = np.random.default_rng(seed)
    return [(int(r), int(c)) for r, c in zip(rng.integers(2600, 3500, n), rng.integers(4200, 5000, n))]


def chip_at(site):
    r, c = site
    slc = load(ROOT / "data" / S["data"])
    return np.array(slc[r - HALF_R:r + HALF_R, c - HALF_C:c + HALF_C])


def inject(chip, band, amp_m, freq, phase):
    r, c = np.ogrid[-HALF_R:HALF_R, -HALF_C:HALF_C]
    disc = 0.5 * (1 - np.tanh((np.hypot(r, c) - RADIUS) / 1.5))
    lo, hi = band
    t = (np.arange(chip.shape[1]) - (lo + hi) / 2) / (hi - lo) * S["t"]
    ph = np.exp(-4j * np.pi * amp_m * np.sin(2 * np.pi * freq * t + phase) / LAMBDA)
    spec = np.fft.fftshift(np.fft.fft(chip * disc, axis=1), axes=1)
    return chip + np.fft.ifft(np.fft.ifftshift(spec * (ph - 1), axes=1), axis=1)


def score(chip, band):
    mid = [(HALF_R, HALF_C)]
    q, centres = sz.trajectories(chip, mid, S["spacing"], band=band)
    r2, _ = sz.depth_scores(q, sz.kz(centres, S["v"] * S["use"], S["r"]), Z)
    m, s, cen = subaperture.split(chip[HALF_R - 24:HALF_R + 24], n_sub=N_SUB, band=band)
    y, _ = tracking.track_line(m, s, [(24, HALF_C)], window=WINDOW)
    h, _ = tomo.tomogram(y, cen)
    d = q - q.mean(axis=1, keepdims=True)
    return dict(ours=float(h.max()), seyfzadeh=float(max(0, np.nan_to_num(r2, nan=-1).max())),
                motion=float(np.sqrt((d ** 2).sum(-1).mean())))


def run(args):
    site, freq, amp, phase = args
    chip = chip_at(site)
    band = subaperture.occupied_band(chip)
    return score(inject(chip, band, amp, freq, phase) if amp else chip, band)


def surrogate(args):
    """Score the real chip's look-alike: noise with the same smoothed brightness and band."""
    site, smooth, seed = args
    chip = chip_at(site)
    band = subaperture.occupied_band(chip)
    rng = np.random.default_rng(seed)
    x = rng.normal(size=chip.shape) + 1j * rng.normal(size=chip.shape)
    if smooth:
        p = np.abs(chip) ** 2
        k = np.ones(smooth) / smooth
        p = np.apply_along_axis(np.convolve, 0, p, k, "same")
        p = np.apply_along_axis(np.convolve, 1, p, k, "same")
        x = x * np.sqrt(p)
    spec = np.fft.fftshift(np.fft.fft(x, axis=1), axes=1)
    spec[:, :band[0]] = 0
    spec[:, band[1]:] = 0
    return score(np.fft.ifft(np.fft.ifftshift(spec, axes=1), axis=1), band)


def main():
    base_sites, inj_sites = sites(160, 1), sites(24, 2)
    khufu = [(5400 + 12 * i, c) for c in (12000, 12150) for i in range(0, 64, 2)]
    phases = np.random.default_rng(3).uniform(0, 2 * np.pi, len(inj_sites))
    grid = [(f, a) for f in FREQS for a in AMPS_MM]
    jobs = [(s, f, a / 1000, p) for f, a in grid for s, p in zip(inj_sites, phases)]
    sur = [(s, k, i) for k in (0, 5, 15) for i, s in enumerate(base_sites[:64])]
    ksur = [(s, k, i) for k in (5, 15) for i, s in enumerate(khufu)]
    with ProcessPoolExecutor(8) as ex:
        base = list(ex.map(run, [(s, 0, 0, 0) for s in base_sites], chunksize=4))
        kh = list(ex.map(run, [(s, 0, 0, 0) for s in khufu], chunksize=4))
        res = list(ex.map(run, jobs, chunksize=8))
        su = list(ex.map(surrogate, sur + ksur, chunksize=4))
    keys = ("ours", "seyfzadeh", "motion")
    thr = {k: float(np.percentile([b[k] for b in base], 95)) for k in keys}
    n = len(inj_sites)
    rate = {k: [[float(np.mean([r[k] > thr[k] for r in res[(i * len(AMPS_MM) + j) * n:][:n]]))
                 for j in range(len(AMPS_MM))] for i in range(len(FREQS))] for k in keys}
    med = lambda rows: {k: float(np.median([r[k] for r in rows])) for k in keys} | dict(
        passing=float(np.mean([r["seyfzadeh"] > 0 for r in rows])), n=len(rows))
    groups = {"desert": med(base), "khufu": med(kh), "white noise": med(su[:64]), "desert surrogate, 5 px": med(su[64:128]),
              "desert surrogate, 15 px": med(su[128:192]), "khufu surrogate, 5 px": med(su[192:256]),
              "khufu surrogate, 15 px": med(su[256:320])}
    print("threshold", thr)
    for k in keys:
        print(k, "rows = Hz", FREQS, "cols = mm", AMPS_MM)
        print(np.array(rate[k]).round(2))
    for g, v in groups.items():
        print(g, {a: round(b, 5) for a, b in v.items()})
    (OUT / "injection_results.json").write_text(json.dumps(
        dict(freqs_hz=FREQS, amps_mm=AMPS_MM, sites=n, threshold=thr, detection_rate=rate, groups=groups), indent=1))

    from matplotlib.colors import LinearSegmentedColormap
    seq = LinearSegmentedColormap.from_list("seq", ["#ffffff", "#cce3fd", "#519ced", "#1757ac", "#0e3d7e"])
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.2), sharey=True, constrained_layout=True)
    for ax, k, title in zip(axes, keys, ("Our chain: tomogram peak", "Seyfzadeh's settings: best adjusted R²",
                                         "Shift series alone, before any depth fit")):
        g = np.array(rate[k])
        ax.imshow(g, cmap=seq, vmin=0, vmax=1, aspect="auto")
        for i in range(g.shape[0]):
            for j in range(g.shape[1]):
                ax.text(j, i, f"{100 * g[i, j]:.0f}", ha="center", va="center", fontsize=8,
                        color="white" if g[i, j] > 0.55 else "#191919")
        ax.set_xticks(range(len(AMPS_MM)), [f"{a:g}" for a in AMPS_MM])
        ax.set_xlabel("vibration amplitude (mm)")
        ax.set_title(title, loc="left", fontsize=10)
    axes[0].set_yticks(range(len(FREQS)), [f"{f:g}" for f in FREQS])
    axes[0].set_ylabel("vibration frequency (Hz)")
    fig.suptitle("Planted vibrations detected, percent of 24 desert sites (5 percent is chance)", x=0.01, ha="left", fontsize=11)
    fig.savefig(OUT / "injection.png", dpi=150)


if __name__ == "__main__":
    main()
