"""Run the chain on simulated scenes and write figures + results.json.

    .venv/bin/python experiments/run.py

Part 1, scenes. One tomographic line through a field of bright scatterers over
speckle. The same line is processed for:
  vibrating   every scatterer vibrates at 12.5 kHz, 1 mm (the paper's regime,
              with a generous amplitude)
  stationary  identical scene and seeds, nothing moves
  speckle     no bright scatterers, speckle and noise only
  noise       white noise only
  shuffled    the vibrating case with the sub-aperture order permuted
  slow        scatterers drift on a 20 s period, 5 mm: motion the tracker can see

Part 2, sweep. One isolated scatterer, vibration frequency from 0.02 Hz to
12.5 kHz at 1 mm: how much the tracked shift series differs from a stationary
target.
"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

import biondi
from biondi import sim, subaperture, tracking

OUT = pathlib.Path(__file__).parent / "out"
OUT.mkdir(exist_ok=True)
RADAR = sim.Radar()
INK, INK2, BLUE, ORANGE = "#191919", "#666666", "#257de0", "#f47230"
SEQ = LinearSegmentedColormap.from_list("seq", ["#ffffff", "#cce3fd", "#519ced", "#1757ac", "#0e3d7e"])
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False})

SHAPE = (96, 2048)
LINE = [(48, a) for a in range(512, 1536, 16)]
N_SUB = 32


def scatterers(motion=None, seed=1):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(40):
        phase = rng.uniform(0, 2 * np.pi)
        m = motion(phase) if motion else (lambda t: np.zeros_like(t))
        out.append(sim.Target(rg=48 + rng.uniform(-6, 6), az=rng.uniform(500, 1548),
                              amp=rng.uniform(4, 12) * np.exp(1j * rng.uniform(0, 2 * np.pi)), motion=m))
    return out


def scenes():
    vib = lambda ph: sim.sinusoid(1e-3, 12_500.0, ph)
    slow = lambda ph: sim.sinusoid(5e-3, 0.05, ph)
    kw = dict(shape=SHAPE, clutter=1.0, noise=0.1, seed=7)
    return {
        "vibrating": sim.simulate(RADAR, scatterers(vib), **kw),
        "stationary": sim.simulate(RADAR, scatterers(), **kw),
        "speckle": sim.simulate(RADAR, [], **kw),
        "noise": sim.simulate(RADAR, [], shape=SHAPE, noise=1.0, seed=7),
        "slow": sim.simulate(RADAR, scatterers(slow), **kw),
    }


def contrast(img):
    return float(img.max() / np.median(img))


def corr(a, b):
    return float(np.corrcoef(a.ravel(), b.ravel())[0, 1])


def part1():
    res, tomos = {}, {}
    band = subaperture.occupied_band(scenes()["stationary"])
    for name, slc in scenes().items():
        masters, slaves, centres = subaperture.split(slc, n_sub=N_SUB, band=band)
        y, q = tracking.track_line(masters, slaves, LINE)
        img, z = biondi.tomo.tomogram(y, centres)
        tomos[name] = (img, z, y)
        res[name] = dict(rms_range_px=float(np.std(y.real)), rms_azimuth_px=float(np.std(y.imag)),
                         mean_peak_correlation=float(q.mean()), tomogram_contrast=contrast(img))
        if name == "vibrating":
            perm = np.random.default_rng(3).permutation(N_SUB)
            img_s, _ = biondi.tomo.tomogram(y[:, perm], centres)
            tomos["shuffled"] = (img_s, z, y[:, perm])
            res["shuffled"] = dict(tomogram_contrast=contrast(img_s))
    v, s = tomos["vibrating"], tomos["stationary"]
    res["vibrating_vs_stationary"] = dict(
        tomogram_correlation=corr(v[0], s[0]),
        max_shift_difference_px=float(np.abs(v[2] - s[2]).max()),
        tomogram_rel_difference=float(np.abs(v[0] - s[0]).max() / s[0].max()))
    res["slow_vs_stationary"] = dict(
        tomogram_correlation=corr(tomos["slow"][0], s[0]),
        max_shift_difference_px=float(np.abs(tomos["slow"][2] - s[2]).max()))

    order = ["vibrating", "stationary", "speckle", "noise", "shuffled", "slow"]
    titles = {"vibrating": "Scatterers vibrating\n12.5 kHz, 1 mm", "stationary": "Same scene,\nnothing moves",
              "speckle": "Speckle only,\nno scatterers", "noise": "White noise only",
              "shuffled": "Vibrating case,\nlook order shuffled", "slow": "Slow drift\n20 s period, 5 mm"}
    fig, axes = plt.subplots(1, 6, figsize=(13, 3.4), sharey=True, constrained_layout=True)
    for ax, name in zip(axes, order):
        img, z, _ = tomos[name]
        ax.imshow(img / img.max(), cmap=SEQ, vmin=0, vmax=1, aspect="auto", origin="upper",
                  extent=[0, len(LINE), z[-1] + (z[1] - z[0]), 0], interpolation="nearest")
        ax.set_title(titles[name], fontsize=9, loc="left")
        ax.set_xlabel("pixel on line")
    axes[0].set_ylabel('"depth" from Eq. 24 (m)')
    fig.suptitle("Simulated data. Output of the chain for six inputs, each scaled to its own maximum",
                 x=0.01, ha="left", fontsize=10)
    fig.savefig(OUT / "tomograms.png", dpi=160)
    plt.close(fig)
    return res


def track_single(motion, n_az, n_sub=16, shape_rg=16):
    """Shift series for one isolated target, cropping each sub-look to save memory."""
    az0 = n_az // 2
    slc = sim.simulate(RADAR, [sim.Target(shape_rg // 2, az0, motion=motion)], shape=(shape_rg, n_az))
    lo, hi = subaperture.occupied_band(slc)
    width = (hi - lo) // 2
    starts = np.linspace(lo, hi - width, n_sub + 1).round().astype(int)
    spec = np.fft.fftshift(np.fft.fft(slc, axis=1), axes=1)
    del slc
    crops = [subaperture.sublook(spec, s, width)[:, az0 - 32:az0 + 32] for s in starts]
    return np.array([complex(*tracking.shift_complex(a, b)[:2]) for a, b in zip(crops[:-1], crops[1:])])


def part2():
    freqs = [0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 30, 100, 300, 1000, 3000, 12_500]
    rows = []
    for f in freqs:
        # azimuth samples enough to hold the phase history without aliasing
        n_az = int(2 ** np.ceil(np.log2(max(4096, 4 * f * RADAR.duration * RADAR.az_oversample))))
        y0 = track_single(lambda t: np.zeros_like(t), n_az)
        y = track_single(sim.sinusoid(1e-3, f, 0.7), n_az)
        d = y - y0
        rows.append(dict(freq_hz=f, n_az=n_az, rms_range_px=float(np.sqrt(np.mean(d.real ** 2))),
                         rms_azimuth_px=float(np.sqrt(np.mean(d.imag ** 2)))))
        print(rows[-1], flush=True)
    plot_sweep(rows)
    return rows


def plot_sweep(rows):
    t_sub = RADAR.duration * 0.5
    fig, ax = plt.subplots(figsize=(7, 3.8), constrained_layout=True)
    f = [r["freq_hz"] for r in rows]
    floor = 0.005                                    # half the 1/100-pixel tracking step
    for key, colour, label in [("rms_azimuth_px", BLUE, "azimuth shift"), ("rms_range_px", ORANGE, "range shift")]:
        v = np.maximum([r[key] for r in rows], floor / 5)
        ax.loglog(f, v, color=colour, lw=2, marker="o", ms=5, label=label)
    ax.axhline(floor, color=INK2, lw=0.8, ls=":")
    ax.text(f[-1], floor * 1.15, "half the tracking step (1/100 pixel)", color=INK2, fontsize=8, ha="right")
    ax.axvline(1 / t_sub, color=INK2, lw=0.8, ls=":")
    ax.text(1 / t_sub * 0.9, 2.2e-3, "1 / sub-aperture duration (7.5 s)", color=INK2, fontsize=8, rotation=90, ha="right", va="bottom")
    ax.text(f[-1], floor / 5 * 1.2, "no change at all (zero, drawn at 0.001)", color=INK2, fontsize=8, ha="right")
    ax.set_xlabel("vibration frequency (Hz), amplitude 1 mm")
    ax.set_ylabel("rms change in tracked shift (pixels)")
    ax.set_title("Simulated data. What the sub-aperture tracker registers of a 1 mm vibration", loc="left", fontsize=10)
    ax.legend(frameon=False, loc="upper right")
    ax.grid(True, which="major", color="#e6e6e6", lw=0.6)
    fig.savefig(OUT / "sweep.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    results = dict(scenes=part1())
    print(json.dumps(results["scenes"], indent=1), flush=True)
    results["sweep"] = part2()
    (OUT / "results.json").write_text(json.dumps(results, indent=1))
