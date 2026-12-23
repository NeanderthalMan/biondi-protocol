"""Run the chain on a real spotlight image: Umbra's open SICD of Giza, 8 Feb 2023.

    .venv/bin/python experiments/umbra.py

Data (CC BY 4.0, Umbra Lab Inc.), 253 MB, anonymous download:
  s3://umbra-open-data-catalog/sar-data/tasks/ad hoc/Pyramids of Giza/
    44da7805-2129-4105-add8-2403bf671f40/2023-02-08-07-54-55_UMBRA-04/
    2023-02-08-07-54-55_UMBRA-04_SICD.nitf
saved under data/umbra-giza-2023-02-08/. Rows are slant range (0.385 m), columns
azimuth (0.80 m). The radar is to the west; Khufu's west face is the bright
triangle near row 3200, column 2365.

Lines were placed by eye on the image. The file's own geolocation puts Khufu
about 450 pixels from where it appears, so it was not used.

Lines:
  khufu_across  along azimuth across the lit west face
  khufu_down    along range from the apex down the face and into the shadow
  desert        open ground west of the pyramids, no structure
  noise         white noise given the same azimuth band as the image
  shuffled      khufu_across with the look order permuted
"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from biondi import subaperture, tomo, tracking

ROOT = pathlib.Path(__file__).parent.parent
DATA = ROOT / "data" / "umbra-giza-2023-02-08"
OUT = pathlib.Path(__file__).parent / "out"
SEQ = LinearSegmentedColormap.from_list("seq", ["#ffffff", "#cce3fd", "#519ced", "#1757ac", "#0e3d7e"])
INK, INK2, BLUE = "#191919", "#666666", "#257de0"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False})

N_SUB, WINDOW, PAD = 32, (16, 32), 24
LINES = {
    "khufu_across": [(3230, c) for c in range(2280, 2472, 3)],
    "khufu_down": [(r, 2365) for r in range(3125, 3573, 7)],
    "desert": [(1900, c) for c in range(1200, 1392, 3)],
}
TITLES = {"khufu_across": "Khufu, across\nthe lit face", "khufu_down": "Khufu, apex down\ninto the shadow",
          "desert": "Open desert,\nno structure", "noise": "White noise in\nthe image's band",
          "shuffled": "Khufu across,\nlook order shuffled"}


def load():
    npy = DATA / "slc.npy"
    if npy.exists():
        return np.load(npy, mmap_mode="r")
    from sarpy.io.complex.converter import open_complex
    slc = open_complex(str(next(DATA.glob("*_SICD.nitf"))))[:, :].astype(np.complex64)
    np.save(npy, slc)
    return slc


def process(slc, line, band, shuffle=False):
    rows = [r for r, _ in line]
    r0, r1 = min(rows) - PAD, max(rows) + PAD
    strip = np.asarray(slc[r0:r1])
    masters, slaves, centres = subaperture.split(strip, n_sub=N_SUB, band=band)
    local = [(r - r0, c) for r, c in line]
    y, q = tracking.track_line(masters, slaves, local, window=WINDOW)
    if shuffle:
        y = y[:, np.random.default_rng(3).permutation(N_SUB)]
    img, z = tomo.tomogram(y, centres)
    hr, ha = WINDOW[0] // 2, WINDOW[1] // 2
    power = np.array([np.mean(np.abs(strip[r - hr:r + hr, c - ha:c + ha]) ** 2) for r, c in local])
    return dict(tomogram=img, z=z, shifts=y, quality=q, power=power)


def summary(res):
    y, img = res["shifts"], res["tomogram"]
    per_pixel = np.sqrt(np.mean(np.abs(y - y.mean(axis=1, keepdims=True)) ** 2, axis=1))
    return dict(rms_range_px=float(np.std(y.real)), rms_azimuth_px=float(np.std(y.imag)),
                mean_peak_correlation=float(res["quality"].mean()),
                tomogram_contrast=float(img.max() / np.median(img)),
                corr_shift_noise_vs_backscatter_db=float(
                    np.corrcoef(np.log10(per_pixel), 10 * np.log10(res["power"]))[0, 1]))


def main():
    slc = load()
    band = subaperture.occupied_band(np.asarray(slc[2000:2400]))
    results = {name: process(slc, line, band) for name, line in LINES.items()}

    rng = np.random.default_rng(11)
    shape = (2 * PAD + 1, slc.shape[1])
    white = rng.normal(size=shape) + 1j * rng.normal(size=shape)
    spec = np.fft.fftshift(np.fft.fft(white, axis=1), axes=1)
    spec[:, :band[0]] = 0
    spec[:, band[1]:] = 0
    noise = np.fft.ifft(np.fft.ifftshift(spec, axes=1), axis=1)
    results["noise"] = process(noise, [(PAD, c) for c in range(2280, 2472, 3)], band)
    results["shuffled"] = process(slc, LINES["khufu_across"], band, shuffle=True)

    stats = {name: summary(r) for name, r in results.items()}
    stats["_setup"] = dict(n_sub=N_SUB, window=WINDOW, azimuth_band=band, aperture_s=1.18,
                           source="Umbra Open Data, 2023-02-08 UMBRA-04 SICD, CC BY 4.0")
    (OUT / "umbra_results.json").write_text(json.dumps(stats, indent=1))
    print(json.dumps(stats, indent=1))

    order = ["khufu_across", "khufu_down", "desert", "noise", "shuffled"]
    fig, axes = plt.subplots(2, 5, figsize=(12.5, 5.2), sharex=True, constrained_layout=True,
                             gridspec_kw=dict(height_ratios=[1, 3.2]))
    for j, name in enumerate(order):
        r = results[name]
        n = r["tomogram"].shape[1]
        top, ax = axes[0, j], axes[1, j]
        top.plot(np.arange(n) + 0.5, 10 * np.log10(r["power"] / np.median(results["desert"]["power"])),
                 color=BLUE, lw=2)
        top.set_title(TITLES[name], fontsize=9, loc="left")
        top.set_ylim(-12, 14)
        ax.imshow(r["tomogram"] / r["tomogram"].max(), cmap=SEQ, vmin=0, vmax=1, aspect="auto",
                  extent=[0, n, r["z"][-1] + r["z"][1], 0], interpolation="nearest")
        ax.set_xlabel("pixel on line")
        if j:
            top.tick_params(labelleft=False)
            ax.tick_params(labelleft=False)
    axes[0, 3].lines[0].remove()
    axes[0, 3].text(32, 1, "uniform by construction", color=INK2, fontsize=8, ha="center")
    axes[0, 0].set_ylabel("radar brightness\n(dB re desert)")
    axes[1, 0].set_ylabel('"depth" from Eq. 24 (m)')
    fig.suptitle("Umbra SICD of Giza, 8 Feb 2023 (CC BY 4.0). Chain output for five inputs, each scaled to its own maximum",
                 x=0.01, ha="left", fontsize=10)
    fig.savefig(OUT / "umbra_tomograms.png", dpi=160)

    a = np.abs(np.asarray(slc[2850:3750, 1950:2900]))
    db = 20 * np.log10(a + 1e-3)
    fig, ax = plt.subplots(figsize=(6.5, 6.2), constrained_layout=True)
    ax.imshow(db, cmap="gray", vmin=np.percentile(db, 5), vmax=np.percentile(db, 99.7),
              extent=[1950, 2900, 3750, 2850], interpolation="nearest")
    for name, colour in (("khufu_across", "#f47230"), ("khufu_down", "#00b894")):
        rr, cc = zip(*LINES[name])
        ax.plot(cc, rr, color=colour, lw=2)
        ax.text(cc[-1] + 12, rr[-1], name.replace("_", " "), color=colour, fontsize=9, va="center",
                bbox=dict(facecolor="black", edgecolor="none", pad=1.5, alpha=0.6))
    ax.set_xlabel("azimuth (pixel)")
    ax.set_ylabel("slant range (pixel)")
    ax.set_title("Khufu in the Umbra image, with the two lines processed", loc="left", fontsize=10)
    fig.savefig(OUT / "umbra_lines.png", dpi=140)


if __name__ == "__main__":
    main()
