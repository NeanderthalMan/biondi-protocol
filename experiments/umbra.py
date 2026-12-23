"""Run the chain on real spotlight images: Umbra's open SICDs of Giza.

    .venv/bin/python experiments/umbra.py

Data (CC BY 4.0, Umbra Lab Inc.), anonymous download from
  s3://umbra-open-data-catalog/sar-data/tasks/ad hoc/Pyramids of Giza/
    44da7805-.../2023-02-08-07-54-55_UMBRA-04/..._SICD.nitf   253 MB, 1.2 s aperture
    5aa49658-.../2023-03-08-07-57-53_UMBRA-04/..._SICD.nitf   1.7 GB, 5.0 s aperture
saved under data/umbra-giza-2023-02-08/ and data/umbra-giza-2023-03-08/. Rows are
slant range, columns azimuth. The radar is to the west; Khufu's west face is the
bright triangle.

Lines were placed by eye on each image. The February file's own geolocation puts
Khufu about 450 pixels from where it appears, so it was not used.

Lines, the same five for each image:
  khufu_across  along azimuth across the lit west face
  khufu_down    along range from the apex down the face and into the dark side
  desert        open ground west of the pyramids, no structure
  noise         white noise given the same azimuth band as the image
  shuffled      khufu_across with the look order permuted
"""
import json
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from realdata import N_SUB, PAD, WINDOW, band_limited_noise, load, process, summary

ROOT = pathlib.Path(__file__).parent.parent
OUT = pathlib.Path(__file__).parent / "out"
SEQ = LinearSegmentedColormap.from_list("seq", ["#ffffff", "#cce3fd", "#519ced", "#1757ac", "#0e3d7e"])
INK, INK2, BLUE = "#191919", "#666666", "#257de0"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False})

SITES = {
    "umbra": dict(
        data="umbra-giza-2023-02-08", label="8 Feb 2023, 1.2 s aperture", aperture_s=1.18,
        view=(2850, 3750, 1950, 2900),
        lines={"khufu_across": [(3230, c) for c in range(2280, 2472, 3)],
               "khufu_down": [(r, 2365) for r in range(3125, 3573, 7)],
               "desert": [(1900, c) for c in range(1200, 1392, 3)]}),
    "umbra5s": dict(
        data="umbra-giza-2023-03-08", label="8 Mar 2023, 5.0 s aperture", aperture_s=5.04,
        view=(5200, 6800, 11200, 13200),
        lines={"khufu_across": [(5520, c) for c in range(11900, 12412, 8)],
               "khufu_down": [(r, 12150) for r in range(5400, 6168, 12)],
               "desert": [(3000, c) for c in range(4300, 4812, 8)]}),
}
TITLES = {"khufu_across": "Khufu, across\nthe lit face", "khufu_down": "Khufu, apex down\ninto the dark side",
          "desert": "Open desert,\nno structure", "noise": "White noise in\nthe image's band",
          "shuffled": "Khufu across,\nlook order shuffled"}


def run(key):
    site = SITES[key]
    slc = load(ROOT / "data" / site["data"])
    results = {name: process(slc, line) for name, line in site["lines"].items()}
    noise = band_limited_noise(slc, (2 * PAD + 1, 4096))
    results["noise"] = process(noise, [(PAD, c) for c in range(1024, 1024 + 64 * 3, 3)])
    results["shuffled"] = process(slc, site["lines"]["khufu_across"], shuffle=True)

    stats = {name: summary(r) for name, r in results.items()}
    stats["_setup"] = dict(n_sub=N_SUB, window=WINDOW, aperture_s=site["aperture_s"],
                           source=f"Umbra Open Data, {site['data']}, CC BY 4.0")
    (OUT / f"{key}_results.json").write_text(json.dumps(stats, indent=1))
    print(key, json.dumps({k: {m: round(v, 3) for m, v in s.items()} for k, s in stats.items() if k[0] != "_"}, indent=1))

    order = ["khufu_across", "khufu_down", "desert", "noise", "shuffled"]
    fig, axes = plt.subplots(2, 5, figsize=(12.5, 5.2), sharex=True, constrained_layout=True,
                             gridspec_kw=dict(height_ratios=[1, 3.2]))
    ref = np.median(results["desert"]["power"])
    for j, name in enumerate(order):
        r = results[name]
        n = r["tomogram"].shape[1]
        top, ax = axes[0, j], axes[1, j]
        top.set_title(TITLES[name], fontsize=9, loc="left")
        top.set_ylim(-14, 16)
        if name == "noise":
            top.text(n / 2, 1, "uniform by construction", color=INK2, fontsize=8, ha="center")
        else:
            top.plot(np.arange(n) + 0.5, 10 * np.log10(r["power"] / ref), color=BLUE, lw=2)
        ax.imshow(r["tomogram"] / r["tomogram"].max(), cmap=SEQ, vmin=0, vmax=1, aspect="auto",
                  extent=[0, n, r["z"][-1] + r["z"][1], 0], interpolation="nearest")
        ax.set_xlabel("pixel on line")
        if j:
            top.tick_params(labelleft=False)
            ax.tick_params(labelleft=False)
    axes[0, 0].set_ylabel("radar brightness\n(dB re desert)")
    axes[1, 0].set_ylabel('"depth" from Eq. 24 (m)')
    fig.suptitle(f"Umbra SICD of Giza, {site['label']} (CC BY 4.0). Chain output for five inputs, each scaled to its own maximum",
                 x=0.01, ha="left", fontsize=10)
    fig.savefig(OUT / f"{key}_tomograms.png", dpi=160)
    plt.close(fig)

    r0, r1, c0, c1 = site["view"]
    step = max(1, (r1 - r0) // 900)
    p = np.abs(np.asarray(slc[r0:r1, c0:c1])) ** 2
    p = p[:p.shape[0] // step * step, :p.shape[1] // step * step]
    p = p.reshape(p.shape[0] // step, step, p.shape[1] // step, step).mean(axis=(1, 3))
    db = 10 * np.log10(p + 1e-9)
    fig, ax = plt.subplots(figsize=(6.5, 6.2), constrained_layout=True)
    ax.imshow(db, cmap="gray", vmin=np.percentile(db, 5), vmax=np.percentile(db, 99.7),
              extent=[c0, c1, r1, r0], interpolation="nearest")
    for name, colour in (("khufu_across", "#f47230"), ("khufu_down", "#00b894")):
        rr, cc = zip(*site["lines"][name])
        ax.plot(cc, rr, color=colour, lw=2)
        ax.text(cc[-1] + (c1 - c0) * 0.012, rr[-1], name.replace("_", " "), color=colour, fontsize=9, va="center",
                bbox=dict(facecolor="black", edgecolor="none", pad=1.5, alpha=0.6))
    ax.set_xlabel("azimuth (pixel)")
    ax.set_ylabel("slant range (pixel)")
    ax.set_title(f"Khufu in the Umbra image, {site['label']}, with the two lines processed", loc="left", fontsize=10)
    fig.savefig(OUT / f"{key}_lines.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    for key in (sys.argv[1:] or SITES):
        run(key)
