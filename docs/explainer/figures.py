"""Diagrams for docs/biondi-protocol-explained.pdf. Simulated data only."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Polygon, Rectangle

from biondi import sim, subaperture, tomo, tracking

OUT = Path(__file__).parent
BLUE, RED, GREY, GOLD = "#1f5fa8", "#b22222", "#777777", "#c58a00"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})


def geometry():
    fig, ax = plt.subplots(figsize=(7.2, 3.3))
    x = np.linspace(-4, 4, 200)
    orbit = 3.0 - 0.02 * x ** 2
    ax.plot(x, orbit, color=GREY, lw=1)
    ax.plot(x[40:160], orbit[40:160], color=BLUE, lw=4, solid_capstyle="butt")
    ax.annotate("", xy=(3.9, 2.72), xytext=(3.1, 2.82), arrowprops=dict(arrowstyle="->", color=GREY))
    ax.text(0, 3.18, "satellite path during one image: about 15 s", ha="center", color=BLUE)
    ax.add_patch(Polygon([[-0.45, 0], [0.45, 0], [0, 0.55]], color=GOLD))
    ax.plot([-4, 4], [0, 0], color="#555555", lw=1)
    for xs in (-2.4, 0, 2.4):
        ax.plot([xs, 0], [3.0 - 0.02 * xs ** 2, 0.3], color=BLUE, lw=0.8, alpha=0.6)
    for lo, hi, col, lab in ((48, 108, RED, "sub-look A"), (60, 120, "#2e7d32", "sub-look B")):
        y0 = 2.6 if col == RED else 2.3
        ax.plot(x[lo:hi], orbit[lo:hi] - (3.0 - y0), color=col, lw=3, solid_capstyle="butt")
        ax.text(x[lo] - 0.1, orbit[lo] - (3.0 - y0), lab, ha="right", va="center", color=col, fontsize=8)
    ax.text(0.6, 0.25, "the radar stares at one spot", va="center")
    ax.text(2.2, 2.05, "each sub-look uses half of the path;\nneighbours overlap almost entirely",
            fontsize=8, color="#333333")
    ax.set_xlim(-4.2, 4.2); ax.set_ylim(-0.15, 3.4); ax.axis("off")
    fig.tight_layout(); fig.savefig(OUT / "fig_geometry.png", dpi=170); plt.close(fig)


def scene():
    radar = sim.Radar()
    rng = np.random.default_rng(3)
    targets = [sim.Target(rng.uniform(12, 52), rng.uniform(150, 870), amp=rng.uniform(4, 10))
               for _ in range(14)]
    return sim.simulate(radar, targets, shape=(64, 1024), clutter=1.0, seed=1)


def sublooks(slc):
    spec = np.fft.fftshift(np.mean(np.abs(np.fft.fft(slc, axis=1)) ** 2, axis=0))
    spec = np.convolve(spec, np.ones(9) / 9, mode="same")
    lo, hi = subaperture.occupied_band(slc)
    width = (hi - lo) // 2
    f = (np.arange(spec.size) - spec.size / 2) / (hi - lo)
    fig, ax = plt.subplots(figsize=(7.2, 2.7))
    ax.fill_between(f, spec / spec.max(), color="#cccccc", lw=0)
    starts = np.linspace(lo, hi - width, 33).round().astype(int)
    for k, (s, col, lab) in enumerate(((starts[8], RED, "master, look 9"),
                                       (starts[9], "#2e7d32", "slave, look 10"))):
        ax.add_patch(Rectangle((f[s], 0.0), f[s + width] - f[s], 1.12 + 0.1 * k, fill=False,
                               edgecolor=col, lw=1.8))
        ax.text(f[s + width] + 0.03, 1.02 + 0.2 * k, lab, color=col, fontsize=8, va="center")
    ax.annotate("", xy=(f[starts[-1]], 1.36), xytext=(f[starts[0]], 1.36),
                arrowprops=dict(arrowstyle="->", color=GREY))
    ax.text(f[starts[-1]] + 0.03, 1.36, "window slides in 32 small steps", va="center", color="#333333", fontsize=8)
    ax.set_xlabel("Doppler frequency (fraction of the image's band) = position along the satellite path")
    ax.set_yticks([]); ax.set_ylim(0, 1.5); ax.set_xlim(-0.62, 0.9)
    ax.set_title("One image, cut into overlapping Doppler windows", fontsize=9.5)
    fig.tight_layout(); fig.savefig(OUT / "fig_sublooks.png", dpi=170); plt.close(fig)


def track(slc):
    masters, slaves, centres = subaperture.split(slc, n_sub=32)
    r, a = 32, 512
    sl = (slice(r - 8, r + 8), slice(a - 16, a + 16))
    m, s = np.abs(masters[8][sl]), np.abs(slaves[8][sl])
    line = [(32, c) for c in range(200, 824, 26)]
    y, _ = tracking.track_line(masters, slaves, line)
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.4), gridspec_kw=dict(width_ratios=[1, 1, 1.5]))
    for ax, im, t in ((axes[0], m, "master patch"), (axes[1], s, "slave patch")):
        ax.imshow(im, cmap="gray", aspect="auto"); ax.set_title(t, fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
    ax = axes[2]
    ax.plot(y[12].imag, color=BLUE, lw=1.2, label="azimuth")
    ax.plot(y[12].real, color=RED, lw=1.2, label="range")
    ax.axhline(0, color=GREY, lw=0.6)
    ax.set_xlabel("look number"); ax.set_ylabel("measured shift (pixels)")
    ax.set_title("shifts at one pixel, still scene", fontsize=9)
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout(); fig.savefig(OUT / "fig_tracking.png", dpi=170); plt.close(fig)
    return y, centres


def inversion(y, centres):
    rng = np.random.default_rng(0)
    noise = (rng.normal(size=y.shape) + 1j * rng.normal(size=y.shape)) * np.abs(y).std() / np.sqrt(2)
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(width_ratios=[1.3, 1, 1]))
    yy = y[12] - y[12].mean()
    col, z = tomo.tomogram(y[12:13], centres)
    ax = axes[0]
    ax2 = ax.twiny()
    ax.plot(np.abs(yy), np.arange(yy.size), color=BLUE, lw=1.1)
    ax.set_ylabel("look number (blue)"); ax.set_xlabel("shift size (pixels)", color=BLUE)
    ax2.plot(col[:, 0], np.arange(col.shape[0]), color=RED, lw=1.1)
    ax2.set_xlabel("its Fourier transform, labelled 'depth'", color=RED)
    ax2.spines["top"].set_visible(True)
    ax.invert_yaxis()
    for ax, data, t in ((axes[1], y, "speckle scene, nothing moving"),
                        (axes[2], noise, "random numbers")):
        img, z = tomo.tomogram(data, centres)
        ax.imshow(img, aspect="auto", cmap="inferno", extent=[0, img.shape[1], z[-1], 0])
        ax.set_title(t, fontsize=9); ax.set_xlabel("position on the line")
        for sp in ax.spines.values():
            sp.set_visible(True)
    axes[1].set_ylabel("'depth' (m)")
    fig.tight_layout(); fig.savefig(OUT / "fig_inversion.png", dpi=170); plt.close(fig)


def averaging():
    t = np.linspace(0, 1, 4000)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.3), sharey=True)
    for ax, f, title in ((axes[0], 0.6, "slow motion: one cycle takes longer than a sub-look"),
                         (axes[1], 40, "fast motion: many cycles inside one sub-look")):
        ax.plot(t, np.sin(2 * np.pi * f * t), color=BLUE, lw=0.8)
        for lo, col in ((0.1, RED), (0.4, "#2e7d32")):
            sel = (t > lo) & (t < lo + 0.5)
            mean = np.sin(2 * np.pi * f * t[sel]).mean()
            ax.plot([lo, lo + 0.5], [mean, mean], color=col, lw=3, solid_capstyle="butt")
        ax.set_title(title, fontsize=8.5); ax.set_xlabel("time through the image"); ax.set_xticks([])
    axes[0].set_ylabel("position of the ground")
    axes[0].text(0.02, -1.35, "thick bars: the average each sub-look sees", fontsize=7.5, color="#333333")
    axes[0].set_ylim(-1.5, 1.2)
    fig.tight_layout(); fig.savefig(OUT / "fig_averaging.png", dpi=170); plt.close(fig)


if __name__ == "__main__":
    geometry()
    slc = scene()
    sublooks(slc)
    y, centres = track(slc)
    inversion(y, centres)
    averaging()
    print("figures written to", OUT)
