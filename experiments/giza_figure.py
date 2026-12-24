"""Figure for the README from the saved outputs of giza_heights.py and giza_5000.py."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from giza_heights import OUT, path
from matplotlib.colors import LinearSegmentedColormap

seq = LinearSegmentedColormap.from_list("seq", ["#ffffff", "#cce3fd", "#519ced", "#1757ac", "#0e3d7e"])
s, p = np.load(OUT / "giza_heights_sections.npz"), np.load(OUT / "giza_5000_images.npz")
x, h, _ = path("Khufu", "west")
fig, axes = plt.subplots(2, 4, figsize=(14, 7.6), constrained_layout=True)
for ax, (k, title) in zip(axes[0], (("real", "Khufu, west face"), ("shuffled", "look pairing scrambled"),
                                    ("buried -6 dB", "echo added 40 m down, -6 dB"), ("buried 0 dB", "echo added 40 m down, 0 dB"))):
    im = ax.imshow(s[f"2024-10-04/Khufu/west/{k}"].T, origin="lower", aspect="auto", cmap=seq, vmin=0, vmax=0.2,
                   extent=[x[0], x[-1], s["Z"][0], s["Z"][-1]])
    ax.plot(x, h, color="#d9480f", lw=1.2, label="true surface")
    ax.set_title(title, loc="left", fontsize=10)
    ax.set_xlabel("metres from the base, inwards")
axes[0, 0].set_ylabel("height from orbit geometry (m)")
axes[0, 0].legend(frameon=False, fontsize=8, loc="lower right")
fig.colorbar(im, ax=axes[0], label="correlation", shrink=0.8)
for ax, (k, title) in zip(axes[1], (("khufu", "Khufu"), ("desert", "open desert"), ("noise", "white noise"), ("shuffled", "Khufu, looks shuffled"))):
    im = ax.imshow(p[k] / np.median(p[k], axis=0), aspect="auto", cmap=seq, vmin=0, vmax=12, extent=[0, p[k].shape[1], p["z"][-1], p["z"][0]])
    ax.set_title(title, loc="left", fontsize=10)
    ax.set_xlabel("position on line")
axes[1, 0].set_ylabel('"depth" of Eq. 24 (m)')
fig.colorbar(im, ax=axes[1], label="energy over median", shrink=0.8)
fig.suptitle("5000 looks, Capella 4 Oct 2024. Top: height axis from the orbit. Bottom: the protocol as published", x=0.01, ha="left")
fig.savefig(OUT / "giza_5000.png", dpi=120)
