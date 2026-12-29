"""Maps from west_angelas.py: `west_angelas.py FOLDER` first, then `west_angelas_figure.py FOLDER`."""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from height_tilt import OUT

ROWS = (("0725_0728", "coherence", "Coherence, 25 to 28 July (110 m baseline)"), ("0725_0814", "coherence", "Coherence, 25 July to 14 August (12 m baseline)"),
        ("0725_0728", "terrain", "Phase, 25 to 28 July, terrain left in"), ("0725_0814", "left", "Phase, 25 July to 14 August, terrain removed"))


def main(folder):
    f, ax = plt.subplots(len(ROWS), 1, figsize=(13, 9.6), sharex=True, constrained_layout=True)
    for a, (name, what, title) in zip(ax, ROWS):
        z = np.load(f"{folder}/{name}.npz")
        s = z["ifg"] / np.sqrt(z["p"] * z["q"])
        extent = [0, s.shape[1] * 16 * 0.2998 / 1e3, 0, s.shape[0] * 100 * 0.0467 / 1e3]
        if what == "coherence":
            im = a.imshow(np.abs(s), cmap="gray", vmin=0, vmax=1, extent=extent, aspect="auto", origin="lower")
            f.colorbar(im, ax=a, label="coherence", pad=0.01)
        else:
            p = np.angle(s * np.exp(1j * np.nan_to_num(z["topo"]))) if what == "terrain" else np.angle(s * np.conj(s.sum()))
            im = a.imshow(p, cmap="twilight", vmin=-np.pi, vmax=np.pi, extent=extent, aspect="auto", origin="lower")
            f.colorbar(im, ax=a, label="radians", pad=0.01)
        a.set_title(title, loc="left", fontsize=10)
        a.set_ylabel("azimuth, km")
    ax[-1].set_xlabel("slant range, km")
    f.savefig(OUT / "west_angelas.png", dpi=110)


if __name__ == "__main__":
    main(sys.argv[1])
