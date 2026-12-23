"""Two follow-ups to seyfzadeh.py, on the 5 s Giza image.

    .venv/bin/python experiments/seyfzadeh_persistence.py

persistence: he keeps a depth cell only if at least P neighbouring line positions,
  about 1 m apart, are positive at that depth (P = 7 or 8). Run with positions 1 m
  apart (32-pixel patches overlap) and 8 m apart (they do not), pyramid, desert, noise.
high count: his later models use K = 3208 looks, W = 1900 and a 1 Hz offset. Here
  1 Hz is taken as 5 Doppler bins of the 5 s image. Ellipse test off ("unrestricted").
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
from realdata import band_limited_noise, load
from seyfzadeh import OUT, ROOT, SITES

from biondi import seyfzadeh as sz
from biondi.subaperture import occupied_band

S, P = SITES["giza_5s"], 7
START = {"khufu": (5400, 12150), "desert": (2700, 4500), "noise": (80, 2048)}
TITLE = {"khufu": "Khufu", "desert": "open desert", "noise": "white noise"}


def persist(mask, p=P):
    """Keep True cells belonging to a run of >= p along axis 0 (line position)."""
    out = np.zeros_like(mask)
    for i in range(mask.shape[0] - p + 1):
        run = mask[i:i + p].all(axis=0)
        out[i:i + p] |= run
    return out


def image(kind, seed=31):
    slc = load(ROOT / "data" / S["data"])
    return band_limited_noise(slc, (2400, 4096), seed=seed) if kind == "noise" else slc


def dense(kind, step):
    slc, (r0, c) = image(kind), START[kind]
    line = [(r0 + step * i, c) for i in range(64)]
    q, centres = sz.trajectories(slc, line, S["spacing"])
    k_z = sz.kz(centres, S["v"] * S["use"], S["r"])
    z = np.linspace(1, 33, 65)
    r2, _ = sz.depth_scores(q, k_z, z)
    return np.nan_to_num(r2, nan=-1.0)


def high_count(kind):
    slc, (r0, c) = image(kind), START[kind]
    n = slc.shape[1]
    line = [(r0 + 12 * i, c) for i in range(12)]
    band = occupied_band(np.asarray(slc[r0:r0 + 144]))
    q, centres = sz.trajectories(slc, line, S["spacing"], band=band, n_looks=3208, cpad=n,
                                 offset=5 * n / 20272 / (band[1] - band[0]), half=0.1)
    k_z = sz.kz(centres, S["v"] * S["use"], S["r"])
    r2, _ = sz.depth_scores(q, k_z, np.linspace(1, 50, 50), w=1900, step=109, select=False)
    ok = np.isfinite(r2).all(axis=1)              # a pixel whose shift never leaves zero has no score
    return dict(pixels=len(line), pixels_with_no_motion_at_all=int((~ok).sum()),
                looks_exactly_zero=float((q == 0).all(axis=2).mean()),
                max=float(r2[ok].max()), median_of_pixel_max=float(np.median(r2[ok].max(axis=1))),
                cells_positive=float((r2[ok] > 0).mean()))


def main():
    with ProcessPoolExecutor(5) as ex:
        a = {(k, s): ex.submit(dense, k, s) for k in START for s in (5, 35)}
        b = {k: ex.submit(high_count, k) for k in START}
        maps, high = {k: f.result() for k, f in a.items()}, {k: f.result() for k, f in b.items()}
    out = {"high_count": high, "persistence": {}}
    for (k, s), r2 in maps.items():
        kept = persist(r2 > 0)
        out["persistence"][f"{k}/{'1m' if s == 5 else '8m'}"] = dict(
            cells_positive=float((r2 > 0).mean()), cells_kept=float(kept.mean()),
            positives_surviving=float(kept.sum() / max(1, (r2 > 0).sum())))
    print(json.dumps(out, indent=1))
    (OUT / "seyfzadeh_persistence.json").write_text(json.dumps(out, indent=1))

    from matplotlib.colors import LinearSegmentedColormap
    seq = LinearSegmentedColormap.from_list("seq", ["#cce3fd", "#519ced", "#1757ac", "#0e3d7e"])
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.2), sharey=True, constrained_layout=True)
    for ax, k in zip(axes, START):
        r2 = maps[k, 5]
        im = ax.imshow(np.where(persist(r2 > 0), r2, np.nan).T, cmap=seq, vmin=0, vmax=0.6, aspect="auto",
                       extent=[0, 64, 33, 1], interpolation="nearest")
        ax.set_title(TITLE[k], loc="left", fontsize=10)
        ax.set_xlabel("position on line (about 1 m apart)")
    axes[0].set_ylabel('"depth" (m)')
    fig.colorbar(im, ax=axes, label="adjusted R²", shrink=0.8)
    fig.suptitle("Seyfzadeh's published settings with P = 7. Same processing, three inputs", x=0.01, ha="left", fontsize=11)
    fig.savefig(OUT / "seyfzadeh_persistence.png", dpi=150)


if __name__ == "__main__":
    main()
