"""Measured motion beside the motion GPS predicts, three Kilauea pairs: experiments/out/kilauea.png."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import kilauea as k

ROWS = [("episode", "19 to 25 August\n(the test)"), ("during", "20 to 23 August\n(the repeat)"), ("skip19", "16 to 25 August\n(chosen afterwards)")]


def flat(c, v, s, los):
    """v without the plane and piece constants of the fit."""
    i = c[:, 3].astype(int)
    level = lambda q: q - (np.bincount(i, q) / np.bincount(i))[i]
    base = np.stack([level(c[:, 0]), level(c[:, 1])], axis=1)
    return level(v) - base @ np.linalg.lstsq(base, level(v), rcond=None)[0]


rows = [r for r in ROWS if (k.ROOT / "data" / f"kilauea_{r[0]}.npz").exists()]
fig, axes = plt.subplots(len(rows), 3, figsize=(13, 4.1 * len(rows)), layout="constrained", squeeze=False)
for ax, (name, label) in zip(axes, rows):
    d = np.load(k.ROOT / "data" / f"kilauea_{name}.npz")
    scene = k.Scene(k.ROOT / "data/strips" / k.SCANS[k.PAIRS[name][0]])
    look = k.toward(scene)
    c = k.curves(d, look)
    c[:, 2] *= -scene.wavelength / (4e-3 * np.pi)
    los = k.predicted(name, c) @ look
    s, share, _ = k.fit(c, los)
    y, x = flat(c, c[:, 2], s, los), flat(c, los, s, los)
    top = 15
    for a, v, title in ((ax[0], x, "GPS predicts"), (ax[1], y, "Radar measures")):
        im = a.scatter(c[:, 0], c[:, 1], c=v, s=10, cmap="RdBu", vmin=-top, vmax=top)
        a.set(aspect="equal", xlim=(-3.4, 3.4), ylim=(-3.5, 3.5), xlabel="km east", title=title)
        t = np.linspace(0, 2 * np.pi, 100)
        a.plot(k.CRATER[0] + k.CRATER[2] * np.cos(t), k.CRATER[1] + k.CRATER[3] * np.sin(t), color="0.6", lw=1)
    ax[0].set_ylabel(f"{label}\n\nkm north")
    fig.colorbar(im, ax=ax[1], label="mm toward the radar")
    ax[2].scatter(x, y, s=8, color="#2a78d6", alpha=0.5, linewidths=0)
    e = np.array([-32, 32])
    ax[2].plot(e, e, color="0.6", lw=1, ls="--")
    ax[2].plot(e, s * e, color="#222", lw=1.5)
    ax[2].set(xlim=e, ylim=e, aspect="equal", xlabel="GPS predicts, mm", ylabel="radar measures, mm", title=f"scale {s:.2f} (dashed: 1)")
fig.savefig(k.OUT / "kilauea.png", dpi=110)
