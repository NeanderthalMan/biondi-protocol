"""Waves over buried rooms: runs the simulations of docs/wave-simulation.md and scores them.
    python experiments/wave_sim.py run FOLDER [WORKERS]     the runs, about 1 to 3 minutes each on one core
    python experiments/wave_sim.py report FOLDER            numbers and figure
"""
import json
import os
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent.parent))
from biondi import forward, waves

OUT = pathlib.Path(__file__).parent / "out"
ROOMS = {                                  # length, width, height, cover, metres
    "King's Chamber, 60 m down": (10, 5, 6, 60),
    "Room 16 x 16 m, 20 m down": (16, 16, 6, 20),
    "Room 12 x 12 m, 4 m roof": (12, 12, 5, 4),
}
FREQS = np.arange(10, 101, 2.)
FINE = dict(size=(90, 90, 80), at=(45., 45.), deep=45., sponge=20, time=.16)      # smaller block for the finer-grid check
JOBS = {f"{kind}-{i}": (kind, room, {}) for kind in ("P", "S", "point") for i, room in enumerate([None, *ROOMS.values()])}
JOBS.update({f"check{dx}-{i}": ("P", room, dict(FINE, dx=dx)) for dx in (1., .5) for i, room in enumerate([None, ROOMS["Room 12 x 12 m, 4 m roof"]])})
FORCE = 270e3                              # newtons, peak, of a large seismic survey truck
FLOORS = {"best case, one pass": forward.phase_floor(45, 300), "smallest found on desert": 3e-4}


def one(folder, name):
    out = pathlib.Path(folder) / f"{name}.npz"
    if not out.exists():
        kind, room, kw = JOBS[name]
        r = waves.simulate(folder, kind, room, **kw)
        np.savez(out, uz=waves.spectrum(r, "vz", FREQS).astype("c8"), ux=waves.spectrum(r, "vx", FREQS).astype("c8"),
                 **({"slice": r["slice"], "t": r["t"], "vz": r["vz"]} if not kw else {}))
    return name


def change(folder, kind, i):
    """(frequency, x, y): size of the change the room makes, vertical; and the motion without the room."""
    z = [np.load(pathlib.Path(folder) / f"{kind}-{n}.npz") for n in (0, i)]
    return np.abs(z[1]["uz"] - z[0]["uz"]), np.abs(z[0]["uz"]), np.abs(z[1]["ux"] - z[0]["ux"]), np.abs(z[0]["ux"])


def report(folder):
    res = dict(rock=dict(vp=waves.VP, vs=waves.VS, rho=waves.RHO), floors_um={k: v * 1e6 for k, v in FLOORS.items()}, truck_newtons=FORCE, rooms={})
    inner = (slice(None), slice(30, 170), slice(30, 130))
    at = lambda y: {f"{f:g} Hz": float(y[FREQS == f][0]) for f in (10, 20, 30, 50, 80, 100)}
    band = np.linspace(1, 50, 981)
    for i, (name, room) in enumerate(ROOMS.items(), 1):
        dz, z, _, _ = change(folder, "P", i)
        _, _, dx, x = change(folder, "S", i)
        over = (slice(None), slice(75, 156), slice(40, 121))          # within 40 m of the room's centre
        p = dz[over].max((1, 2)) / z[:, 115, 80]
        s = dx[over].max((1, 2)) / x[:, 115, 80]
        d, u, _, _ = change(folder, "point", i)
        near = np.hypot(*np.meshgrid(np.arange(200) - 75, np.arange(160) - 80, indexing="ij")) < 5     # the truck itself
        d[:, near] = 0
        per_newton = d[inner].max((1, 2))
        best = int(per_newton.argmax())
        ratio = np.interp(band, FREQS, np.maximum(p, s)) * np.minimum(1, band / FREQS[0])
        amb = {q: float(np.sqrt(np.trapezoid((forward.ambient_asd(band, q) * ratio) ** 2, band)) * 1e6) for q in ("quiet", "noisy", "urban")}
        a = (np.prod(room[:3]) * 3 / 4 / np.pi) ** (1 / 3)            # radius of a ball of the same volume
        res["rooms"][name] = dict(
            change_from_wave_below_P=at(p), change_from_wave_below_S=at(s), largest_change=[float(max(p.max(), s.max())), float(FREQS[np.maximum(p, s).argmax()])],
            scaling_law=at(forward.perturbation(FREQS, a, room[3], waves.VS, 3)),
            truck_change_um=at(per_newton * FORCE * 1e6), truck_best=[float(per_newton[best] * FORCE * 1e6), float(FREQS[best])],
            truck_total_motion_over_room_um=float(u[best, 115, 80] * FORCE * 1e6),
            newtons_needed={k: float(v / per_newton[best]) for k, v in FLOORS.items()}, trucks_needed={k: float(v / per_newton[best] / FORCE) for k, v in FLOORS.items()},
            half_width_m=float(np.sqrt((d[best][inner[1:]] > per_newton[best] / 2).sum() * 4 / np.pi)), ambient_change_um=amb)
    q = []
    for dx in (1., .5):
        d, z, _, _ = change(folder, f"check{dx}", 1)
        c = round(45 / dx)
        q.append(d[:, c, c] / z[:, c, c])
    res["finer_grid_check"] = {"1 m cells": at(q[0]), "0.5 m cells": at(q[1])}
    OUT.joinpath("wave_sim.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
    figure(folder, res)


def figure(folder, res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    ink, soft, colours = "#1a1a1a", "#666666", ("#257de0", "#f47230", "#00b894")
    plt.rcParams.update({"font.size": 9, "text.color": ink, "axes.labelcolor": soft, "xtick.color": soft, "ytick.color": soft, "axes.edgecolor": "#bbbbbb",
                         "axes.spines.top": False, "axes.spines.right": False})
    two = LinearSegmentedColormap.from_list("two", ["#1c5cab", "#86b6ef", "#f0efec", "#ec835a", "#a8321a"])
    one_hue = LinearSegmentedColormap.from_list("one", ["#ffffff", "#86b6ef", "#257de0", "#0d366b"])
    fig, ax = plt.subplots(3, 3, figsize=(12, 11.5), gridspec_kw=dict(height_ratios=(1, 1, 1.15)), layout="constrained")
    plain = np.load(pathlib.Path(folder) / "P-0.npz")
    now = int(np.argmin(abs(plain["t"] - .085)))
    top = np.abs(plain["slice"]).max()
    for i, (name, room) in enumerate(ROOMS.items()):
        z = np.load(pathlib.Path(folder) / f"P-{i + 1}.npz")
        a = ax[0, i]
        im0 = a.imshow((z["slice"][now] - plain["slice"][now]).T / top * 100, extent=(-115, 85, 137, -3), cmap=two, vmin=-20, vmax=20, aspect="equal")
        a.add_patch(plt.Rectangle((-room[0] / 2, room[3]), room[0], room[2], fc="white", ec=ink, lw=1))
        a.axhline(0, color=ink, lw=.8)
        a.set(xlim=(-70, 70), ylim=(90, -8), title=name)
        a = ax[1, i]
        d, u, _, _ = change(folder, "P", i + 1)
        n = int(np.flatnonzero(FREQS == 50)[0])
        m = d[n] / u[n, 115, 80] * 100
        im = a.imshow(m.T, extent=(-115, 85, 80, -80), cmap=one_hue, vmin=0, vmax=m[75:156, 40:121].max())
        a.add_patch(plt.Rectangle((-room[0] / 2, -room[1] / 2), room[0], room[1], fc="none", ec=ink, lw=1))
        a.set(xlim=(-40, 40), ylim=(40, -40), xlabel="metres")
        fig.colorbar(im, ax=a, shrink=.8, label="% of the ground's own motion")
    fig.colorbar(im0, ax=ax[0, 2], shrink=.8, label="% of the wave's peak, clipped")
    ax[0, 0].set_ylabel("Side view, metres down\nwaves the room adds, wave from below", color=ink)
    ax[1, 0].set_ylabel("From above, metres\nchange at the surface, 50 Hz", color=ink)
    for a in ax[2]: a.remove()
    grid = ax[2, 0].get_gridspec()
    a = fig.add_subplot(grid[2, :2])
    for i, (name, c) in enumerate(zip(ROOMS, colours), 1):
        d, u, _, _ = change(folder, "P", i)
        y = d[:, 75:156, 40:121].max((1, 2)) / u[:, 115, 80] * 100
        a.plot(FREQS, y, color=c, lw=2); a.annotate(name, (100, y[-1]), xytext=(6, 0), textcoords="offset points", va="center")
    a.set(yscale="log", xlim=(10, 130), xlabel="Shaking, times per second (Hz)", xticks=range(20, 101, 20), title="Largest change at the surface, % of the ground's own motion")
    a.yaxis.set_major_formatter(lambda v, _: f"{v:g}"); a.grid(axis="y", color="#e6e6e6")
    a = fig.add_subplot(grid[2, 2])
    v = [r["truck_best"][0] for r in res["rooms"].values()]
    a.scatter(v, range(3), c=colours, s=70, zorder=3)
    for y, x in enumerate(v): a.annotate(f"{x:.2g} \u00b5m", (x, y), xytext=(0, 9), textcoords="offset points", ha="center")
    for (name, f), h in zip(res["floors_um"].items(), (-.8, -.45)): a.axvline(f, color=ink, lw=1, ls="--"); a.text(f / 1.2, h, f"{name}, {f:.1f} \u00b5m" if f < 10 else f"{name}, {f:.0f} \u00b5m", fontsize=8, va="center", ha="right", bbox=dict(fc="white", ec="none", pad=1))
    a.set_yticks(range(3), [q.replace(", ", ",\n") for q in ROOMS])
    a.set(xscale="log", xlim=(8e-4, 1e3), ylim=(2.5, -1.1), xlabel="micrometres", title="Change made by one 270 kN survey truck,\nagainst what a radar pass can see")
    fig.savefig(OUT / "wave_sim.png", dpi=130)


if __name__ == "__main__":
    what, folder = sys.argv[1:3]
    if what == "run":
        from concurrent.futures import ProcessPoolExecutor, as_completed
        os.nice(10)
        waves.build(folder)
        with ProcessPoolExecutor(int(sys.argv[3]) if len(sys.argv) > 3 else 3) as ex:
            for f in as_completed([ex.submit(one, folder, n) for n in JOBS]):
                print(f.result(), flush=True)
    else:
        report(folder)
