"""Elastic waves passing over a buried room: 3-D simulation with and without the room. Solver in waves.c, built on first use.

The rock is uniform limestone and loses no energy, which favours seeing the room."""
import pathlib
import subprocess
import tempfile

import numpy as np
from scipy.special import j0

VP, VS, RHO = 2600., 1500., 2300.      # m/s, m/s, kg/m3
AIR = 3                                # cells of air on top
SOURCE = pathlib.Path(__file__).with_name("waves.c")
KINDS = {"point": 0, "P": 1, "S": 2}


def build(folder):
    exe = pathlib.Path(folder) / "waves"
    if not exe.exists() or exe.stat().st_mtime < SOURCE.stat().st_mtime:
        subprocess.run(["cc", "-O3", "-ffast-math", "-mcpu=native", str(SOURCE), "-o", str(exe), "-lm"], check=True)
    return exe


def pulse(steps, dt, peak=45.):
    """Ricker pulse of force, 1 N at its top; strong from about 10 to 120 Hz."""
    x = (np.pi * peak * (np.arange(steps) * dt - 1.3 / peak)) ** 2
    return ((1 - 2 * x) * np.exp(-x)).astype("f4")


def simulate(folder, kind, room=None, size=(200, 160, 140), dx=1., time=.32, at=(115., 80.), source=(75., 80.), deep=95., sponge=25):
    """room: (length x, width y, height, cover) in metres, centred under `at`. Returns a dict of velocity maps over time."""
    nx, ny, nz = (round(s / dx) for s in size)
    dt = .9 * dx / (VP * 3 ** .5)
    steps, every = round(time / dt), max(1, round(.001 / dt))
    a = np.zeros((nx, ny, nz), "u1")
    a[:, :, :AIR] = 1
    if room:
        cell = [slice(round((c - s / 2) / dx), round((c + s / 2) / dx)) for c, s in zip(at, room)]
        a[cell[0], cell[1], AIR + round(room[3] / dx):AIR + round((room[3] + room[2]) / dx)] = 1
    f = pulse(steps, dt)
    with tempfile.TemporaryDirectory(dir=folder) as d:
        d = pathlib.Path(d)
        (d / "in").write_bytes(a.tobytes() + np.array([VP, VS, RHO]).tobytes() + f.tobytes())
        subprocess.run([str(build(folder)), str(d / "in"), str(d / "out"), *map(str, (nx, ny, nz, AIR, dx, dt, steps, every, KINDS[kind], round(source[0] / dx),
                        round(source[1] / dx), AIR + round(deep / dx), round(sponge / dx)))], check=True)
        r = np.fromfile(d / "out", "f4").reshape(-1, 2 * nx * ny + nx * nz)
    n = nx * ny
    return dict(vz=r[:, :n].reshape(-1, nx, ny), vx=r[:, n:2 * n].reshape(-1, nx, ny), slice=r[:, 2 * n:].reshape(-1, nx, nz),
                t=np.arange(len(r)) * every * dt, force=f, dt=dt, dx=dx)


def spectrum(run, key, freqs):
    """Displacement per newton (or per N/m2 for a plane wave) at each frequency: (frequency, x, y)."""
    w, t = 2 * np.pi * np.asarray(freqs, float), run["t"]
    v = np.tensordot(np.exp(-1j * np.outer(w, t)), run[key], 1) * (t[1] - t[0])
    s = np.arange(len(run["force"])) * run["dt"]
    f = np.exp(-1j * np.outer(w, s)) @ run["force"] * run["dt"]
    return v / (1j * w * f)[:, None, None]


def lamb(r, freq):
    """Exact vertical motion per newton of a uniform half-space at distance r from a vertical force (Lamb 1904), size only."""
    w = 2 * np.pi * freq * (1 - .0005j)
    ka, kb = w / VP, w / VS
    k = np.linspace(0, 60 * abs(kb), 2000001)[1:]
    a, b = np.sqrt(k ** 2 - ka ** 2 + 0j), np.sqrt(k ** 2 - kb ** 2 + 0j)
    y = k * a * kb ** 2 / ((2 * k ** 2 - kb ** 2) ** 2 - 4 * k ** 2 * a * b)
    limit = -.5 / (1 - (VS / VP) ** 2)            # its value at large k, whose integral is known: limit / r
    return abs(np.trapezoid((y - limit) * j0(k * r), k) + limit / r) / (2 * np.pi * RHO * VS ** 2)
