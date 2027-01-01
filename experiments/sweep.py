"""Settings sweep: is there a sweet spot among the settings the paper leaves open? Rule in PREREG_sweep.md.

One job = one scan, one look length, one taper, one planted motion (or none). It measures every spacing, window and tracker at once and writes
a small file, so jobs can run anywhere in any order. Needs only numpy, scipy and the cut-out scans (`cut`, 200 MB, made once).

    python experiments/sweep.py cut FOLDER             needs the scans
    python experiments/sweep.py jobs                   prints the job names
    python experiments/sweep.py run FOLDER JOB ...     what a farm node runs
    python experiments/sweep.py all FOLDER WORKERS     every missing job, on this machine
"""
import itertools
import os
import pathlib
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path[:0] = [str(pathlib.Path(__file__).parent.parent), str(pathlib.Path(__file__).parent)]
import numpy as np
from scipy import fft, signal


LENGTHS = (1 / 2, 1 / 4, 1 / 8, 1 / 16, 1 / 32)       # of the dwell
TAPERS = ("hamming", "none")
SPACINGS = (.005, .02, .06, .125, .5)                 # between the two looks of a pair, of a look length
WINDOWS = ((8, 2.4), (16, 4.8), (32, 9.6), (64, 9.6)) # samples along the track (about two per resolution cell), metres across
TRACKERS = ("phase", "brightness")
CENTRES = 384                                         # looks per series; 96 lose the motion, see PREREG_sweep.md
AMPLITUDES, RATES = (.1e-3, .3e-3, .6e-3, 1e-3), (1.1, 3.3, 9.7, 31.)
TRAIN, TRANSFER = "20240916", ("20241004", "20250602")
PATCH = 12.                                           # metres, radius of a planted patch
SETTINGS = list(itertools.product(range(len(SPACINGS)), range(len(WINDOWS)), range(len(TRACKERS))))


def jobs():
    """Planted motion on desert of the training scan first, then the pyramid on all three."""
    looks = [(l, t) for l in range(len(LENGTHS)) for t in range(len(TAPERS))]
    out = [f"desert-{TRAIN}-{l}-{t}-still" for l, t in looks]
    out += [f"desert-{TRAIN}-{l}-{t}-{a}{r}" for l, t in looks for a in range(len(AMPLITUDES)) for r in range(len(RATES))]
    return out + [f"khufu-{d}-{l}-{t}-still" for d in (TRAIN, *TRANSFER) for l, t in looks]


def desert_points():
    """48 places to shake, then 16 that stay still, 40 m apart on flat desert; latitude, longitude, height."""
    import kings
    lat, lon = 29.966373, 31.123144                   # desert_b of experiments/repeat.py
    n, e = np.meshgrid((np.arange(8) - 3.5) * 40, (np.arange(8) - 3.5) * 40, indexing="ij")
    p = np.column_stack((lat + n.ravel() / 110850., lon + e.ravel() / 96500., np.full(64, kings.PAVEMENT)))
    order = np.r_[[i for i in range(64) if i % 4], [i for i in range(64) if not i % 4]]
    return p[order]


def cut(folder):
    """The part of each scan that is needed, its look times and the steering geometry, in one file per scene."""
    import kings
    for name, d in [("desert", TRAIN)] + [("khufu", d) for d in (TRAIN, *TRANSFER)]:
        s = (kings.Iceye if d == "20250602" else kings.Capella)(kings.ROOT / "data" / kings.FOLDER[d])
        pts = desert_points() if name == "desert" else kings.stations()
        rc = s.pixels(pts)
        lo = np.floor(rc.min(0)).astype(int) - s.guard
        shape = tuple(fft.next_fast_len(int(k)) for k in np.ceil(rc.max(0)).astype(int) + s.guard - lo)
        img = s.read(lo, shape).astype(np.complex64)
        spec, tau, _ = s.spectrum(img)
        if tau.shape != img.shape:                    # ICEYE: time runs along rows only; its spectrum is made here in both directions
            tau = np.broadcast_to(tau, img.shape)
            spec = fft.fft(spec, axis=1)
        grid = np.linspace(0, s.T, 257)
        g = kings.geometry(s, grid, pts)
        np.savez(pathlib.Path(folder) / f"{name}-{d}.npz", spec=spec.astype(np.complex64), tau=(tau / s.T).astype("f4"), at=(rc - lo).astype("f4"),
                 spacing=s.spacing, dwell=s.T, wavelength=.0311, grid=grid, img=img, **g)
        print(name, d, img.shape, flush=True)


def up2(x, axis):
    """Twice as many samples along an axis, so that a brightness image holds its full band."""
    n = x.shape[axis]
    x = np.moveaxis(x, axis, -1)
    y = np.zeros((*x.shape[:-1], 2 * n), x.dtype)
    y[..., :n // 2], y[..., -(n // 2):] = x[..., :n // 2], x[..., -(n // 2):]
    return np.moveaxis(y, -1, axis)


def displacement(a, b, brightness):
    """biondi.scan.displacement in single precision: shift of b against a, (n, 2) samples, no step size."""
    f = 1
    if brightness:
        a, b = (np.abs(fft.ifft2(up2(up2(fft.fft2(x), 1), 2))) ** 2 for x in (a, b))
        a, b = ((x - x.mean((1, 2), keepdims=True)).astype(np.complex64) for x in (a, b))
        f = 2
    cross = fft.fft2(b) * fft.fft2(a).conj()
    n, p, q = cross.shape
    peak = np.abs(fft.ifft2(cross)).reshape(n, -1).argmax(1)
    d = np.stack(np.unravel_index(peak, (p, q)), 1).astype(float)
    d -= np.where(d > np.array([p, q]) // 2, [p, q], 0)
    w0, w1 = 2j * np.pi * fft.fftfreq(p), 2j * np.pi * fft.fftfreq(q)
    cross /= np.abs(cross).max((1, 2), keepdims=True) + 1e-30
    for _ in range(8):
        e0, e1 = np.exp(d[:, :1] * w0), np.exp(d[:, 1:] * w1)
        A = np.stack([e0, e0 * w0, e0 * w0 ** 2], 1).astype(np.complex64)
        B = np.stack([e1, e1 * w1, e1 * w1 ** 2], 2).astype(np.complex64)
        g = (A @ cross @ B).astype(complex)
        c = g[:, 0, 0].conj()
        g0, g1 = 2 * (g[:, 1, 0] * c).real, 2 * (g[:, 0, 1] * c).real
        h00, h11 = 2 * (g[:, 2, 0] * c).real + 2 * abs(g[:, 1, 0]) ** 2, 2 * (g[:, 0, 2] * c).real + 2 * abs(g[:, 0, 1]) ** 2
        h01 = 2 * (g[:, 1, 1] * c).real + 2 * (g[:, 1, 0] * g[:, 0, 1].conj()).real
        det = h00 * h11 - h01 ** 2
        ok = (h00 < 0) & (det > 0)
        safe = np.where(ok, det, 1)
        step = np.clip(np.where(ok[:, None], np.stack([-(h11 * g0 - h01 * g1) / safe, -(h00 * g1 - h01 * g0) / safe], 1), 0), -.25, .25)
        d += step
        if np.abs(step).max() < 1e-5:
            break
    return d / f


class Scene:
    def __init__(self, folder, name, date, plant):
        copy = name.startswith("copy")
        with np.load(pathlib.Path(folder) / f"{'khufu' if copy else name}-{date}.npz") as z:
            self.spec, self.tau, self.at, self.spacing, self.T = z["spec"], np.nan_to_num(z["tau"], nan=-9.), z["at"], z["spacing"], float(z["dwell"])
            img = z["img"] if copy or plant else None
            lam = float(z["wavelength"])
        if copy:                                      # the same brightness over 3 x 3 pixels, random detail, nothing moving
            from scipy.ndimage import uniform_filter
            rng = np.random.default_rng(int(name[4:]))
            x = np.sqrt(uniform_filter(np.abs(img) ** 2, 3)) * (rng.normal(size=img.shape) + 1j * rng.normal(size=img.shape))
            self.spec = fft.fft2(x.astype(np.complex64)) * (self.tau > -1)
        if plant:
            amp, rate = plant
            m = np.zeros(img.shape, "f4")
            i, j = np.indices(img.shape, sparse=True)
            for r, c in self.at[:48]:
                m = np.maximum(m, (((i - r) * self.spacing[0]) ** 2 + ((j - c) * self.spacing[1]) ** 2 < PATCH ** 2).astype("f4"))
            self.spec = self.spec + fft.fft2(img * m) * (np.exp(4j * np.pi / lam * amp * np.sin(2 * np.pi * rate * self.tau * self.T)) - 1) * (self.tau > -1)
        self.rows = np.arange(self.spec.shape[0])
        on = (self.tau > -1).any(1)
        f = fft.fftfreq(len(on))[on]
        self.band = f.max() - f.min()
        order = np.argsort(f)
        t = np.array([np.median(q[q > -1]) for q in self.tau[on]])
        self.f_of_t = lambda x: float(np.interp(x, *((t[order], f[order]) if t[order][-1] > t[order][0] else (t[order][::-1], f[order][::-1]))))

    def looks(self, length, taper):
        """Prepare a look length: rows of the spectrum it can touch, folded onto a coarser grid that still holds the look."""
        n = self.spec.shape[0]
        need = int(1.25 * length * self.band * n) + 64
        self.step = max(1, n // max(need, 1))
        while n % self.step:
            self.step -= 1
        self.m = n // self.step
        self.half, self.taper = length / 2, taper

    def look(self, t, centre):
        """The look at time t (0 to 1), moved to zero along-track frequency by `centre`, on the coarser rows."""
        c = int(round(centre * self.spec.shape[0]))
        k = np.arange(-(self.m // 2), self.m - self.m // 2)
        src = (c + k) % self.spec.shape[0]
        rel = (self.tau[src] - t) / self.half
        w = np.where(np.abs(rel) <= 1, .54 + .46 * np.cos(np.pi * rel) if self.taper == "hamming" else 1, 0).astype("f4")
        x = np.zeros((self.m, self.spec.shape[1]), np.complex64)
        x[k % self.m] = self.spec[src] * w
        return fft.ifft2(x)


def run(folder, job, only=None):
    """only: one (spacing, window, tracker), for the motionless copies."""
    out = pathlib.Path(folder) / "out" / f"{job}.npz"
    if out.exists():
        return 0.
    t0 = time.time()
    name, date, l, taper, plant = job.split("-")
    s = Scene(folder, name, date, None if plant == "still" else (AMPLITUDES[int(plant[0])], RATES[int(plant[1])]))
    length = LENGTHS[int(l)]
    s.looks(length, TAPERS[int(taper)])
    at = np.round(s.at / [s.step, 1]).astype(int)
    cuts = []
    for a, metres in WINDOWS:
        b = 2 * max(2, round(metres / s.spacing[1] / 2))
        cuts.append((at[:, 0, None, None] + np.arange(-a // 2, a // 2)[None, :, None], at[:, 1, None, None] + np.arange(-b // 2, b // 2)[None, None, :]))
    res = np.full((len(SPACINGS), len(WINDOWS), len(TRACKERS), CENTRES, len(at), 2), np.nan, "f4")
    times = np.full((len(SPACINGS), CENTRES), np.nan)
    for j, d in enumerate(SPACINGS):
        gap = d * length
        if only and j != only[0]:
            continue
        if gap > .75 * (1 - length):
            continue                                  # half-dwell looks a whole look apart: no room to slide
        times[j] = np.linspace(length / 2, 1 - length / 2 - gap, CENTRES)
        for i, t in enumerate(times[j]):
            u = t + gap
            centre = s.f_of_t((t + u) / 2)
            a, b = s.look(t, centre), s.look(u, centre)
            for k, (r, c) in enumerate(cuts):
                for q in range(len(TRACKERS)):
                    if only and (k, q) != tuple(only[1:]):
                        continue
                    res[j, k, q, i] = displacement(a[r, c], b[r, c], q == 1)
        times[j] += gap / 2
    out.parent.mkdir(exist_ok=True)
    np.savez_compressed(out.with_suffix(".part.npz"), shift=res * [s.spacing[0] * s.step, s.spacing[1]], times=times)
    out.with_suffix(".part.npz").rename(out)
    return time.time() - t0


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "jobs":
        print(*jobs(), sep="\n")
    elif what == "cut":
        cut(sys.argv[2])
    elif what == "run":
        for j in sys.argv[3:]:
            print(j, round(run(sys.argv[2], j)), "s", flush=True)
    elif what == "all":
        from concurrent.futures import ProcessPoolExecutor, as_completed
        os.nice(15)                                   # yields to whatever else the machine is doing
        with ProcessPoolExecutor(int(sys.argv[3])) as ex:
            todo = {ex.submit(run, sys.argv[2], j): j for j in jobs()}
            for n, f in enumerate(as_completed(todo), 1):
                print(n, "/", len(todo), todo[f], round(f.result()), "s", flush=True)
