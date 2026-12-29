"""Is anything at an iron-ore plant shaking at a steady rate? The two-sided ghost detector, box by box.

    PYTHONPATH=.:experiments python experiments/plant.py fetch       # 0.4 GB of three Capella open-data scans
    PYTHONPATH=.:experiments python experiments/plant.py plant       # what planted motion scores, on 25 July
    PYTHONPATH=.:experiments python experiments/plant.py measure     # all three passes, 3 to 25 Hz

Site   West Angelas, Western Australia: stockyard, transfer towers, conveyors and plant buildings.
       Three passes of 31 s in July and August 2024. The machines were not recorded.
Cells  2 x 4 boxes of 8 range by 32 azimuth pixels, 5 by 6 m. Score: ghost power over the cell's own
       median over rates, so 1 is noise.
"""
import concurrent.futures
import json
import pathlib
import sys
import urllib.request

import numpy as np
from scipy import fft
from scipy.ndimage import uniform_filter

from biondi.capella import Scene

ROOT, EDGE, BOX = pathlib.Path("data/plant"), .40, (8, 32)
RATES = np.arange(3, 25, 1 / 32)
ITEMS = ["CAPELLA_C14_SP_SLC_HH_20240725021030_20240725021101", "CAPELLA_C14_SP_SLC_HH_20240728005844_20240728005915",
         "CAPELLA_C14_SP_SLC_HH_20240811185958_20240811190029"]
PART = (4608, 8192, 79872, 92160)                           # image rows and columns kept in part.npy
ROWS, HIGH = range(1600, 3376, 296), 296                    # of part.npy, read in slabs


def fetch(item):
    import tifffile
    from height_tilt import BUCKET, Remote, ranged
    day, (r0, r1, c0, c1) = item.split("_")[5], PART
    base = f"{BUCKET}{day[:4]}/{int(day[4:6])}/{int(day[6:8])}/{item}/{item}"
    (ROOT / item).mkdir(parents=True, exist_ok=True)
    (ROOT / item / f"{item}_extended.json").write_bytes(urllib.request.urlopen(base + "_extended.json", timeout=60).read())
    page = tifffile.TiffFile(Remote(base + ".tif")).pages[0]
    across, out = -(-page.shape[1] // 512), np.zeros((c1 - c0, r1 - r0, 2), np.int16)

    def tile(a):
        c, r = a
        k = c // 512 * across + r // 512
        x = np.asarray(page.decode(ranged(base + ".tif", page.dataoffsets[k], page.databytecounts[k]), k)[0]).reshape(-1, 512)
        view = out[c - c0:c - c0 + len(x), r - r0:r - r0 + 512]
        view[..., 0], view[..., 1] = x.real, x.imag

    with concurrent.futures.ThreadPoolExecutor(12) as ex:
        list(ex.map(tile, [(c, r) for c in range(c0, c1, 512) for r in range(r0, r1, 512)]))
    np.save(ROOT / item / "part.npy", out)


def strip(item, row):
    v = np.load(ROOT / item / "part.npy", mmap_mode="r")[:PART[3] - PART[2], row:row + HIGH].astype(np.float32)
    return (v[..., 0] + 1j * v[..., 1]).T


def boxsum(v):
    r, c = v.shape[0] // BOX[0], v.shape[1] // BOX[1]
    return v[:r * BOX[0], :c * BOX[1]].reshape(r, BOX[0], c, BOX[1]).sum(axis=(1, 3))


def ghosts(x, t, rates):
    """(2, rates, box rows, box columns): ghosts in opposite phase on the two sides, which is motion, and in
    the same phase. A still neighbour on one side splits evenly between them."""
    nu = fft.fftfreq(x.shape[1])
    spec = fft.fft(x, axis=1).astype(np.complex64)
    out = np.zeros((2, len(rates), x.shape[0] // BOX[0], x.shape[1] // BOX[1]), np.complex64)
    for s in (-1, 1):                                       # halves of the scan
        win = np.where((s * nu > 0) & (s * nu < EDGE), np.sin(np.pi * np.clip(s * nu / EDGE, 0, 1)) ** 2, 0).astype(np.float32)
        z0 = fft.ifft(spec * win, axis=1)
        for j, f in enumerate(rates):
            turn, side = np.exp(2j * np.pi * f * t).astype(np.complex64), []
            for u in (turn, turn.conj()):
                y = fft.ifft(spec * win * u, axis=1)
                w = 1 / (uniform_filter(np.abs(y) ** 2, (5, 9)) + 1e-6)
                side.append(boxsum(w * y * z0.conj()) / np.sqrt(boxsum(w * np.abs(z0) ** 2) + 1e-9))
            out[0, j] += (side[0] - side[1].conj()) / 2
            out[1, j] += (side[0] + side[1].conj()) / 2
    return out


def cells(g):
    q = np.abs(g[:, :, :g.shape[2] // 2 * 2, :g.shape[3] // 4 * 4]) ** 2
    q = q / (np.median((q[0] + q[1]) / 2, axis=0) / np.log(2) + 1e-9)
    return q.reshape(2, q.shape[1], q.shape[2] // 2, 2, q.shape[3] // 4, 4).mean((3, 5))


def times(item, n):
    return Scene(ROOT / item).slow_time(np.clip(fft.fftfreq(n), -.45, .45))


def job(a):
    item, row, rates = a
    x = strip(item, row)
    return ghosts(x, times(item, x.shape[1]), rates)


def measure(ex, item):
    step = 88
    got = list(ex.map(job, [(item, r, RATES[k:k + step]) for r in ROWS for k in range(0, RATES.size, step)]))
    n = RATES.size // step
    c = cells(np.concatenate([np.concatenate(got[i * n:i * n + n], axis=1) for i in range(len(ROWS))], axis=2))
    np.save(ROOT / f"cells_{item[22:30]}.npy", c.astype(np.float32))
    return c


def tops(c, count=8):
    return {name: [dict(score=round(float(v[i]), 2), rate_hz=float(RATES[i[0]]), cell=[int(i[1]), int(i[2])], other=round(float(c[1 - k][i]), 2))
                   for i in (np.unravel_index(j, v.shape) for j in np.argsort(-v.ravel())[:count])] for k, (name, v) in enumerate(zip(("motion", "still"), c))}


def planted(a):
    """Shake the ground of one bright cell at 15 Hz; score that cell."""
    r, c, amp = a
    x = strip(ITEMS[0], int(np.clip(ROWS[0] + r * 16 - 24, 0, 3500)))[:64]
    t, wave = times(ITEMS[0], x.shape[1]), Scene(ROOT / ITEMS[0]).wavelength
    top = 24
    part = np.zeros_like(x)
    part[top:top + 16, c * 128:c * 128 + 128] = x[top:top + 16, c * 128:c * 128 + 128]
    x = x + fft.ifft(fft.fft(part, axis=1) * np.exp(-4j * np.pi / wave * amp * np.sin(2 * np.pi * 15 * t + 1)), axis=1) - part
    rates = np.r_[np.arange(12, 13, 1 / 16), 15., np.arange(17, 18, 1 / 16)]
    q = np.abs(ghosts(x, t, rates)[:, :, top // 8:top // 8 + 2, c * 4:c * 4 + 4]) ** 2
    level = np.median(np.delete((q[0] + q[1]) / 2, 16, axis=0), axis=0) / np.log(2)
    return [float(v) for v in (q[:, 16] / level).mean((1, 2))]


def bright_cells(count=20):
    power = np.concatenate([boxsum(np.abs(strip(ITEMS[0], r)) ** 2) for r in ROWS])
    power = 10 * np.log10(power / np.median(power))
    q = power.reshape(len(power) // 2, 2, -1, 4).max((1, 3))
    at = np.argwhere(q > 18)
    return at[np.random.default_rng(1).permutation(len(at))[:count]].tolist()


def main(verb):
    if verb == "fetch":
        for item in ITEMS:
            if not (ROOT / item / "part.npy").exists():
                fetch(item)
        return
    with concurrent.futures.ProcessPoolExecutor(5) as ex:
        if verb == "plant":
            where, out = bright_cells(), {}
            for amp in (0, .1e-3, .2e-3, .4e-3, 1e-3):
                got = np.array(list(ex.map(planted, [(r, c, amp) for r, c in where])))
                out[f"{amp * 1e3:g}"] = dict(motion=np.sort(got[:, 0]).round(1).tolist(), still=np.sort(got[:, 1]).round(1).tolist())
                print(amp * 1e3, "mm: motion median", np.median(got[:, 0]).round(1), "share over 4.5:", (got[:, 0] > 4.5).mean(), "still median", np.median(got[:, 1]).round(1), flush=True)
        else:
            every = [measure(ex, item) for item in ITEMS]
            out = {item[22:30]: tops(c) for item, c in zip(ITEMS, every)} | {"mean of the three": tops(np.mean(every, axis=0))}
            for k, v in out.items():
                print(k, {n: [(d["score"], d["rate_hz"]) for d in w[:3]] for n, w in v.items()})
    pathlib.Path(f"experiments/out/plant_{verb}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
