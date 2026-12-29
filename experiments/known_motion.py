"""The phase detector of whole.py on Capella scans, tried on bridges that carry traffic.

    PYTHONPATH=. python experiments/known_motion.py land      # quiet land and planted motion only
    PYTHONPATH=. python experiments/known_motion.py score     # the decks, PREREG.md test 20

Scan   central Cairo, 23 November 2024, 35 s (data/bridge-cairo).
Boxes  16 azimuth by 11 range pixels along the four parapets of the 6 October and 15 May bridges,
       200 to 250 boxes each. The ridge lines are in bridge_strips.json, traced for the earlier bridge
       check. A narrow box is needed because at 0.5 Hz a ghost is only 21 pixels away.
Rates  0.5 to 4 Hz. The first modes of these decks should lie near 0.7 to 1.1 Hz.
"""
import concurrent.futures
import json
import pathlib
import sys

import numpy as np
from scipy import fft
from scipy.ndimage import uniform_filter

from biondi.capella import Scene

SCAN = pathlib.Path("data/bridge-cairo")
MAP = json.loads(pathlib.Path("experiments/bridge_strips.json").read_text())
N, EDGE, HALF_ROWS, HALF_COLS = 8192, .40, 5, 8
RATES = np.arange(.5, 4., 1 / 32)
PLANTS = [(a, f) for a in (.1e-3, .2e-3, .4e-3) for f in (.9, 2.1)]
GROUP = 16                                                   # boxes added in step, 11 m of deck
FLOOR = 1.                                                   # of the local mean brightness, in the pair weights


def boxes(name, at=None):
    """[(row, column)] of box centres; `at` moves the strip to a land place (row, column)."""
    s = MAP["strips"][name]
    rows, cols = np.array(s["rows"]), s["first_column"] + 16 * np.arange(len(s["rows"]))
    return np.stack([rows, cols], 1) if at is None else np.stack([rows - rows.min() + 10 + at[0], cols - cols[0] + 10 + at[1]], 1)


def shake(x, scene, ridge, amp, rate, t):
    """Move a deck-shaped band, 6 rows either side of the ridge, by amp sin(2 pi rate t + 1)."""
    band = .5 * (1 - np.tanh((np.abs(np.arange(len(x))[:, None] - ridge) - 6) / 1.5))
    turn = np.exp(-4j * np.pi / scene.wavelength * amp * np.sin(2 * np.pi * rate * t + 1))
    part = x * band
    return x + fft.ifft(fft.fft(part, axis=1) * turn, axis=1) - part


def ghosts(scene, at, plant=None):
    """Ghost height J1 per stretch of deck, signed and unsigned: (2, stretches, halves, rates).

    Motion puts a ghost of pixel a on pixel b, and the opposite ghost of b on a, so the product b a*
    gains J1 (|a|^2 if a is on the deck, less |b|^2 if b is) in phase with the motion. Each pair is
    weighted by that gain. The same pairs with the sign of the weight dropped keep the still clutter
    and lose the motion: that is the null.
    """
    nu = fft.fftfreq(N)
    t = scene.slow_time(np.clip(nu, -.45, .45))
    lag = np.rint(RATES * np.subtract(*scene.slow_time(np.array([.1, -.1]))) / .2).astype(int)
    wins = [np.where((s * nu > 0) & (s * nu < EDGE), np.sin(np.pi * np.clip(s * nu / EDGE, 0, 1)) ** 2, 0) for s in (-1, 1)]
    step = 16 * GROUP
    n = len(at) // GROUP
    out = np.zeros((2, n, 2, RATES.size), complex)
    for k in range(0, n, 4):
        some = range(k, min(k + 4, n))
        part = at[k * GROUP:(some[-1] + 1) * GROUP]
        r0, r1 = part[:, 0].min() - 20, part[:, 0].max() + 21
        c0 = int(np.clip(part[:, 1].mean() - N // 2, 0, scene.slc().shape[0] - N))
        x = scene.chip(int(r0), int(r1), c0, c0 + N)
        ridge = np.interp(np.arange(N) + c0, at[:, 1], at[:, 0]) - r0
        if plant:
            x = shake(x, scene, ridge, *plant, t)
        along = np.arange(N) + c0
        deck = (np.abs(np.arange(len(x))[:, None] - ridge) <= HALF_ROWS) & (along >= at[0, 1] - 8) & (along < at[-1, 1] + 8)
        spec = fft.fft(x, axis=1)
        for h, win in enumerate(wins):
            z0 = fft.ifft(spec * win, axis=1)
            a2 = np.abs(z0) ** 2
            floor = FLOOR * uniform_filter(a2, (9, 33)) + 1e-12
            for j, f in enumerate(RATES):
                up = fft.ifft(spec * win * np.exp(2j * np.pi * f * t), axis=1)
                b2, z = np.abs(up) ** 2, up * z0.conj()
                gain = a2 * deck - b2 * np.roll(deck, -lag[j], axis=1)
                w = gain / (a2 + floor) / (b2 + np.roll(floor, -lag[j], axis=1))
                for m in some:
                    c = at[m * GROUP, 1] - c0 - 8 - lag[j] // 2                # pairs centred on this stretch
                    q = np.s_[:, max(c, 0):c + step]
                    out[:, m, h, j] = np.array([(w[q] * z[q]).sum(), (np.abs(w[q]) * z[q]).sum()]) / (w[q] * gain[q]).sum()
    return out


def scores(g):
    both = [np.abs(v.sum(axis=1)) ** 2 for v in g]
    kern = np.ones(17) / 17
    level = np.stack([np.convolve(np.pad(v, 8, mode="reflect"), kern, "valid") for v in (both[0] + both[1]) / 2])
    return both[0] / level, both[1] / level


def verdict(g, wavelength, draws=5000):
    pm, am = scores(g)
    top, rng = pm.mean(axis=0), np.random.default_rng(0)
    swap = rng.random((draws, len(pm))) < .5
    null = np.array([(am.sum(axis=0) + (pm - am)[s].sum(axis=0)).max() for s in swap]) / len(pm)
    i = int(top.argmax())
    halves = []
    for h in (0, 1):
        a, b = (np.abs(v[:, h, i]) ** 2 for v in g)
        d = (a - b) / (a + b)
        halves.append(float((1 + np.sum(rng.choice([-1, 1], (draws, len(d))) @ d >= d.sum())) / (1 + draws)))
    pw = [np.median(np.abs(v.mean(axis=1))[:, i] ** 2) for v in g]
    p = float((1 + np.sum(null >= top[i])) / (1 + draws))
    return dict(p=p, half_p=halves, rate_hz=float(RATES[i]), score=float(top[i]), groups=len(pm), found=bool(p < .002 and max(halves) < .05),
                size_mm=float(np.sqrt(max(0, pw[0] - pw[1])) * wavelength / 2 / np.pi * 1e3))


def job(args):
    name, at, plant = args
    scene = Scene(SCAN)
    return dict(strip=name, land=at, planted_mm=plant and plant[0] * 1e3, planted_hz=plant and plant[1],
                **verdict(ghosts(scene, boxes(name, at), plant), scene.wavelength))


def show(r):
    print({k: np.round(v, 4).tolist() if isinstance(v, (float, list)) else v for k, v in r.items() if v is not None}, flush=True)


def main(verb):
    names = list(MAP["strips"])
    if verb == "land":
        land = [p for p in MAP["land"] if 4000 < p[1] < 100000]
        todo = [(names[i % 4], tuple(p), None) for i, p in enumerate(land[2::max(1, len(land) // 72)][:72])]
        todo += [(names[i % 4], tuple(p), v) for v in PLANTS[2:] for i, p in enumerate(land[5::40])]
    else:
        todo = [(n, None, None) for n in names] + [(n, None, v) for n in names for v in PLANTS]
    with concurrent.futures.ProcessPoolExecutor(5) as pool:
        out = list(pool.map(job, todo))
    for r in out:
        if verb == "score" or r["planted_mm"]:
            show(r)
    if verb == "land":
        still = np.array([r["p"] for r in out if not r["planted_mm"]])
        print("quiet land:", len(still), "strips, share p<.05", (still < .05).mean(), "p<.002", (still < .002).mean(), "found", sum(r["found"] for r in out if not r["planted_mm"]))
        print(sorted((round(r["p"], 4), r["rate_hz"]) for r in out if not r["planted_mm"])[:8])
    pathlib.Path(f"experiments/out/known_motion_{verb}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
