"""Vibration maps from a whole scan, compared on desert and on planted motion.

  shift   pixel shifts between images 400 Hz apart, 850 Hz wide, every 100 Hz over the whole
          band, then the power of the shift series at each vibration rate
  ghosts  the phase method. Motion A sin(2 pi f t) along the line of sight gives a bright point
          two faint copies, f seconds-per-hertz either side, in antisymmetric phase (PM). A still
          neighbour makes a copy on one side only, which is half PM and half symmetric (AM).
          PM above the AM level is motion; AM is the built-in measure of the still clutter.

Both are run on each half of the scan separately. Agreement is the correlation between halves
of log power, over positions, with each rate's mean removed. Still scenes agree too, because the
scatterers are the same, so agreement counts only above that of copies with no motion.

  python experiments/whole.py dev       both methods on desert and planted motion
  python experiments/whole.py test      the frozen run, PREREG.md test 19
"""
import concurrent.futures
import json
import sys

import numpy as np
from scipy import fft

from biondi.iceye import Scene
from experiments import osiris as o

HALF_AZ, BAND, OVER = 6000, 84000., 8
RATES = np.arange(1., 23., .125)                     # Hz
SEC_PER_HZ = 17.835 / 86879.553
LAMBDA = 299792458 / 9.8e9
DESERT = {"b": (29.966373, 31.123144), "c": (29.962766, 31.128330)}
ROW_STEP, NROW, COLS = 60, 12, (-900, -300, 300, 900)      # positions share no range row within a chip


def height(lat, lon):
    from experiments.repeat import dem
    return float(dem(lat, lon))


def chip(scene, row, col):
    """Complex strip centred on (row, col): (range, azimuth), and its spectrum's band centre."""
    h = NROW * ROW_STEP // 2 + 70
    v = scene.raw(row - h, row + h, col - HALF_AZ, col + HALF_AZ).astype(np.float32)
    x = (v[..., 0] / 1e4) ** 4 * np.exp(2j * np.pi * v[..., 1] / 65536)
    p = (np.abs(fft.fft(x, axis=1)) ** 2).mean(axis=0)
    n = x.shape[1]
    w = int(86879.553 / o.PRF * n)
    c = np.cumsum(np.r_[p, p])
    k = int(np.argmax(c[w:w + n] - c[:n])) + w / 2
    return (x * np.exp(-2j * np.pi * round(k) * np.arange(n) / n)).astype(np.complex64)


FREQ = fft.fftfreq(2 * HALF_AZ, 1 / o.PRF)
CENTRES = [(NROW * ROW_STEP // 2 + 70 + int((i - (NROW - 1) / 2) * ROW_STEP), HALF_AZ) for i in range(NROW)]


def still_copy(x, seed):
    turn = np.random.default_rng(seed).random(x.shape)
    s = fft.fft(np.abs(x) * np.exp(2j * np.pi * turn), axis=1) * (np.abs(FREQ) < 43000)
    s = fft.ifft(s, axis=1)
    return (s * np.sqrt((np.abs(x) ** 2).mean() / (np.abs(s) ** 2).mean())).astype(np.complex64)


def shake(x, amp, rate, seed, radius=20, centres=None):
    """Move a disc of ground at every position by amp sin(2 pi rate t + phase), in its own phase history."""
    rng, y = np.random.default_rng(seed), x.copy()
    for r, c in centres or CENTRES:
        rr = slice(r - radius - 5, r + radius + 6)
        a = np.arange(-radius - 5, radius + 6)[:, None]
        b = np.arange(x.shape[1])[None] - c
        disc = .5 * (1 - np.tanh((np.hypot(a, b * .67) - radius) / 1.5))
        part = x[rr] * disc
        t = FREQ * SEC_PER_HZ
        turn = np.exp(-4j * np.pi / LAMBDA * amp * np.sin(2 * np.pi * rate * t + rng.uniform(0, 2 * np.pi)))
        y[rr] += (fft.ifft(fft.fft(part, axis=1) * turn, axis=1) - part).astype(np.complex64)
    return y


def ghosts(x, box=(12, 20), even=True, centres=None):
    """PM and AM amplitude (positions, halves, rates), as a fraction of the ground's own echo.

    Every pixel of the 24 x 40 box is matched with the pixel where its ghost would fall. With
    `even`, pairs are weighted by one over the local brightness there, so a bright neighbour
    does not drown the rest.
    """
    from scipy.ndimage import uniform_filter
    n, centres = x.shape[1], centres or CENTRES
    out = np.zeros((2, len(centres), 2, RATES.size), complex)
    lag = np.rint(RATES * SEC_PER_HZ * o.PRF * OVER).astype(int)
    for i, (r, c) in enumerate(centres):
        rows = slice(r - box[1], r + box[1])
        spec = fft.fft(x[rows], axis=1)
        bright = uniform_filter(np.abs(x[rows]) ** 2, 9)
        cols = np.arange(c - box[0], c + box[0])
        at = cols[:, None] * OVER + np.array([0, 1, -1])[:, None, None] * lag      # (3, column, rate)
        w = 1 / bright[:, at // OVER] if even else np.ones((len(spec), 1, 1, 1))
        for h, side in enumerate((-1, 1)):
            u = side * FREQ / (BAND / 2)
            win = np.where((u > 0) & (u < 1), np.sin(np.pi * np.clip(u, 0, 1)) ** 2, 0)
            big = np.zeros((spec.shape[0], n * OVER), np.complex64)
            s = spec * win
            big[:, :n // 2], big[:, -n // 2:] = s[:, :n // 2], s[:, -n // 2:]
            z = fft.ifft(big, axis=1)[:, at]                                          # (range, 3, column, rate)
            c0 = z[:, 0].conj()
            up = (z[:, 1] * c0 * w[:, 1 if even else 0]).sum(axis=(0, 1))
            dn = (z[:, 2] * c0 * w[:, 2 if even else 0]).sum(axis=(0, 1)).conj()
            e = np.sqrt((np.abs(c0) ** 2 * w[:, 1 if even else 0]).sum(axis=(0, 1)) * (np.abs(c0) ** 2 * w[:, 2 if even else 0]).sum(axis=(0, 1)))
            out[0, i, h], out[1, i, h] = (up - dn) / 2 / e, (up + dn) / 2 / e
    return out


def shifts(x, width=850., gap=400., step=100.):
    """Shift series (looks, positions, 2) in pixels over the whole band, and look times."""
    n = x.shape[1]
    centre = np.arange(-BAND / 2 + width, BAND / 2 - width - gap, step)
    ys = []
    rows = [slice(r - 64, r + 64) for r, _ in CENTRES]
    spec = fft.fft(x, axis=1)
    k = np.arange(HALF_AZ - 64, HALF_AZ + 64)

    def look(f):
        b = np.flatnonzero(np.abs(FREQ - f) <= width / 2)
        return spec[:, b] @ np.exp(2j * np.pi * np.outer(FREQ[b], k) / o.PRF).astype(np.complex64)
    for f in centre:
        a, b = look(f - gap / 2), look(f + gap / 2)
        a, b = (np.stack([v[s] for s in rows]) for v in (a, b))
        ys.append(o.register(a, fft.fft2(a), fft.fft2(b)))
    y = np.array(ys)
    return y - np.median(y, axis=1, keepdims=True), centre * SEC_PER_HZ


def shift_power(y, t):
    """Power of the shift series at each rate, per half: (positions, halves, rates)."""
    y = np.clip(y, *(np.array([-4, 4])[:, None, None] * 1.48 * np.median(np.abs(y), axis=0)))
    out = []
    for m in (t < 0, t >= 0):
        w = np.hanning(m.sum())[:, None]
        e = w * np.exp(-2j * np.pi * np.outer(t[m], RATES))
        q = y[m] - y[m].mean(axis=0)
        out.append((np.abs(np.einsum("tpc,tr->pcr", q, e)) ** 2 / (q ** 2).sum(axis=0)[..., None]).sum(axis=1))
    return np.stack(out, axis=1)


def agreement(p):
    """Correlation between halves of log power (positions, 2, rates), each rate's mean removed."""
    v = np.log(p + 1e-30)
    v = v - v.mean(axis=0, keepdims=True)
    return float(np.corrcoef(v[:, 0].ravel(), v[:, 1].ravel())[0, 1])


def ghost_score(g):
    """(motion, clutter) scores, each (positions, rates): PM and AM power over their nearby mean.

    The clutter score is what the same spot gives with no motion, so it is the null for the first.
    """
    both = [np.abs(v.sum(axis=1)) ** 2 for v in g]
    k = np.ones(33) / 33
    level = np.stack([np.convolve(np.pad(v, 16, mode="reflect"), k, "valid") for v in (both[0] + both[1]) / 2])
    return both[0] / level, both[1] / level


def shift_score(p):
    s = p.sum(axis=1)
    return s / np.median(s, axis=1, keepdims=True)


def dev(args):
    area, col, what, amp, rate = args
    scene = Scene(o.SCENE)
    lat, lon = DESERT[area]
    r, c = scene.pixel(lat, lon, height(lat, lon))
    x = chip(scene, int(r), int(c) + col)
    seed = (ord(area) * 7 + col) % 10007
    if what == "copy":
        x = still_copy(x, seed)
    elif what == "shake":
        x = shake(x, amp, rate, seed)
    y, t = shifts(x)
    return args, ghosts(x), shift_power(y, t)


# The frozen test. Boxes do not overlap. Azimuth, range steps are at least one box, 24 x 40 pixels.
def places(scene, area):
    """[(range row, azimuth column)] of the box centres."""
    if area == "shaft":                                  # 27 boxes around position 138 of the published line
        a, r = o.centres(scene)[138]
        return [(int(r + 40 * i), int(a + 24 * j)) for i in range(-1, 2) for j in range(-4, 5)]
    if area == "khufu":                                  # east face, as in repeat_third.py, every second row up
        from repeat import ALONG, UP
        from repeat_third import THIRD, place
        g = place("khufu", THIRD).reshape(UP.size, ALONG.size, 2)[::2]
        return [(int(round(r)), int(round(c))) for r, c in g.reshape(-1, 2)]
    lat, lon = DESERT[area]
    r, c = scene.pixel(lat, lon, height(lat, lon))
    return [(int(r) + 60 * i, int(c) + 122 * j) for i in range(-2, 2) for j in range(-6, 6)]


def cut_out(scene, at):
    """Band-centred strip holding all the boxes, and their centres in it."""
    at = np.array(at)
    r0, c0 = at[:, 0].min() - 64, int(at[:, 1].mean()) - HALF_AZ
    r1 = at[:, 0].max() + 64
    v = scene.raw(int(r0), int(r1), c0, c0 + 2 * HALF_AZ).astype(np.float32)
    x = (v[..., 0] / 1e4) ** 4 * np.exp(2j * np.pi * v[..., 1] / 65536)
    n = x.shape[1]
    p = (np.abs(fft.fft(x, axis=1)) ** 2).mean(axis=0)
    w = int(86879.553 / o.PRF * n)
    c = np.cumsum(np.r_[p, p])
    k = int(np.argmax(c[w:w + n] - c[:n])) + w / 2
    return ((x * np.exp(-2j * np.pi * round(k) * np.arange(n) / n)).astype(np.complex64),
            [(int(a - r0), int(b - c0)) for a, b in at])


def rock(x, centres, amp, rate, phase=1.):
    """Move all the ground under the boxes together, as one rigid piece."""
    mask = np.zeros(x.shape, np.float32)
    for r, c in centres:
        mask[max(0, r - 26):r + 26, c - 18:c + 18] = 1
    part = x * mask
    turn = np.exp(-4j * np.pi / LAMBDA * amp * np.sin(2 * np.pi * rate * FREQ * SEC_PER_HZ + phase))
    return x + (fft.ifft(fft.fft(part, axis=1) * turn, axis=1) - part).astype(np.complex64)


def verdict(g, draws=5000):
    """Greatest mean motion score over rates, against swapping motion and clutter at random per box."""
    pm, am = ghost_score(g)
    top = pm.mean(axis=0)
    rng, null = np.random.default_rng(0), []
    for _ in range(draws):
        s = rng.random(len(pm)) < .5
        null.append(np.where(s[:, None], pm, am).mean(axis=0).max())
    i = int(top.argmax())
    size = np.sqrt(max(0, np.median(np.abs(g[0].mean(axis=1))[:, i] ** 2 - np.abs(g[1].mean(axis=1))[:, i] ** 2)))
    cut = np.quantile(am.max(axis=1), .95)
    halves = []
    for h in (0, 1):                                      # at the rate chosen from both halves
        a, b = (np.abs(v[:, h, i]) ** 2 for v in g)
        d = (a - b) / (a + b)
        flips = rng.choice([-1, 1], (draws, len(d))) @ d
        halves.append(float((1 + np.sum(flips >= d.sum())) / (1 + draws)))
    return {"half_p": halves, "p": float((1 + np.sum(np.array(null) >= top[i])) / (1 + draws)), "rate_hz": float(RATES[i]),
            "size_mm": float(size * LAMBDA / (2 * np.pi) * 1e3), "score": float(top[i]),
            "boxes_over_own_clutter": float((pm.max(axis=1) > cut).mean()), "boxes": len(pm),
            "agreement": agreement(np.abs(g[0]) ** 2)}


PLANTS = [(a, f) for a in (.1e-3, .2e-3, .4e-3, 1e-3) for f in (3., 9.)]


def trial(args):
    area, amp, rate = args
    scene = Scene(o.SCENE)
    x, c = cut_out(scene, places(scene, area))
    return args, verdict(ghosts(rock(x, c, amp, rate) if amp else x, centres=c))


def test(areas):
    with concurrent.futures.ProcessPoolExecutor(5) as pool:
        out = [dict(area=a, planted_mm=amp * 1e3, planted_hz=f, **v) for (a, amp, f), v in
               pool.map(trial, [(a, *p) for a in areas for p in [(0, 0)] + PLANTS])]
    for r in out:
        print({k: np.round(v, 4).tolist() if isinstance(v, (float, list)) else v for k, v in r.items()})
    return out


AMPS, TEST_RATES = (.03e-3, .1e-3, .3e-3, 1e-3), (3., 9.)


def main():
    todo = [(a, c, w, 0, 0) for a in DESERT for c in COLS for w in ("real", "copy")]
    todo += [(a, c, "shake", amp, f) for a in DESERT for c in COLS for amp in AMPS for f in TEST_RATES]
    got = {}
    with concurrent.futures.ProcessPoolExecutor(5) as pool:
        for k, g, p in pool.map(dev, todo):
            got[k] = g, p
    out = {}
    for a in DESERT:
        join = lambda w, amp=0, f=0: (np.concatenate([got[a, c, w, amp, f][0] for c in COLS], axis=1),
                                      np.concatenate([got[a, c, w, amp, f][1] for c in COLS]))
        real, copy = join("real"), join("copy")
        q = out[a] = {"agreement": {
            "shift": [agreement(real[1]), agreement(copy[1])],
            "ghosts PM": [agreement(np.abs(real[0][0]) ** 2), agreement(np.abs(copy[0][0]) ** 2)]}}
        for name, f, i in (("shift", shift_score, 1), ("ghosts", lambda g: ghost_score(g)[0], 0)):
            null = f(real[i]).max(axis=1)
            cut = np.quantile(null, .95)
            q[name] = {"cut": float(cut), "cut on still copies": float(np.quantile(f(copy[i]).max(axis=1), .95))}
            for amp in AMPS:
                for rate in TEST_RATES:
                    s = f(join("shake", amp, rate)[i])
                    hit = (s.max(axis=1) > cut) & (np.abs(RATES[s.argmax(axis=1)] - rate) <= .25)
                    q[name][f"{amp * 1e3:g} mm at {rate:g} Hz"] = round(float(hit.mean()), 2)
    (o.OUT / "whole_dev.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "dev":
        main()
    elif sys.argv[1] == "check":
        test(["b", "c"])
    else:
        (o.OUT / "whole.json").write_text(json.dumps(test(["shaft", "khufu", "b", "c"]), indent=1) + "\n")
