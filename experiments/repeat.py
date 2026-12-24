"""Do the tomograms repeat? Two Capella scans of Giza, 18 days apart, same ground.

    PYTHONPATH=. .venv/bin/python experiments/repeat.py check    # geometry and brightness only
    PYTHONPATH=. .venv/bin/python experiments/repeat.py          # the scores

Voids do not move, so a depth profile that shows them must recur at the same place on
both dates. PLAN, committed before any score was computed:

Data      16 September 2024 (31.9 s) and 4 October 2024 (32.9 s), full aperture.
Areas     96 positions each, 8 m apart (12 along by 8 up): the middle of the east faces
          of Khufu and Khafre, which both scans see spread out, and two areas of open desert.
          Positions are ground coordinates, projected into each scan by its own geometry.
          Desert heights are from the Copernicus 30 m model.
Register  pyramids: none. Their modelled outlines were laid over both images and fit to a
          few metres. Desert, whose height is less certain: shifted by up to 12 m between
          dates to make radar BRIGHTNESS agree best. Scores play no part in it.
Tracking  Seyfzadeh's: half-band pairs 2.04 % apart, 32 x 32 patches, flank correction.
          400 looks, because at this aperture 50 looks alias beyond 7 m of "depth".
Scores    seyfzadeh  adjusted R^2 against depth, 1 to 50 m, W = 200, best window, no mode
                     limit (his later "unrestricted" setting; six modes would stop at 3 m)
          ours       |sum of shift series x steering vector|, no flank correction
Profiles  averaged over 2 m of depth and 3 x 3 positions; the area's mean profile removed.
R_depth   mean over positions of the correlation between the two dates' profiles.
Null      one date's grid slid (wrapping) and mirrored in every way that moves it by more
          than two cells. p = share of these with R_depth at least as large.
Primary   R_depth for the two pyramids and two scores: four tests, so p < 0.0125 counts.
          It must also beat the surrogate, which is noise carrying each scan's own
          brightness (5 pixel smoothing) and no motion.
R_map     secondary: rank correlation between dates of each position's highest score.
Power     desert_b again with a 1 Hz vibration of 1, 3 or 10 mm added on both dates to a
          checkerboard of 3 x 3 blocks, random phase. R_map says if the test can see it.
Detect    as injection.py: share of 40 desert_c positions above the 95th percentile of that
          area untouched, for 0.2, 1, 5 and 20 Hz and 0.1 to 3 mm.
"""
import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.ndimage import uniform_filter, uniform_filter1d
from scipy.stats import rankdata

from biondi import iceye
from biondi import seyfzadeh as sz
from biondi import subaperture
from biondi.capella import Scene

ROOT = pathlib.Path(__file__).parent.parent
OUT = pathlib.Path(__file__).parent / "out"
DATES = ("2024-09-16", "2024-10-04")
K, W, Z = 400, 200, np.arange(1, 50.01, 0.25)
UP, ALONG = np.arange(4, 61, 8.0), np.arange(-44, 45, 8.0)
GEOID = 15.5
#        lat, lon, half base, tan(face angle), base height above sea level
FACES = {"khufu": (29.97917, 31.13422, 115.15, np.tan(np.radians(51.84)), 60.0),
         "khafre": (29.97604, 31.13078, 107.65, np.tan(np.radians(53.13)), 70.0)}
DESERTS = {"desert_b": (29.966373, 31.123144), "desert_c": (29.962766, 31.128330)}
AREAS = (*FACES, *DESERTS)
HALF_R, HALF_C, RADIUS = 72, 2048, 20


def open_scene(date):
    if date in DATES:
        return Scene(ROOT / "data" / f"capella-giza-{date}")
    return iceye.Scene(ROOT / "data" / f"iceye-giza-{date}")


def dem(lat, lon):
    import tifffile
    z = tifffile.imread(ROOT / "data/dem/Copernicus_DSM_COG_10_N29_00_E031_00_DEM.tif")
    i, j = (30 - lat) * z.shape[0] - 0.5, (lon - 31) * z.shape[1] - 0.5
    a, b = np.floor(i).astype(int), np.floor(j).astype(int)
    u, v = i - a, j - b
    return z[a, b] * (1 - u) * (1 - v) + z[a + 1, b] * u * (1 - v) + z[a, b + 1] * (1 - u) * v + z[a + 1, b + 1] * u * v + GEOID


def ground(area, up, along):
    """(lat, lon, height) for positions `up` the slope (metres from the base edge) and `along` it (north)."""
    if area in FACES:
        lat, lon, half, slope, base = FACES[area]
        east, h = half - up, base + GEOID + up * slope
    else:
        lat, lon = DESERTS[area]
        east, h = -up + 32, None
    la, lo = lat + along / 110850, lon + east / (111320 * np.cos(np.radians(lat)))
    return la, lo, dem(la, lo) if h is None else h


def pixels(area, date, shift=(0, 0), up=UP, along=ALONG):
    u, a = np.meshgrid(up + shift[0], along + shift[1], indexing="ij")
    r, c = open_scene(date).pixel(*ground(area, u, a))
    return np.stack([r, c], axis=-1)


def brightness(area, date, up, along):
    """Log power in 2 m cells, read through the geometry."""
    scene = open_scene(date)
    p = pixels(area, date, (0, 0), up, along)
    r0, c0 = (np.floor(p.min(axis=(0, 1))) - 60).astype(int)
    r1, c1 = (np.ceil(p.max(axis=(0, 1))) + 60).astype(int)
    power = np.abs(scene.chip(r0, r1, c0, c1)) ** 2
    power = uniform_filter(power, (int(2 / scene.dr), int(2 / scene.da)))
    i, j = np.round(p - [r0, c0]).astype(int).reshape(-1, 2).T
    return np.log(power[i, j] + 1).reshape(p.shape[:2])


def register(area, reach=12, step=2):
    """Shift (up, along) in metres to add on the second date, and brightness correlation before and after."""
    up, along = np.arange(-12, 77, step, float), np.arange(-60, 61, step, float)
    a, b = (brightness(area, d, up, along) for d in DATES)
    n = reach // step
    core = a[n:-n, n:-n]
    cc = np.array([[np.corrcoef(core.ravel(), b[n + i:b.shape[0] - n + i, n + j:b.shape[1] - n + j].ravel())[0, 1]
                    for j in range(-n, n + 1)] for i in range(-n, n + 1)])
    i, j = np.unravel_index(cc.argmax(), cc.shape)
    return (float((i - n) * step), float((j - n) * step)), float(cc[n, n]), float(cc.max())


def fast_displacement(a, b, half=None):
    """sz.displacement with the 0.01 px grid searched in two steps (0.1, then 0.01)."""
    n, p, _ = a.shape
    cross = np.fft.fft2(b) * np.conj(np.fft.fft2(a))
    k = np.abs(np.fft.ifft2(cross)).reshape(n, -1).argmax(axis=1)
    d = np.stack(np.unravel_index(k, (p, p)), axis=1).astype(float)
    d[d > p // 2] -= p
    f = np.fft.fftfreq(p)
    for lags in (np.arange(-7, 8) / 10, np.arange(-10, 11) / 100):
        base = np.exp(2j * np.pi * np.outer(lags, f))
        k0, k1 = (base[None] * np.exp(2j * np.pi * d[:, i, None] * f)[:, None, :] for i in (0, 1))
        m = np.abs(k0 @ cross @ k1.transpose(0, 2, 1)).reshape(n, -1).argmax(axis=1)
        i, j = np.unravel_index(m, (lags.size, lags.size))
        d = d + np.stack([lags[i], lags[j]], axis=1)
    return d


def analyse(job):
    """Profiles (2, depth) at one position. job: date, (row, col), surrogate seed or None, (Hz, metres, phase) or None."""
    date, (r, c), seed, shake = job
    scene = open_scene(date)
    r, c = int(round(r)), int(round(c))
    chip = scene.chip(r - HALF_R, r + HALF_R, c - HALF_C, c + HALF_C)
    lo, hi = subaperture.occupied_band(chip)
    f = (np.arange(2 * HALF_C) - HALF_C) / (2 * HALF_C)
    if seed is not None:
        rng = np.random.default_rng(seed)
        x = (rng.normal(size=chip.shape) + 1j * rng.normal(size=chip.shape)) * np.sqrt(uniform_filter(np.abs(chip) ** 2, 5))
        s = np.fft.fftshift(np.fft.fft(x, axis=1), axes=1)
        s[:, :lo], s[:, hi:] = 0, 0
        chip = np.fft.ifft(np.fft.ifftshift(s, axes=1), axis=1)
    if shake:
        hz, amp, phase = shake
        i, j = np.ogrid[-HALF_R:HALF_R, -HALF_C:HALF_C]
        disc = 0.5 * (1 - np.tanh((np.hypot(i, j) - RADIUS) / 1.5))
        ph = np.exp(-4j * np.pi * amp * np.sin(2 * np.pi * hz * scene.slow_time(f) + phase) / scene.wavelength)
        s = np.fft.fftshift(np.fft.fft(chip * disc, axis=1), axes=1)
        chip = chip + np.fft.ifft(np.fft.ifftshift(s * (ph - 1), axes=1), axis=1)
    raw = {}
    sz.displacement = fast_displacement
    q, centres = trajectories(chip, (scene.dr, scene.da), (lo, hi), raw)
    t = scene.slow_time((np.array([lo, hi]) - HALF_C) / (2 * HALF_C))
    aperture = np.linalg.norm(np.diff([np.interp(t + scene.duration / 2, scene._t, scene._arp[:, k]) for k in range(3)], axis=1))
    k_z = sz.kz(centres, aperture, np.linalg.norm(scene._arp[len(scene._arp) // 2] - scene.srp))
    r2, _ = sz.depth_scores(q[None], k_z, Z, w=W, step=25, select=False)
    y = raw["y"] - raw["y"].mean(axis=0)
    ours = np.linalg.norm(np.exp(-1j * np.outer(Z, k_z)) @ y, axis=1) / K
    d = q - q.mean(axis=0)
    return np.stack([r2[0], ours]), float(np.sqrt((d ** 2).sum(-1).mean())), float(np.log(np.mean(np.abs(chip[HALF_R - 16:HALF_R + 16, HALF_C - 16:HALF_C + 16]) ** 2)))


def trajectories(chip, spacing, band, raw):
    """One position at the chip centre; keeps the uncorrected series in raw['y']."""
    c = sz.patch_centres([(HALF_R, HALF_C)])[0]
    h, lo = sz.PATCH // 2, c[:, 1].min() - sz.PATCH // 2
    ri = c[:, 0, None, None] + np.arange(-h, h)[None, :, None]
    ci = c[:, 1, None, None] - lo + np.arange(-h, h)[None, None, :]
    y, centres = [], []
    for ref, off, centre in sz.looks(chip, band, K, cols=slice(lo, c[:, 1].max() + h)):
        y.append(fast_displacement(ref[ri, ci], off[ri, ci]))
        centres.append(centre)
    y = np.stack(y, axis=1) * np.asarray(spacing)                    # (patch, look, 2)
    raw["y"] = y[0]
    n = len(sz.ARC_ANGLES)
    arcs = [sz.geometric_median(np.moveaxis(y[s], 0, 1)) for s in (slice(1, 1 + n), slice(1 + n, None))]
    return y[0] - (arcs[0] + arcs[1]) / 2, np.array(centres)


def moves(shape):
    """Every slide and mirror of the grid that displaces positions by more than two cells on average."""
    i, j = np.indices(shape)
    out = []
    for fi in (1, -1):
        for fj in (1, -1):
            for a in range(shape[0]):
                for b in range(shape[1]):
                    ii, jj = (fi * i + a) % shape[0], (fj * j + b) % shape[1]
                    if np.hypot(ii - i, jj - j).mean() > 2:
                        out.append((ii, jj))
    return out


def compare(a, b, corr):
    """Observed statistic, null mean, p."""
    obs = corr(a, b)
    null = np.array([corr(a, b[m]) for m in moves(a.shape[:2])])
    return dict(r=float(obs), null_mean=float(null.mean()), null_95=float(np.percentile(null, 95)),
                p=float((1 + (null >= obs).sum()) / (1 + null.size)))


def profile_corr(a, b):
    a, b = (x - x.mean(axis=2, keepdims=True) for x in (a, b))
    return ((a * b).sum(2) / np.sqrt((a ** 2).sum(2) * (b ** 2).sum(2))).mean()


def smooth(p):
    p = uniform_filter1d(uniform_filter(p, (3, 3, 1), mode="nearest"), 8, axis=2, mode="nearest")
    return p - p.mean(axis=(0, 1), keepdims=True)


rank_corr = lambda a, b: np.corrcoef(rankdata(a), rankdata(b))[0, 1]


def main():
    shift = {a: register(a) for a in DESERTS}
    print("brightness registration", shift, flush=True)
    grids = {(a, d): pixels(a, d, shift[a][0] if a in shift and d == DATES[1] else (0, 0)) for a in AREAS for d in DATES}
    rng = np.random.default_rng(7)
    i, j = np.indices((UP.size, ALONG.size))
    block = (i // 3 + j // 3) % 2 == 0
    jobs, runs = [], {}

    def add(key, items):
        runs[key] = (len(jobs), len(items))
        jobs.extend(items)

    for a in AREAS:
        for d in DATES:
            p = grids[a, d].reshape(-1, 2)
            add((a, d), [(d, x, None, None) for x in p])
            add((a + " surrogate", d), [(d, x, int(rng.integers(1 << 30)), None) for x in p])
    for mm in (1, 3, 10):
        for d in DATES:
            p = grids["desert_b", d].reshape(-1, 2)
            add((f"desert_b, {mm} mm", d), [(d, x, None, (1.0, mm / 1000, rng.uniform(0, 6.28)) if b else None)
                                            for x, b in zip(p, block.ravel())])
    pick = rng.permutation(96)[:40]
    hz, mms = (0.2, 1, 5, 20), (0.1, 0.3, 1, 3)
    for f in hz:
        for mm in mms:
            add(("detect", f, mm), [(DATES[1], grids["desert_c", DATES[1]].reshape(-1, 2)[k], None, (f, mm / 1000, rng.uniform(0, 6.28)))
                                    for k in pick])
    with ProcessPoolExecutor(8) as ex:
        res = list(ex.map(analyse, jobs, chunksize=4))
    prof = {k: np.array([r[0] for r in res[a:a + n]]) for k, (a, n) in runs.items()}
    rms = {k: np.array([r[1] for r in res[a:a + n]]) for k, (a, n) in runs.items()}
    bright = {k: np.array([r[2] for r in res[a:a + n]]) for k, (a, n) in runs.items()}
    grid = lambda v: v.reshape(UP.size, ALONG.size, *v.shape[1:])
    out = dict(registration=shift, areas={}, detect={})
    for a in dict.fromkeys(k[0] for k in runs if k[0] != "detect"):
        out["areas"][a] = q = {}
        A, B = (prof[a, d] for d in DATES)
        for m, name in enumerate(("seyfzadeh", "ours")):
            x, y = grid(A[:, m]), grid(B[:, m])
            q[name] = dict(R_depth=compare(smooth(x), smooth(y), profile_corr), R_map=compare(x.max(2), y.max(2), rank_corr),
                           median_peak=[float(np.median(v.max(2))) for v in (x, y)])
        q["motion"] = compare(*(grid(rms[a, d]) for d in DATES), rank_corr)
        q["motion"]["median_mm"] = [float(1000 * np.median(rms[a, d])) for d in DATES]
        q["brightness"] = compare(*(grid(bright[a, d]) for d in DATES), rank_corr)
        print(a, {n: ({s: (round(v[s]["r"], 3), round(v[s]["p"], 4)) for s in ("R_depth", "R_map")} if "R_depth" in v
                      else (round(v["r"], 3), round(v["p"], 4))) for n, v in q.items()}, flush=True)
    base = "desert_c", DATES[1]
    for m, name in ((0, "seyfzadeh"), (1, "ours"), (None, "motion")):
        val = lambda k: rms[k] if m is None else prof[k][:, m].max(1)
        thr = np.percentile(val(base), 95)
        out["detect"][name] = [[float((val(("detect", f, mm)) > thr).mean()) for mm in mms] for f in hz]
        print("detect", name, "rows Hz", hz, "cols mm", mms, out["detect"][name], flush=True)
    (OUT / "repeat_results.json").write_text(json.dumps(out, indent=1))
    np.savez_compressed(OUT / "repeat_profiles.npz", z=Z, **{f"{k[0]}|{k[1]}": v.astype(np.float32) for k, v in prof.items()
                                                             if k[0] in AREAS})


if __name__ == "__main__":
    if sys.argv[1:] == ["check"]:
        for a in AREAS:
            print(a, register(a))
    else:
        main()
