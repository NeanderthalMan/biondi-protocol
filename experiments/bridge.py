"""Can the detector register real motion? Two Nile bridges under traffic. Register entry 9.

    PYTHONPATH=. .venv/bin/python experiments/bridge.py plan       # decks and controls, from metadata
    PYTHONPATH=. .venv/bin/python experiments/bridge.py check      # the same code on Giza, planted motion
    PYTHONPATH=. .venv/bin/python experiments/bridge.py score      # once

Fixed in the commit that adds this file, before the image was downloaded. No void is
involved. A pass says the detector sees a bridge move and says nothing about voids.

Scan     CAPELLA_C13_SP_SLC_HH_20241123062737_20241123062813, central Cairo, 35.0 s, Saturday
         08:27 local time. Chosen from metadata: its centre is about 1 km from a large Nile
         bridge, the closest match when some 50 well-known bridges were compared with Capella's
         open spotlight scans of 25 s or more. No image or thumbnail was opened.
Decks    6 October and 15 May, over the main Nile channel. They are the two crossings in the
         scan with a published main span, 110 m and 115 m, both prestressed box girders. By the
         rule of thumb 80/L to 120/L their first mode is near 0.7 to 1.1 Hz. Outlines are
         OpenStreetMap's (bridge_map.json): 12 m either side of each carriageway line, over
         water. Deck height is taken as 47 m above the ellipsoid, 14 m above the river; this is
         an estimate. An error in it moves the outline 0.7 m in range per metre and not at all
         in azimuth, along which motion is measured.
Controls The same two outlines moved to land, on a grid of places that do not overlap, at least
         60 m from any mapped bridge and off the river. Viaducts on land are bridges, so they
         are not controls.
Measure  biondi/deck.py: the 300 cleanest points of an outline, motion that points 2 to 60
         rows apart share between 0.5 and 4 Hz, noise from 5 to 10 Hz, as z against random
         phase. Settings were chosen on Giza (2024-10-04) with planted motion.
Marks    Z = (z of 6 October + z of 15 May) / sqrt(2). For controls, the same sum over the two
         outlines at one place.
         valid  at most 10 % of single control outlines have z > 2, and motion of 1 mm rms along
                the line of sight, planted in every third control, puts at least half of those above 2
         pass   Z is above 2 and p < 0.05, p being the rank of Z among the controls
         limit  rms at which motion planted on the decks gives Z above both marks in 80 % of
                draws. No pass with a limit of 1 mm or less is a fail. No pass with a higher
                limit, or an invalid run, is inconclusive.
         On Giza (`check`): 4.6 % of 504 still outlines above 2; with 0.4, 1 and 2 mm rms
         planted, 49, 75 and 75 % of 126.
         The other three river bridges are measured and listed. They do not count.
"""
import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from matplotlib.path import Path

from biondi import deck
from biondi.capella import Scene

HERE = pathlib.Path(__file__).parent
ROOT, OUT = HERE.parent, HERE / "out"
SCAN, GIZA = ROOT / "data/bridge-cairo", ROOT / "data/capella-giza-2024-10-04"
MAP = json.loads((HERE / "bridge_map.json").read_text())
SCORED = ("6 October", "15 May")
HEIGHT, HALF_WIDTH, CLEAR = 47.0, 12.0, 60.0                  # metres
NFFT, EDGE, POINTS, REACH = 16384, 0.41, 300, 60
BAND, NOISE_BAND = (0.5, 4.0), (5.0, 10.0)                    # Hz
LEVELS = (0.1e-3, 0.2e-3, 0.4e-3, 1e-3, 2e-3)                 # m rms, line of sight
WORKERS, DRAWS = 6, 20


def near_line(lon, lat, line):
    """Distance in metres from points to a polyline of (lon, lat)."""
    m = np.array([111320 * np.cos(np.radians(30.045)), 110850])
    p, v = np.stack([lon, lat], axis=-1) * m, np.array(line) * m
    best = np.full(p.shape[:-1], np.inf)
    for a, b in zip(v[:-1], v[1:]):
        t = np.clip(((p - a) @ (b - a)) / max((b - a) @ (b - a), 1e-9), 0, 1)
        best = np.minimum(best, np.linalg.norm(p - a - t[..., None] * (b - a), axis=-1))
    return best


def on_river(lon, lat):
    p = np.stack([np.ravel(lon), np.ravel(lat)], axis=1)
    wet = Path(MAP["river"]).contains_points(p)
    for hole in MAP["river_holes"]:
        wet &= ~Path(hole).contains_points(p)
    return wet.reshape(np.shape(lon))


def to_ground(scene, h):
    """Affine map from (row, col) to (lon, lat) at height h, good to centimetres over 5 km."""
    lat0, lon0 = 30.044, 31.236
    la, lo = (v.ravel() for v in np.meshgrid(lat0 + np.linspace(-.022, .022, 9), lon0 + np.linspace(-.026, .026, 9)))
    r, c = scene.pixel(la, lo, h)
    basis = lambda r, c: np.stack([np.ones_like(r), r / 1e4, c / 1e5, r * c / 1e9, (r / 1e4) ** 2, (c / 1e5) ** 2], axis=-1)
    k = np.linalg.lstsq(basis(r, c), np.stack([lo - lon0, la - lat0], axis=1), rcond=None)[0]
    return lambda r, c: tuple(np.moveaxis(basis(np.asarray(r, float), np.asarray(c, float)) @ k, -1, 0) + np.array([lon0, lat0]).reshape(2, *[1] * np.ndim(r)))


def outline(scene, name):
    """(first row, first column, mask) of a deck over water."""
    ground = to_ground(scene, HEIGHT)
    lines = MAP["decks"][name]
    v = np.concatenate([np.linspace(a, b, 50) for l in lines for a, b in zip(l[:-1], l[1:])])
    v = v[on_river(v[:, 0], v[:, 1])]
    if name == "6 October":
        v = v[v[:, 0] > 31.224]                               # the main channel, not the one west of Gezira
    r, c = scene.pixel(v[:, 1], v[:, 0], HEIGHT)
    pad = 2 * HALF_WIDTH
    r0, r1 = int(r.min() - pad / scene.dr), int(r.max() + pad / scene.dr)
    c0, c1 = int(c.min() - pad / scene.da), int(c.max() + pad / scene.da)
    rows, cols = np.arange(max(r0, 0), r1), np.arange(c0, c1, 8)
    lon, lat = ground(*np.meshgrid(rows, cols, indexing="ij"))
    ok = np.min([near_line(lon, lat, l) for l in lines], axis=0) < HALF_WIDTH
    ok &= on_river(lon, lat)
    return int(rows[0]), c0, np.repeat(ok, 8, axis=1)


def modal(t, hz, rms, seed, damping=0.02):
    """A lightly damped mode driven at random, which is how traffic excites a deck."""
    f = np.fft.rfftfreq(t.size, t[1] - t[0])
    gain = (f > 0.05) / (hz ** 2 - f ** 2 + 2j * damping * hz * f + 1e-9)
    x = np.fft.irfft(gain * np.fft.rfft(np.random.default_rng(seed).normal(size=t.size)), t.size)
    return x * rms / x.std()


def measure(folder, r0, c0, mask, plant=None):
    """z, mean square, points and per-0.5 Hz z for an outline at (r0, c0). plant: (rms, seed)."""
    scene = Scene(folder)
    n = scene.slc().shape[0]
    a = int(np.clip(c0 + mask.shape[1] // 2 - NFFT // 2, 0, n - NFFT))
    chip = scene.chip(r0, r0 + len(mask), a, a + NFFT)
    full = np.zeros(chip.shape, bool)
    full[:, c0 - a:c0 - a + mask.shape[1]] = mask
    half = float(np.ptp(scene.slow_time(np.array([-EDGE, EDGE]))))
    pts = deck.pick(chip, full, int(8 / scene.da), int(0.8 / scene.da), int(17 / scene.da), POINTS)
    if plant:
        rms, seed = plant
        t = np.linspace(-scene.duration, scene.duration, 16384)
        hz = np.random.default_rng(seed).uniform(0.7, 1.6)
        st = scene.slow_time(np.clip(np.fft.fftfreq(NFFT), -0.42, 0.42))
        move = np.interp(st, t, modal(t, hz, rms, seed))
        chip = np.fft.ifft(np.fft.fft(chip, axis=1) * np.exp(4j * np.pi * move / scene.wavelength), axis=1)
    d, r, noise = deck.spectra(chip, pts, scene.wavelength, half, BAND, NOISE_BAND, (0.5 - EDGE, 0.5 + EDGE))
    z, ms = deck.shared(d, r, noise, pts[:, 0], REACH)
    f = np.arange(d.shape[1]) / half + BAND[0]
    bins = [deck.shared(d[:, k], r[:, k], noise, pts[:, 0], REACH)[0]
            for k in ((f >= lo) & (f < lo + 0.5) for lo in np.arange(*BAND, 0.5))]
    return dict(z=z, rms_um=float(np.sign(ms) * np.sqrt(abs(ms)) * 1e6), points=len(pts), noise_um=float(np.sqrt(np.median(noise) * d.shape[1]) * 1e6),
                z_by_half_hz=np.round(bins, 1).tolist())


def places(scene, masks, land):
    """Top-left corners of a grid of non-overlapping sites that hold every outline."""
    h, w = (max(m.shape[i] for m in masks) for i in (0, 1))
    nr, nc = scene.meta["image"]["columns"], scene.meta["image"]["rows"]
    out = [(r, c) for r in range(50, nr - h - 50, h) for c in range(1000, nc - w - 1000, w)]
    if not land:
        return out
    ground, keep = to_ground(scene, 38.0), []                 # street level
    for r, c in out:
        ok = True
        for m in masks:
            i, j = np.nonzero(m[::16, ::64])
            lon, lat = ground(r + 16 * i, c + 64 * j)
            ok = ok and not on_river(lon, lat).any() and min(near_line(lon, lat, l).min() for l in MAP["all_bridges"]) > CLEAR
        if ok:
            keep.append((r, c))
    return keep


def pair(rows):
    return (rows[0]["z"] + rows[1]["z"]) / np.sqrt(2)


def controls(ex, folder, masks, sites, plant=None):
    jobs = [[ex.submit(measure, folder, r, c, m, plant and (plant, 1000 * k + i)) for i, m in enumerate(masks)] for k, (r, c) in enumerate(sites)]
    return [[j.result() for j in two] for two in jobs]


def summary(rows):
    z = np.array([[m["z"] for m in two] for two in rows])
    return dict(places=len(z), share_above_2=float((z > 2).mean()), median_z=float(np.median(z)), z_5_95=np.percentile(z, [5, 95]).round(2).tolist(),
                pair_95=float(np.percentile([pair(two) for two in rows], 95)), median_noise_um=float(np.median([m["noise_um"] for two in rows for m in two])))


def main(verb):
    scene = Scene(SCAN)
    decks = {k: outline(scene, k) for k in MAP["decks"]}
    masks = [decks[k][2] for k in SCORED]
    land = places(scene, masks, True)
    if verb == "plan":
        for k, (r, c, m) in decks.items():
            print(f"{k:12s} rows {r}+{m.shape[0]} cols {c}+{m.shape[1]} area {m.sum() * scene.dr * scene.da:.0f} m2")
        print(len(land), "control places")
    elif verb == "check":
        sites = places(Scene(GIZA), masks, False)
        with ProcessPoolExecutor(WORKERS) as ex:
            print("no motion", summary(controls(ex, GIZA, masks, sites)), flush=True)
            for a in LEVELS:
                print(f"{a * 1e6:.0f} um", summary(controls(ex, GIZA, masks, sites[::4], a)), flush=True)
    elif verb == "score":
        path = OUT / "bridge.json"
        if path.exists():
            raise SystemExit(f"{path} exists: this scan has been scored, and it is scored once")
        scene.slc()                                           # decode once, before the workers start
        with ProcessPoolExecutor(WORKERS) as ex:
            got = {k: ex.submit(measure, SCAN, *v) for k, v in decks.items()}
            still, shaken = controls(ex, SCAN, masks, land), controls(ex, SCAN, masks, land[::3], 1e-3)
            planted = {a: [[ex.submit(measure, SCAN, *decks[k], (a, 1000 * s + i)) for i, k in enumerate(SCORED)] for s in range(DRAWS)] for a in LEVELS}
            got = {k: j.result() for k, j in got.items()}
            planted = {a: [pair([j.result() for j in two]) for two in v] for a, v in planted.items()}
        null = np.array([pair(two) for two in still])
        z = pair([got[k] for k in SCORED])
        mark = max(2.0, float(np.percentile(null, 95)))
        share = {f"{a * 1e6:.0f}": float((np.array(v) > mark).mean()) for a, v in planted.items()}
        limit = next((float(k) for i, k in enumerate(share) if min(list(share.values())[i:]) >= 0.8), None)
        p = (1 + int((null >= z).sum())) / (1 + len(null))
        base, plant = summary(still), summary(shaken)
        valid = base["share_above_2"] <= 0.10 and plant["share_above_2"] >= 0.5
        passed = bool(valid and z > 2 and p < 0.05)
        verdict = "pass" if passed else "fail" if valid and limit and limit <= 1000 else "inconclusive"
        out = dict(verdict=verdict, Z=float(z), p=p, valid=valid, decks=got, controls=base, controls_with_1_mm=plant,
                   planted_on_decks_share_found=share, limit_um=limit, control_Z=null.round(2).tolist())
        path.write_text(json.dumps(out, indent=1))
        print(json.dumps({k: v for k, v in out.items() if k != "control_Z"}, indent=1))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(*sys.argv[1:])
