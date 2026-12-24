"""The scan with 5000 look pairs and a physical height axis, against the known pyramids.

    PYTHONPATH=. .venv/bin/python experiments/giza_heights.py

Data: two Capella spotlight SLCs of Giza, about 32 s each (sources in the
main README). `biondi.scan.heights` scores every height at every image position.

section   a path from 100 m outside the base, over flat ground, up the middle of a lit
          face to the top. Seven parallel paths within 40 m are averaged. The model says
          which pixels to read; the height at each is measured.
model     square pyramids aligned to true north; plateau heights above sea level plus
          15.5 m of geoid. Nothing is fitted to it.
shuffled  the same images with the pairing of the looks scrambled.
buried    points added to the image 40 m below the flat ground west of Khufu, at several
          powers relative to the ground return, to see whether the scan would show them.

History, because it matters for how far to trust the match: a first version, fixed before
the images were opened, used an image-contrast score and took the slant plane as the focus
plane. It failed on Khufu and Menkaure (errors of -233 and +198 m). The errors showed the
image is focused on the ground plane, and the contrast score was then replaced by pair
correlation. Its shuffled null then showed a static component pulling every height towards
the focus plane, which led to the brightness normalisation in scan.heights. The window
settings here were chosen on Khafre with 64 pairs. Khufu and Menkaure are the test of
those settings, though earlier versions had been scored on them.
"""
import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from biondi import scan
from biondi.capella import Scene

ROOT = pathlib.Path(__file__).parent.parent
OUT = pathlib.Path(__file__).parent / "out"
PASSES = {"2024-09-16": "capella-giza-2024-09-16", "2024-10-04": "capella-giza-2024-10-04"}
LIT = {"2024-09-16": ("west", "north"), "2024-10-04": ("west", "south")}
GEOID = 15.5
#            lat       lon       base m  height m  face angle  base height above sea level m
PYRAMIDS = {"Khafre": (29.97604, 31.13078, 215.3, 136.4, 53.13, 70.0),
            "Khufu": (29.97917, 31.13422, 230.3, 138.5, 51.84, 60.0),
            "Menkaure": (29.97249, 31.12823, 105.0, 61.0, 51.34, 73.0)}
NORMAL = {"west": (-1, 0), "east": (1, 0), "north": (0, 1), "south": (0, -1)}
Z = np.arange(-120.0, 341.0, 3.0)                  # ellipsoidal height
N_PAIRS, NFFT, WINDOW, WIDTH, SEP = 5000, 16384, (5, 384), 1 / 16, 1 / 4
SHIFT = {}                                         # east, north metres per pyramid, from register()
TRACKS = np.arange(-36, 37, 12.0)


def path(name, face):
    """Distance along the section (0 at the base), ellipsoidal height, half width of the face."""
    _, _, base, height, angle, msl = PYRAMIDS[name]
    run = height / np.tan(np.radians(angle))
    x = np.arange(-99, run, 3.0)
    h = np.clip(x, 0, None) * np.tan(np.radians(angle))
    return x, h + msl + GEOID, base / 2 - np.clip(x, 0, None)


def register(name, reach=12):
    """East, north offset of a pyramid from where the map puts it, from image brightness only.

    The two lit faces should be brighter than the ground around them. One offset is
    fitted to both passes together; heights are not used.
    """
    from matplotlib.path import Path
    from scipy.ndimage import binary_dilation, map_coordinates
    _, _, base, _, angle, _ = PYRAMIDS[name]
    b, total = base / 2, 0
    steps = np.arange(-reach, reach + 1.0)
    for date, folder in PASSES.items():
        scene = Scene(ROOT / "data" / folder)
        place = lambda e, n, h: np.array(ground(scene, name, e, n, h))
        origin = place(0, 0, 0)
        east, north = place(1, 0, 0) - origin, place(0, 1, 0) - origin
        top = place(0, 0, b * np.tan(np.radians(angle)))
        ends = {"west": ((-b, -b), (-b, b)), "north": ((-b, b), (b, b)), "south": ((-b, -b), (b, -b))}
        tri = [np.array([top, *(place(*c, 0) for c in ends[f])]) for f in LIT[date]]
        lo, hi = np.concatenate(tri).min(0) - [80, 600], np.concatenate(tri).max(0) + [80, 600]
        r0, c0, r1, c1 = (int(v) for v in (*lo, *hi))
        chip = np.abs(scene.chip(r0, r1, c0, c1)) ** 2
        chip = np.log(chip[:, :chip.shape[1] // 16 * 16].reshape(chip.shape[0], -1, 16).mean(axis=2) + 1)
        rr, cc = np.mgrid[:chip.shape[0], :chip.shape[1]]
        at = np.stack([rr.ravel() + r0, (cc.ravel() + 0.5) * 16 + c0], axis=1)
        face = sum(Path(t).contains_points(at) for t in tri).reshape(chip.shape) > 0
        ring = binary_dilation(face, np.ones((25, 15))) & ~face
        fi, ri = np.argwhere(face), np.argwhere(ring)
        fit = np.empty((steps.size, steps.size))
        for i, de in enumerate(steps):
            for j, dn in enumerate(steps):
                move = (de * east + dn * north) / [1, 16]
                fit[i, j] = np.subtract(*(map_coordinates(chip, (q + move).T, order=0, mode="nearest").mean() for q in (fi, ri)))
        total = total + fit
    i, j = np.unravel_index(total.argmax(), total.shape)
    return float(steps[i]), float(steps[j])


def ground(scene, name, east, north, h):
    """Pixel of a point `east`, `north` metres from the centre and `h` metres above the base."""
    lat, lon, *_, msl = PYRAMIDS[name]
    de, dn = SHIFT.get(name, (0, 0))
    return scene.pixel(lat + (north + dn) / 110850, lon + (east + de) / (111320 * np.cos(np.radians(lat))), h + msl + GEOID)


def pixels(scene, name, face, x, h, across):
    base, msl = PYRAMIDS[name][2], PYRAMIDS[name][5]
    e, n = NORMAL[face]
    out = base / 2 - x
    return np.stack(ground(scene, name, e * out + n * across, n * out + e * across, h - msl - GEOID), axis=-1)


def section(date, name, face, n_pairs=N_PAIRS, shuffle=None, buried_db=None, shift=(0, 0)):
    """Mean correlation (positions, Z) over the parallel tracks."""
    SHIFT[name] = shift
    scene = Scene(ROOT / "data" / PASSES[date])
    x, h, half = path(name, face)
    pts = np.stack([pixels(scene, name, face, x, h, a) for a in TRACKS])           # (track, position, 2)
    use = np.abs(TRACKS)[:, None] < 0.8 * half[None]
    centres = pts[use]
    r0, c0 = int(centres[:, 0].min()) - 8, int(centres[:, 1].mean()) - NFFT // 2
    chip = scene.chip(r0, int(centres[:, 0].max()) + 8, c0, c0 + NFFT)
    if buried_db is not None:
        flat = pts[:, (x > -80) & (x < -20)].reshape(-1, 2) - [r0, c0]
        chip = chip + buried(scene, chip, flat, h[0] - 40 - scene.h0, buried_db)
    cc = scan.heights(chip, centres - [r0, c0], scene.height_phase, Z - scene.h0, n_pairs, WIDTH, SEP, WINDOW,
                      shuffle=shuffle)
    full = np.full((*use.shape, Z.size), np.nan)
    full[use] = cc
    return np.nanmean(full, axis=0)


def buried(scene, chip, where, height, db, seed=5):
    """Point scatterers `height` metres from the focus plane, spread around the pixels `where`.

    Their mean power over the windows is `db` relative to the image there.
    """
    rng = np.random.default_rng(seed)
    n = chip.shape[1]
    f = np.fft.fftfreq(n)
    lo, hi = scan.band_edges(chip)
    on = np.fft.fftshift(np.arange(n))[lo:hi]
    spec = np.zeros(chip.shape, complex)
    for r, c in where:
        for k in range(-2, 3):
            for a in rng.uniform(-WINDOW[1] / 2, WINDOW[1] / 2, 6):
                spec[int(r) + k, on] += np.exp(2j * np.pi * (rng.random() - f[on] * (c + a)))
    phase = np.zeros(n)
    phase[on] = height * scene.height_phase(f[on])
    add = np.fft.ifft(spec * np.exp(1j * phase), axis=1)
    mask = np.zeros(chip.shape, bool)
    for r, c in where:
        mask[int(r) - 2:int(r) + 3, int(c) - WINDOW[1] // 2:int(c) + WINDOW[1] // 2] = True
    return add * np.sqrt((np.abs(chip[mask]) ** 2).mean() / (np.abs(add[mask]) ** 2).mean() * 10 ** (db / 10))


def score(cc, name, face):
    x, h, _ = path(name, face)
    got, on = Z[cc.argmax(axis=1)], x > 3
    e = got - h
    q = dict(face_positions=int(on.sum()), face_median_error_m=float(np.median(e[on])),
             face_median_abs_error_m=float(np.median(np.abs(e[on]))), face_within_15m=float((np.abs(e[on]) <= 15).mean()),
             chance_within_15m=30 / float(np.ptp(Z)), face_correlation=float(np.corrcoef(got[on], h[on])[0, 1]),
             face_slope=float(np.polyfit(h[on], got[on], 1)[0]), ground_model_m=float(h[0]),
             ground_median_m=float(np.median(got[x < -10])), ground_abs_error_m=float(np.median(np.abs(e[x < -10]))),
             peak_correlation=float(np.median(cc.max(axis=1))))
    return {k: round(v, 3) for k, v in q.items()}


def main():
    shift = {n: register(n) for n in PYRAMIDS}
    print("map offsets from brightness, east and north metres:", shift, flush=True)
    jobs = {}
    with ProcessPoolExecutor(6) as ex:
        for d in PASSES:
            for n in PYRAMIDS:
                for f in LIT[d]:
                    jobs[d, n, f, "real"] = ex.submit(section, d, n, f, shift=shift[n])
                    jobs[d, n, f, "shuffled"] = ex.submit(section, d, n, f, shuffle=1, shift=shift[n])
        case = ("2024-10-04", "Khufu", "west")
        for k in (8, 32, 128, 512):
            jobs[(*case, f"{k} pairs")] = ex.submit(section, *case, n_pairs=k, shift=shift["Khufu"])
        for db in (-12, -9, -6, -3, 0, 3):
            jobs[(*case, f"buried {db} dB")] = ex.submit(section, *case, buried_db=db, shift=shift["Khufu"])
        maps, out = {}, {"map_offsets_east_north_m": shift}
        for key, job in jobs.items():
            maps["/".join(key)] = cc = job.result()
            out["/".join(key)] = q = score(cc, key[1], key[2])
            print("/".join(key), {k: q[k] for k in ("face_median_error_m", "face_median_abs_error_m", "face_within_15m", "face_correlation",
                                                    "face_slope", "ground_model_m", "ground_median_m", "peak_correlation")}, flush=True)
    x, h, _ = path("Khufu", "west")
    flat = (x > -80) & (x < -20)
    for key, cc in maps.items():
        if key.startswith("2024-10-04/Khufu/west/"):
            m = cc[flat].mean(axis=0)
            s, b = np.interp([h[0], h[0] - 40], Z, m)
            out[key].update(ground_cc=round(float(s), 4), minus_40m_cc=round(float(b), 4))
            print(key, "flat ground: correlation at surface %.3f, 40 m below %.3f" % (s, b))
    (OUT / "giza_heights.json").write_text(json.dumps(out, indent=1))
    np.savez_compressed(OUT / "giza_heights_sections.npz", Z=Z, **{k: v.astype(np.float32) for k, v in maps.items()})


if __name__ == "__main__":
    main()
