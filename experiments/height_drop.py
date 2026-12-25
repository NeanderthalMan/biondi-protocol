"""Where did the ground fall between two lidar surveys the way it does over collapsed workings?

    PYTHONPATH=. .venv/bin/python experiments/height_drop.py NAME WEST SOUTH EAST NORTH      # degrees

Writes at most 20 places to experiments/out/height_NAME.json, strongest first, and the ground that could be searched to
experiments/out/height_NAME.npz. Commit both before scoring (height_score.py). No map of mines is read.
"""
import json
import subprocess
import sys

import numpy as np
from scipy import ndimage as nd

import height_fetch as hf
from giza_heights import OUT, ROOT

WORK = ROOT / "data/team/height/work"
CELL = hf.CELL
DROP = (0.4, 3.0)            # metres; less is noise and crops, more is digging
STRONG = 0.6                 # metres; a place needs one patch with a median drop of this
WIDE, AREA = 60, 0.15        # half the least width of a patch, metres; its least area, km2
ROUGH = 0.25                 # metres; sunken ground keeps its small shapes, dug ground does not
LEVEL = 0.5                  # metres; ground this level is a lake bed or a lake
WILD = 0.1                   # part of the ground within 300 m that changed by more than 4 m
DUG = (1000, 0.1, 0.9)       # with this much ground, km2, changed by over 4 m this near, metres, a patch must drop this much, metres: spoil settles
LINK, MOST = 1000, 20        # patches this close, metres, are one place; places listed
EDGE = 500                   # metres at the border of the area, left out
YEARS = (2011, 2016, 2021)   # land cover


def far(m):
    """Distance in metres to the nearest marked pixel."""
    return nd.distance_transform_edt(~m) * CELL if m.any() else np.full(m.shape, 1e9)


def plane(a, k):
    """The plane that fits most of the marked values, whatever the rest do."""
    i, j = np.nonzero(k)
    x = np.column_stack([np.ones(len(i)), i / 100, j / 100])
    v, w = a[k].astype("f8"), np.ones(len(i))
    for _ in range(30):
        c = np.linalg.lstsq(x.T @ (x * w[:, None]), x.T @ (v * w), rcond=None)[0]
        w = 1 / np.maximum(abs(v - x @ c), .02)
    i, j = np.ogrid[:a.shape[0], :a.shape[1]]
    return c[0] + c[1] * i / 100 + c[2] * j / 100


def background(d, group):
    """The height change of still ground: per pair of surveys a plane, then a smooth surface 4 km wide, blind to what stands out."""
    s = 5
    a, g = d[::s, ::s], group[::s, ::s]
    low = np.zeros(a.shape, "f4")
    for v in np.unique(g[np.isfinite(a)]):
        q = g == v
        k = q & np.isfinite(a)
        first = plane(a, k) if k.sum() > 100 else np.median(a[k])
        fit = np.broadcast_to(first, a.shape)
        for limit in (.5, .3, .25):
            use = k & (abs(a - fit) < limit)
            w = nd.gaussian_filter(use.astype("f4"), 40)
            z = nd.gaussian_filter(np.where(use, a - first, 0).astype("f4"), 40)
            fit = first + np.where(w > .02, z / np.maximum(w, 1e-6), 0)
        low[q] = fit[q]
    i, j = (np.minimum(np.arange(n) // s, m - 1) for n, m in zip(d.shape, a.shape))
    return nd.uniform_filter(low[i][:, j], 5)


def change(old, new, group):
    """New minus old, less the height offset and the sideways shift between the surveys.

    A survey that lies a few metres to one side makes slopes facing one way fall and those facing the other way rise. The shift is
    fitted within about 3 km, separately for each pair of surveys, from ground that shows no other change."""
    s = 25
    n, m = (-(-v // s) for v in old.shape)
    pad = lambda a: np.pad(a, ((0, n * s - a.shape[0]), (0, m * s - a.shape[1]))).reshape(n, s, m, s)
    smooth = lambda a: nd.gaussian_filter(pad(a).sum((1, 3)), 3)
    d = new - old
    d -= background(d, group)
    gy, gx = np.gradient(nd.uniform_filter(np.nan_to_num(old + new) / 2, 3), CELL)
    ok = ~nd.binary_dilation(~np.isfinite(d), iterations=3)
    e, x, y = (np.where(ok, a, 0).astype("f4") for a in (d, gx, gy))
    move = np.zeros_like(e)
    i, j = np.meshgrid(*((np.arange(v) + .5) / s - .5 for v in d.shape), indexing="ij")
    for v in np.unique(group[ok]):
        q = group == v
        for limit in (3, .8, .4):
            use = (ok & q & (abs(e - move) < limit)).astype("f4")
            xx, xy, yy = smooth(use * x * x), smooth(use * x * y), smooth(use * y * y)
            xe, ye, w = smooth(use * x * e), smooth(use * y * e), smooth(use)
            xx, yy = xx + 1e-4 * w + 1e-6, yy + 1e-4 * w + 1e-6
            det = xx * yy - xy * xy
            at = lambda a: nd.map_coordinates(a, [i, j], order=1, mode="nearest")
            move[q] = (at((yy * xe - xy * ye) / det) * x + at((xx * ye - xy * xe) / det) * y)[q]
    d -= move
    return d - background(d, group)


def flat(z):
    """Lakes that the survey levelled: ten or more joined pixels without any relief."""
    z = np.nan_to_num(z, nan=-1)
    f, _ = nd.label(nd.maximum_filter(z, 3) - nd.minimum_filter(z, 3) < .01)
    n = np.bincount(f.ravel())
    n[0] = 0
    return n[f] >= 10


def patches(old, new, group, water=None, bare=None):
    """Patches of even drop, as a list, and the ground that could be searched."""
    d = change(old, new, group)
    gone = ~np.isfinite(d)
    d = np.nan_to_num(d)
    seam = gone.copy()
    seam[1:] |= group[1:] != group[:-1]
    seam[:, 1:] |= group[:, 1:] != group[:, :-1]
    wet = flat(old) | flat(new)
    free = ~gone & (far(wet) > 40) & (far(seam) > 100)
    free &= nd.binary_erosion(np.ones(d.shape, bool), iterations=EDGE // CELL)
    for m in (water, bare):
        if m is not None:
            free &= far(m) > 60
    mid = nd.median_filter(d, 5)
    rough = np.sqrt(np.maximum(nd.uniform_filter(np.minimum((d - mid) ** 2, 1), 7), 0))
    ok = free & (mid < -DROP[0]) & (mid > -DROP[1]) & (rough < ROUGH)
    ok = far(far(~ok) > WIDE) <= WIDE
    lab, _ = nd.label(ok)
    out = []
    for q, at in enumerate(nd.find_objects(lab), 1):
        area = (lab[at] == q).sum() * CELL ** 2 / 1e6
        if area < AREA:
            continue
        at = tuple(slice(max(s.start - DUG[0] // CELL, 0), s.stop + DUG[0] // CELL) for s in at)
        me = lab[at] == q
        away = far(me)
        relief = min(np.ptp(np.percentile(z[at][me], [5, 95])) for z in (old, new))
        wild = (abs(d[at][away <= 300]) > 4).mean()
        dug = (abs(mid[at][away <= DUG[0]]) > 4).sum() * CELL ** 2 / 1e6
        drop = -np.median(mid[at][me])
        if relief < LEVEL or wild > WILD or (dug > DUG[1] and drop < DUG[2]):
            continue
        i, j = np.unravel_index(np.argmax(np.where(me, far(~me), 0)), me.shape)
        out.append(dict(i=int(i + at[0].start), j=int(j + at[1].start), km2=round(float(area), 2), drop=round(float(drop), 2),
                        relief=round(float(relief), 1), rough=round(float(np.median(rough[at][me])), 3), wild=round(float(wild), 3), dug=round(float(dug), 2), label=q))
    return out, free, lab


def places(found, lab):
    """Patches joined into places, strongest first: the volume that fell, in millions of cubic metres."""
    if not found:
        return []
    keep = np.isin(lab, [p["label"] for p in found])
    group, _ = nd.label(far(keep) <= LINK / 2)
    out = {}
    for p in found:
        out.setdefault(int(group[p["i"], p["j"]]), []).append(p)
    rows = []
    for ps in out.values():
        if max(p["drop"] for p in ps) < STRONG:
            continue
        top = max(ps, key=lambda p: p["km2"] * p["drop"] * (p["drop"] >= STRONG))
        rows.append(dict(top, patches=len(ps), all_km2=round(sum(p["km2"] for p in ps), 2),
                         volume=round(sum(p["km2"] * p["drop"] for p in ps), 2)))
    return sorted(rows, key=lambda p: -p["volume"])[:MOST]


def search(box, work=WORK):
    g, old, new, which, used, files = hf.fetch(box, work)
    if not (which[0] >= 0).any():
        sys.exit("no ground here has two lidar surveys")
    c = [hf.cover(y, g, work) for y in YEARS]
    found, free, lab = patches(old, new, np.where(which[0] >= 0, which[0] * 1000 + which[1], -1), np.any([v == 11 for v in c], 0),
                               np.any([v == 31 for v in c], 0))
    picks = places(found, lab)
    for p in picks:
        lon, lat = hf.lonlat(g, p["i"], p["j"])
        a, b = (used[which[k][p["i"], p["j"]]] for k in (0, 1))
        p.update(lon=round(float(lon), 5), lat=round(float(lat), 5), old=a, new=b)
        del p["label"]
    share = {}
    for k in (0, 1):
        for v in np.unique(which[k]):
            share[("old: ", "new: ")[k] + (" ".join(used[v]) if v >= 0 else "no pair of lidar surveys")] = round(float((which[k] == v).mean()), 3)
    return dict(box=box, epsg=g[0], x0=g[1].c, y1=g[1].f, searched_km2=round(float(free.sum()) * CELL ** 2 / 1e6), surveys=share, editions=files,
                picks=picks), free


def main(name, *box):
    path = OUT / f"height_{name}.json"
    if path.exists():
        sys.exit(f"{path} exists")
    out, free = search([float(v) for v in box])
    out["code"] = subprocess.run(["git", "describe", "--always", "--dirty"], capture_output=True, text=True, cwd=ROOT).stdout.strip()
    path.write_text(json.dumps(out, indent=1))
    n, m = (v // 5 for v in free.shape)
    np.savez_compressed(path.with_suffix(".npz"), free=np.packbits(free[2:n * 5:5, 2:m * 5:5]), shape=(n, m), cell=CELL * 5)
    print(json.dumps(out["surveys"], indent=1))
    print(out["searched_km2"], "km2 searched")
    for k, p in enumerate(out["picks"], 1):
        print(k, *(f"{a}={p[a]}" for a in ("lat", "lon", "drop", "km2", "all_km2", "patches", "volume", "relief", "rough", "wild", "dug", "i", "j")))


if __name__ == "__main__":
    main(*sys.argv[1:])
