"""Second blind search for working longwalls: every face path in a burst, with bare ground marked. docs/blind-coal-2.md

    PYTHONPATH=.:experiments python experiments/blind_coal2.py known <site> <first pair>   # ulan, narrabri or district
    PYTHONPATH=.:experiments python experiments/blind_coal2.py find <site>                 # the one run at a new site

Bare ground comes from ESA WorldCover 2021, read over the network. No mine map is used.
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import blind_coal
from biondi import face_path as fp
from biondi import moving_band as mb

LEAST, LEAST_METRES, MOST_BARE, MOST = 14.2, 500, 0.3, 10
SAME = 600                 # metres; a weaker path with 40 percent of its places this close to a stronger one is the same
TILE = "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{}_Map.tif"


def heading(job):
    return fp.search_heading(*job)


def bare(path, crs, reach=400):
    """Share of bare or built-up ground within `reach` metres of a path, WorldCover classes 50 and 60."""
    import rasterio
    from pyproj import Transformer
    from rasterio.windows import from_bounds
    p = np.array(path, float)
    lonlat = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    (x0, y0), (x1, y1) = p.min(0) - reach, p.max(0) + reach
    lon, lat = lonlat.transform([x0, x0, x1, x1], [y0, y1, y0, y1])
    many = total = 0
    for a in range(int(np.floor(min(lat) / 3)) * 3, int(np.floor(max(lat) / 3)) * 3 + 1, 3):
        for o in range(int(np.floor(min(lon) / 3)) * 3, int(np.floor(max(lon) / 3)) * 3 + 1, 3):
            name = f"{'S' if a < 0 else 'N'}{abs(a):02d}{'W' if o < 0 else 'E'}{abs(o):03d}"
            with rasterio.open(TILE.format(name)) as src:
                w = from_bounds(max(min(lon), o), max(min(lat), a), min(max(lon), o + 3), min(max(lat), a + 3), src.transform)
                w = w.round_offsets().round_lengths()
                m, t = src.read(1, window=w), src.window_transform(w)
            r, c = np.mgrid[: m.shape[0], : m.shape[1]]
            x, y = lonlat.transform(t.c + (c + .5) * t.a, t.f + (r + .5) * t.e, direction="INVERSE")
            near = np.min([np.hypot(x - q[0], y - q[1]) for q in p], 0) <= reach
            many += np.isin(m, (50, 60))[near].sum()
            total += near.sum()
    return float(many / max(total, 1))


def separate(found):
    """Strongest first; a path with 40 percent of its places near a stronger one's is dropped."""
    out = []
    for f in sorted(found, key=lambda f: -f["score"]):
        p = np.array(f["path"], float)
        if not any((np.hypot(*(p[:, None] - np.array(o["path"], float)[None]).transpose(2, 0, 1)).min(1) < SAME).mean() >= .4
                   for o in out):
            out.append(f)
    return out


def look(stack, ref, days, workers=5, keep=40):
    t, cell = ref[0], ref[0].a * mb.CELL
    loss, land, _ = mb.losses(stack)
    with ProcessPoolExecutor(workers) as pool:
        found = sum(pool.map(heading, [(loss, land, cell, a) for a in fp.HEADINGS]), [])
    out = [dict(score=round(f["total"], 1), metres=round(f["metres"]), heading=f["heading"],
                path=[[round(t.c + (c + .5) * cell), round(t.f - (r + .5) * cell)] for _, r, c in f["path"]],
                days=[days[k] for k, _, _ in f["path"]]) for f in found if f["metres"] >= LEAST_METRES]
    return separate(out)[:keep]


def listed(found):
    return [f for f in found if f["score"] >= LEAST and f["bare"] <= MOST_BARE][:MOST]


def show(f):
    return "%5.1f %5d m heading %3d bare %.2f  %s to %s  %s to %s" % (
        f["score"], f["metres"], f["heading"], f["bare"], f["path"][0], f["path"][-1], f["days"][0], f["days"][-1])


if __name__ == "__main__":
    what, site = sys.argv[1:3]
    out = os.path.join(blind_coal.run.HERE, "out", f"blind_coal2_{site}.json")
    if what == "find" and os.path.exists(out):
        sys.exit("already run: " + out)
    parts = [site, site + "_between"] if what == "known" and site != "district" else [site]
    stack, ref, days = blind_coal.series(parts)
    if what == "known":
        s0 = int(sys.argv[3])
        stack, days = stack[s0:s0 + 28], days[s0:s0 + 28]
    if len(days) != 28:
        sys.exit(f"{len(days)} pairs, 28 needed")
    found = look(stack, ref, days, workers=2 if what == "known" else 5)
    crs = blind_coal.run.CFG["crs"]
    for f in found:
        f["bare"] = round(bare(f["path"], crs), 2) if f["score"] >= 10 else None
    keep = listed([f for f in found if f["bare"] is not None])
    if what == "find":
        json.dump({"crs": crs, "burst": blind_coal.run.CFG["burst"], "listed": keep, "all": found}, open(out, "w"), indent=1)
    print("==", site, days[0], len(keep), "listed")
    for f in (found[:12] if what == "known" else keep):
        if f["bare"] is not None:
            print("*" if f in keep else " ", show(f))
