"""Search whole scenes for old voids whose ground is sagging. docs/old-mines.md

    export PYTHONPATH=.:experiments
    python experiments/old_mines.py known                      # the opened scenes used for tuning
    python experiments/old_mines.py plant                      # bowls planted in opened scenes: how small a sag is found?
    python experiments/old_mines.py bare <pool_sealed.json> <regions.json>      # copies names, bursts, dates and the area to search, nothing else
    python experiments/old_mines.py submit|fetch <regions.json>
    python experiments/old_mines.py find <regions.json>        # one run; writes the list of finds

regions.json holds, for each region, only the two bursts, their dates and the area to search. ESA WorldCover is the only map used.
"""
import glob
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import collapse_pairs as cp
from biondi import sag_field as sf

HERE = os.path.dirname(os.path.abspath(__file__))
PIXEL = 40.
LEAST, MOST_BARE, AROUND, APART, MOST = 9., .3, 250, 500, 10       # score; share of bare or built ground within AROUND m; spacing (m); list length
OPEN = {"Stebnyk 2017": ["collapse26-collapses_sealed-C03-029_060432_IW2", "collapse26-collapses_sealed-C03-080_170467_IW2"],
        "Stebnyk 2016": ["collapse26-stebnyk-C03-029_060432_IW2-year", "collapse26-stebnyk-C03-080_170467_IW2-year"],
        "Zacatepec 2021": ["collapse26-open-O08-005_008701_IW1", "collapse26-open-O08-143_305969_IW2"],
        "Zacatepec 2020": ["collapse-O08-005_008701_IW1-year", "collapse-O08-143_305969_IW2-year"],
        "Hamadan 2018": ["collapse26-open-O03-101_214998_IW2", "collapse26-open-O03-108_230695_IW2"],
        "Olkusz 2021": ["collapse26-open-O09-124_264969_IW1", "collapse26-open-O09-175_374035_IW3"],
        "Pinzan Morado 2018": ["collapse26-open-O01-041_086886_IW2", "collapse26-open-O01-151_322291_IW3"],
        "Daisetta 2023": ["collapse26-collapses_sealed-C22-136_290146_IW1", "collapse26-collapses_sealed-C22-143_305902_IW1"]}


def read(product, box, crs):
    """One pair on the common grid, 40 m. A scene in another projection is first moved to `crs`, nearest pixel."""
    import rasterio
    from rasterio.vrt import WarpedVRT
    from rasterio.windows import from_bounds
    a = []
    for kind in ("wrapped_phase", "corr"):
        with rasterio.open(glob.glob(os.path.join(product, f"*_{kind}.tif"))[0]) as src:
            if str(src.crs) == crs:
                w = from_bounds(*box, src.transform).round_offsets().round_lengths()
                m = src.read(1, window=w, boundless=True, fill_value=0).astype("float32")
            else:
                w, h = (int(round((box[i + 2] - box[i]) / 20)) for i in (0, 1))
                with WarpedVRT(src, crs=crs, transform=rasterio.transform.from_origin(box[0], box[3], 20, 20), width=w, height=h, nodata=0) as v:
                    m = v.read(1).astype("float32")
            a.append(np.where(m == 0, np.nan, m))
    return sf.coarse(*a)


def grid(folders):
    """Area common to all scenes, on whole 40 m steps, in the projection of the first one."""
    import rasterio
    from rasterio.warp import transform_bounds
    b, crs = [], None
    for f in folders:
        with rasterio.open(sorted(glob.glob(os.path.join(f, "*", "*_corr.tif")))[0]) as src:
            crs = crs or str(src.crs)
            b.append(src.bounds if str(src.crs) == crs else transform_bounds(src.crs, crs, *src.bounds))
    up, down = lambda v: int(np.ceil(v / 40) * 40), lambda v: int(np.floor(v / 40) * 40)
    return (up(max(v[0] for v in b)), up(max(v[1] for v in b)), down(min(v[2] for v in b)), down(min(v[3] for v in b))), crs


def products(folder):
    return sorted(glob.glob(os.path.join(folder, "*", "")), key=lambda p: os.path.basename(p[:-1]).split("_")[3])


def stack(job):
    folder, box, crs, use, extra = job
    def pairs():
        for p in use:
            z, c, ok = read(p, box, crs)
            yield (z if extra is None else z * extra), c, ok
    return sf.track(pairs(), PIXEL)


def scene(folders, before=None, extra=None):
    """Score of steady sinking at every place, the lowest over the tracks and the best over the bowl sizes."""
    box, crs = grid(folders)
    use = [[p for p in products(f) if before is None or os.path.basename(p[:-1]).split("_")[4] < before] for f in folders]
    with ProcessPoolExecutor(len(folders)) as pool:
        got = list(pool.map(stack, [(f, box, crs, u, extra) for f, u in zip(folders, use)]))
    low = np.min([[size[1] for size in g] for g in got], 0)
    size = np.argmax(np.where(np.isfinite(low), low, -np.inf), 0)
    score = np.take_along_axis(low, size[None], 0)[0]
    rate = np.array([np.take_along_axis(np.array([q[0] for q in g]), size[None], 0)[0] for g in got])
    high = np.max([[size[1] for size in g] for g in got], 0)
    high = np.min(np.where(np.isfinite(high), high, np.inf), 0)
    return {"high": high, "score": score, "size": size, "rate": rate, "box": box, "crs": crs, "pairs": [len(u) for u in use]}


def bare(x, y, crs):
    """Share of bare or built-up ground (WorldCover 60, 50) within AROUND metres."""
    import blind_coal2
    return blind_coal2.bare([[x, y]], crs, AROUND)


def slug(name):
    import re
    return re.sub("[^a-z0-9]+", "-", name.lower()).strip("-")[:40]


def pool(path):
    got = json.load(open(path))
    return got["regions"] if isinstance(got, dict) else got


def strip(path, out):
    """Only what the search needs; prints counts, no names."""
    rows = [{"name": slug(r["region"]), "bursts": [r["bursts"][k] for k in ("ascending", "descending")], "overlap_wgs84": r["overlap_wgs84"]}
            for r in pool(path)]
    rows = [r | {"bursts": [{"id": b["id"], "dates": b["dates"]} for b in r["bursts"]]} for r in rows]
    if len({r["name"] for r in rows}) != len(rows):
        sys.exit("two regions share a name")
    json.dump({"regions": rows}, open(out, "w"), indent=1)
    print(len(rows), "regions,", sum(len(b["dates"]) - 1 for r in rows for b in r["bursts"]), "pairs")


def inside(m, ring):
    """Which places lie in the area to search."""
    import shapely
    from pyproj import Transformer
    to = Transformer.from_crs("EPSG:4326", m["crs"], always_xy=True)
    g = shapely.transform(shapely.make_valid(shapely.Polygon(ring)), to.transform, interleaved=False)
    r, c = np.mgrid[:m["score"].shape[0], :m["score"].shape[1]]
    shapely.prepare(g)
    return shapely.contains_xy(g, m["box"][0] + (c + .5) * PIXEL, m["box"][3] - (r + .5) * PIXEL)


def finds(m):
    """Every peak at or above LEAST, with its ground; those on bare or built ground are kept but not listed."""
    from pyproj import Transformer
    to = Transformer.from_crs(m["crs"], "EPSG:4326", always_xy=True)
    out = []
    for s, r, c in sf.peaks(m["score"], PIXEL, APART, LEAST):
        x, y = m["box"][0] + (c + .5) * PIXEL, m["box"][3] - (r + .5) * PIXEL
        lon, lat = to.transform(x, y)
        out.append({"score": round(s, 1), "lat": round(lat, 5), "lon": round(lon, 5), "disc_m": sf.SIZES[m["size"][r, c]][0],
                    "mm_a_pair": [round(float(v), 1) for v in m["rate"][:, r, c]], "bare": round(bare(x, y, m["crs"]), 2)})
    good = [f for f in out if f["bare"] <= MOST_BARE]
    return good[:MOST], [f for f in out if f not in good[:MOST]]


def known():
    out = {}
    for name, folders in OPEN.items():
        last = {"Stebnyk 2017": "20170929", "Zacatepec 2021": "20210528", "Hamadan 2018": "20180818", "Olkusz 2021": "20220104",
                "Pinzan Morado 2018": "20180629", "Daisetta 2023": "20230401"}.get(name)
        m = scene([os.path.join(cp.DATA, f) for f in folders], last)
        good, dropped = finds(m)
        up = scene_up(m)
        out[name] = {"km2": round(float(np.isfinite(m["score"]).sum() * PIXEL ** 2 / 1e6)), "pairs": m["pairs"], "listed": good, "dropped": dropped,
                     "next_best": [round(p[0], 1) for p in sf.peaks(m["score"], PIXEL, APART, 3) if p[0] < LEAST][:3], "rising_at_least_as_strong": up}
        print(name, json.dumps(out[name]), flush=True)
    json.dump(out, open(os.path.join(HERE, "out", "old_mines_known.json"), "w"), indent=1)


def scene_up(m):
    """How many places rise as strongly as the cut-off; a guide to how often noise would."""
    return len(sf.peaks(-m["high"], PIXEL, APART, LEAST))


def plant():
    """Bowls of known rate every 3 km in two opened scenes; share found at the cut-off."""
    out = {}
    for name in ("Stebnyk 2016", "Zacatepec 2020", "Daisetta 2023"):
        folders = [os.path.join(cp.DATA, f) for f in OPEN[name]]
        quiet = scene(folders)
        h, w = quiet["score"].shape
        y, x = np.mgrid[:h, :w] * PIXEL
        at = [(r, c) for r in range(40, h - 40, 75) for c in range(40, w - 40, 75)
              if np.isfinite(quiet["score"][r - 3:r + 4, c - 3:c + 4]).all() and np.max(quiet["score"][r - 5:r + 6, c - 5:c + 6]) < 4]
        for wide in (75, 150):
            for mm in (2, 4, 8):
                bowl = np.zeros((h, w))
                for r, c in at:
                    cut = np.s_[max(r - 25, 0):r + 26, max(c - 25, 0):c + 26]
                    bowl[cut] += mm * np.exp(-((y[cut] - r * PIXEL) ** 2 + (x[cut] - c * PIXEL) ** 2) / (2 * wide ** 2))
                m = scene(folders, extra=np.exp(1j * bowl / sf.MM_PER_RADIAN).astype("complex64"))
                got = np.mean([np.nanmax(m["score"][r - 5:r + 6, c - 5:c + 6]) >= LEAST for r, c in at])
                out[f"{name}, {mm} mm a pair, about {4 * wide} m across"] = {"planted": len(at), "found": round(float(got), 2)}
                print(name, wide, mm, len(at), round(float(got), 2), flush=True)
    json.dump(out, open(os.path.join(HERE, "out", "old_mines_planted.json"), "w"), indent=1)


def label(region, burst):
    return f"old-mines-{region}-{burst}"


def regions(path):
    return json.load(open(path))["regions"]


def submit(path):
    import hyp3_sdk
    hyp3 = hyp3_sdk.HyP3()
    for g in regions(path):
        for b in g["bursts"]:
            name, days = label(g["name"], b["id"]), b["dates"]
            if os.path.isdir(os.path.join(cp.DATA, name)) or len(hyp3.find_jobs(name=name)):
                print("already ordered", name)
                continue
            for _ in range(8):
                ids = cp.passes(b["id"], days[0], days[-1])
                if set(days) <= set(ids):
                    break
            for one, two in zip(days, days[1:]):
                hyp3.submit_insar_isce_burst_job(ids[one], ids[two], name=name, looks="5x1", apply_water_mask=False)
            print("ordered", name, len(days) - 1, flush=True)
    print("credits left", hyp3.check_credits())


def find(path):
    out = os.path.join(HERE, "out", "old_mines_finds.json")
    if os.path.exists(out):
        sys.exit("already run: " + out)
    book, short = {}, []
    for g in regions(path):
        for b in g["bursts"]:
            n = len(products(os.path.join(cp.DATA, label(g["name"], b["id"]))))
            if n < min(len(b["dates"]) - 1, max(len(b["dates"]) - 3, 12)):       # up to two failed pairs a track are let go
                short.append((g["name"], b["id"], n))
    if short:
        sys.exit(f"not run, pairs missing: {short}")
    for g in regions(path):
        m = scene([os.path.join(cp.DATA, label(g["name"], b["id"])) for b in g["bursts"]])
        m["score"] = np.where(inside(m, g["overlap_wgs84"]), m["score"], np.nan)
        good, dropped = finds(m)
        book[g["name"]] = {"crs": m["crs"], "box": m["box"], "pairs": m["pairs"], "listed": good, "dropped": dropped}
        np.savez_compressed(os.path.join(cp.DATA, f"old-mines-{g['name']}-usable.npz"), usable=np.isfinite(m["score"]))
        print(g["name"], m["pairs"], len(good), "listed", json.dumps(good), "dropped", len(dropped), flush=True)
    json.dump(book, open(out, "w"), indent=1)


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "bare":
        sys.exit(strip(*sys.argv[2:4]))
    if what == "fetch":
        cp.collect([(label(g["name"], b["id"]), len(b["dates"]) - 1) for g in regions(sys.argv[2]) for b in g["bursts"]])
    elif what in ("known", "plant"):
        {"known": known, "plant": plant}[what]()
    else:
        {"submit": submit, "find": find}[what](sys.argv[2])
