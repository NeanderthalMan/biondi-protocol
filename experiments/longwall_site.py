"""The Narrabri coherence test at another mine. Same statistic and same scoring code; only the site file changes.

    PYTHONPATH=.:experiments python experiments/longwall_site.py ulan check    # burst and geometry, no radar values
    PYTHONPATH=.:experiments python experiments/longwall_site.py ulan submit   # order the 28 pairs
    PYTHONPATH=.:experiments python experiments/longwall_site.py ulan fetch    # keep the coherence maps only
    PYTHONPATH=.:experiments python experiments/longwall_site.py ulan score    # the one scoring run

The site file is experiments/longwall/<site>.json. Needs an Earthdata login in ~/.netrc.
"""

import json
import os
import sys
import tempfile
import zipfile
from concurrent.futures import ThreadPoolExecutor

import longwall_narrabri as run
from biondi import longwall


def use(site):
    """Point the Narrabri script at another site. Its load() and score() are used unchanged."""
    run.CFG = json.load(open(os.path.join(run.HERE, "longwall", site + ".json")))
    run.DATA = os.path.join(run.HERE, "..", "data", "longwall", site)
    run.OUT = os.path.join(run.HERE, "out", f"longwall_{site}.json")
    return run.CFG


def granules(cfg):
    import asf_search as asf
    dates = cfg["base_dates"] + cfg["mine_dates"]
    res = asf.search(dataset=asf.DATASET.SLC_BURST, fullBurstID=cfg["burst"], polarization=cfg["polarization"],
                     start=min(dates), end=max(dates) + "T23:59:59Z")
    by = {p.properties["startTime"][:10]: p for p in res}
    missing = [d for d in dates if d not in by]
    if missing:
        sys.exit("no burst for " + ", ".join(missing))
    return by


def places(cfg):
    c = cfg["controls"]
    centre = longwall.rect_centre(cfg["target"]["origin"], cfg["azimuth_deg"], cfg["along_m"])
    return centre, longwall.control_centres(centre, c["step_m"], c["radius_m"], c["exclude_box"])


def check(cfg):
    from pyproj import Transformer
    from shapely.geometry import Point, shape
    by = granules(cfg)
    outline = shape(by[cfg["mine_dates"][0]].geometry)
    lonlat = Transformer.from_crs(cfg["crs"], "EPSG:4326", always_xy=True).transform
    centre, controls = places(cfg)
    inside = [outline.contains(Point(lonlat(*p))) for p in controls]
    print("dates found", len(cfg["base_dates"] + cfg["mine_dates"]), "target in burst", outline.contains(Point(lonlat(*centre))),
          "control places", len(controls), "in burst", sum(inside))


def submit(cfg):
    import hyp3_sdk
    hyp3 = hyp3_sdk.HyP3()
    if len(hyp3.find_jobs(name=cfg["name"])):
        sys.exit("already ordered: " + cfg["name"])
    by = granules(cfg)
    for a, b in run.pairs(cfg["base_dates"]) + run.pairs(cfg["mine_dates"]):
        hyp3.submit_insar_isce_burst_job(by[a].properties["fileID"], by[b].properties["fileID"], name=cfg["name"],
                                         looks=cfg["job"]["looks"], apply_water_mask=False)
        print("ordered", a, b)


def fetch(cfg):
    import hyp3_sdk
    os.makedirs(run.DATA, exist_ok=True)

    def one(job):
        name = job.files[0]["filename"][:-4]
        if os.path.exists(os.path.join(run.DATA, name)):
            return name
        with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(run.DATA))) as t:
            with zipfile.ZipFile(job.download_files(t)[0]) as z:
                z.extractall(run.DATA, [m for m in z.namelist() if m.endswith(("_corr.tif", ".txt"))])
        return name

    jobs = hyp3_sdk.HyP3().find_jobs(name=cfg["name"])
    print(jobs)
    with ThreadPoolExecutor(4) as pool:
        for name in pool.map(one, [j for j in jobs if j.succeeded()]):
            print(name, flush=True)


if __name__ == "__main__":
    cfg = use(sys.argv[1])
    what = sys.argv[2]
    run.score() if what == "score" else {"check": check, "submit": submit, "fetch": fetch}[what](cfg)
