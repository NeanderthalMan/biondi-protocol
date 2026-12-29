"""Narrabri longwall 204: the preset coherence test. Plan in docs/longwall-test.md.

    python experiments/longwall_narrabri.py submit   # order the 28 pairs from ASF HyP3
    python experiments/longwall_narrabri.py fetch    # download the finished products
    python experiments/longwall_narrabri.py score    # the one scoring run

Needs an Earthdata login in ~/.netrc. Products go to data/longwall/narrabri.
"""

import glob
import json
import os
import sys
import zipfile

import numpy as np

from biondi import longwall

HERE = os.path.dirname(os.path.abspath(__file__))
CFG = json.load(open(os.path.join(HERE, "longwall", "narrabri.json")))
DATA = os.path.join(HERE, "..", "data", "longwall", "narrabri")
OUT = os.path.join(HERE, "out", "longwall_narrabri.json")
JOB_NAME = "narrabri-lw204"


def pairs(dates):
    return list(zip(dates[:-1], dates[1:]))


def granules():
    import asf_search as asf
    res = asf.search(dataset=asf.DATASET.SLC_BURST, fullBurstID=CFG["burst"],
                     polarization=CFG["polarization"], start="2024-06-01", end="2025-12-31")
    by = {p.properties["startTime"][:10]: p.properties["fileID"] for p in res}
    missing = [d for d in CFG["base_dates"] + CFG["mine_dates"] if d not in by]
    if missing:
        sys.exit("no burst for " + ", ".join(missing))
    return by


def submit():
    import hyp3_sdk
    hyp3 = hyp3_sdk.HyP3()
    by = granules()
    for a, b in pairs(CFG["base_dates"]) + pairs(CFG["mine_dates"]):
        hyp3.submit_insar_isce_burst_job(by[a], by[b], name=JOB_NAME,
                                         looks=CFG["job"]["looks"], apply_water_mask=False)
        print("ordered", a, b)


def fetch():
    import hyp3_sdk
    hyp3 = hyp3_sdk.HyP3()
    jobs = hyp3.find_jobs(name=JOB_NAME)
    print(jobs)
    os.makedirs(DATA, exist_ok=True)
    for f in jobs.filter_jobs(succeeded=True, running=False, failed=False).download_files(DATA):
        with zipfile.ZipFile(f) as z:
            z.extractall(DATA)


def coherence(first, second):
    tag = first.replace("-", "") + "_" + second.replace("-", "")
    hits = [p for p in glob.glob(os.path.join(DATA, "*", "*_corr.tif")) if tag in os.path.basename(p)]
    if len(hits) != 1:
        sys.exit(f"expected one coherence file for {tag}, found {len(hits)}")
    return hits[0]


def load(dates, ref=None):
    import rasterio
    from rasterio.warp import Resampling, reproject
    stack = []
    for a, b in pairs(dates):
        with rasterio.open(coherence(a, b)) as src:
            if ref is None:
                assert src.crs.to_string() == CFG["crs"], src.crs
                ref = (src.transform, src.width, src.height, src.crs)
            arr = np.full((ref[2], ref[1]), np.nan, "float32")
            reproject(src.read(1).astype("float32"), arr, src_transform=src.transform,
                      src_crs=src.crs, src_nodata=0, dst_transform=ref[0], dst_crs=ref[3],
                      dst_nodata=np.nan, resampling=Resampling.nearest)
            stack.append(arr)
    return np.array(stack), ref


def score():
    if os.path.exists(OUT):
        sys.exit("already scored: " + OUT)
    base, ref = load(CFG["base_dates"])
    mine, _ = load(CFG["mine_dates"], ref)
    t = ref[0]
    cols, rows = np.meshgrid(np.arange(ref[1]) + 0.5, np.arange(ref[2]) + 0.5)
    east = t.c + t.a * cols
    north = t.f + t.e * rows
    az, along, hw = CFG["azimuth_deg"], CFG["along_m"], CFG["half_width_m"]
    c = CFG["controls"]

    def stats(origin):
        m = longwall.rect_mask(east, north, origin, az, along, hw)
        return longwall.area_stats(base, mine, m, c["min_valid"])

    controls = []
    centre = longwall.rect_centre(CFG["target"]["origin"], az, along)
    for cc in longwall.control_centres(centre, c["step_m"], c["radius_m"], c["exclude_box"]):
        s = stats(longwall.origin_for_centre(cc, az, along))
        if s:
            controls.append(s)
    out = {"controls_usable": len(controls)}
    for key in ("target", "placebo"):
        s = stats(CFG[key]["origin"])
        out[key] = (longwall.score(s, controls, c["match"], c["min_controls"], CFG["alpha"])
                    if s else {"result": "no result", "reason": "too few valid pixels"})
    t_res, p_res = out["target"]["result"], out["placebo"]["result"]
    if t_res == "no result":
        out["outcome"] = "no result"
    elif t_res == "pass" and p_res != "pass":
        out["outcome"] = "pass"
    else:
        out["outcome"] = "fail"
    json.dump(out, open(OUT, "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    {"submit": submit, "fetch": fetch, "score": score}[sys.argv[1]]()
