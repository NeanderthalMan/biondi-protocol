"""Order and fetch 12-day radar pairs before dated ground collapses. docs/collapse-warning.md

    PYTHONPATH=.:experiments python experiments/collapse_pairs.py plan      # choose passes, no radar
    PYTHONPATH=.:experiments python experiments/collapse_pairs.py submit
    PYTHONPATH=.:experiments python experiments/collapse_pairs.py fetch     # keeps wrapped phase, coherence and look angles

data/collapses/open.json is the open half of the event list; the other half stays sealed.
"""
import json
import os
import sys
import tempfile
import zipfile
from concurrent.futures import ThreadPoolExecutor
from datetime import date, timedelta

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data", "collapses")
PLAN = os.path.join(HERE, "collapse_plan.json")
SITES = {"O03": ["101_214998_IW2", "108_230695_IW2"], "O08": ["005_008701_IW1", "143_305969_IW2"],
         "O09": ["051_108171_IW2", "102_217238_IW1"], "O10": ["156_334172_IW3"], "O17": ["092_195690_IW2"],
         "O01": ["041_086886_IW2"], "O04": ["125_267096_IW3", "001_000318_IW2"]}
BEFORE, LONGEST = 18, 24         # pairs before the collapse, and the longest pair in days
KEEP = ("_wrapped_phase.tif", "_corr.tif", "_lv_theta.tif", "_lv_phi.tif", ".txt")


def events():
    return {e["id"]: e for e in json.load(open(os.path.join(DATA, "open.json")))["events"]}


def chain(days, day, slack):
    """Passes about 12 days apart, back from the last one safely before the collapse, and the first one safely after."""
    days = sorted(date.fromisoformat(d) for d in days)
    early = [d for d in days if d < day - timedelta(slack)]
    late = [d for d in days if d > day + timedelta(slack)]
    out = early[-1:]
    while out and len(out) <= BEFORE:
        back = [d for d in early if 12 <= (out[-1] - d).days <= LONGEST]
        if not back:
            break
        out.append(back[-1])
    return [d.isoformat() for d in out[::-1]], [d.isoformat() for d in late[:1]]


def passes(burst, first, last):
    import asf_search as asf
    res = asf.search(dataset=asf.DATASET.SLC_BURST, fullBurstID=burst, polarization="VV", start=first, end=last + "T23:59:59Z")
    return {p.properties["startTime"][:10]: p.properties["fileID"] for p in res}


def plan():
    ev, out = events(), []
    for site, bursts in SITES.items():
        day, slack = date.fromisoformat(ev[site]["date"]), ev[site]["date_error_days"]
        for burst in bursts:
            by = passes(burst, (day - timedelta(500)).isoformat(), (day + timedelta(40)).isoformat())
            before, after = chain(by, day, slack)
            out.append({"site": site, "burst": burst, "before": before, "after": after})
            print(site, ev[site]["name"], burst, len(before) - 1, "pairs from", before[0], "to", before[-1], "then", after)
    json.dump(out, open(PLAN, "w"), indent=1)


def name(row):
    return f"collapse-{row['site']}-{row['burst']}"


def submit():
    import hyp3_sdk
    hyp3 = hyp3_sdk.HyP3()
    for row in json.load(open(PLAN)):
        if len(hyp3.find_jobs(name=name(row))):
            print("already ordered", name(row))
            continue
        days = row["before"] + row["after"]
        by = passes(row["burst"], days[0], days[-1])
        for a, b in zip(days, days[1:]):
            hyp3.submit_insar_isce_burst_job(by[a], by[b], name=name(row), looks="5x1", apply_water_mask=False)
        print("ordered", name(row), len(days) - 1)
    print("credits left", hyp3.check_credits())


def collect(wanted):
    """Download finished jobs, given as (job name, number expected); the folder has the job's name."""
    import socket

    import hyp3_sdk
    socket.setdefaulttimeout(120)
    hyp3 = hyp3_sdk.HyP3()

    def one(task):
        job, folder = task
        product = job.files[0]["filename"][:-4]
        if not os.path.exists(os.path.join(folder, product)):
            with tempfile.TemporaryDirectory(dir=DATA) as t:
                with zipfile.ZipFile(job.download_files(t)[0]) as z:
                    z.extractall(folder, [m for m in z.namelist() if m.endswith(KEEP)])

    tasks = []
    for label, n in wanted:
        folder = os.path.join(DATA, label)
        os.makedirs(folder, exist_ok=True)
        jobs = [j for j in hyp3.find_jobs(name=label) if j.succeeded()]
        print(label, len(jobs), "of", n, flush=True)
        tasks += [(j, folder) for j in jobs]
    with ThreadPoolExecutor(8) as pool:
        list(pool.map(one, tasks))


def fetch(path=PLAN, tag=""):
    collect([(name(r) + tag, len(r["before"] + r["after"]) - 1) for r in json.load(open(path))])


if __name__ == "__main__":
    if sys.argv[1:] == ["fetch", "year"]:
        fetch(os.path.join(HERE, "collapse_plan_year.json"), "-year")
    else:
        {"plan": plan, "submit": submit, "fetch": fetch}[sys.argv[1]]()
