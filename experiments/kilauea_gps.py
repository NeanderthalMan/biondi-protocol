"""Ground motion at Kilauea summit from GPS alone, for three pairs of Capella scans, August 2025.

    PYTHONPATH=. .venv/bin/python experiments/kilauea_gps.py

Episode 31 of the summit eruption ran from 00:04 to 12:52 UTC on 23 August 2025 (USGS). Two pairs
span it or its first eight hours; one ends before it. Positions are the Nevada Geodetic Laboratory's
daily and five-minute solutions (geodesy.unr.edu), kept in data/gps.

Scan times on quiet days: a straight line through the daily positions on that side of the
episode. The scan inside the episode: five-minute positions within 45 minutes, less the same
hours of the four days before. A source in an elastic half space (Mogi, or a horizontal
crack on top of it) is then fitted, and gives the motion everywhere in the frame.
"""
import gzip
import json
import pathlib
import re
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta

import numpy as np
from scipy.optimize import least_squares

from giza_heights import OUT, ROOT

GPS = ROOT / "data/gps"
START, END = datetime(2025, 8, 23, 0, 4), datetime(2025, 8, 23, 12, 52)
SCANS = {"0816": "CAPELLA_C13_SP_SLC_VV_20250816203133_20250816203212",
         "0819": "CAPELLA_C13_SP_SLC_VV_20250819192817_20250819192856",
         "0825": "CAPELLA_C13_SP_SLC_VV_20250825172146_20250825172224",
         "0820": "CAPELLA_C13_SP_SLC_VV_20250820092405_20250820092446",
         "0823": "CAPELLA_C13_SP_SLC_VV_20250823082049_20250823082131"}
PAIRS = {"quiet": ("0816", "0819"), "episode": ("0819", "0825"), "during": ("0820", "0823")}
LAT0, LON0 = 19.409, -155.282


def download():
    """Station list, daily positions within about 20 km, and 2025's five-minute positions near the summit."""
    GPS.mkdir(parents=True, exist_ok=True)
    site = "https://geodesy.unr.edu/"
    get = lambda path: urllib.request.urlopen(site + path, timeout=200).read()
    rows = [l.split() for l in get("NGLStationPages/llh.out").decode().splitlines()]
    rows = [(r[0], r[1], float(r[2]) + 360 * (float(r[2]) < -180), r[3]) for r in rows]
    rows = [r for r in rows if 19.25 < float(r[1]) < 19.55 and -155.5 < r[2] < -155.05]

    def one(name):
        (GPS / f"{name}.tenv3").write_bytes(get(f"gps_timeseries/IGS20/tenv3/IGS20/{name}.tenv3"))
        if name in "BYRL CRIM OUTL UWEV CNPK AHUP KOSM DVLT PUHI PUHR".split():
            path = GPS / f"{name}.2025.kenv.zip"
            path.write_bytes(get(f"gps_timeseries/IGS20/kenv/{name}/{path.name}"))
            zipfile.ZipFile(path).extractall(GPS / f"k5_{name}")

    with ThreadPoolExecutor(10) as ex:
        list(ex.map(one, [r[0] for r in rows]))
    (GPS / "wide.txt").write_text("".join(f"{r[0]} {r[1]} {r[2]} {r[3]}\n" for r in rows))


def when(day):
    return datetime.strptime(re.search(r"_(\d{14})_", SCANS[day])[1], "%Y%m%d%H%M%S")


def local(lat, lon):
    """East, north in km from the frame centre."""
    return (np.asarray(lon) - LON0) * 111.32 * np.cos(np.radians(LAT0)), (np.asarray(lat) - LAT0) * 110.7


def daily(name):
    """Days from the episode start (at noon) and positions, mm, 10 to 31 August."""
    t, x = [], []
    for line in open(GPS / f"{name}.tenv3"):
        f = line.split()
        if f[1].startswith("25AUG") and int(f[1][5:]) >= 10:
            t.append((datetime(2025, 8, int(f[1][5:]), 12) - START).total_seconds() / 86400)
            x.append([float(f[7]) + float(f[8]), float(f[9]) + float(f[10]), float(f[11]) + float(f[12])])
    return np.array(t), 1e3 * np.array(x)


def line_at(t, x, lo, hi, at):
    """Value at `at` of a line through the days in [lo, hi], and its standard error, mm."""
    k = (t > lo) & (t < hi)
    A = np.stack([np.ones(k.sum()), t[k] - at], axis=1)
    q, *_ = np.linalg.lstsq(A, x[k], rcond=None)
    s2 = ((x[k] - A @ q) ** 2).sum(axis=0) / max(1, k.sum() - 2)
    return q[0], np.sqrt(s2 * np.linalg.inv(A.T @ A)[0, 0])


def fine(name, at, half=45):
    """Median five-minute position within `half` minutes of a time, mm, or None."""
    x = []
    for d in {(at - timedelta(minutes=half)).date(), (at + timedelta(minutes=half)).date()}:
        p = GPS / f"k5_{name}" / f"{name}.2025.{d.timetuple().tm_yday:03d}.kenv.gz"
        if p.exists():
            for line in gzip.open(p, "rt"):
                f = line.split()
                if f[0] == name:
                    t = datetime(2000, 1, 1, 12) + timedelta(seconds=float(f[1]) - 18)
                    if abs((t - at).total_seconds()) <= half * 60:
                        x.append([float(v) for v in f[8:11]])
    return 1e3 * np.median(x, axis=0) if len(x) > 6 else None


def moved(name, pair):
    """East, north, up motion between two scans, mm, and standard errors."""
    t, x = daily(name)
    a, b = (when(d) for d in PAIRS[pair])
    ta, tb = ((v - START).total_seconds() / 86400 for v in (a, b))
    if pair == "quiet":
        k = (t < -0.6)
        A = np.stack([np.ones(k.sum()), t[k]], axis=1)
        q, *_ = np.linalg.lstsq(A, x[k], rcond=None)
        s = np.sqrt(((x[k] - A @ q) ** 2).sum(axis=0) / (k.sum() - 2) * np.linalg.inv(A.T @ A)[1, 1])
        return q[1] * (tb - ta), s * (tb - ta)
    u, su = line_at(t, x, -20, -0.6, ta)
    if pair == "episode":
        v, sv = line_at(t, x, 0.8, 20, tb)
        return v - u, np.hypot(su, sv)
    now, before = fine(name, b), [(d, fine(name, b - timedelta(days=d, minutes=-3.93 * d))) for d in (1, 2, 3, 4)]
    before = [(d, v) for d, v in before if v is not None]
    if now is None or len(before) < 3:
        return None
    # bring each earlier day to the first scan with the quiet rate
    k = (t < -0.6)
    rate = np.polyfit(t[k], x[k], 1)[0]
    ref = np.array([v + rate * (ta - (tb - d)) for d, v in before])
    return now - ref.mean(axis=0), np.sqrt(ref.var(axis=0, ddof=1) * (1 + 1 / len(ref)))


def mogi(p, e, n, nu=0.25):
    """East, north, up (mm) at e, n (km) from a source at p = east, north, depth (km), volume (1e6 m3)."""
    dx, dy = e - p[0], n - p[1]
    k = 1e3 * (1 - nu) / np.pi * p[3] / (dx ** 2 + dy ** 2 + p[2] ** 2) ** 1.5
    return np.stack([k * dx, k * dy, k * p[2] + 0 * dx], axis=-1)


def field(p, e, n):
    """Displacement (mm) of one or two sources plus a uniform shift."""
    p = np.asarray(p)
    return sum(mogi(p[i:i + 4], e, n) for i in range(0, len(p) - 3, 4)) + p[-3:]


def fit(e, n, d, s, sources=1):
    best = None
    starts = [(0, 0, 1.0), (1, 0, 1.5), (-0.5, -1, 2), (0.5, -1.5, 3)]
    for i, c in enumerate(starts):
        p = list(c) + [-0.5]
        lo, hi = [-4, -5, 0.4, -50], [4, 4, 6, 50]
        if sources == 2:
            p, lo, hi = p + [0.5, -2, 3, -1], lo + [-4, -5, 0.4, -50], hi + [4, 4, 6, 50]
        r = least_squares(lambda q: ((field(q, e, n) - d) / s).ravel(), p + [0, 0, 0], bounds=(lo + [-20] * 3, hi + [20] * 3), x_scale=np.r_[np.ones(len(p)), [5] * 3], loss="soft_l1")
        best = r if best is None or r.cost < best.cost else best
    return best


def main():
    if not (GPS / "wide.txt").exists():
        download()
    near = [l.split() for l in open(GPS / "wide.txt")]
    out = {}
    for pair in PAIRS:
        rows = []                                 # `during` comes last and borrows the episode's source
        for name, lat, lon, _ in near:
            e, n = local(float(lat), float(lon))
            if np.hypot(e, n) > 15 or len(daily(name)[0]) < 18:
                continue
            m = moved(name, pair)
            if m is not None:
                rows.append((name, e, n, *m))
        e, n = (np.array([r[i] for r in rows]) for i in (1, 2))
        d, s = np.array([r[3] for r in rows]), np.maximum([r[4] for r in rows], [1.0, 1.0, 3.0])
        out[pair] = dict(scans=[SCANS[k] for k in PAIRS[pair]],
                         stations={r[0]: dict(east_km=round(r[1], 3), north_km=round(r[2], 3), mm=np.round(r[3], 1).tolist(), se=np.round(r[4], 1).tolist()) for r in rows})
        if pair == "during":
            # five-minute heights are too noisy: horizontals only, source position from the whole episode
            src = np.array(out["episode"]["sources_1"]["p"])
            g = field(np.r_[src[:4], 0, 0, 0], e, n)[:, :2].ravel()
            shift = np.tile(np.eye(2), (len(e), 1))
            w = 1 / s[:, :2].ravel()
            r = least_squares(lambda q: w * (g * q[0] + shift @ q[1:] - d[:, :2].ravel()), [1, 0, 0], loss="soft_l1")
            se = np.sqrt(np.linalg.inv(r.jac.T @ r.jac)[0, 0])
            out[pair]["share_of_episode"] = [round(float(r.x[0]), 3), round(float(se), 3)]
            print(pair, "share of the episode's motion", out[pair]["share_of_episode"])
            continue
        for k in (1, 2):
            r = fit(e, n, d, s, k)
            z = (field(r.x, e, n) - d) / s
            left_out = []
            for i in range(len(e)):
                if np.hypot(e[i], n[i]) < 5:
                    j = np.arange(len(e)) != i
                    q = fit(e[j], n[j], d[j], s[j], k).x
                    left_out.append((rows[i][0], np.round(field(q, e[i], n[i]) - d[i], 1).tolist()))
            out[pair][f"sources_{k}"] = dict(p=np.round(r.x, 4).tolist(), chi2_per_dof=round(float((z ** 2).sum() / (z.size - r.x.size)), 2), left_out_error_mm=dict(left_out))
            print(pair, k, out[pair][f"sources_{k}"])
        for r in rows:
            if np.hypot(r[1], r[2]) < 6:
                print("  ", r[0], round(r[1], 2), round(r[2], 2), np.round(r[3], 1), np.round(r[4], 1))
    (OUT / "kilauea_gps.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
