"""Seyfzadeh's published settings (biondi/seyfzadeh.py) on Giza, desert, noise and Hoover Dam.

    .venv/bin/python experiments/seyfzadeh.py

Giza: four range lines (he uses range lines only) down Khufu's lit face, four over
open desert, four in white noise with the image's Doppler band, and the Khufu lines
with the look order shuffled. The February image is cut to 0.7 s, the length he had;
the March image is used at its full 5 s.

Hoover: the 24 lines fixed earlier in hoover_lines.json. The score was fixed here
before the run: M = highest adjusted R^2 over depth (0 if no window passes the
ellipse test), D = mean M over void points - mean M over clear points per line,
tested by the same sign flips as before.
"""
import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from hoover import PLAN, sign_flip_p
from realdata import band_limited_noise, load

from biondi import seyfzadeh as sz
from biondi.subaperture import occupied_band

ROOT = pathlib.Path(__file__).parent.parent
OUT = pathlib.Path(__file__).parent / "out"
rng_line = lambda r0, step, c: [(r0 + step * i, c) for i in range(64)]
SITES = {
    "giza_0.7s": dict(data="umbra-giza-2023-02-08", spacing=(0.3846, 0.7993), r=591893, v=7689, t=1.182, use=0.7,
                      khufu=[rng_line(3125, 7, c) for c in (2325, 2345, 2365, 2385)],
                      desert=[rng_line(1700, 7, c) for c in (1200, 1260, 1320, 1380)]),
    "giza_5s": dict(data="umbra-giza-2023-03-08", spacing=(0.2314, 0.2092), r=634971, v=7676, t=5.041, use=5.041,
                    khufu=[rng_line(5400, 12, c) for c in (12000, 12075, 12150, 12225)],
                    desert=[rng_line(2700, 12, c) for c in (4300, 4500, 4700, 4900)]),
    "hoover": dict(data="umbra-hoover-2023-06-14", spacing=(0.3904, 0.4183), r=603255, v=7674, t=2.431, use=2.431),
}


def analyse(site, line, kind):
    s = SITES[site]
    slc = load(ROOT / "data" / s["data"])
    if kind == "noise":
        slc = band_limited_noise(slc, (900, 4096), seed=line)
        line = rng_line(80, 11, 2048)
    cols = [c for _, c in line]
    c0, c1 = max(0, min(cols) - 1090), min(slc.shape[1], max(cols) + 1090)
    lo, hi = occupied_band(np.asarray(slc[min(r for r, _ in line):max(r for r, _ in line) + 1, c0:c1]))
    slc, line = slc[:, c0:c1], [(r, c - c0) for r, c in line]
    mid, half = (lo + hi) / 2, (hi - lo) / 2 * s["use"] / s["t"]
    q, centres = sz.trajectories(slc, line, s["spacing"], band=(int(mid - half), int(mid + half)), cpad=4096)
    if kind == "shuffled":
        q = q[:, np.random.default_rng(3).permutation(sz.K)]
    k_z = sz.kz(centres, s["v"] * s["use"], s["r"])
    alias = np.pi / (np.ptp(k_z) / (sz.K - 1))
    z = np.linspace(1, min(alias, 200), 100)
    sel, share = sz.depth_scores(q, k_z, z)
    raw, _ = sz.depth_scores(q, k_z, z, select=False)
    d = q - q.mean(axis=1, keepdims=True)
    lag1 = float((d[:, 1:] * d[:, :-1]).sum() / (d ** 2).sum())
    return dict(M=np.nan_to_num(np.nanmax(np.where(np.isnan(sel), -1, sel), axis=1).clip(0)),
                raw=raw.max(axis=1), share=share, rms_mm=float(1000 * np.sqrt((d ** 2).sum(-1).mean())),
                lag1=lag1, alias=float(alias))


def main():
    jobs = {}
    with ProcessPoolExecutor(6) as ex:
        for site in ("giza_0.7s", "giza_5s"):
            for i in range(4):
                for kind in ("khufu", "desert", "noise", "shuffled"):
                    line = i + 20 if kind == "noise" else SITES[site]["khufu" if kind == "shuffled" else kind][i]
                    jobs[site, kind, i] = ex.submit(analyse, site, line, kind)
        for name, pts in PLAN.items():
            jobs["hoover", name, 0] = ex.submit(analyse, "hoover", [(p["row"], p["col"]) for p in pts], "scene")
        res = {k: f.result() for k, f in jobs.items()}

    out = {}
    for site in ("giza_0.7s", "giza_5s"):
        for kind in ("khufu", "desert", "noise", "shuffled"):
            r = [res[site, kind, i] for i in range(4)]
            M, raw = np.concatenate([x["M"] for x in r]), np.concatenate([x["raw"] for x in r])
            out[f"{site}/{kind}"] = dict(
                pixels_passing=float((M > 0).mean()), windows_passing=float(np.mean([x["share"].mean() for x in r])),
                M_median=float(np.median(M)), M_max=float(M.max()), M_median_per_line=[float(np.median(x["M"])) for x in r],
                raw_median=float(np.median(raw)), rms_mm=float(np.mean([x["rms_mm"] for x in r])),
                lag1=float(np.mean([x["lag1"] for x in r])), alias_m=r[0]["alias"])
            print(site, kind, {k: np.round(v, 3).tolist() for k, v in out[f"{site}/{kind}"].items()}, flush=True)
    D = {}
    for name, pts in PLAN.items():
        cls, M = np.array([p["cls"] for p in pts]), res["hoover", name, 0]["M"]
        D[name] = float(M[cls == "void"].mean() - M[cls == "clear"].mean())
    cross = [n for n in PLAN if not n.endswith("_control")]
    a, b = np.array([D[n] for n in cross]), np.array([D[n + "_control"] for n in cross])
    out["hoover"] = dict(crossing_mean=float(a.mean()), crossing_p=sign_flip_p(a), crossing_positive=int((a > 0).sum()),
                         control_mean=float(b.mean()), control_p=sign_flip_p(b), control_positive=int((b > 0).sum()),
                         paired_p=sign_flip_p(a - b), D=D,
                         M_median=float(np.median(np.concatenate([res["hoover", n, 0]["M"] for n in PLAN]))))
    print("hoover", {k: v for k, v in out["hoover"].items() if k != "D"})
    (OUT / "seyfzadeh_results.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
