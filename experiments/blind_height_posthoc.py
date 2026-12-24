"""Follow-ups to blind_height.py chosen after seeing its result. None of this changes the outcome.

    PYTHONPATH=. .venv/bin/python experiments/blind_height_posthoc.py

A  why so few cells: peak heights and image brightness, and the response at lower thresholds
B  how firm the pass is: where the cells are, and the margin over the best guess when whole
   800 m strips are resampled
"""
import json
import sys

import numpy as np
from blind_height import OFFSETS, OUT, folder, gn, gt

from biondi import scan
from biondi.capella import Scene


def cells(key):
    s, m = Scene(folder(key)), np.load(OUT / f"blind_height_{key}_maps.npz")
    gt.Z = gn.Z = s.h0 + OFFSETS
    rows, cols = gt.grid(s)
    r, c = np.meshgrid((rows - s.ref[0]) * s.dr / 1000, (cols - s.ref[1]) * s.da / 1000, indexing="ij")
    return s, m, r, c


def main():
    out = {}
    for key in "AB":
        s, m, r, c = cells(key)
        dem, got, peak = m["dem"].astype(float), m["real_height"].astype(float), m["real_peak"]
        chip = s.chip(5000, 5400, 50000, 58192)
        band = scan.band_edges(chip)
        p = np.fft.fftshift((np.abs(np.fft.fft(chip, axis=1)) ** 2).mean(axis=0))
        out_of_band = float(np.median(np.r_[p[:200], p[-200:]]) / np.median(p[band[0]:band[1]]))
        q = dict(peak_percentiles_50_90_99=np.percentile(peak, [50, 90, 99]).round(3).tolist(),
                 shuffled_peak_percentiles=np.percentile(m["shuffled_peak"], [50, 90, 99]).round(3).tolist(),
                 band_fraction=[round(v / 8192 - 0.5, 3) for v in band], out_of_band_power=round(out_of_band, 3), thresholds={})
        for cut in (0.10, 0.12, 0.15, 0.22):
            gn.PEAK = cut
            n = int((np.isfinite(dem) & (peak > cut) & (got > gt.Z[1]) & (got < gt.Z[-2])).sum())
            if n < 40:
                q["thresholds"][cut] = dict(cells=n)
                continue
            true = gn.response(got, peak, dem, s)
            least = int(np.ceil(1000 / (gt.COL_STEP * s.da)))
            null = np.array([gn.response(got, peak, np.roll(dem, k, axis=1), s)[0] for k in range(least, dem.shape[1] - least + 1)])
            q["thresholds"][cut] = dict(cells=n, metres_per_metre=round(true[0], 3), spearman=round(true[1], 3),
                                        p=round((1 + int((null >= true[0]).sum())) / (1 + len(null)), 4))
        gn.PEAK = gt.PEAK
        out[key] = q
    # B: margin over the quadratic-surface guess, resampling strips
    s, m, r, c = cells("B")
    dem, got, peak = m["dem"].astype(float), m["real_height"].astype(float), m["real_peak"]
    ok = np.isfinite(dem) & (peak > gt.PEAK) & (got > gt.Z[1]) & (got < gt.Z[-2])
    y, h, r, c = got[ok] - s.h0, dem[ok] - s.h0, r[ok], c[ok]
    strip = np.floor(c / 0.8).astype(int)
    plane = np.stack([np.ones(y.size), r], axis=1)
    full = np.stack([np.ones(y.size), r, c, r * c, r ** 2, c ** 2], axis=1)
    a, b = np.empty(y.size), np.empty(y.size)
    for train in (strip % 2 == 0, strip % 2 != 0):
        a[~train] = np.abs(y - h - plane @ gt.fit((y - h)[train], plane[train]))[~train]
        b[~train] = np.abs(h - full @ gt.fit(h[train], full[train]))[~train]
    ids, rng = np.unique(strip), np.random.default_rng(0)
    draw = lambda: np.concatenate([np.flatnonzero(strip == i) for i in rng.choice(ids, ids.size)])
    margin = np.array([np.median(b[i]) - np.median(a[i]) for i in (draw() for _ in range(4000))])
    out["B"].update(strips=ids.size, cells_per_strip={int(i): int((strip == i).sum()) for i in ids},
                    margin_m=float(np.median(b) - np.median(a)), margin_95=np.percentile(margin, [2.5, 97.5]).round(1).tolist(),
                    share_of_resamples_where_scan_loses=round(float((margin <= 0).mean()), 3),
                    range_km=[round(float(v), 2) for v in (r.min(), np.median(r), r.max())])
    print(json.dumps(out, indent=1))
    (OUT / "blind_height_posthoc.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
