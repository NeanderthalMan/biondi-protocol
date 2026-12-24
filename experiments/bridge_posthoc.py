"""Post hoc look at the bridge test: is there motion in the crisp deck edges?

    PYTHONPATH=. .venv/bin/python experiments/bridge_posthoc.py

Written after the preset score and after seeing the image, so nothing here is a test. In the
image most of each preset outline is a smeared band, probably echoes that bounce between the
deck and the moving water. The parapets are sharp lines, and one of each pair is outside
the outline. Here the same measurement runs on strips along the four parapets, 5 rows either
side of the ridge, against strips of the same shape on land.
"""
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import bridge as b
from biondi.capella import Scene

# (column, row) read off the image by eye; the ridge is then followed within 15 rows
EDGES = {"6 October, north-west": [(77000, 6679), (78600, 6429), (80500, 6131)],
         "6 October, south-east": [(77900, 6704), (79300, 6484), (81200, 6184)],
         "15 May, north-west": [(98300, 7621), (100225, 7494), (101700, 7403)],
         "15 May, south-east": [(99440, 7663), (101441, 7523), (103515, 7427)]}


def strip(scene, guess):
    """(first row, first column, mask) along the brightest line near `guess`, and its contrast in dB."""
    c, r = np.array(guess, float).T
    k = np.polyfit((c - c[0]) / 1000, r, 2)
    cols = np.arange(int(c[0]), int(c[-1]), 64)
    x = (cols - c[0]) / 1000
    top = int(r.min()) - 60
    p = np.abs(scene.chip(top, int(r.max()) + 60, cols[0], cols[-1] + 64)) ** 2
    p = p[:, :len(cols) * 64].reshape(len(p), len(cols), 64).mean(axis=2)
    for reach in (15, 6, 4):
        mid = np.round(np.polyval(k, x)).astype(int) - top
        win = np.stack([p[mid + d, np.arange(len(cols))] for d in range(-reach, reach + 1)])
        got = win.argmax(axis=0) - reach + mid + top
        keep = np.abs(got - np.median(got - np.polyval(k, x)) - np.polyval(k, x)) < reach
        k = np.polyfit(x[keep], got[keep], 2)
    line = np.polyval(k, (np.arange(cols[0], cols[-1]) - c[0]) / 1000)
    r0, r1 = int(line.min()) - 6, int(line.max()) + 7
    mask = np.abs(np.arange(r0, r1)[:, None] - line[None]) <= 5
    mid = np.round(np.polyval(k, x)).astype(int) - top
    j = np.arange(len(cols))
    return r0, int(cols[0]), mask, float(10 * np.log10(np.median(p[mid, j]) / np.median(np.concatenate([p[mid - 15, j], p[mid + 15, j]]))))


def main():
    scene = Scene(b.SCAN)
    edges = {k: strip(scene, g) for k, g in EDGES.items()}
    masks = [v[2] for v in edges.values()]
    land = b.places(scene, masks, True)[::2]
    out = {}
    with ProcessPoolExecutor(b.WORKERS) as ex:
        real = {k: ex.submit(b.measure, b.SCAN, *v[:3]) for k, v in edges.items()}
        null = {k: [ex.submit(b.measure, b.SCAN, r, c, v[2]) for r, c in land] for k, v in edges.items()}
        plant = {k: {a: [ex.submit(b.measure, b.SCAN, *v[:3], (a, s)) for s in range(10)] for a in b.LEVELS[:4]} for k, v in edges.items()}
        for k in edges:
            z0 = np.array([j.result()["z"] for j in null[k]])
            got = real[k].result()
            out[k] = dict(got, ridge_over_sides_db=edges[k][3], p=float((1 + (z0 >= got["z"]).sum()) / (1 + len(z0))), controls=len(z0), controls_95=float(np.percentile(z0, 95)),
                          planted_median_z={f"{a * 1e6:.0f}": float(np.median([j.result()["z"] for j in v])) for a, v in plant[k].items()})
            print(k, json.dumps(out[k]), flush=True)
    (b.OUT / "bridge_posthoc.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
