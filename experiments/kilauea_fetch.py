"""Fetch ten evenly spaced azimuth strips of each Kilauea scan into data/strips (about 1.4 GB a scan).

    PYTHONPATH=. .venv/bin/python experiments/kilauea_fetch.py 0816 0819 ...
"""
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import tifffile

from height_tilt import BUCKET, ROOT, Remote, ranged
from kilauea_gps import SCANS

FIRST, TILES = range(8, 216, 23), 6                  # tiles of 512 lines; about 130 m each, 490 m apart


def patient(call, *args):
    for i in range(6):
        try:
            return call(*args)
        except OSError:
            time.sleep(2 ** i)
    return call(*args)


def fetch(day):
    item = SCANS[day]
    folder = ROOT / "data/strips" / item
    folder.mkdir(parents=True, exist_ok=True)
    d = item.split("_")[5]
    base = f"{BUCKET}{d[:4]}/{int(d[4:6])}/{int(d[6:8])}/{item}/{item}"
    (folder / f"{item}_extended.json").write_bytes(patient(lambda: urllib.request.urlopen(base + "_extended.json", timeout=60).read()))
    page = patient(lambda: tifffile.TiffFile(Remote(base + ".tif")).pages[0])
    size, wide, across = page.tilelength, page.tilewidth, -(-page.shape[1] // page.tilewidth)

    def tile(a):
        j, i = a
        k = j * across + i
        x = np.asarray(page.decode(patient(ranged, base + ".tif", page.dataoffsets[k], page.databytecounts[k]), k)[0]).reshape(-1, wide)
        return np.stack([x.real, x.imag], axis=-1).astype(np.int16)

    with ThreadPoolExecutor(20) as ex:
        for f in FIRST:
            path = folder / f"part_{f:03d}.npy"
            if not path.exists():
                got = list(ex.map(tile, [(j, i) for j in range(f, f + TILES) for i in range(across)]))
                rows = [np.concatenate(got[j * across:(j + 1) * across], axis=1) for j in range(TILES)]
                part = path.with_suffix(".tmp.npy")
                np.save(part, np.concatenate(rows)[:, :page.shape[1]])
                part.rename(path)
            print(day, path.name, flush=True)


if __name__ == "__main__":
    for day in sys.argv[1:]:
        fetch(day)
