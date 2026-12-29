"""Ground velocity from NASA's OPERA displacement products (Sentinel-1), read from the public map tiles.

Source: OPERA L3 DISP-S1, NASA/JPL, shown by the ASF displacement portal. No login is needed. Velocities are along
the line of sight in mm per year, clipped at 30, in steps of 0.24; negative is away from the satellite. Tiles are
kept in data/opera. Web Mercator zoom 12, so a pixel is about 32 m at 32 degrees north.
"""
import os
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO

import numpy as np
from PIL import Image

from giza_heights import ROOT

URL = "https://d3g9emy65n853h.cloudfront.net/main/{}/vel/12/{}/{}.png"
SIZE = 256 * 2 ** 12


def pixel(lat, lon):
    """Fractional row and column in the world picture at zoom 12."""
    lat, lon = np.asarray(lat, float), np.asarray(lon, float)
    return (0.5 - np.arcsinh(np.tan(np.radians(lat))) / (2 * np.pi)) * SIZE, (lon + 180) / 360 * SIZE


def metres(lat):
    """Size of a pixel on the ground."""
    return 40075017 / SIZE * np.cos(np.radians(lat))


def fetch(way, x, y):
    path = ROOT / f"data/opera/{way}/{x}_{y}.png"
    if path.exists() and path.stat().st_size:         # an empty file means "no tile" and is asked for again
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    for i in range(6):
        try:
            b = urllib.request.urlopen(urllib.request.Request(URL.format(way, x, y), headers={"User-Agent": "ground-motion-research/1.0"}), timeout=30).read()
            break
        except urllib.error.HTTPError as e:
            if e.code == 404:                          # no tile here
                b = b""
                break
            time.sleep(2 + i)
        except OSError:
            time.sleep(2 + i)
    else:
        raise OSError(f"no answer for {way} {x} {y}")
    part = path.with_suffix(f".{os.getpid()}.part")
    part.write_bytes(b)
    part.replace(path)
    return path


def velocity(way, rows, cols):
    """Velocity over a block of whole tiles, rows and cols being ranges of tile numbers. NaN where there is none."""
    out = np.full((256 * len(rows), 256 * len(cols)), np.nan, "f4")
    jobs = [(i, j, x, y) for i, y in enumerate(rows) for j, x in enumerate(cols)]
    with ThreadPoolExecutor(12) as ex:
        for (i, j, _, _), p in zip(jobs, ex.map(lambda q: fetch(way, q[2], q[3]), jobs)):
            b = p.read_bytes()
            if b:
                a = np.asarray(Image.open(BytesIO(b)).convert("LA"), "f4")
                out[256 * i:256 * i + 256, 256 * j:256 * j + 256] = np.where(a[..., 1] > 0, a[..., 0] / 255 * 60 - 30, np.nan)
    return out
