"""Points of BGR's Ground Motion Service Germany (Sentinel-1 persistent scatterers), from its public map tiles.

Source: BodenBewegungsdienst Deutschland, (c) BGR, contains modified Copernicus Sentinel data.
Velocities are the service's mean_velocity, mm per year. Tiles are kept in data/bbd.
"""
import gzip
import math
import struct
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from giza_heights import ROOT

URL = "https://bodenbewegungsdienst.bgr.de/srv111/rest/services/Hosted/velocity_vec_tiles_{}0625/VectorTileServer/tile/{}/{}/{}.pbf"
Z = 12


def varint(b, i):
    v = s = 0
    while True:
        c = b[i]
        i += 1
        v |= (c & 127) << s
        if c < 128:
            return v, i
        s += 7


def fields(b):
    i = 0
    while i < len(b):
        k, i = varint(b, i)
        if k & 7 == 2:
            n, i = varint(b, i)
            yield k >> 3, b[i:i + n]
            i += n
        elif k & 7 == 0:
            v, i = varint(b, i)
            yield k >> 3, v
        else:                                          # fixed 64 or 32 bit
            n = 8 if k & 7 == 1 else 4
            yield k >> 3, b[i:i + n]
            i += n


def value(b):
    """A tag value: strings, or the integer kinds the symbol numbers use."""
    for f, v in fields(b):
        if f == 1:
            return v.decode()
        if f in (4, 5, 7):
            return v
        if f in (2, 3):
            return struct.unpack("<f" if f == 2 else "<d", v)[0]
        if f == 6:
            return (v >> 1) ^ -(v & 1)
        return v
    return None


def decode(b):
    """All points of a tile: fractional x, y in the tile and the tags of each."""
    out = []
    for f, layer in fields(b):
        if f != 3:
            continue
        keys, values, feats, extent = [], [], [], 4096
        for g, v in fields(layer):
            if g == 3:
                keys.append(v.decode())
            elif g == 4:
                values.append(value(v))
            elif g == 5:
                extent = v
            elif g == 2:
                feats.append(v)
        for ft in feats:
            tags, geo = {}, []
            for g, v in fields(ft):
                if g in (2, 4):
                    i, n = 0, []
                    while i < len(v):
                        q, i = varint(v, i)
                        n.append(q)
                    if g == 2:
                        tags = {keys[n[j]]: values[n[j + 1]] for j in range(0, len(n) - 1, 2)}
                    else:
                        geo = n
            x = y = 0
            for j in range(1, len(geo) - 1, 2):        # one MoveTo, any number of points
                x += (geo[j] >> 1) ^ -(geo[j] & 1)
                y += (geo[j + 1] >> 1) ^ -(geo[j + 1] & 1)
                out.append((x / extent, y / extent, tags))
    return out


def tile(kind, x, y):
    """Raw tile bytes, from disk or the service. A missing tile is empty."""
    path = ROOT / "data/bbd" / kind / f"{Z}_{x}_{y}.pbf"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        for i in range(5):
            try:
                b = urllib.request.urlopen(URL.format(kind, Z, y, x), timeout=60).read()
                break
            except urllib.error.HTTPError as e:
                if e.code == 404:
                    b = b""
                    break
                time.sleep(2 ** i)
            except OSError:
                time.sleep(2 ** i)
        else:
            raise OSError(f"tile {kind} {x} {y}")
        path.write_bytes(gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b)
    return path.read_bytes()


def tiles_near(lat, lon, km):
    n, k = 2 ** Z, 40075 * math.cos(math.radians(lat)) / 2 ** Z
    x = (lon + 180) / 360 * n
    y = (1 - math.asinh(math.tan(math.radians(lat))) / math.pi) / 2 * n
    return [(i, j) for i in range(int(x - km / k), int(x + km / k) + 1) for j in range(int(y - km / k), int(y + km / k) + 1)]


def fetch(kind, tiles):
    with ThreadPoolExecutor(6) as ex:
        list(ex.map(lambda t: tile(kind, *t), tiles))


def points(kind, lat, lon, km):
    """Array of (lat, lon, mm per year) of the tiles that reach within km of a place."""
    want = tiles_near(lat, lon, km)
    fetch(kind, want)
    n, out = 2 ** Z, {}
    for x, y in want:
        for u, v, tag in decode(tile(kind, x, y)):
            if 0 <= u < 1 and 0 <= v < 1:              # tiles overlap by a margin
                out[tag["pid"]] = (math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * (y + v) / n)))), (x + u) / n * 360 - 180, tag["mean_velocity"])
    return np.array(list(out.values())).reshape(-1, 3)
