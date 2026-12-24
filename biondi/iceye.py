"""ICEYE dwell SLC (cloud-optimised GeoTIFF plus STAC json), with the interface of capella.Scene.

The image is on a zero-Doppler grid. A spotlight scatterer's azimuth spectrum is centred on a
Doppler centroid that drifts along the image, and here it wraps round the sampling band. `chip`
finds the centre of the band from the chip itself and moves it to zero frequency, so slow time is
frequency over the Doppler rate. Pixels come from the rational polynomial model in the metadata.
"""
import datetime
import json
import pathlib

import numpy as np

C = 299792458.0
AMPLITUDE_POWER = 4


class Scene:
    def __init__(self, data_dir):
        self.dir = pathlib.Path(data_dir)
        p = self.meta = json.loads(next(self.dir.glob("*_SLC.json")).read_text())["properties"]
        self.dr, self.da = p["sar:pixel_spacing_range"], p["sar:pixel_spacing_azimuth"]
        self.wavelength = C / p["sar:center_frequency"]
        self.prf, self.bandwidth = p["iceye:processing_prf"], p["iceye:processing_bandwidth_azimuth"]
        when = lambda s: datetime.datetime.fromisoformat(s.replace("Z", "+00:00")).timestamp()
        t0, t1 = when(p["start_datetime"]), when(p["end_datetime"])
        self.duration = t1 - t0
        self.rate = self.bandwidth / self.duration                         # Hz per second
        o = p["iceye:orbit_states"]
        self._t = np.linspace(0, self.duration, 4001)
        ts = np.array([when(s["time"]) for s in o]) - t0
        from scipy.interpolate import CubicSpline
        self._arp = CubicSpline(ts, np.array([s["position"] for s in o], float))(self._t)
        from .capella import ecef
        self.srp = ecef(p["proj:centroid"]["lat"], p["proj:centroid"]["lon"], p["iceye:average_scene_height"])
        self._tif = self._page = None

    def pixel(self, lat, lon, h):
        """(row, col) from the RPC model (standard RPC00B term order)."""
        g = self.meta["iceye:rpc"].__getitem__
        P = (np.asarray(lat) - g("lat_off")) / g("lat_scale")
        L = (np.asarray(lon) - g("long_off")) / g("long_scale")
        H = (np.asarray(h) - g("height_off")) / g("height_scale")
        P, L, H = np.broadcast_arrays(P, L, H)
        m = np.stack([np.ones_like(P), L, P, H, L * P, L * H, P * H, L * L, P * P, H * H, P * L * H, L ** 3, L * P * P,
                      L * H * H, L * L * P, P ** 3, P * H * H, L * L * H, P * P * H, H ** 3], axis=-1)
        f = lambda k: m @ np.array(g(k))
        return (f("line_num_coeff") / f("line_den_coeff") * g("line_scale") + g("line_off"),
                f("samp_num_coeff") / f("samp_den_coeff") * g("samp_scale") + g("samp_off"))

    def raw(self, r0, r1, c0, c1):
        """Stored uint16 bands (r1 - r0, c1 - c0, 2); only the tiles needed are read."""
        import tifffile
        if self._tif is None:
            self._tif = tifffile.TiffFile(next(self.dir.glob("*_SLC.tif")))
            self._page = self._tif.pages[0]
        pg = self._page
        th, tw = pg.tilelength, pg.tilewidth
        across = -(-pg.imagewidth // tw)
        down = -(-pg.imagelength // th)
        planes = 2 if pg.planarconfig == 2 else 1
        out = np.zeros((r1 - r0, c1 - c0, 2), np.uint16)
        fh = self._tif.filehandle
        for b in range(planes):
            for i in range(r0 // th, (r1 - 1) // th + 1):
                for j in range(c0 // tw, (c1 - 1) // tw + 1):
                    k = (b * down + i) * across + j
                    fh.seek(pg.dataoffsets[k])
                    tile = pg.decode(fh.read(pg.databytecounts[k]), k)[0]
                    if tile is None:
                        continue
                    tile = tile.reshape(tile.shape[-3:])
                    a0, a1 = max(r0, i * th), min(r1, i * th + tile.shape[0])
                    b0, b1 = max(c0, j * tw), min(c1, j * tw + tile.shape[1])
                    part = tile[a0 - i * th:a1 - i * th, b0 - j * tw:b1 - j * tw]
                    out[a0 - r0:a1 - r0, b0 - c0:b1 - c0, b:b + part.shape[2]] = part
        return out

    def slow_time(self, f_az):
        """Seconds from mid-aperture for frequency in cycles per pixel of a centred chip."""
        return np.asarray(f_az) * self.prf / self.rate

    def chip(self, r0, r1, c0, c1):
        """Complex chip [range, azimuth] with its Doppler band centred on zero frequency.

        Band 1 holds amplitude^(1/4) (the metadata's exponent 0.25) and band 2 phase in 1/65536 turns.
        That power also gives desert speckle its exponential intensity (normalised variance 1.02).
        """
        v = self.raw(r0, r1, c0, c1).astype(np.float32)
        s = (v[..., 0] / 1e4) ** AMPLITUDE_POWER * np.exp(2j * np.pi * v[..., 1] / 65536)
        n = s.shape[1]
        p = np.mean(np.abs(np.fft.fft(s, axis=1)) ** 2, axis=0)
        # centre of the occupied band, circularly: the window of the band's width holding most power
        w = int(round(self.bandwidth / self.prf * n))
        total = np.cumsum(np.r_[p, p])
        k = int(np.argmax(total[w:w + n] - total[:n])) + w / 2 + 1
        return (s * np.exp(-2j * np.pi * k * np.arange(n) / n)).astype(np.complex64)
