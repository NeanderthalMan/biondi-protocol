"""Capella spotlight SLCs: reader and imaging geometry.

Images are used as [range, azimuth]. The SLC is a polar-format image, so its axes are
fixed directions in the slant plane (`row_direction`, `col_direction`) through a scene
reference point, and azimuth frequency maps to the polar angle, hence to slow time.
"""
import json
import pathlib

import numpy as np
from numpy.polynomial import polynomial as P

C = 299792458.0


def ecef(lat, lon, h):
    """WGS84 degrees and ellipsoidal metres to ECEF metres."""
    a, e2 = 6378137.0, 6.69437999014e-3
    lat, lon = np.radians(lat), np.radians(lon)
    n = a / np.sqrt(1 - e2 * np.sin(lat) ** 2)
    return np.stack(np.broadcast_arrays((n + h) * np.cos(lat) * np.cos(lon), (n + h) * np.cos(lat) * np.sin(lon),
                                        (n * (1 - e2) + h) * np.sin(lat)), axis=-1)


class Scene:
    def __init__(self, data_dir):
        self.dir = pathlib.Path(data_dir)
        self.meta = json.loads(next(self.dir.glob("*_extended.json")).read_text())["collect"]
        im = self.meta["image"]
        g = im["image_geometry"]
        assert g["type"] == "pfa"
        self.ref = np.array(g["scene_reference_point_row_col"], float)
        self.srp = np.array(g["scene_reference_point_ecef"])
        self.dr, self.da = g["row_sample_spacing"], g["col_sample_spacing"]
        self.axes = np.array([g["row_direction"], g["col_direction"], g["slant_plane_normal"]])
        self.duration = 2 * g["center_of_aperture"]["time"]
        self.k0 = 2 * self.meta["radar"]["center_frequency"] / C          # cycles per metre
        self.wavelength = 2 / self.k0
        self.version = json.loads(next(self.dir.glob("*_extended.json")).read_text())["software_version"]
        self._t = np.linspace(0, self.duration, 4001)
        self._theta = P.polyval(self._t, g["polar_angle_polynomial"]["coefficients"])
        poly = g["antenna_reference_point_polynomial"]
        self._arp = np.stack([P.polyval(self._t, poly[k]["coefficients"]) for k in "xyz"], axis=1)
        # local vertical at the scene reference point, and its ellipsoidal height
        p = np.hypot(self.srp[0], self.srp[1])
        lon, lat = np.arctan2(self.srp[1], self.srp[0]), np.arctan2(self.srp[2], p * (1 - 6.69437999014e-3))
        for _ in range(5):
            h = p / np.cos(lat) - 6378137.0 / np.sqrt(1 - 6.69437999014e-3 * np.sin(lat) ** 2)
            n = 6378137.0 / np.sqrt(1 - 6.69437999014e-3 * np.sin(lat) ** 2)
            lat = np.arctan2(self.srp[2], p * (1 - 6.69437999014e-3 * n / (n + h)))
        self.h0 = float(h)
        self.up = self.axes @ np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])

    def slc(self):
        """int16 pairs, memory-mapped, shape (azimuth, range, 2). Decoded from the TIFF once."""
        npy = self.dir / "slc_i16.npy"
        if not npy.exists():
            import tifffile
            x = tifffile.imread(next(self.dir.glob("*.tif")))             # complex64, whole numbers
            out = np.lib.format.open_memmap(npy, "w+", np.int16, (*x.shape, 2))
            for i in range(0, len(x), 4096):
                out[i:i + 4096, :, 0], out[i:i + 4096, :, 1] = x[i:i + 4096].real, x[i:i + 4096].imag
            out.flush()
        return np.load(npy, mmap_mode="r")

    def chip(self, r0, r1, c0, c1):
        """Complex chip [range, azimuth]."""
        x = np.asarray(self.slc()[c0:c1, r0:r1]).astype(np.float32)
        return (x[..., 0] + 1j * x[..., 1]).T

    def pixel(self, lat, lon, h):
        """(row, col) of a ground point."""
        d = (ecef(lat, lon, h) - self.srp) @ self.axes.T
        return self.ref[0] + d[..., 0] / self.dr, self.ref[1] + d[..., 1] / self.da

    def slow_time(self, f_az):
        """Slow time, seconds from mid-aperture, for azimuth frequency in cycles per pixel.

        The sign (whether frequency rises or falls with time) is not in the metadata.
        """
        theta = np.arctan(np.asarray(f_az) / self.da / self.k0)
        s = np.sign(self._theta[-1] - self._theta[0])
        return np.interp(theta, s * self._theta, self._t) - self.duration / 2 if s > 0 else \
            np.interp(theta, self._theta[::-1], self._t[::-1]) - self.duration / 2

    def height_phase(self, f_az):
        """Phase in radians per metre of height, at a fixed image position.

        The orbit leaves the slant plane by u.n over the aperture. A scatterer s metres
        off the plane picks up 2 pi K s (u.n); s = height / (up.n). The part linear in
        frequency only moves the scatterer in azimuth and is removed.

        Zero phase is at height `h0`, the reference point's own: the processor focuses
        on the ground plane, not the slant plane. The metadata gives both normals and
        does not say which; the pyramids do (experiments/giza_heights.py).
        """
        t = self.slow_time(f_az) + self.duration / 2
        u = self._arp - self.srp
        un = (u / np.linalg.norm(u, axis=1, keepdims=True)) @ self.axes[2]
        k = self.k0 * np.sqrt(1 + (np.asarray(f_az) / self.da / self.k0) ** 2)
        phi = 2 * np.pi * k * np.interp(t, self._t, un) / self.up[2]
        return phi - np.polyval(np.polyfit(f_az, phi, 1), f_az)

    def range_defocus(self, f_az):
        """Phase error in radians per metre of slant range from the reference row.

        Fitting a rectangle inside the polar annulus trims the top of the band, so the
        centre of the processed band sits (pulse - processed bandwidth) / 2 below the
        radar's centre frequency. SLCs from processor versions 2.57 to 3.8 behave as if
        that shift was left out when the polar grid was resampled: a point r metres from
        the reference row keeps 2 pi r dK / (ksf cos(theta)), dK being the shift in cycles
        per metre. It looks like a height error of 35 to 55 m per km of slant range.
        Inferred from the images (experiments/height_tilt.py), not from documentation.
        Later scenes tested do not have it, and there this returns zero.
        """
        f_az = np.asarray(f_az)
        if tuple(int(v) for v in self.version.split(".")[:2]) > (3, 8):
            return np.zeros(f_az.shape)
        pulse = self.meta["radar"]["time_varying_parameters"][0]["pulse_bandwidth"]
        dk = (pulse - self.meta["image"]["processed_range_bandwidth"]) / C
        theta = np.interp(self.slow_time(f_az) + self.duration / 2, self._t, self._theta)
        g = self.meta["image"]["image_geometry"]["spatial_frequency_scale_factor_polynomial"]["coefficients"]
        phi = 2 * np.pi * dk / (P.polyval(theta, g) * np.cos(theta))
        return phi - np.polyval(np.polyfit(f_az, phi, 1), f_az)
