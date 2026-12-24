"""How much does the ground over a void move, and could the radar see it?

X-band does not return from inside rock, so a buried void can only show through
motion of the surface above it. This module puts numbers on that motion and on
the smallest motion a single-pass spotlight image can register, so the two can
be compared before any image is opened. It is an order-of-magnitude budget, not
a wave simulation. Sources and ranges are in docs/forward-model.md.

Three pieces:

* `ambient_asd`     ground displacement spectrum with no local source
* `perturbation`    fraction of that motion a void adds at the surface above it
* `phase_floor`     smallest sinusoidal motion a set of point scatterers reveals
"""
from dataclasses import dataclass

import numpy as np

X_BAND = 0.031          # m, 9.65 GHz

# Displacement amplitude spectral density, m/sqrt(Hz), at 1 and 10 Hz. From the
# acceleration fits of Peterson (1993), USGS OFR 93-322: high model -116.85 and
# -91.5 dB re (m/s^2)^2/Hz, low model -166.4 and -168.0 dB, divided by (2 pi f)^4.
# "urban" is the high model times ten, for ground beside a large city.
_ASD_ANCHORS = {
    "quiet": (1.2e-10, 1.0e-12),
    "noisy": (3.5e-8, 6.7e-9),
    "urban": (3.5e-7, 6.7e-8),
}


def ambient_asd(f, site="noisy"):
    """Ground displacement ASD (m/sqrt(Hz)) at f Hz, log-log through the anchors."""
    a1, a10 = _ASD_ANCHORS[site]
    return a1 * np.asarray(f, float) ** np.log10(a10 / a1)


def vdb_to_velocity(vdb):
    """RMS velocity in m/s from VdB re 1 micro-inch per second (the FTA unit)."""
    return 25.4e-9 * 10 ** (np.asarray(vdb, float) / 20)


def velocity_to_displacement(v, f):
    return np.asarray(v, float) / (2 * np.pi * f)


def perturbation(f, radius, depth, speed, dim=2, c1=2.0, cap=1.0):
    """Extra surface motion over a void, as a fraction of the motion beside it.

    A wave much longer than the void strains the rock by k*u. The void relieves
    that strain and displaces rock at distance r by about strain * a^2 / r for a
    tunnel (dim=2) or strain * a^3 / r^2 for a chamber (dim=3). With the free
    surface doubling it (c1 = 2):

        eps = min(c1 * k * a, cap) * (a / depth)^(dim - 1)

    `cap` bounds the response near resonance, where the wavelength is a few
    void radii; published simulations of shallow cavities give 0.5 to 3.
    """
    ka = 2 * np.pi * np.asarray(f, float) * radius / speed
    return np.minimum(c1 * ka, cap) * min(radius / depth, 1.0) ** (dim - 1)


def passive_signal(radius, depth, speed, site, dim=2, band=(1.0, 50.0), **kw):
    """RMS extra surface motion (m) over a void lit only by ambient vibration."""
    f = np.geomspace(*band, 400)
    extra = ambient_asd(f, site) * perturbation(f, radius, depth, speed, dim, **kw)
    return float(np.sqrt(np.trapezoid(extra ** 2, f)))


def phase_floor(snr_db, n_points=1, wavelength=X_BAND, factor=3.0):
    """Smallest sinusoidal line-of-sight amplitude (m) detectable from phase.

    A point of signal-to-clutter ratio S, followed through the aperture, fixes
    the amplitude of a sinusoid in its phase to sqrt(2 / S) radians, which is
    lambda / (4 pi) metres per radian. n_points moving together divide the
    variance. `factor` is the margin for a 5 percent false-alarm rate when the
    frequency is not known in advance. The same number follows from the paired
    echoes of a vibrating point, which stand 2 pi A / lambda below it.
    """
    s = n_points * 10 ** (snr_db / 10)
    return factor * wavelength / (4 * np.pi) * np.sqrt(2 / s)


def snr_needed(amplitude, wavelength=X_BAND, factor=3.0):
    """Total signal-to-clutter (dB, points times ratio) to detect `amplitude` m."""
    return 10 * np.log10(2 * (factor * wavelength / (4 * np.pi * amplitude)) ** 2)


@dataclass
class Case:
    """One class of site. Amplitudes are RMS surface displacement in metres."""
    name: str
    rung: str
    low: float
    typical: float
    high: float
    note: str = ""


def _self_sourced(name, rung, vdb, f, note):
    lo, typ, hi = (float(velocity_to_displacement(vdb_to_velocity(v), f)) for v in vdb)
    return Case(name, rung, lo, typ, hi, note)


def _passive(name, rung, sites, note, **geom):
    lo, typ, hi = (passive_signal(site=s, **g) for s, g in zip(sites, geom["sets"]))
    return Case(name, rung, lo, typ, hi, note)


def cases():
    """The site classes of the plan, with low, typical and high signal."""
    out = [
        Case("Bridge deck under traffic (detector check, no void)", "check",
             1e-4, 1e-3, 1e-2, "0.1 to 10 mm at 1 to 3 Hz"),
        _self_sourced("Shallow rail tunnel, trains running", "1", (65, 72, 85), 30.0,
                      "surface level 65 to 85 VdB at 30 Hz"),
        _self_sourced("Road tunnel, heavy traffic", "1", (55, 65, 75), 15.0,
                      "surface level 55 to 75 VdB at 15 Hz"),
        _passive("Hoover tunnels, 7.6 m radius, 90 to 260 m down", "1",
                 ("quiet", "noisy", "urban"), "ambient motion times void response",
                 sets=(dict(radius=7.6, depth=260, speed=3000, dim=2, cap=0.5),
                       dict(radius=7.6, depth=150, speed=2500, dim=2),
                       dict(radius=7.6, depth=90, speed=2000, dim=2, cap=3.0))),
        _passive("Shallow cave or mine room, 10 m radius, 20 m down", "2",
                 ("quiet", "noisy", "urban"), "ambient motion times void response",
                 sets=(dict(radius=10, depth=40, speed=2000, dim=3, cap=0.5),
                       dict(radius=10, depth=20, speed=1000, dim=3),
                       dict(radius=10, depth=12, speed=600, dim=2, cap=3.0))),
        _passive("Khufu, King's Chamber, 4 m radius, 60 m from the face", "3",
                 ("quiet", "noisy", "urban"), "ambient motion times void response",
                 sets=(dict(radius=4, depth=60, speed=3000, dim=3, cap=0.5),
                       dict(radius=4, depth=60, speed=2000, dim=3),
                       dict(radius=4, depth=60, speed=1500, dim=3, cap=3.0))),
        _passive("Khufu, Grand Gallery, 2.5 m radius, 50 m from the face", "3",
                 ("quiet", "noisy", "urban"), "ambient motion times void response",
                 sets=(dict(radius=2.5, depth=50, speed=3000, dim=2, cap=0.5),
                       dict(radius=2.5, depth=50, speed=2000, dim=2),
                       dict(radius=2.5, depth=50, speed=1500, dim=2, cap=3.0))),
    ]
    return out


# Detection floors in metres. The first two were measured in this repo.
FLOORS = {
    "Patch tracking, 32 s scan, measured": 1e-3,
    "Phase of 150 points on Khufu, measured": 4e-4,
    "Phase, one 50 dB point": phase_floor(50),
    "Phase, 300 points of 45 dB moving together": phase_floor(45, 300),
}
