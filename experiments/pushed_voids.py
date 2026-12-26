"""Would a stable void show from orbit if a known force pushes on it? Arithmetic only, no radar. docs/stable-voids.md

    PYTHONPATH=. python experiments/pushed_voids.py

Lengths in metres, stresses in pascals. Results are half of the peak-to-peak surface motion unless named otherwise.
"""
import json
import math
import os

import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "pushed_voids.json")


def cavern_uplift(volume, depth, pressure, r=0.0, shear=10e9, nu=0.25):
    """Vertical motion at distance r from a pressurised sphere in an elastic half space (Mogi)."""
    a3 = 3 * volume / (4 * math.pi)
    return (1 - nu) * pressure * a3 / shear * depth / (depth ** 2 + r ** 2) ** 1.5


def field_uplift(n, spacing, volume, depth, pressure, **k):
    """Motion over the middle of a square field of n equal caverns."""
    m = math.ceil(math.sqrt(n))
    g = (np.arange(m) - (m - 1) / 2) * spacing
    r = np.sort(np.hypot(*np.meshgrid(g, g)).ravel())[:n]
    return float(sum(cavern_uplift(volume, depth, pressure, x, **k) for x in r))


def extra_over_void(stress, young, size, depth, tunnel=False):
    """Extra surface motion because a void relieves an outside stress. Same scaling law as biondi/forward.py."""
    return 2 * stress / young * (size ** 2 / depth if tunnel else size ** 3 / depth ** 2)


def roof_bow(span, thickness, dtemp, expansion=1e-5):
    """Upper limit: a loosely held roof slab warmer on one face than the other. A roof gripped at its edges bows far less."""
    return expansion * dtemp * span ** 2 / (8 * thickness)


def floor(per_date, dates):
    """Smallest amplitude found at three sigma when the timing of the push is known."""
    return 3 * per_date * math.sqrt(2 / dates)


CAVERNS = {"Epe": 76, "Ruestringen": 38, "Jemgum and Nuettermoor": 38, "Bad Lauchstaedt": 17, "Katharina": 11, "Sottorf": 9,
           "Stassfurt": 9, "Blexen": 8, "Xanten": 8, "Bremen-Lesum": 7, "Huntorf": 6, "Empelde": 5, "Peckensen": 5,
           "Harsefeld and Ohrensen": 4, "Kraak": 4, "Reckrod": 3, "Kiel-Roenne": 2, "Ruedersdorf": 1}


def main():
    ground = dict(volume=4e5, depth=1200, pressure=5.3e6 / 2)
    mm = lambda n, **k: 1e3 * field_uplift(n, 300, **{**ground, **k})
    # The published motion at Epe is larger than elastic rock gives, because salt also creeps with the pressure.
    # Reported as up to 6 mm, seen only in a summary of the paper; it may be the half swing or the full one.
    creep = [3.0 / mm(76), 6.0 / mm(76)]
    out = {"epe_elastic_mm": mm(76), "epe_published_half_swing_mm": [3.0, 6.0], "creep_factor": creep,
           "floor_mm": {f"{s} mm per date": floor(s, 300) for s in (1, 2, 4)},
           "caverns_mm": {k: dict(caverns=n, elastic=mm(n), with_creep=[c * mm(n) for c in creep]) for k, n in CAVERNS.items()},
           "other_um": {
               "Khufu, King's Chamber, weather pressure 2 kPa": 1e6 * extra_over_void(2e3, 2e10, 4.2, 40),
               "Khufu, Grand Gallery, weather pressure 2 kPa": 1e6 * extra_over_void(2e3, 2e10, 6, 40),
               "Cave 5 m radius, 20 m down, weather pressure 2 kPa": 1e6 * extra_over_void(2e3, 1e10, 5, 20),
               "Hoover tunnel, 90 m down, reservoir change passing on 100 kPa": 1e6 * extra_over_void(1e5, 3e10, 7.6, 90, True),
               "Roof 10 m wide, 2 m thick, 10 degrees across it, upper limit": 1e6 * roof_bow(10, 2, 10),
               "Roof 5 m wide, 2 m thick, 10 degrees across it, upper limit": 1e6 * roof_bow(5, 2, 10)}}
    json.dump(out, open(OUT, "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
