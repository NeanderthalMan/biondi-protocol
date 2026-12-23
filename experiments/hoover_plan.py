"""Place the Hoover Dam test lines. Run and commit BEFORE experiments/hoover.py.

    .venv/bin/python experiments/hoover_plan.py

Writes experiments/hoover_lines.json: every test point with its image pixel and
its class, fixed before any tomogram is computed.

Design. Twelve lines, each 192 m long with 64 points, cross a known tunnel
corridor at right angles: three each over the Nevada and Arizona penstock
corridors (30 ft header plus the inner 50 ft diversion tunnel, about 90 to 180 m
below ground) and three each over the Nevada and Arizona outer tunnels (50 ft
spillway outlets, about 160 to 260 m down). A point is

    void    within 25 m in plan of any mapped tunnel line
    clear   60 m or more from every mapped tunnel line
    buffer  in between, not used

Each line has a control: the same line moved 350 m inland along its own
direction, scored with the same void/clear index mask.

Pre-fixed statistics, per point: E, the sum over depth of |h|^2, and C, the
maximum of |h| over depth divided by its median. Per line: D = mean over void
points minus mean over clear points. The test is whether D over the twelve
crossing lines differs from zero and from D over the twelve controls.

Tunnel plan positions are OpenStreetMap traces (no survey source stated) whose
lengths agree with Bureau of Reclamation figures; treat them as good to about
20 m. Ground heights are from the USGS 3DEP 1/3 arc-second tile n37w115
(prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/current/n37w115/), saved
under data/dem/. "Above the void" means
vertically above. The scene is steep and laid over, so a pixel also holds
returns from other ground at the same range.
"""
import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))
ROOT = pathlib.Path(__file__).parent.parent
DATA = ROOT / "data" / "umbra-hoover-2023-06-14"
DEM = ROOT / "data" / "dem" / "USGS_13_n37w115.tif"
PLAN = pathlib.Path(__file__).parent / "hoover_lines.json"
GEOID = -29.0          # m, ellipsoid height = NAVD88 height + GEOID near Hoover Dam
LAT0, LON0 = 36.01624, -114.73729   # crest midpoint
HALF, N_PTS, SHIFT = 96.0, 64, 350.0
VOID_M, CLEAR_M = 25.0, 60.0

VOIDS = {
    "nv_header": [(36.01700, -114.73777), (36.01623, -114.73924), (36.01595, -114.73963), (36.01571, -114.73995),
                  (36.01547, -114.74028), (36.01481, -114.74060), (36.014183, -114.741016)],
    "az_header": [(36.015591, -114.736345), (36.01476, -114.73710), (36.01440, -114.73752), (36.01413, -114.73785),
                  (36.01391, -114.73815), (36.01319, -114.73916), (36.01329, -114.73979)],
    "nv_inner": [(36.01643, -114.73922), (36.01619, -114.73953), (36.01592, -114.73989), (36.01566, -114.74024)],
    "az_inner": [(36.01451, -114.73708), (36.01439, -114.73725), (36.01418, -114.73755), (36.01394, -114.73790)],
    "nv_outer": [(36.01816, -114.73848), (36.01563, -114.74168), (36.01534, -114.74196), (36.01502, -114.74217),
                 (36.01437, -114.74237)],
    "az_outer": [(36.01346, -114.73603), (36.01046, -114.74151), (36.01030, -114.74174)],
}
# corridor segment to cross, and where along it (fraction of its length)
SITES = {
    "nv_penstock": ((36.01623, -114.73924), (36.01547, -114.74028), (0.2, 0.5, 0.8)),
    "az_penstock": ((36.01476, -114.73710), (36.01391, -114.73815), (0.2, 0.5, 0.8)),
    "nv_outer": ((36.01722, -114.73950), (36.01563, -114.74168), (0.25, 0.5, 0.75)),
    "az_outer": ((36.01275, -114.73731), (36.01046, -114.74151), (0.15, 0.3, 0.8)),   # skips the bridge near 0.5
}
RIVER = (36.01533, -114.73841)       # dam arc centre, used only to decide which way is inland


def to_xy(lat, lon):
    return np.array([(lon - LON0) * 111_320 * np.cos(np.radians(LAT0)), (lat - LAT0) * 110_950])


def to_ll(xy):
    return LAT0 + xy[1] / 110_950, LON0 + xy[0] / (111_320 * np.cos(np.radians(LAT0)))


def dist_to_polyline(p, poly):
    best = np.inf
    for a, b in zip(poly[:-1], poly[1:]):
        ab = b - a
        t = np.clip(np.dot(p - a, ab) / np.dot(ab, ab), 0, 1)
        best = min(best, np.linalg.norm(p - (a + t * ab)))
    return best


def load_dem():
    """USGS 3DEP 1/3 arc-second tile n37w115 (NAVD88 metres), bilinear sampler."""
    import tifffile
    with tifffile.TiffFile(DEM) as t:
        page = t.pages[0]
        scale, tie = page.tags["ModelPixelScaleTag"].value, page.tags["ModelTiepointTag"].value
        grid = page.asarray()

    def sample(lat, lon):
        x, y = (lon - tie[3]) / scale[0], (tie[4] - lat) / scale[1]
        x0, y0 = int(np.floor(x)), int(np.floor(y))
        fx, fy = x - x0, y - y0
        g = grid[y0:y0 + 2, x0:x0 + 2]
        return float(g[0, 0] * (1 - fx) * (1 - fy) + g[0, 1] * fx * (1 - fy) + g[1, 0] * (1 - fx) * fy + g[1, 1] * fx * fy)
    return sample


def main():
    from sarpy.geometry import point_projection
    from sarpy.io.complex.converter import open_complex
    sicd = open_complex(str(next(DATA.glob("*_SICD.nitf")))).sicd_meta
    voids = {k: [to_xy(*p) for p in v] for k, v in VOIDS.items()}
    river = to_xy(*RIVER)

    lines = {}
    for site, (a, b, fracs) in SITES.items():
        a, b = to_xy(*a), to_xy(*b)
        along = (b - a) / np.linalg.norm(b - a)
        across = np.array([-along[1], along[0]])
        for i, f in enumerate(fracs):
            centre = a + f * (b - a)
            inland = across if np.linalg.norm(centre + across - river) > np.linalg.norm(centre - across - river) else -across
            offs = np.linspace(-HALF, HALF, N_PTS)
            lines[f"{site}_{i}"] = [centre + o * inland for o in offs]
            lines[f"{site}_{i}_control"] = [centre + (o + SHIFT) * inland for o in offs]

    elevation = load_dem()
    plan = {}
    for name, pts in lines.items():
        height = [elevation(*to_ll(q)) for q in pts]
        rows = []
        for p, hgt in zip(pts, height):
            lat, lon = to_ll(p)
            rc = point_projection.ground_to_image_geo(np.array([lat, lon, hgt + GEOID]), sicd)[0]
            d = min(dist_to_polyline(p, v) for v in voids.values())
            rows.append(dict(lat=round(lat, 6), lon=round(lon, 6), height_m=round(float(hgt), 1),
                             row=int(round(rc[0])), col=int(round(rc[1])), dist_to_void_m=round(float(d), 1)))
        plan[name] = rows
        print(name, "rows", min(r["row"] for r in rows), max(r["row"] for r in rows),
              "cols", min(r["col"] for r in rows), max(r["col"] for r in rows),
              "min dist", min(r["dist_to_void_m"] for r in rows), flush=True)

    # classes come from the crossing line; its control reuses the same mask
    for name in [n for n in plan if not n.endswith("_control")]:
        for r, rc in zip(plan[name], plan[name + "_control"]):
            cls = "void" if r["dist_to_void_m"] <= VOID_M else "clear" if r["dist_to_void_m"] >= CLEAR_M else "buffer"
            r["cls"] = rc["cls"] = cls
    PLAN.write_text(json.dumps(dict(
        settings=dict(half_length_m=HALF, points=N_PTS, control_shift_m=SHIFT, void_m=VOID_M, clear_m=CLEAR_M,
                      geoid_m=GEOID, statistics=["E = sum over depth of |h|^2", "C = max|h| / median|h|"],
                      per_line="D = mean(void points) - mean(clear points)"),
        lines=plan), indent=1))
    for name, rows in plan.items():
        c = [r["cls"] for r in rows]
        print(f"{name:26s} void {c.count('void'):2d} clear {c.count('clear'):2d} buffer {c.count('buffer'):2d}"
              + (f"  control min dist to any void {min(r['dist_to_void_m'] for r in rows)} m" if name.endswith("control") else ""))


if __name__ == "__main__":
    main()
