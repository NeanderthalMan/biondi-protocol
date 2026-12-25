"""Does bare ground stay locked between two scans? Capella pairs over West Angelas, Australia.

    PYTHONPATH=. .venv/bin/python experiments/west_angelas.py

Five scans of one arid iron-ore mine from nearly the same orbit position, 25 July to 14 August
2024, chosen from metadata: the only group in the archive list with baselines under 300 m and
3-day steps. The middle 478 m of azimuth is read, over the full 5 km of ground range.

For each pair the second scan is aligned to the first, the phase the elevation model and
orbits predict is removed, and coherence is measured in boxes of about 5 x 7 m on the ground.
The floor is the same calculation with the second scan slid 60 m along azimuth, so that no
box is compared with itself. `residual_fringes` is what is left of the predicted phase: 0 cycles
per km if the geometry is right.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np
from blind_height import dem_tile, geoid
from height_tilt import OUT, ROOT, strip
from scipy.interpolate import LinearNDInterpolator

from biondi import pair
from biondi.capella import Scene

ITEM = "CAPELLA_C14_SP_SLC_HH_"
SCANS = {"0725": "20240725021030_20240725021101", "0728": "20240728005844_20240728005915",
         "0805": "20240805212327_20240805212358", "0811": "20240811185958_20240811190029",
         "0814": "20240814174811_20240814174842"}
LAT, LON, TILES = -23.18, 118.77, 20
CENTRES, WIDTH, BOX = np.arange(-0.35, 0.36, 0.1), 0.1, (10, 16)       # eight sub-looks; box in sub-look pixels
CHUNK, PAD, FLOOR = 512, 16, 1285                                      # range pixels; azimuth pixels of the slide


class Strip:
    def __init__(self, day):
        folder = strip(ITEM + SCANS[day], TILES)
        self.scene, z = Scene(folder), np.load(folder / "strip.npz")
        self.x, self.first = z["x"], int(z["first"])

    def read(self, r0, r1):
        p = self.x[:, r0:r1].astype(np.float32)
        return p[..., 0] + 1j * p[..., 1]


def ground():
    """Elevation model points (lat, lon, ellipsoidal height) under the frame."""
    import tifffile
    z = tifffile.imread(ROOT / "data/dem" / f"{dem_tile(LAT, LON)}.tif").astype(float)
    lat = np.floor(LAT) + 1 - (np.arange(z.shape[0]) + 0.5) / z.shape[0]
    lon = np.floor(LON) + (np.arange(z.shape[1]) + 0.5) / z.shape[1]
    i, j = np.flatnonzero(np.abs(lat - LAT) < 0.035), np.flatnonzero(np.abs(lon - LON) < 0.038)
    a, o = np.meshgrid(lat[i], lon[j], indexing="ij")
    return a.ravel(), o.ravel(), z[np.ix_(i, j)].ravel() + geoid(LAT, LON)


def solve(a, b, points):
    """Align b to a, given ground points (lat, lon, height). Returns the azimuth and range offsets as quadratics in range, the
    range shear and azimuth stretch per azimuth pixel, and the checks."""
    pa, pb, phase = pair.geometry(a.scene, b.scene, *points)
    keep = (pa[:, 1] > a.first - 1500) & (pa[:, 1] < a.first + len(a.x) + 1500)
    pa, pb, phase = pa[keep], pb[keep], phase[keep]
    at = np.arange(300, a.x.shape[1] - 300 - CHUNK, 700)

    def coarse(r0):
        d = pair.offset(a.read(r0, r0 + CHUNK), b.read(r0, r0 + CHUNK))
        return r0 + CHUNK / 2, *d

    with ThreadPoolExecutor(5) as ex:
        m = np.array(list(ex.map(coarse, at)))
    c = pa[:, 1] - a.first - len(a.x) / 2
    shape = np.stack([pa[:, 0] ** 2, pa[:, 0], np.ones(len(pa)), c], axis=1)
    pred = [np.linalg.lstsq(shape, pb[:, i] - pa[:, i] - (i == 1) * (b.first - a.first), rcond=None)[0] for i in (0, 1)]
    shear, stretch = (float(p[3]) for p in pred)
    pred = [p[:3] for p in pred]
    # the orbits give the shape of the misfit; timing error leaves a constant, read from the images
    left = [m[:, 2] - np.polyval(pred[0], m[:, 0]), m[:, 1] - np.polyval(pred[1], m[:, 0])]
    rg, az = (np.r_[p[:2], p[2] + np.median(v)] for p, v in zip(pred, left))
    info = dict(orbit_misfit_px=[round(float(np.median(v)), 2) for v in left],
                misfit_spread_px=[round(float(np.median(np.abs(v - np.median(v)))), 2) for v in left])
    return pa, phase, az, rg, shear, stretch, info


def make(a, b, az, rg, shear, stretch, bend, flat, slide=0, centres=CENTRES):
    """Box sums (look, azimuth, range) of the aligned pair with the phase `flat(azimuth, range)` removed."""
    tilt = np.arange(len(a.x)) - len(a.x) / 2
    edges = np.arange(PAD, a.x.shape[1] - CHUNK - PAD, CHUNK)

    def one(r0):
        r = np.arange(r0 - PAD, r0 + CHUNK + PAD)
        u, v = a.read(r[0], r[-1] + 1), b.read(r[0], r[-1] + 1)
        v = pair.shifted(v, np.polyval(az, r) + slide, np.polyval(rg, r0 + CHUNK / 2) + shear * tilt, stretch, bend) * np.exp(1j * flat(a.first + np.arange(len(a.x))[:, None], r))
        return [q.astype(np.complex64) for q in pair.interferogram(u[:, PAD:-PAD], v[:, PAD:-PAD], centres, WIDTH, BOX)]

    with ThreadPoolExecutor(5) as ex:
        parts = list(ex.map(one, edges))
    x, p, q = (np.concatenate(k, axis=2) for k in zip(*parts))
    return x, p.real, q.real, edges[0] + (np.arange(x.shape[2]) + 0.5) * BOX[1]


def fringe(x, step):
    """Strongest residual fringe rate along range, cycles per metre."""
    s = np.abs(np.fft.fft(x, 1 << 16, axis=-1)).sum(axis=tuple(range(x.ndim - 1)))
    return float(np.fft.fftfreq(1 << 16, step)[s.argmax()])


def run(a, b, points, sign=1.0):                  # sign -1 is the check that the geometry's sign is right
    pa, phase, az, rg, shear, stretch, info = solve(a, b, points)
    c0, r0 = a.first + len(a.x) / 2, a.x.shape[1] / 2
    terms = lambda c, r: [0 * c + 0 * r + 1, r, r ** 2, r ** 3, c, c * r]
    scaled = lambda c, r: terms((c - c0) / 5e3, (r - r0) / 5e3)
    trend = np.linalg.lstsq(np.stack(scaled(pa[:, 1], pa[:, 0]), axis=1), phase, rcond=None)[0]
    flat = lambda c, r: sign * sum(k * t for k, t in zip(trend, scaled(c, r)))
    # fine azimuth alignment: a shift of d pixels turns look c by 2 pi c d
    # closely spaced looks first: a turn is ambiguous beyond half a cycle, 5 pixels for looks 0.1 apart
    bend = 0.0
    for centres in (CENTRES / 4, CENTRES / 2, CENTRES, CENTRES):
        x, p, q, r = make(a, b, az, rg, shear, stretch, bend, flat, centres=centres)
        s = x / np.sqrt(p * q)
        gap, mid = s[1:] * np.conj(s[:-1]), (centres[1:] + centres[:-1]) / 2
        t = gap.sum(axis=(1, 2))
        lag = np.angle(t * np.conj(t[len(t) // 2])) / (2 * np.pi * (centres[1] - centres[0]))
        slope = np.polyfit(mid, lag, 1, w=np.abs(t))[0]
        bend += slope / 2
        gap = gap * np.exp(-2j * np.pi * (centres[1] - centres[0]) * slope * mid)[:, None, None]
        turn = pair.boxes(gap.sum(axis=0), (s.shape[1] // 4, CHUNK // BOX[1]))
        d = np.angle(turn) / (2 * np.pi * (centres[1] - centres[0]))
        w = np.abs(turn)
        rr = np.broadcast_to(r.reshape(-1, CHUNK // BOX[1]).mean(axis=1), d.shape)
        cc = np.broadcast_to(((np.arange(4) - 1.5) * len(a.x) / 4)[:, None], d.shape)
        k = np.linalg.lstsq(np.stack([w * rr, w, w * cc], axis=-1).reshape(-1, 3), (w * d).ravel(), rcond=None)[0]
        az, stretch = az + np.r_[0, k[:2]], stretch + k[2]
        info.setdefault("fine_azimuth_px", []).append(round(float(np.median(np.abs(d))), 3))
    info["shear_range_px_over_strip"] = round(shear * len(a.x), 2)
    info["bend_px_at_band_edge"] = round(2 * bend * 0.4, 2)
    info["stretch_px_over_strip"] = round(stretch * len(a.x), 2)
    x, p, q, r = make(a, b, az, rg, shear, stretch, bend, flat)
    c = a.first + (np.arange(x.shape[1]) + 0.5) * BOX[0] / WIDTH
    grid = np.stack(np.meshgrid(c, r, indexing="ij"), axis=-1)
    topo = LinearNDInterpolator(np.stack([pa[:, 1], pa[:, 0]], axis=1), sign * phase - flat(pa[:, 1], pa[:, 0]))(grid)
    s = x * np.exp(-1j * np.nan_to_num(topo))
    turn = (s.sum(axis=(1, 2)) * np.conj(s.sum()))                       # one constant per look
    ifg = (s * np.conj(turn / np.abs(turn))[:, None, None]).sum(axis=0)
    p, q = p.sum(axis=0), q.sum(axis=0)
    f = make(a, b, az, rg, shear, stretch, bend, flat, slide=FLOOR)
    floor = pair.coherence(f[0].sum(axis=0), f[1].sum(axis=0), f[2].sum(axis=0))
    return a, ifg, p, q, floor, topo, c, r, info


def by_area(ifg, g, topo, step_km):
    """The terrain scale of `terrain` for ground west of, in and east of the pits, coherent boxes only.

    The split was made after seeing the maps.
    """
    km, out = np.arange(ifg.shape[1]) * step_km, {}
    for name, lo, hi in (("west", 0, 1.0), ("pits", 1.0, 2.3), ("east", 2.3, 9)):
        ok = (g > 0.2) & np.isfinite(topo) & (km >= lo) & (km < hi)
        w = np.where(ok, ifg / np.abs(ifg), 0)
        scales = np.arange(-1, 3.01, 0.05)
        got = [np.abs(np.fft.fft2(w * np.exp(1j * np.nan_to_num(topo) * (1 - s)), (256, 2048))).max() for s in scales]
        out[name] = [round(float(scales[int(np.argmax(got))]), 2), round(float(max(got) / ok.sum()), 2)]
    return out


def baseline(a, b):
    """Perpendicular baseline at mid-aperture, metres."""
    u, v = (s._arp[len(s._arp) // 2] - s.srp for s in (a, b))
    along = a._arp[2001] - a._arp[2000]
    d, r, t = v - u, u / np.linalg.norm(u), along / np.linalg.norm(along)
    return float(np.linalg.norm(d - (d @ r) * r - (d @ t) * t))


def terrain(ifg, topo):
    """How much of the predicted terrain phase is in the interferogram: 1 if all of it.

    `ifg` has had all of it removed. Adding back a share 1 - s and removing a plane, the scale
    s that lines the phases up best is the answer. The null slides the terrain along range.
    """
    w = ifg / np.abs(ifg).max()
    ok = np.isfinite(topo)
    scales = np.arange(-1, 3.01, 0.05)

    def best(raw, t):
        got = [np.abs(np.fft.fft2(np.where(ok, raw * np.exp(-1j * s * np.nan_to_num(t)), 0), (256, 2048))).max() for s in scales]
        k = int(np.argmax(got))
        return float(scales[k]), float(got[k] / np.abs(w[ok]).sum())

    raw = w * np.exp(1j * np.nan_to_num(topo))
    n = topo.shape[1]
    null = [best(raw, np.roll(topo, k, axis=1)) for k in range(n // 10, n - n // 10, n // 24)]
    return best(raw, topo), best(raw, 0 * topo)[1], null


def bowl(ifg, g, wavelength, across=12):
    """Scatter of (mean phase in a square) - (mean phase around it), mm of motion along the line of sight.

    A sinking patch would show as such a difference. The square is `across` boxes, about 55 m
    along azimuth and 85 m of ground range; the surround is 1.7 times as wide. Only squares with
    median coherence above 0.3 count. Real terrain error is in here too.
    """
    z, out = ifg / np.abs(ifg), []
    k, m = across // 2, int(across * 0.85)
    for i in range(m, z.shape[0] - m, across):
        for j in range(m, z.shape[1] - m, across):
            t, u = z[i - m:i + m, j - m:j + m], z[i - k:i + k, j - k:j + k]
            if np.median(g[i - m:i + m, j - m:j + m]) > 0.3:
                ring = t.sum() - u.sum()
                out.append(np.angle(u.sum() * np.conj(ring)))
    v = np.array(out) * wavelength / (4 * np.pi) * 1e3
    return dict(patches=v.size, median_abs_mm=round(float(np.median(np.abs(v))), 2), p95_mm=round(float(np.percentile(np.abs(v), 95)), 2)) if v.size else None


def one(pair_days, folder=None):
    days = tuple(pair_days)
    a, ifg, p, q, floor, topo, c, r, info = run(Strip(days[0]), Strip(days[1]), ground())
    b = Scene(ROOT / "data/strips" / (ITEM + SCANS[days[1]]))
    g, cut = pair.coherence(ifg, p, q), float(np.percentile(floor, 99))
    (scale, fit), flat, null = terrain(ifg, topo)
    out = dict(info, baseline_m=round(baseline(a.scene, b)), coherence_10_50_90=np.percentile(g, [10, 50, 90]).round(3).tolist(),
               floor_50_99=np.percentile(floor, [50, 99]).round(3).tolist(), share_above_floor=round(float((g > cut).mean()), 3),
               residual_fringes_per_km=round(1e3 * fringe(ifg, BOX[1] * a.scene.dr), 2),
               terrain_sd_rad=round(float(np.nanstd(topo)), 2), metres_per_metre=round(scale, 2), phase_agreement=round(fit, 3),
               agreement_without_terrain=round(flat, 3), best_agreement_wrong_terrain=round(max(v for _, v in null), 3), wrong_terrains=len(null),
               metres_per_metre_and_agreement=by_area(ifg, g, topo, BOX[1] * a.scene.dr / 1e3),
               patch_against_surround=bowl(ifg, g, a.scene.wavelength))
    if folder:
        np.savez(f"{folder}/{days[0]}_{days[1]}.npz", ifg=ifg, p=p, q=q, floor=floor, topo=topo, c=c, r=r)
    return "-".join(days), out, ifg.astype(np.complex64), g.astype(np.float32)


def closure(got):
    """a-b + b-c - a-c around each triplet, for boxes above 0.3 in all three. Noise gives 90 degrees."""
    days, out = list(SCANS), {}
    for i, x in enumerate(days):
        for j, y in enumerate(days[i + 1:], i + 1):
            for z in days[j + 1:]:
                (p, gp), (q, gq), (r, gr) = got[f"{x}-{y}"], got[f"{y}-{z}"], got[f"{x}-{z}"]
                n = min(v.shape[1] for v in (p, q, r))
                t = p[:, :n] * q[:, :n] * np.conj(r[:, :n])
                ok = (gp[:, :n] > 0.3) & (gq[:, :n] > 0.3) & (gr[:, :n] > 0.3)
                t = t[ok] / np.abs(t[ok])
                if t.size > 200:
                    out[f"{x}-{y}-{z}"] = dict(boxes=int(t.size), median_abs_deg=round(float(np.degrees(np.median(np.abs(np.angle(t * np.conj(t.mean())))))), 1))
    return out


def main(folder=None):
    days, got, maps = list(SCANS), {}, {}
    for d in days:
        strip(ITEM + SCANS[d], TILES)
    jobs = [(x, y) for i, x in enumerate(days) for y in days[i + 1:]]
    with ProcessPoolExecutor(2) as ex:
        for name, out, *m in ex.map(one, jobs, [folder] * len(jobs)):
            got[name], maps[name] = out, m
            print(name, json.dumps(out), flush=True)
    got["closure"] = closure(maps)
    print(json.dumps(got["closure"]))
    (OUT / "west_angelas.json").write_text(json.dumps(got, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
