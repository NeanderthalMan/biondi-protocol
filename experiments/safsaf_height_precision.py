"""Could BIOMASS tell whether the echo in the buried channels comes from below the sand? Error only: the channels' own height is never computed.

Heights come from the low-resolution phase tables in the L1c files. The channel shapes are slid over the ground north of the channels, where they mean
nothing, and the height differences that appear there are the error.
    PYTHONPATH=.:experiments python experiments/safsaf_height_precision.py <folder with reference.npz> data/biomass_safsaf
"""
import glob, json, sys
from concurrent.futures import ProcessPoolExecutor
import netCDF4, numpy as np
from pyproj import Transformer
from scipy import ndimage as nd
from safsaf_reference import GRID, NX, NY, smooth
from safsaf_score import dark

H = 240                                  # rows of the channel zone, at the bottom of the grid
NORTH = slice(0, NY - H - 20)
trig = lambda inc, n: n * np.cos(inc) / np.sqrt(1 - (np.sin(inc) / n) ** 2)   # apparent over true depth, refractive index n


def gridded(path):
    tf = Transformer.from_crs(4326, 32635, always_xy=True)
    with netCDF4.Dataset(path) as d:
        if "interferometry" not in d.groups: return None
        g = d["geometry"]; F = lambda v: np.ma.filled(v[:], np.nan).astype("f8")
        x, y = tf.transform(F(g["longitude"]), F(g["latitude"]))
        kz, coh, ph, inc = F(d["coregistration/waveNumbers"]), F(d["interferometry/coherence"]), F(d["interferometry/interferogram"]), F(g["incidenceAngle"])
    i, j = np.floor((GRID.f - y) / 50), np.floor((x - GRID.c) / 50)
    ok = (i >= 0) & (i < NY) & (j >= 0) & (j < NX) & np.isfinite(ph) & np.isfinite(coh)
    k = (i[ok] * NX + j[ok]).astype(int)
    b = lambda v: nd.gaussian_filter(np.bincount(k, v[ok], NX * NY).reshape(NY, NX), 1.5)
    n = np.maximum(b(np.ones_like(x)), 1e-6)
    z = b(coh * np.cos(ph)) / n + 1j * b(coh * np.sin(ph)) / n
    return z, b(kz) / n, b(coh) / n, float(np.nanmedian(inc[ok]))


def height(got, wide):
    """Height against the surroundings (gaussian of `wide` cells), fitted over passes. Rows outside NORTH are blanked first."""
    num = den = 0
    for z, kz, coh, _ in got:
        z = z.copy(); z[NORTH.stop:] = 0
        ref = nd.gaussian_filter(z.real, wide) + 1j * nd.gaussian_filter(z.imag, wide)
        ph = np.angle(z * np.conj(ref)); w = coh ** 2 / np.maximum(1 - coh ** 2, 0.05)
        num = num + w * kz * ph; den = den + w * kz ** 2
    return num / den


def spread(h, mask):
    m0 = mask[-H:]; out = []; top = NORTH.stop - H
    for flip in (m0, m0[::-1], m0[:, ::-1], m0[::-1, ::-1]):
        for r in range(0, top + 1, 70):
            for c in range(0, NX, 58):
                m = np.roll(flip, c, 1); a = h[r:r + H]; out.append(np.nanmean(a[m]) - np.nanmean(a[~m]))
    return np.array(out)


if __name__ == "__main__":
    ref, src = sys.argv[1:3]
    L = dict(np.load(ref + "/reference.npz")); mask = dark(L); out = {}; Hs = {}
    with ProcessPoolExecutor(5) as ex:
        for k, t in (("asc", "_M03_"), ("desc", "_M06_")):
            Hs[k] = [g for g in ex.map(gridded, sorted(glob.glob(f"{src}/*{t}*.nc"))) if g]
    for k, got in Hs.items():
        inc = np.radians(got[0][3]); z = np.zeros_like(mask); z[-H:] = mask[-H:]
        out[k] = dict(passes=len(got), kz=[round(float(np.median(g[1][NORTH])), 3) for g in got], coherence_north=[round(float(np.median(g[2][NORTH])), 2) for g in got],
                      coherence_channels=[round(float(np.median(g[2][z])), 2) for g in got], apparent_over_true_depth=[round(float(trig(inc, n)), 2) for n in (1.6, 1.9)])
    # a known sinking planted under the channel shapes, on the blank ground
    P = np.zeros(mask.shape, bool); P[:H] = mask[-H:]; soft = nd.gaussian_filter(P.astype(float), 1.5)
    for k, got in Hs.items():
        f = lambda d: (lambda h: float(h[P[:H]].mean() - h[~P[:H]].mean()))(height([(z * np.exp(1j * kz * d * soft), kz, c, i) for z, kz, c, i in got], 40)[:H])
        out[k]["planted_-3_m_reads"] = round(f(-3.0) - f(0.0), 2)
        q = lambda c: np.mean([(1 - x ** 2) / x ** 2 for x in c]); out[k]["noise_in_channels_over_north"] = round(float(np.sqrt(q(out[k]["coherence_channels"]) / q(out[k]["coherence_north"]))), 1)
    dem = smooth(L["dem"], 1.5)
    for wide in (20, 40):
        h = {k: height(g, wide) for k, g in Hs.items()}; h["both"] = (h["asc"] + h["desc"]) / 2
        out[f"error_m_against_{2 * wide * 50 / 1000:g}_km"] = {k: dict(sd=round(float(np.std(s := spread(v, mask))), 2), worst=round(float(np.abs(s).max()), 2)) for k, v in h.items()}
        a, b = h["asc"][NORTH], h["desc"][NORTH]
        dl = (dem - nd.gaussian_filter(dem, wide))[NORTH]
        out[f"error_m_against_{2 * wide * 50 / 1000:g}_km"].update(two_directions_agree=round(float(np.corrcoef(a.ravel(), b.ravel())[0, 1]), 2), sd_per_place_m=[round(float(np.std(q)), 1) for q in (a, b)],
                                                                    follows_terrain=[round(float(np.corrcoef(q.ravel(), dl.ravel())[0, 1]), 2) for q in (a, b)])
    print(json.dumps(out, indent=1)); json.dump(out, open("experiments/out/safsaf_height_precision.json", "w"), indent=1)
