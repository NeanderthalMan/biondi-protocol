"""Bir Safsaf height test, the fixed rule in PREREG_safsaf_height.md.
    PYTHONPATH=.:experiments python experiments/safsaf_height.py <folder with reference.npz, laser.npz> data/biomass_safsaf
"""
import glob, json, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy import ndimage as nd
from safsaf_height_precision import H, gridded
from safsaf_reference import GRID, NX, NY
from safsaf_score import dark

WIDE, EDGE = 40, NY - H                   # 4 km surroundings; first row of the channel zone


def local(v, w, s=WIDE):
    """v minus the weighted mean of its surroundings."""
    ok = np.isfinite(v) & (w > 0); a, b = np.where(ok, v * w, 0), np.where(ok, w, 0)
    r = v - nd.gaussian_filter(a, s) / np.maximum(nd.gaussian_filter(b, s), 1e-9); r[~ok] = np.nan; return r


def height(got, side=0):
    """Fitted height against the surroundings, separately for the channel zone and the north. side: +1 or -1 keeps only passes with that sign of kz."""
    out = np.zeros((NY, NX))
    for part in (slice(0, EDGE), slice(EDGE, NY)):
        num = den = 0
        for z, kz, coh, _ in got:
            if side and np.sign(np.median(kz)) != side: continue
            z = z[part]; ref = nd.gaussian_filter(z.real, WIDE) + 1j * nd.gaussian_filter(z.imag, WIDE)
            c = coh[part]; w = c ** 2 / np.maximum(1 - c ** 2, 0.05)
            num = num + w * kz[part] * np.angle(z * np.conj(ref)); den = den + w * kz[part] ** 2
        out[part] = num / den
    return out


def diff(v, m):
    return float(np.nanmean(v[m]) - np.nanmean(v[~m]))


def laser_grid(P):
    """Laser minus surface map, median in each 50 m cell, and the track each cell came from."""
    i, j = ((GRID.f - P["y"]) // 50).astype(int), ((P["x"] - GRID.c) // 50).astype(int)
    d = P["h"] - P["dem"]; d = d - np.median(d); ok = np.abs(d) < 8
    k = (i * NX + j)[ok]; d, t = d[ok], P["track"][ok]; o = np.argsort(k); k, d, t = k[o], d[o], t[o]
    u, s = np.unique(k, return_index=True); g, tr = np.full(NY * NX, np.nan), np.full(NY * NX, -1)
    g[u] = [np.median(q) for q in np.split(d, s[1:])]; tr[u] = t[s]
    return g.reshape(NY, NX), tr.reshape(NY, NX)


def boot(f, tr, n=300):
    """Standard error from redrawing whole tracks."""
    rng = np.random.default_rng(0); u = np.unique(tr[tr >= 0]); r = []
    for _ in range(n):
        r.append(f(np.bincount(rng.choice(u, u.size), minlength=u.max() + 1)))
    return float(np.nanstd(r))


def judge(L, G, P):
    """G: {'asc': [...], 'desc': [...]} from gridded(); P: laser points."""
    m = dark(L); zone = np.zeros_like(m); zone[EDGE:] = True; g, tr = laser_grid(P)
    e = np.full_like(g, np.nan)
    for part in (slice(0, EDGE), slice(EDGE, NY)): e[part] = local(g[part], np.isfinite(g[part]).astype(float))
    ok = np.isfinite(e); out = {}
    # 1. surface map: is it wrong in the channels only?
    def S(c):
        w = c[tr] * ok * zone; return (e * w)[ok & m].sum() / w[ok & m].sum() - (e * w)[ok & ~m].sum() / w[ok & ~m].sum()
    one = np.ones(tr.max() + 1); out["surface"] = dict(m=round(S(one), 2), se=round(boot(S, tr), 2), cells_in_channels=int((ok & zone & m).sum()), tracks=int(np.unique(tr[ok & zone]).size))
    margin = abs(out["surface"]["m"]) + 2 * out["surface"]["se"]
    # 2. sign: does the radar follow real errors of the surface map in the north?
    H1 = {k: height(v) for k, v in G.items()}; both = (H1["asc"] + H1["desc"]) / 2
    def K(c, h=both):
        w = c[tr] * ok * ~zone; return (e * h * w)[ok].sum() / (e * e * w)[ok].sum()
    out["sign"] = dict(slope=round(K(one), 3), se=round(boot(K, tr), 3), each={k: round(K(one, h), 3) for k, h in H1.items()})
    t = out["sign"]["slope"] / out["sign"]["se"]; s = float(np.sign(t)) if abs(t) >= 3 and len({np.sign(v) for v in out["sign"]["each"].values()}) == 1 else np.nan
    # 3. the channels
    for k, v in G.items():
        north = [diff(H1[k][r:r + H], np.roll(q, c, 1)) for q in (m[EDGE:], m[EDGE:][::-1], m[EDGE:][:, ::-1]) for r in range(0, EDGE - H + 1, 70) for c in range(0, NX, 58)]
        d = s * diff(H1[k][EDGE:], m[EDGE:]); parts = [s * diff(height(v, q)[EDGE:], m[EDGE:]) for q in (1, -1)]
        out[k] = dict(m=round(d, 2), kz_plus=round(parts[0], 2), kz_minus=round(parts[1], 2), worst_north=round(float(np.abs(north).max()), 2))
        out[k]["below"] = bool(d + margin <= -0.5 and max(parts) < 0 and abs(d) > 2 * out[k]["worst_north"])
        out[k]["unsigned_m"] = round(abs(diff(H1[k][EDGE:], m[EDGE:])), 2)
    out["result"] = "no sign, no result" if np.isnan(s) else "surface map too uncertain" if margin > 1 else "below the sand" if out["asc"]["below"] and out["desc"]["below"] else "not shown"
    return out


def stacks(src):
    with ProcessPoolExecutor(5) as ex:
        return {k: [g for g in ex.map(gridded, sorted(glob.glob(f"{src}/*{t}*.nc"))) if g] for k, t in (("asc", "_M03_"), ("desc", "_M06_"))}


if __name__ == "__main__":
    ref, src = sys.argv[1:3]
    out = judge(dict(np.load(ref + "/reference.npz")), stacks(src), dict(np.load(ref + "/laser.npz")))
    print(json.dumps(out, indent=1)); json.dump(out, open("experiments/out/safsaf_height.json", "w"), indent=1)
