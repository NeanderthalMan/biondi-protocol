"""Bir Safsaf control, step 2: the fixed rule in PREREG_safsaf.md. Takes maps on the reference grid.

    score(L, nisar={'asc': dB, 'desc': dB}, biomass={'asc': dB, 'desc': dB})
"""
import numpy as np
from safsaf_reference import NY, PIX, features, residual, smooth

ZONE = slice(NY - 240, NY)            # the southern 12 km, where the channels are
SHIFTS, LEAST = 300, int(2000 / PIX)  # shifted copies, moved at least 2 km


def corr(a, b, m=None):
    ok = np.isfinite(a) & np.isfinite(b) & (True if m is None else m)
    return float(np.corrcoef(a[ok], b[ok])[0, 1]) if ok.sum() > 500 else np.nan


def against_shifts(a, b, m=None):
    """Correlation in the zone, and the largest found when one map is slid along by 2 km or more."""
    a, b = a[ZONE], b[ZONE]; m = None if m is None else m[ZONE]
    rng = np.random.default_rng(1); h, w = a.shape; null = []
    while len(null) < SHIFTS:
        s = (int(rng.integers(h)), int(rng.integers(w)))
        if min(s[0], h - s[0]) < LEAST and min(s[1], w - s[1]) < LEAST: continue
        null.append(corr(a, np.roll(b, s, (0, 1)), None if m is None else m & np.roll(m, s, (0, 1))))
    return dict(r=round(corr(a, b, m), 3), largest_shifted=round(float(np.nanmax(null)), 3))


def dark(L):
    y = smooth(L["L_HH"], 1)
    return y < np.nanpercentile(y[ZONE], 30)


def beyond_L(L, pair, extra=()):
    """Do two viewing directions agree on structure in the dark channels that older radar, optical and terrain do not predict?"""
    f = features(L) + [smooth(L["L_HH"], 1), smooth(L["L_HV"], 1)] + [smooth(e, 1) for e in extra]
    a, b = (residual(smooth(pair[k], 1), f) for k in ("asc", "desc"))
    return against_shifts(a, b, dark(L))


def seen(L, pair):
    m = residual(smooth(np.mean([pair["asc"], pair["desc"]], 0), 1), features(L, False))
    return against_shifts(m, L["hidden_optical"])


def score(L, nisar=None, biomass=None):
    out = {}
    if nisar:
        out["A"] = seen(L, nisar); out["A"]["pass"] = bool(out["A"]["r"] >= 0.5 and out["A"]["r"] > out["A"]["largest_shifted"])
        out["yardstick"] = beyond_L(L, nisar)
    if biomass:
        out["B"] = seen(L, biomass); out["B"]["pass"] = bool(out["B"]["r"] >= 0.3 and out["B"]["r"] > out["B"]["largest_shifted"])
        c = out["C"] = beyond_L(L, biomass, tuple(nisar.values()))
        c["pass"] = bool(c["r"] >= 0.3 and c["r"] > c["largest_shifted"] and c["r"] > out["yardstick"]["r"])
    return out
