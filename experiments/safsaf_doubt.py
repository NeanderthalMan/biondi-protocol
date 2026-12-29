"""Bir Safsaf control, afterwards: can anything duller than depth explain score C? Not part of the fixed rule.
    PYTHONPATH=.:experiments python experiments/safsaf_doubt.py <folder>
"""
import json, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy import ndimage as nd
from safsaf_reference import features, residual, smooth
from safsaf_score import against_shifts, beyond_L, dark

D = sys.argv[1] if len(sys.argv) > 1 else "."
lin, db = lambda a: 10 ** (a / 10), lambda a: 10 * np.log10(np.maximum(a, 1e-9))


def load():
    return (dict(np.load(f"{D}/{n}.npz")) for n in ("reference", "nisar", "biomass"))


def blurred(a, s): return db(nd.gaussian_filter(lin(a), s))


def case(c):
    L, N, B = load(); ex = tuple(N.values()); P = {k: B[k] for k in ("asc", "desc")}
    kind, v = c
    if kind == "as scored": return c, beyond_L(L, P, ex)
    if kind == "NISAR blurred, passed off as BIOMASS":     # stretched to the BIOMASS contrast, own noise
        rng = np.random.default_rng(7); out = {}
        for k in P:
            z = blurred(N[k], v); st = np.nanstd(P[k]) / np.nanstd(z)
            out[k] = (z - np.nanmean(z)) * st + smooth(rng.normal(size=z.shape), 1) * 1.0
        return c, beyond_L(L, out, ex)
    if kind == "BIOMASS, with blurred L-band copies also known":
        f = features(L) + [smooth(e, 1) for e in (L["L_HH"], L["L_HV"]) + ex] + [blurred(e, s) for e in (N["asc"], N["desc"]) for s in v]
        a, b = (residual(smooth(P[k], 1), f) for k in ("asc", "desc")); return c, against_shifts(a, b, dark(L))
    if kind == "BIOMASS, linear fit on blurred copies inside the dark channels":
        m = dark(L); F = features(L) + [e for e in (L["L_HH"], L["L_HV"])] + [blurred(e, s) for e in ex for s in v]
        A = np.stack([smooth(f, 1)[m] for f in F] + [np.ones(m.sum())], 1); A = (A - A.mean(0)) / (A.std(0) + 1e-9); A[:, -1] = 1; r = []
        for k in ("asc", "desc"):
            y = smooth(P[k], 1); z = np.full(y.shape, np.nan); z[m] = y[m] - A @ np.linalg.lstsq(A, y[m], rcond=None)[0]; r.append(z)
        return c, against_shifts(*r, m)
    if kind.startswith("like for like"):                   # known: PALSAR, C band, optical, terrain, NISAR HH, each also blurred
        name, s = v; src = dict(BIOMASS=P, NISAR=N, NISAR_blurred={k: blurred(N[k], s) for k in P} if s else None)[name]
        m = dark(L); base = [L["L_HH"], L["L_HV"], N["wide"], L["C_vv"], L["C_vh"]]
        F = features(L) + base + [blurred(e, q) for e in base for q in (1, 2, 3, 5)]
        A = np.stack([smooth(f, 1)[m] for f in F] + [np.ones(m.sum())], 1); A = (A - A.mean(0)) / (A.std(0) + 1e-9); A[:, -1] = 1; r = []
        for k in ("asc", "desc"):
            y = smooth(src[k], 1); z = np.full(y.shape, np.nan); z[m] = y[m] - A @ np.linalg.lstsq(A, y[m], rcond=None)[0]; r.append(z)
        out = against_shifts(*r, m); out["left_over_dB"] = round(float(np.nanstd((r[0] + r[1]) / 2)), 2)
        out["share_of_variance"] = round(float(np.nanvar((r[0] + r[1]) / 2) / np.var(smooth((src["asc"] + src["desc"]) / 2, 1)[m])), 3); return c, out
    if kind == "split passes, same direction":
        z = [db(B["desc_each"][i::2].mean(0)) for i in (0, 1)]; return c, beyond_L(L, dict(asc=z[0], desc=z[1]), ex)


CASES = [("as scored", 0)] + [("NISAR blurred, passed off as BIOMASS", s) for s in (0.7, 1.5, 2.5)] + \
    [("BIOMASS, with blurred L-band copies also known", (1.5, 3)), ("BIOMASS, linear fit on blurred copies inside the dark channels", (1, 2, 3, 5)), ("split passes, same direction", 0)] + \
    [("like for like", v) for v in (("BIOMASS", 0), ("NISAR", 0), ("NISAR_blurred", 1.5), ("NISAR_blurred", 2.5))]

if __name__ == "__main__":
    out = []
    if len(sys.argv) > 2: CASES = [c for c in CASES if c[0] == sys.argv[2]]
    with ProcessPoolExecutor(4) as x:
        for c, r in x.map(case, CASES): print(c, r, flush=True); out.append(dict(case=c[0], setting=c[1], **r))
    if len(sys.argv) < 3: json.dump(out, open("experiments/out/safsaf_doubt.json", "w"), indent=1)
