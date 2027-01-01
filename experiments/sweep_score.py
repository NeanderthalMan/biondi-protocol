"""Scores the settings sweep by the rule in PREREG_sweep.md.
    python experiments/sweep_score.py motion FOLDER       step 1, planted motion on desert
    python experiments/sweep_score.py chambers FOLDER     step 2, needs step 1
"""
import itertools, json, pathlib, sys
import numpy as np
import sweep as S

OUT = pathlib.Path(__file__).parent / "out"
PARTS = ("along", "across", "both")
SCALES = list(itertools.product(("along", "elevation"), (.24, .30, .48)))
LABELS = (43., 21.5, -30.)                    # King's, Queen's and Subterranean chamber, metres above the pavement
TRIPLES = 2000
LOOKS = [(l, t) for l in range(len(S.LENGTHS)) for t in range(len(S.TAPERS))]


def load(folder, job, still):
    """Shift series in metres without the drift of the `still` stations; (spacing, window, tracker, centre, station, 2) and times."""
    with np.load(pathlib.Path(folder) / "out" / f"{job}.npz") as z:
        v, t = z["shift"], z["times"]
    v = v - np.median(v[..., still, :], axis=-2, keepdims=True)
    return v - v.mean(3, keepdims=True), t


def parts(v):
    """(3, centre, station) complex: along, across, both."""
    return np.stack([v[..., 0] + 0j, v[..., 1] + 0j, v[..., 0] + 1j * v[..., 1]])


def share(y, a):
    """Share of each series explained by the steering a, (..., centre, station)."""
    a = a - a.mean(-2, keepdims=True)
    return np.abs((a.conj() * y).sum(-2)) ** 2 / ((np.abs(a) ** 2).sum(-2) * (np.abs(y) ** 2).sum(-2) + 1e-30)


def motion(folder):
    """Share of the 48 shaken places found, per setting, amplitude and rate, at 5 percent false alarms."""
    dwell = float(np.load(pathlib.Path(folder) / f"desert-{S.TRAIN}.npz")["dwell"])
    found = np.full((len(LOOKS), len(S.SPACINGS), len(S.WINDOWS), len(S.TRACKERS), 3, len(S.AMPLITUDES), len(S.RATES)), np.nan)
    wave = lambda f, t: np.exp(2j * np.pi * f * t * dwell)[:, None]
    both = lambda y, f, t: share(y, wave(f, t)) + share(y, wave(-f, t))
    for n, (l, t) in enumerate(LOOKS):
        rest, times = load(folder, f"desert-{S.TRAIN}-{l}-{t}-still", slice(48, 64))
        for r, f in enumerate(S.RATES):
            for a in range(len(S.AMPLITUDES)):
                v, _ = load(folder, f"desert-{S.TRAIN}-{l}-{t}-{a}{r}", slice(48, 64))
                for j, w, k in S.SETTINGS:
                    if np.isnan(times[j, 0]): continue
                    y0, y = parts(rest[j, w, k][:, :48]), parts(v[j, w, k][:, :48])
                    null = np.concatenate([both(y0, f * q, times[j]) for q in (.8, .9, 1, 1.1, 1.25)], -1)
                    found[n, j, w, k, :, a, r] = (both(y, f, times[j]) > np.quantile(null, .95, axis=-1)[:, None]).mean(-1)
    return found


def name(i):
    n, j, w, k, c = i[:5]
    l, t = LOOKS[n]
    d = S.SPACINGS[j]
    s = [f"looks 1/{round(1 / S.LENGTHS[l])} of the pass", S.TAPERS[t], f"{d} look apart", f"window {S.WINDOWS[w][0]} x {S.WINDOWS[w][1]} m", S.TRACKERS[k], PARTS[c]]
    return ", ".join(s + ([f"{SCALES[i[5]][0]} axis, {SCALES[i[5]][1]} m"] if len(i) > 5 else []))


def beaten(folder, job, looks=None):
    """How many of its 32 neighbours each of the 41 places beats, at each of the three labels: (setting ..., scale, label, place)."""
    kind, date = job
    with np.load(pathlib.Path(folder) / f"khufu-{date}.npz") as z:
        grid, dwell, K = z["grid"], float(z["dwell"]), {g: z[g] for g in ("along", "elevation")}
    out = np.full((len(LOOKS), len(S.SPACINGS), len(S.WINDOWS), len(S.TRACKERS), 3, len(SCALES), 3, 41), np.nan, "f4")
    for n, (l, t) in enumerate(LOOKS):
        if looks is not None and n not in looks: continue
        v, times = load(folder, f"{kind}-{date}-{l}-{t}-still", slice(-32, None))
        for j in range(len(S.SPACINGS)):
            if np.isnan(times[j, 0]): continue
            steer = np.stack([[np.exp(1j * h / lam * np.stack([np.interp(times[j] * dwell, grid, q) for q in K[g][:, :1353].T], 1)) for h in LABELS] for g, lam in SCALES])
            for w in range(len(S.WINDOWS)):
                for k in range(len(S.TRACKERS)):
                    y = parts(v[j, w, k][:, :1353])
                    s = np.stack([share(p[None, None], steer) for p in y]).reshape(3, len(SCALES), 3, 41, 33)
                    out[n, j, w, k] = (s[..., 1:] < s[..., :1]).sum(-1)
    return out


def judge(train, transfer, copies, fixed, rng=np.random.default_rng(0)):
    """train, transfer[date]: from beaten(). copies: function of a setting -> total beaten on each motionless copy. fixed: setting chosen on desert, without scale."""
    pick = [np.array([0, 1, 2])] + [rng.choice(np.arange(3, 41), 3, False) for _ in range(TRIPLES)]
    total = lambda b, p: sum(b[..., i, q] for i, q in enumerate(p))        # of 96
    shape = train.shape[:6]
    best, carried, hill, base, hold = [], [], [], [], []
    for p in pick:
        t = total(train, p); i = np.unravel_index(np.nanargmax(t), shape); best.append(t[i])
        after = [total(b, p) for b in transfer]
        carried.append(min(a[i] for a in after))
        near = [i[:d] + (q,) + i[d + 1:] for d in range(6) for q in range(shape[d]) if q != i[d]]
        hill.append(np.nanmean([a[q] for a in after for q in near]))
        hold.append(max(min(b[tuple(fixed) + (s,)] for b in [t, *after]) for s in range(shape[5])))
        base.append(i)
    p = lambda v: float((1 + sum(x >= v[0] for x in v[1:])) / len(v))
    c = copies(base[0])
    out = dict(best_setting=name(base[0]), best_on_training=[float(best[0]), p(best)], carried=[float(carried[0]), p(carried)], similar_settings=[float(hill[0]), p(hill)],
               motionless_copies=[float(x) for x in c], settings_tried=int(np.isfinite(total(train, pick[0])).sum()), desert_setting=name(tuple(fixed)), desert_setting_on_all_scans=[float(hold[0]), p(hold)],
               solid_places_best_on_training=float(np.median(best[1:])))
    out["tuned_pass"] = bool(out["carried"][1] < .005 and out["similar_settings"][1] < .05 and carried[0] > max(c))
    out["desert_pass"] = bool(out["desert_setting_on_all_scans"][1] < .005)
    return out


if __name__ == "__main__":
    what, folder = sys.argv[1:3]
    if what == "motion":
        f = motion(folder); np.save(pathlib.Path(folder) / "motion.npy", f)
        m = f.mean((-1, -2)); order = np.argsort(np.where(np.isfinite(m), m, -1).ravel())[::-1]
        top = [np.unravel_index(o, m.shape) for o in order[:10]]
        out = dict(settings=int(np.isfinite(m).sum()), best=[int(x) for x in top[0]], top=[dict(setting=name(i), mean=round(float(m[i]), 3), found=np.round(f[i], 2).tolist()) for i in top], median=float(np.nanmedian(m)),
                   ever_80_percent={f"{a * 1e3:g} mm, {r:g} Hz": int((f[..., x, y] >= .8).sum()) for x, a in enumerate(S.AMPLITUDES) for y, r in enumerate(S.RATES)})
        json.dump(out, open(OUT / "sweep_motion.json", "w"), indent=1); print(json.dumps(out, indent=1))
    else:
        from concurrent.futures import ProcessPoolExecutor
        fixed = json.load(open(OUT / "sweep_motion.json"))["best"]
        with ProcessPoolExecutor(3) as ex: b = list(ex.map(beaten, [folder] * 3, [("khufu", d) for d in (S.TRAIN, *S.TRANSFER)]))
        def copies(i):
            l, t = LOOKS[i[0]]
            r = []
            for s in range(20):
                S.run(folder, f"copy{s}-{S.TRAIN}-{l}-{t}-still", i[1:4])
                q = beaten(folder, (f"copy{s}", S.TRAIN), {i[0]})[i]
                r.append(sum(q[x, x] for x in range(3)))
            return r
        out = judge(b[0], b[1:], copies, fixed); json.dump(out, open(OUT / "sweep_chambers.json", "w"), indent=1); print(json.dumps(out, indent=1))
