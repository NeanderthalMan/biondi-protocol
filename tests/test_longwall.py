import numpy as np

from biondi import longwall


def grid(n=400, step=40.0):
    e = 770000 + step * np.arange(n)
    nn = 6610000 + step * np.arange(n)
    return np.meshgrid(e, nn)


def test_rect_mask_has_the_right_area_and_follows_the_azimuth():
    east, north = grid()
    m = longwall.rect_mask(east, north, (775000, 6615000), 0.0, (60, 500), 141)
    assert abs(m.sum() * 40 * 40 - 440 * 282) < 0.15 * 440 * 282
    # turned to point east, the long side runs along eastings
    m2 = longwall.rect_mask(east, north, (775000, 6615000), 90.0, (60, 500), 141)
    assert np.ptp(east[m2]) > np.ptp(north[m2])
    c = longwall.rect_centre((775000, 6615000), 90.0, (60, 500))
    assert c == (775280.0, 6615000.0) or np.allclose(c, (775280, 6615000))
    o = longwall.origin_for_centre(c, 90.0, (60, 500))
    assert np.allclose(o, (775000, 6615000))


def test_controls_avoid_the_excluded_box_and_stay_in_range():
    cs = longwall.control_centres((774600, 6616900), 500, 12000, (771500, 780500, 6615800, 6625500))
    assert len(cs) > 500
    for e, n in cs:
        assert np.hypot(e - 774600, n - 6616900) <= 12000
        assert not (771500 <= e <= 780500 and 6615800 <= n <= 6625500)
        assert e % 500 == 0 and n % 500 == 0


def simulate(drop, seed=0, noise=0.03):
    rng = np.random.default_rng(seed)
    east, north = grid()
    land = 0.35 + 0.25 * np.sin(east / 3000.0) * np.cos(north / 2500.0)
    base = land + noise * rng.standard_normal((14,) + east.shape)
    year = 0.02 * rng.standard_normal(east.shape)  # change that has nothing to do with mining
    mine = land + year + noise * rng.standard_normal((14,) + east.shape)
    origin, az, along, hw = (776000, 6617000), 3.5, (60, 500), 141
    tm = longwall.rect_mask(east, north, origin, az, along, hw)
    mine[:, tm] -= drop
    target = longwall.area_stats(base, mine, tm)
    controls = []
    for c in longwall.control_centres(longwall.rect_centre(origin, az, along), 500, 6000,
                                      (775000, 777000, 6616500, 6618000)):
        m = longwall.rect_mask(east, north, longwall.origin_for_centre(c, az, along), az, along, hw)
        s = longwall.area_stats(base, mine, m)
        if s:
            controls.append(s)
    return target, controls


def test_a_real_drop_passes_and_no_drop_fails():
    target, controls = simulate(0.15)
    r = longwall.score(target, controls)
    assert r["result"] == "pass" and r["p"] <= 0.05 and r["matched"] >= 30
    target, controls = simulate(0.0)
    assert longwall.score(target, controls)["result"] == "fail"


def test_false_alarm_rate_is_near_five_percent():
    hits = sum(longwall.score(*simulate(0.0, seed=s))["result"] == "pass" for s in range(60))
    assert hits <= 8


def test_too_few_controls_gives_no_result_and_gaps_are_rejected():
    target, controls = simulate(0.15)
    assert longwall.score(target, controls[:10])["result"] == "no result"
    east, north = grid(50)
    base = np.full((3,) + east.shape, np.nan)
    m = longwall.rect_mask(east, north, (770800, 6610800), 0.0, (0, 400), 150)
    assert longwall.area_stats(base, base, m) is None


def test_the_second_mine_keeps_the_rules_of_the_first():
    import json
    import pathlib
    d = pathlib.Path(__file__).parent.parent / "experiments" / "longwall"
    a, b = (json.loads((d / f"{s}.json").read_text()) for s in ("narrabri", "ulan"))
    assert all(a[k] == b[k] for k in ("alpha", "along_m", "job", "polarization"))
    assert all(a["controls"][k] == b["controls"][k] for k in a["controls"] if k != "exclude_box")
    from datetime import date
    for c in (a, b):
        for k in ("base_dates", "mine_dates"):
            t = [date.fromisoformat(x) for x in c[k]]
            assert len(t) == 15 and all((y - x).days == 12 for x, y in zip(t, t[1:]))
