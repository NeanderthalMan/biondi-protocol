import json

import numpy as np
import pytest
import shapely

from biondi import velocity_field as vf
from experiments import opera


@pytest.fixture
def ss(monkeypatch):
    import sys
    monkeypatch.syspath_prepend("experiments")
    import salt_search
    return salt_search


def bowl(h, w, r, c, deep, wide, pixel):
    y, x = np.mgrid[:h, :w]
    return -deep * np.exp(-((y - r) ** 2 + (x - c) ** 2) * pixel ** 2 / (2 * wide ** 2))


def test_bowl_is_seen_where_it_is_and_slopes_are_not():
    v = np.mgrid[:120, :120][0] * .1 + bowl(120, 120, 70, 40, 30, 400, 90)
    s = -vf.against_ring(v.astype("f4"), 90, vf.SIZES[1])
    assert np.unravel_index(np.nanargmax(s), s.shape) == (70, 40)
    assert 12 < np.nanmax(s) < 30
    assert abs(s[20, 100]) < .2


def test_coarse_needs_a_quarter_measured():
    v = np.full((6, 6), np.nan, "f4")
    v[0, 0], v[3:, 3:] = 5, 2
    got = vf.coarse(v, 3)
    assert np.isnan(got[0, 0]) and got[1, 1] == 2


def test_lonlat_undoes_pixel(ss):
    rows, cols = range(1641, 1643), range(851, 853)
    lon, lat = ss.lonlat(20, 30, rows, cols)
    r, c = opera.pixel(lat, lon)
    assert abs(r - (rows[0] * 256 + 61.5)) < 1e-4 and abs(c - (cols[0] * 256 + 91.5)) < 1e-4


def fake(ss, monkeypatch, asc, desc):
    monkeypatch.setattr(ss.opera, "velocity", lambda way, rows, cols: {"asc": asc, "desc": desc}[way][:256 * len(rows), :256 * len(cols)])


def test_both_directions_must_see_it(ss, monkeypatch):
    area = shapely.box(-104.0, 32.1, -103.8, 32.3)
    n = 256 * 6
    deep = bowl(n, n, 500, 500, 40, 500, 32).astype("f4")
    flat = np.zeros((n, n), "f4")
    fake(ss, monkeypatch, deep, deep)
    one = ss.finds(ss.scene(area), [])[0]
    assert len(one) == 1 and one[0]["score"] > 12
    fake(ss, monkeypatch, deep, flat)
    assert ss.finds(ss.scene(area), [])[0] == []
    fake(ss, monkeypatch, deep, flat * np.nan)              # only one direction covers the region
    m = ss.scene(area)
    assert m["views"] == ["asc"] and len(ss.finds(m, [])[0]) == 1


def test_mapped_waste_is_dropped(ss, monkeypatch):
    n = 256 * 6
    deep = bowl(n, n, 500, 500, 40, 500, 32).astype("f4")
    fake(ss, monkeypatch, deep, deep)
    m = ss.scene(shapely.box(-104.0, 32.1, -103.8, 32.3))
    f = ss.finds(m, [])[0][0]
    good, dropped = ss.finds(m, [("landfill", shapely.Point(f["lon"] + .003, f["lat"]).buffer(.001))])
    assert good == [] and dropped[0]["why"] == ["landfill"]
    assert len(ss.finds(m, [("landfill", shapely.Point(f["lon"] + .01, f["lat"]).buffer(.001))])[0]) == 1


def test_only_names_and_areas_leave_the_sealed_file(ss, tmp_path):
    ring = [[0, 0], [1, 0], [1, 1], [0, 0]]
    (tmp_path / "s.json").write_text(json.dumps({"regions": [{"region": "Some Place", "area_wgs84": ring, "voids": [{"mine": "secret"}], "notes": "x"}]}))
    ss.strip(tmp_path / "s.json", tmp_path / "r.json")
    assert json.loads((tmp_path / "r.json").read_text()) == {"regions": [{"name": "some-place", "area_wgs84": ring}]}


def test_score_counts_right_false_left_out_and_idle(ss):
    import salt_score as sc
    x = np.linspace(-104, -103, 150)
    lon, lat = (a.ravel() for a in np.meshgrid(x, x + 136))
    point = lambda m, a, b, idle: {"mine": m, "idle_since": idle, "point_wgs84": [a, b], "radius_m": 50}
    region = {"region": "T", "utm_epsg": 32613, "area_wgs84": [[-104, 32], [-103, 32], [-103, 33], [-104, 33], [-104, 32]],
              "voids": [point("A", -103.5, 32.5, 1990), point("B", -103.3, 32.7, None), point("C", -103.8, 32.2, 2020)], "left_out": [point("sink", -103.1, 32.1, None)]}
    f = lambda a, b: {"lon": a, "lat": b, "score": 20}
    g = {"t": sc.Seen(lon, lat, sc.to_metres(region))}
    got = sc.score([region], {"t": [f(-103.5, 32.501), f(-103.3, 32.7), f(-103.8, 32.2), f(-103.1, 32.1), f(-103.6, 32.9)]}, g)
    assert (got["right"], got["false"], got["left_out"], got["mines"]) == (3, 1, 1, 3)
    assert got["idle_since_before_2016"] == ["A"] and got["pass"]
    assert not sc.score([region], {"t": [f(-103.6, 32.9)]}, g)["pass"]
    assert not sc.score([region], {"t": []}, g)["pass"]


def test_more_right_finds_on_one_mine_do_not_undo_a_pass(ss):
    import salt_score as sc
    x = np.linspace(-104, -103, 300)
    lon, lat = (a.ravel() for a in np.meshgrid(x, x + 136))
    box = lambda m, a, b: {"mine": m, "idle_since": None, "geometry_wgs84": {"type": "Polygon", "coordinates": [[[a, b], [a + .06, b], [a + .06, b + .05], [a, b + .05], [a, b]]]}}
    region = {"region": "T", "utm_epsg": 32613, "area_wgs84": [[-104, 32], [-103, 32], [-103, 33], [-104, 33], [-104, 32]],
              "voids": [box("A", -103.8, 32.2), box("B", -103.5, 32.5), box("C", -103.3, 32.8)], "left_out": []}
    spots = lambda n: [{"lon": v["geometry_wgs84"]["coordinates"][0][0][0] + .01 + .02 * (i % 3), "lat": v["geometry_wgs84"]["coordinates"][0][0][1] + .01 + .02 * (i // 3), "score": 20}
                       for v in region["voids"] for i in range(n)]
    for n in (1, 3, 5):
        assert sc.score([region], {"t": spots(n)}, {"t": sc.Seen(lon, lat, sc.to_metres(region))})["pass"], n


def test_ground_beside_mapped_waste_is_not_used_for_chance(ss, monkeypatch):
    n = 256 * 6
    fake(ss, monkeypatch, np.zeros((n, n), "f4"), np.zeros((n, n), "f4"))
    m = ss.scene(shapely.box(-104.0, 32.1, -103.8, 32.3))
    off = ss.near_waste(m, [("quarry", shapely.box(-103.91, 32.19, -103.90, 32.20))])
    km2 = off.sum() * m["pixel"] ** 2 / 1e6
    assert 1.9 < km2 < 2.4 and off[np.hypot(m["lon"] + 103.905, m["lat"] - 32.195) < .003].all()


def test_refused_tile_is_not_taken_for_an_empty_one(ss, monkeypatch, tmp_path):
    import urllib.error
    o = ss.opera
    monkeypatch.setattr(o, "ROOT", tmp_path)
    monkeypatch.setattr(o.time, "sleep", lambda s: None)
    code = [403]
    def refuse(*a, **k):
        raise urllib.error.HTTPError("u", code[0], "no", {}, None)
    monkeypatch.setattr(o.urllib.request, "urlopen", refuse)
    with pytest.raises(OSError):
        o.fetch("asc", 1, 1)
    code[0] = 404
    assert o.fetch("asc", 1, 1).read_bytes() == b""
