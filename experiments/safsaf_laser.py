"""ICESat-2 ATL06 heights inside the Bir Safsaf grid, read piecewise from NASA (needs Earthdata login in ~/.netrc).
    PYTHONPATH=.:experiments python experiments/safsaf_laser.py <folder> <biomass folder>
"""
import glob, http.cookiejar, io, json, netrc, re, sys, base64, urllib.request as u
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor
import h5py, netCDF4, numpy as np
from pyproj import Transformer
from scipy.spatial import cKDTree
from safsaf_reference import GRID, NX, NY

UA, BLOCK = {"User-Agent": "ground-motion-research/1.0"}, 1 << 18


class Login(u.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, new):
        r = super().redirect_request(req, fp, code, msg, headers, new)
        if r and r.host == "urs.earthdata.nasa.gov":
            a = netrc.netrc().authenticators(r.host); r.add_unredirected_header("Authorization", "Basic " + base64.b64encode(f"{a[0]}:{a[2]}".encode()).decode())
        return r


class Remote(io.RawIOBase):
    def __init__(s, url):
        s.o = u.build_opener(u.HTTPCookieProcessor(http.cookiejar.CookieJar()), Login()); s.p, s.c, s.got = 0, {}, 0
        q = s.o.open(u.Request(url, headers={**UA, "Range": "bytes=0-0"}), timeout=60); s.n = int(q.headers["Content-Range"].split("/")[1]); s.url = q.geturl()
    def readable(s): return True
    def seekable(s): return True
    def seek(s, o, w=0): s.p = o + (0, s.p, s.n)[w]; return s.p
    def tell(s): return s.p
    def _block(s, b):
        if b not in s.c:
            for k in range(4):
                try: s.c[b] = s.o.open(u.Request(s.url, headers={**UA, "Range": f"bytes={b * BLOCK}-{min(s.n, (b + 1) * BLOCK) - 1}"}), timeout=60).read(); break
                except Exception:
                    if k == 3: raise
            s.got += len(s.c[b])
        return s.c[b]
    def readinto(s, buf):
        e = min(s.n, s.p + len(buf)); d = b"".join(s._block(b) for b in range(s.p // BLOCK, (e - 1) // BLOCK + 1)) if e > s.p else b""
        o = s.p % BLOCK; d = d[o:o + e - s.p]; buf[:len(d)] = d; s.p += len(d); return len(d)


def one(a):
    n, url = a; out = []
    try:
        r = Remote(url)
        with h5py.File(r, "r") as h:
            for q, b in enumerate(("gt1l", "gt1r", "gt2l", "gt2r", "gt3l", "gt3r")):
                if b not in h or "land_ice_segments" not in h[b]: continue
                g = h[b]["land_ice_segments"]; la = g["latitude"][:]; k = np.flatnonzero((la > 22.55) & (la < 22.94))
                if not k.size: continue
                k = slice(k[0], k[-1] + 1); lo, z, f = g["longitude"][k], g["h_li"][k], g["atl06_quality_summary"][k]
                ok = (f == 0) & (z < 1e4) & (lo > 29.1) & (lo < 29.5)
                out.append(np.stack([lo[ok], la[k][ok], z[ok], np.full(ok.sum(), n * 6 + q)], 1))
        return np.concatenate(out) if out else np.zeros((0, 4)), r.got, None
    except Exception as e:
        return np.zeros((0, 4)), 0, f"{url.split('/')[-1]}: {type(e).__name__} {e}"


if __name__ == "__main__":
    ref, src = sys.argv[1:3]
    q = "https://cmr.earthdata.nasa.gov/search/granules.json?short_name=ATL06&version=007&provider=NSIDC_CPRD&bounding_box=29.15,22.57,29.44,22.92&page_size=300"
    E = json.load(u.urlopen(u.Request(q, headers=UA), timeout=60))["feed"]["entry"]
    U = [[l["href"] for l in e["links"] if l["href"].startswith("https") and l["href"].endswith(".h5")][0] for e in E]
    with ProcessPoolExecutor(6) as ex: R = list(ex.map(one, enumerate(U)))
    bad = [r[2] for r in R if r[2]]; print(len(U), "files,", round(sum(r[1] for r in R) / 1e6), "MB read,", len(bad), "failed", bad[:2])
    P = np.concatenate([r[0] for r in R]); x, y = Transformer.from_crs(4326, 32635, always_xy=True).transform(P[:, 0], P[:, 1])
    k = (x > GRID.c) & (x < GRID.c + NX * 50) & (y < GRID.f) & (y > GRID.f - NY * 50); x, y, P = x[k], y[k], P[k]
    with netCDF4.Dataset(sorted(glob.glob(src + "/*_M03_C04_*.nc"))[0]) as d:     # the surface map ESA used
        g = d["geometry"]; a, b = Transformer.from_crs(4326, 32635, always_xy=True).transform(g["longitude"][:].filled(np.nan), g["latitude"][:].filled(np.nan)); z = g["height"][:].filled(np.nan)
    o = np.isfinite(a) & np.isfinite(z); dist, i = cKDTree(np.stack([a[o], b[o]], 1)).query(np.stack([x, y], 1), k=4); w = 1 / np.maximum(dist, 1)
    dem = (z[o][i] * w).sum(1) / w.sum(1); near = dist[:, 0] < 100
    np.savez_compressed(ref + "/laser.npz", x=x[near], y=y[near], h=P[near, 2], dem=dem[near], track=P[near, 3].astype(int)); print(int(near.sum()), "laser points in the grid")
