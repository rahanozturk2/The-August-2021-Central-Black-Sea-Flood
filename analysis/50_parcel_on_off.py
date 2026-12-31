# -*- coding: utf-8 -*-
# EN: Parcel diagnostics for Mountain-OFF and an independent check with a theta-e method (Section 4.3).
"""50_parcel_on_off.py -- 49'daki parsel hesabinin (a) Mountain-OFF icin tekrari, (b) bagimsiz kontrolu:
Bolton (1980) theta-e korunumu ile basinc koordinatinda ters cozum; LFC, CIN, CAPE karsilastirilir."""
import os, json, sys, importlib.util, numpy as np
from paths import DATA
from concurrent.futures import ProcessPoolExecutor
from netCDF4 import Dataset
from scipy.ndimage import distance_transform_edt as edt
from scipy.optimize import brentq
s = importlib.util.spec_from_file_location("m", os.path.join(os.path.dirname(os.path.abspath(__file__)), "49_bulk_n2_parcels.py")); m = importlib.util.module_from_spec(s); s.loader.exec_module(m)
RUN = {"ON": "era5_micro28new_sstoff", "OFF": "era5_micro28_sstoff_mountainoff"}
EP = {"1": ["2021-08-10_%02d:00:00" % h for h in range(16, 23)], "2": ["2021-08-11_%02d:00:00" % h for h in range(5, 12)]}
def the(T, p, r, TL): return T * (1e5 / p) ** (.2854 * (1 - .28 * r)) * np.exp((3376. / TL - 2.54) * r * (1 + .81 * r))
def bolton(z, th, p, q):
    b = z <= 500; th0, q0 = th[b].mean(), q[b].mean(); r0 = q0 / (1 - q0); zi = np.arange(z[0], 15000, 50.); pi = np.exp(np.interp(zi, z, np.log(p))); Te = np.interp(zi, z, th * (p / 1e5) ** .2857); qe = np.interp(zi, z, q); T0 = th0 * (pi[0] / 1e5) ** .2857
    e = pi[0] * r0 / (.622 + r0) / 100; TL = 2840. / (3.5 * np.log(T0) - np.log(e) - 4.805) + 55; E0 = the(T0, pi[0], r0, TL); B = np.zeros(len(zi)); lcl = None
    for i, P in enumerate(pi):
        T = th0 * (P / 1e5) ** .2857; w = r0
        if T <= TL:
            lcl = zi[i] if lcl is None else lcl; rs = lambda x: .622 * m.es(x) / (P - m.es(x)); T = brentq(lambda x: the(x, P, rs(x), x) - E0, 150, 320); w = rs(T)
        Tv = T * (1 + .608 * w / (1 + w)); Tve = Te[i] * (1 + .608 * qe[i]); B[i] = 9.81 * (Tv - Tve) / Tve
    k = next((i for i in range(len(zi)) if zi[i] >= lcl and (B[i:i + 20] > 0).all()), None); return (lcl, zi[k], np.clip(B[:k], None, 0).sum() * 50, np.clip(B[k:], 0, None).sum() * 50) if k is not None else (lcl, np.nan, np.nan, 0)
def hour(a):
    fk, pts, step = a; z, th, p, q, _ = m.rd(fk); P = [(z[:, y, x], th[:, y, x], p[:, y, x], q[:, y, x]) for y, x in pts]; return [m.parcel(*c) for c in P], [(m.parcel(*c), bolton(*c)) for c in P[::step]]
if __name__ == "__main__":
    F = {k: m.times(v) for k, v in RUN.items()}; n = Dataset(list(F["ON"].values())[0][0]); LAT, LON, LM = (np.asarray(n[v][0]) for v in ("XLAT", "XLONG", "LANDMASK")); n.close(); sea = LM < .5; sub = np.zeros_like(sea); sub[::5, ::5] = 1
    pts = list(zip(*np.where(sea & sub & (edt(sea) >= 30) & (LON >= 33.75) & (LON <= 34.75) & (LAT >= 42.2) & (LAT <= 42.6)))); out = {}
    jobs = [(r, e, t) for r in RUN for e in EP for t in EP[e]]
    with ProcessPoolExecutor(8) as ex: R = list(ex.map(hour, [(F[r][t], pts, 40) for r, e, t in jobs]))
    for r in RUN:
        for e in EP:
            a = np.array([x for (jr, je, _), z in zip(jobs, R) if jr == r and je == e for x in z[0]], float); f = lambda v: "%.0f (%.0f-%.0f)" % tuple(np.nanpercentile(v, [50, 25, 75])); out[r + e] = np.nanpercentile(a, [25, 50, 75], axis=0).tolist(); print(r, "epizot", e, "n", len(a), "LCL", f(a[:, 0]), "LFC", f(a[:, 1]), "CIN %.1f" % np.nanmedian(a[:, 2]), "CIN p10 %.1f" % np.nanpercentile(a[:, 2], 10), "CAPE", f(a[:, 3]))
    C = np.array([(x, y) for z in R for x, y in z[1]], float); print("bagimsiz kontrol n", len(C)); [print("  ", nm, "49: %.0f  Bolton: %.0f  en buyuk fark %.0f" % (np.nanmedian(C[:, 0, i]), np.nanmedian(C[:, 1, i]), np.nanmax(np.abs(C[:, 0, i] - C[:, 1, i])))) for i, nm in enumerate(("LCL", "LFC", "CIN", "CAPE"))]
    json.dump(out, open(os.path.join(DATA, "parcel_on_off.json"), "w"))
