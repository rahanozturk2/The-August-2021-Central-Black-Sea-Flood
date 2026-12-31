# -*- coding: utf-8 -*-
# EN: Bulk and level-by-level N2 of the upstream air; LFC, CIN and CAPE of upstream parcels (Section 4.2).
"""49_bulk_n2_parcels.py -- Rev2.
(A) 34.32E kesiti (20 enlem x 96 saat) ve deniz alani: alt 1655 m'de katman N2 > 0 iken tek tek model seviyeleri arasi N2 <= 0 payi.
(B) akis yukarisi deniz (33.75-34.75E, 42.2-42.6N, kiyidan >= 30 km), iki epizot: alt 500 m karisik katman parselinin LCL, LFC, CIN, CAPE'i (sozde-adyabatik, sanal sicaklik)."""
import os, json, numpy as np
from glob import glob
from netCDF4 import Dataset
from scipy.ndimage import distance_transform_edt as edt
from paths import CAL, DATA, OBS, IDEAL; G, RD, CP, LV, EPS = 9.81, 287.04, 1005.7, 2.5e6, .622
es = lambda T: 611.2 * np.exp(17.67 * (T - 273.15) / (T - 29.65)); qs = lambda T, p: EPS * es(T) / (p - es(T))
def times(run):
    o = {}
    for f in sorted(glob(os.path.join(CAL, run, "wrfout_d02*"))):
        n = Dataset(f)
        for k, x in enumerate(n["Times"][:]): o["".join(x.astype(str))] = (f, k)
        n.close()
    return o
def rd(fk):
    n = Dataset(fk[0]); k = fk[1]; g = lambda v: np.asarray(n[v][k]); zw = (g("PH") + g("PHB")) / G; r = (.5 * (zw[1:] + zw[:-1]) - zw[0], g("T") + 300, g("P") + g("PB"), g("QVAPOR"), g("QCLOUD")); n.close(); return r
def parcel(z, th, p, q):
    """yukseklik z(m, yer ustu); alt 500 m karisik parsel"""
    b = z <= 500; th0, q0 = th[b].mean(), q[b].mean(); zi = np.arange(z[0], 15000, 50.); pi = np.exp(np.interp(zi, z, np.log(p))); Te = np.interp(zi, z, th * (p / 1e5) ** .2857); qe = np.interp(zi, z, q); Tve = Te * (1 + .608 * qe)
    T = th0 * (pi[0] / 1e5) ** .2857; Tp, qp, lcl = [], [], None
    for i in range(len(zi)):
        if i:
            if lcl is None: T = th0 * (pi[i] / 1e5) ** .2857
            else:
                w = qs(T, pi[i - 1]); T -= G * (1 + LV * w / (RD * T)) / (CP + LV ** 2 * w * EPS / (RD * T ** 2)) * 50.
        if lcl is None and q0 >= qs(T, pi[i]): lcl = zi[i]
        Tp.append(T); qp.append(q0 if lcl is None else qs(T, pi[i]))
    B = G * (np.array(Tp) * (1 + .608 * np.array(qp)) - Tve) / Tve
    if lcl is None: return np.nan, np.nan, np.nan, 0.
    a = zi >= lcl; pos = np.where(a & (B > 0))[0]
    if not len(pos): return lcl, np.nan, np.nan, 0.
    # LFC: ustunde kesintisiz (>=1000 m) pozitif kaldirma baslayan ilk seviye
    lfc = next((i for i in pos if (B[i:i + 20] > 0).all()), None)
    if lfc is None: return lcl, np.nan, np.nan, float((np.clip(B, 0, None) * 50)[a].sum())
    cape = float((np.clip(B[lfc:], 0, None) * 50).sum()); cin = float((np.clip(B[:lfc], None, 0) * 50).sum()); return lcl, zi[lfc], cin, cape
if __name__ == "__main__":
    F = times("era5_micro28new_sstoff"); n = Dataset(list(F.values())[0][0]); LAT, LON, LM = (np.asarray(n[v][0]) for v in ("XLAT", "XLONG", "LANDMASK")); n.close(); sea = LM < .5; ds = edt(sea)
    j = int(np.abs(LON[LAT.shape[0] // 2] - 34.32).argmin()); ii = [int(np.abs(LAT[:, j] - la).argmin()) for la in np.arange(41.95, 42.95, .05)]
    sub = np.zeros_like(sea); sub[::5, ::5] = 1; area = sea & sub & (LON >= 33.75) & (LON <= 34.75) & (LAT >= 41.9) & (LAT <= 42.9)
    ep = {"1. epizot": ["2021-08-10_%02d:00:00" % h for h in range(15, 23)], "2. epizot": ["2021-08-11_%02d:00:00" % h for h in range(4, 12)], "tepe 09": ["2021-08-11_09:00:00"]}
    up = sea & sub & (ds >= 30) & (LON >= 33.75) & (LON <= 34.75) & (LAT >= 42.2) & (LAT <= 42.6); print("parsel noktasi", up.sum(), "alan noktasi", area.sum())
    c = {"kesit": [0, 0, 0, 0], "alan": [0, 0, 0, 0]}; low = []; P = {k: [] for k in ep}
    for t, fk in F.items():
        if t >= "2021-08-13": continue
        z, th, p, q, qc = rd(fk)
        for nm, sl in (("kesit", (slice(None), ii, j)), ("alan", (slice(None), area))):
            Z, TH = z[sl], th[sl]; dz = np.diff(Z, axis=0); lv = (Z[1:] <= 1655); n2 = np.diff(TH, axis=0) / dz; a = np.diff(TH, axis=0) <= 0
            c[nm][0] += int((a & lv).sum()); c[nm][1] += int(lv.sum()); c[nm][2] += int((a & lv).any(0).sum()); c[nm][3] += Z.shape[1]
            if nm == "kesit": low += list(Z[1:][a & lv])
        for k, T in ep.items():
            if t in T: P[k] += [parcel(z[:, y, x], th[:, y, x], p[:, y, x], q[:, y, x]) + (float((qc[:, y, x] >= 1e-5)[z[:, y, x] < 3000].any()),) for y, x in zip(*np.where(up))]
    for k, v in c.items(): print(k, "seviye cifti N2<=0: %d/%d (%.1f%%); en az bir boyle cift olan hucre %.0f%%" % (v[0], v[1], 100 * v[0] / v[1], 100 * v[2] / v[3]))
    print("   bu ciftlerin ust yuksekligi (m): med %.0f p90 %.0f maks %.0f" % (np.median(low), np.percentile(low, 90), np.max(low)))
    out = {"n2": c}
    for k, v in P.items():
        a = np.array(v, float); m = lambda x: "%.0f (%.0f-%.0f)" % tuple(np.nanpercentile(x, [50, 25, 75])); print(k, "n", len(a), "LCL", m(a[:, 0]), "LFC", m(a[:, 1]), "CIN", m(a[:, 2]), "CAPE", m(a[:, 3]), "| LFC yok %.0f%%, LFC<1655 m %.0f%%, bulutlu %.0f%%" % (100 * np.isnan(a[:, 1]).mean(), 100 * (a[:, 1] < 1655).mean(), 100 * a[:, 4].mean())); out[k] = np.nanpercentile(a[:, :4], [25, 50, 75], axis=0).tolist()
    json.dump(out, open(os.path.join(DATA, "bulk_n2_parcels.json"), "w"))
