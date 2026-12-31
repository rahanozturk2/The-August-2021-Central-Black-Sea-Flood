# -*- coding: utf-8 -*-
# EN: MP28 aerosol and droplet number in both terrain runs (Section 2.3, Table S5).
"""48_aerosol_on_off.py -- Rev2: MP28 aerosol alanlari Mountain-ON ve Mountain-OFF'ta ne kadar farkli?
(A) baslangic (9 Agu 00 UTC), D02: deniz ve kara sutunlari, yer yakini, sutun (rho agirlikli), yuzey kaynagi.
(B) faz boyunca (10 Agu 12 - 11 Agu 15 UTC): akis yukarisi deniz (kiyidan >=30 km, 33.5-35.0E), alt 1655 m ort. QNWFA/QNIFA.
(C) faz boyunca bulutlu hucrelerde (QCLOUD>=1e-5) medyan damlacik sayisi, kara kutusu ve deniz kutusu."""
import os, json, numpy as np
from glob import glob
from netCDF4 import Dataset
from concurrent.futures import ProcessPoolExecutor
from scipy.ndimage import distance_transform_edt as edt
from paths import CAL, DATA, OBS, IDEAL; R = {"ON": "era5_micro28new_sstoff", "OFF": "era5_micro28_sstoff_mountainoff"}
def files(run):
    o = []
    for f in sorted(glob(os.path.join(CAL, run, "wrfout_d02*"))):
        n = Dataset(f); o += [("".join(x.astype(str)), f, k) for k, x in enumerate(n["Times"][:])]; n.close()
    return {t: (f, k) for t, f, k in o}
def rd(fk, vs):
    n = Dataset(fk[0]); d = {v: np.asarray(n[v][fk[1]]) for v in vs}; n.close(); return d
def col(d):
    zw = (d["PH"] + d["PHB"]) / 9.81; dz = np.diff(zw, axis=0); z = .5 * (zw[1:] + zw[:-1]); th = d["T"] + 300; p = d["P"] + d["PB"]
    rho = p / (287.04 * th * (p / 1e5) ** .2857 * (1 + .608 * d["QVAPOR"])); return zw, z, dz, rho
B = ["PH", "PHB", "T", "P", "PB", "QVAPOR", "QNWFA", "QNIFA"]
def hour(a):
    fk, sea, lb, sb = a; d = rd(fk, B + ["QCLOUD", "QNCLOUD"]); zw, z, dz, rho = col(d); ag = z - zw[0]; m = rho * dz * (ag <= 1655)
    r = {}
    for v in ("QNWFA", "QNIFA"): r[v] = float((d[v] * m)[:, sea].sum() / m[:, sea].sum())
    c = d["QCLOUD"] >= 1e-5
    for nm, k in (("kara", lb), ("deniz", sb)):
        s = c[:, k]; r["nc_" + nm] = (d["QNCLOUD"] * rho / 1e6)[:, k][s][::7].astype("f4")
    return r
if __name__ == "__main__":
    F = {k: files(v) for k, v in R.items()}; t0 = "2021-08-09_00:00:00"; out = {}
    S = {k: rd(F[k][t0], B + ["QNWFA2D", "HGT", "LANDMASK", "XLAT", "XLONG"]) for k in R}
    LAT, LON, L = S["ON"]["XLAT"], S["ON"]["XLONG"], S["ON"]["LANDMASK"] > .5; H = S["ON"]["HGT"]; C = {k: col(S[k]) for k in R}
    for v, bg in (("QNWFA", None), ("QNIFA", None)):
        a, b = S["ON"][v], S["OFF"][v]; print("==", v, "deniz: maks bagil fark %.2e" % np.abs(a[:, ~L] / b[:, ~L] - 1).max())
        bgv = min(a.min(), b.min()); ex = {k: ((S[k][v] - bgv) * C[k][3] * C[k][2]).sum(0) for k in R}; tot = {k: (S[k][v] * C[k][3] * C[k][2]).sum(0) for k in R}
        q = ex["ON"][L] / ex["OFF"][L]; hi = H[L] > 1000 - 25; w = tot["ON"][L].mean() / tot["OFF"][L].mean()
        print("  arka plan %.3g | en alt seviye ON/OFF ort %.3f min %.3f" % (bgv, (a[0][L] / b[0][L]).mean(), (a[0][L] / b[0][L]).min()))
        print("  sutun fazlasi ON/OFF: tum kara toplam orani %.3f | arazi<975 m %.3f | arazi>=975 m %.3f | kara payi >=975 m %.2f | min %.2f" % (ex["ON"][L].sum() / ex["OFF"][L].sum(), q[~hi].mean(), ex["ON"][L][hi].sum() / ex["OFF"][L][hi].sum(), hi.mean(), q.min()), "| toplam sutun orani %.3f" % w)
        zz = (1000, 1500, 2000, 3000, 4000); I = lambda k, h, m: np.array([np.interp(h, C[k][1][:, j, i], S[k][v][:, j, i]) for j, i in zip(*np.where(m))])
        sub = np.zeros_like(L); sub[::4, ::4] = 1; 
        for h in zz:
            m = L & sub & (H < h - 100); print("   %d m AMSL (yer ustunde kalan kara): ON %.3g OFF %.3g oran %.2f" % (h, I("ON", h, m).mean(), I("OFF", h, m).mean(), I("ON", h, m).mean() / I("OFF", h, m).mean()))
    e = S["ON"]["QNWFA2D"][L].sum() / S["OFF"]["QNWFA2D"][L].sum(); print("yuzey kaynagi QNWFA2D kara toplam ON/OFF %.3f, deniz %.4f" % (e, S["ON"]["QNWFA2D"][~L].sum() / S["OFF"]["QNWFA2D"][~L].sum()))
    ds = edt(~L); up = ~L & (ds >= 30) & (LON >= 33.5) & (LON <= 35.0) & (LAT <= 42.9); lb = L & (LAT >= 41) & (LON >= 33) & (LON <= 35.5); sb = ~L & (LON >= 33) & (LON <= 36)
    T = [t for t in sorted(F["ON"]) if "2021-08-10_12" <= t[:13] <= "2021-08-11_15"]; print(len(T), "saat, akis yukarisi nokta", up.sum())
    with ProcessPoolExecutor(8) as ex_: Z = {k: list(ex_.map(hour, [(F[k][t], up, lb, sb) for t in T])) for k in R}
    for v in ("QNWFA", "QNIFA"):
        a = np.array([x[v] for x in Z["ON"]]); b = np.array([x[v] for x in Z["OFF"]]); print("faz, akis yukarisi deniz alt 1655 m", v, "ON %.3g OFF %.3g oran %.3f | saatlik oran %.3f-%.3f" % (a.mean(), b.mean(), a.mean() / b.mean(), (a / b).min(), (a / b).max())); print("   ", (a / b).round(2)); out[v] = [a.tolist(), b.tolist()]
    for nm in ("kara", "deniz"):
        a, b = (np.concatenate([x["nc_" + nm] for x in Z[k]]) for k in ("ON", "OFF")); print("bulutlu hucre Nc medyan", nm, "ON %.1f OFF %.1f cm-3 (n %d, %d)" % (np.median(a), np.median(b), a.size, b.size)); out["nc_" + nm] = [float(np.median(a)), float(np.median(b))]
    json.dump(out, open(os.path.join(DATA, "aerosol_on_off.json"), "w"))
