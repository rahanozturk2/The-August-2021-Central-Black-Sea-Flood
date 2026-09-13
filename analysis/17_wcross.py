# -*- coding: utf-8 -*-
"""
17_wcross.py -- 34.32E boyunca dusey hiz kesiti: sayilarin dogrulanmasi.

Devir notu: "Mevcut versiyonlarda tutarsizlik var (bir figurde max 18 m/s,
baskasinda 7 m/s)". Burada gercek degerler cikarilir.

Manuscript §3.2 (paragraf 85-86) iddialari:
  - kiyi arayuzunde (41.9N) derin bir yukselici sutun
  - bu cekirdekte w > 5 m/s
  - 6 km'ye kadar ulasiyor
  - sirtin hemen guneyinde (41.7N) alcalma bolgesi
"""
import os
import sys
import io
import json

import numpy as np
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import CAL, DATA, OBS, IDEAL
OUT = os.path.join(DATA, "wcross.json")
FILE = "wrfout_d02_2021-08-11_00_00_00"
RUNS = {"ON": "era5_micro28new_sstoff", "OFF": "era5_micro28_sstoff_mountainoff"}

LON0 = 34.32
LAT_MIN, LAT_MAX = 41.0, 42.6
ZLEV = np.arange(0.0, 12001.0, 100.0)     # m AMSL
G = 9.81


def times_of(nc):
    return ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]


def section(run, when):
    nc = Dataset(os.path.join(CAL, run, FILE))
    ts = times_of(nc)
    k = ts.index(when)
    LAT = np.asarray(nc.variables["XLAT"][0])
    LON = np.asarray(nc.variables["XLONG"][0])
    j = int(np.argmin(np.abs(LON[LAT.shape[0] // 2, :] - LON0)))
    sel = np.where((LAT[:, j] >= LAT_MIN) & (LAT[:, j] <= LAT_MAX))[0]

    W = np.asarray(nc.variables["W"][k, :, sel, j])          # (z_stag, n)
    PH = np.asarray(nc.variables["PH"][k, :, sel, j])
    PHB = np.asarray(nc.variables["PHB"][k, :, sel, j])
    TH = np.asarray(nc.variables["T"][k, :, sel, j]) + 300.0
    V = np.asarray(nc.variables["V"][k, :, :, j])
    V = 0.5 * (V[:, sel] + V[:, sel + 1])
    hgt = np.asarray(nc.variables["HGT"][0, sel, j])
    lat = LAT[sel, j]
    nc.close()

    wm = 0.5 * (W[:-1] + W[1:])
    zs = (PH + PHB) / G
    zm = 0.5 * (zs[:-1] + zs[1:])

    nz, n = wm.shape
    Wi = np.full((len(ZLEV), n), np.nan)
    Ti = np.full((len(ZLEV), n), np.nan)
    Vi = np.full((len(ZLEV), n), np.nan)
    for i in range(n):
        m = ZLEV >= hgt[i]
        Wi[m, i] = np.interp(ZLEV[m], zm[:, i], wm[:, i])
        Ti[m, i] = np.interp(ZLEV[m], zm[:, i], TH[:, i])
        Vi[m, i] = np.interp(ZLEV[m], zm[:, i], V[:, i])
    return dict(lat=lat, hgt=hgt, w=Wi, th=Ti, v=Vi)


def report(tag, s):
    w = s["w"]
    lat, z = s["lat"], ZLEV
    iz, ix = np.unravel_index(np.nanargmax(w), w.shape)
    jz, jx = np.unravel_index(np.nanargmin(w), w.shape)
    print(f"\n  --- {tag} ---")
    print(f"    w maksimumu : {w[iz,ix]:+6.2f} m/s @ {lat[ix]:.3f}N, {z[iz]/1000:.2f} km")
    print(f"    w minimumu  : {w[jz,jx]:+6.2f} m/s @ {lat[jx]:.3f}N, {z[jz]/1000:.2f} km")
    # >5 m/s cekirdek
    core = w >= 5.0
    if core.any():
        zz, xx = np.where(core)
        print(f"    w >= 5 m/s  : {core.sum()} hucre, enlem {lat[xx].min():.2f}-"
              f"{lat[xx].max():.2f}N, yukseklik {z[zz].min()/1000:.1f}-"
              f"{z[zz].max()/1000:.1f} km")
    else:
        print(f"    w >= 5 m/s  : YOK  (maksimum {np.nanmax(w):.2f})")
    for thr in (3.0, 7.0, 10.0):
        c = w >= thr
        if c.any():
            zz, _ = np.where(c)
            print(f"    w >= {thr:4.1f} m/s: {int(c.sum()):4d} hucre, "
                  f"en yuksek {z[zz].max()/1000:.1f} km")
        else:
            print(f"    w >= {thr:4.1f} m/s: yok")
    # kiyi civari (41.85-41.95N) ve sirt guneyi (41.65-41.75N)
    for nm, (a, b) in {"kiyi arayuzu 41.85-41.95N": (41.85, 41.95),
                       "sirt guneyi 41.65-41.75N": (41.65, 41.75)}.items():
        m = (lat >= a) & (lat <= b)
        sub = w[:, m]
        print(f"    {nm}: w max {np.nanmax(sub):+.2f}, min {np.nanmin(sub):+.2f} m/s")


if __name__ == "__main__":
    WHEN = "2021-08-11 10:00:00"
    print(f"KESIT: {LON0}E, {LAT_MIN}-{LAT_MAX}N, {WHEN}")
    store = {}
    for tag, run in RUNS.items():
        s = section(run, WHEN)
        store[tag] = s
        report(tag, s)

    # ON - OFF farki
    d = store["ON"]["w"] - store["OFF"]["w"]
    iz, ix = np.unravel_index(np.nanargmax(np.abs(d)), d.shape)
    print(f"\n  --- ON - OFF (kesit boyunca) ---")
    print(f"    |dw| maksimumu : {d[iz,ix]:+.2f} m/s @ "
          f"{store['ON']['lat'][ix]:.3f}N, {ZLEV[iz]/1000:.2f} km")

    # zaman taramasi: kesit boyunca gunun her saatinde max w
    print(f"\n  --- ON: 11 Agustos boyunca kesit maksimumu ---")
    nc = Dataset(os.path.join(CAL, RUNS["ON"], FILE))
    ts = times_of(nc); nc.close()
    peak = []
    for t in ts:
        s = section(RUNS["ON"], t)
        peak.append((t, float(np.nanmax(s["w"])), float(np.nanmin(s["w"]))))
    for t, mx, mn in peak:
        if mx > 2.0:
            print(f"      {t[11:16]}  max {mx:+6.2f}  min {mn:+6.2f} m/s")
    best = max(peak, key=lambda r: r[1])
    print(f"    gun icinde en yuksek: {best[1]:.2f} m/s @ {best[0][11:16]}")

    json.dump(dict(zlev=ZLEV.tolist(), when=WHEN,
                   **{k: dict(lat=v["lat"].tolist(), hgt=v["hgt"].tolist(),
                              w=np.where(np.isnan(v["w"]), None, v["w"]).tolist(),
                              th=np.where(np.isnan(v["th"]), None, v["th"]).tolist())
                      for k, v in store.items()}),
              open(OUT, "w", encoding="utf-8"))
    print(f"\n  kaydedildi -> {OUT}")
