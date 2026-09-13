# -*- coding: utf-8 -*-
"""
09_imerg_fix.py -- IMERG_WRFgrid_hourly.nc birim hatasinin dogrulanmasi ve
Table 2 skorlarinin duzeltilmis IMERG ile yeniden hesaplanmasi.

HATA: IMERG ham urununde 'precipitation' degiskeni **mm/hr** cinsinden bir ORANDIR
(30 dakikalik pencerede ortalama yagis siddeti). Saatlik BIRIKIM icin iki yarim
saatlik oranin ORTALAMASI alinmalidir. Mevcut .nc dosyasi bunlari TOPLAMIS,
dolayisiyla her deger gercek saatlik birikimin tam 2 katidir.

  dogru_birikim_mm = IMERG_WRFgrid_hourly.nc degeri * 0.5
"""
import os
import sys
import io
import glob
from collections import defaultdict

import numpy as np
import pandas as pd
import xarray as xr
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import ROOT, DATA, OBS
CAL = os.path.join(ROOT, "Calisma")
NCF = os.path.join(CAL, "IMERG_WRFgrid_hourly.nc")
D02 = os.path.join(CAL, "era5_micro28new_sstoff", "wrfout_d02_2021-08-11_00_00_00")

THRESH, ALPHA, EPS = 1.0, 0.25, 1e-9
BOX = dict(lat=(41.5, 42.25), lon=(33.0, 35.5))
WIN = ("2021-08-09T00", "2021-08-13T00")

RUNS = {"MP6 (WSM6)": "era5_micro6_sstoff", "MP8 (Thompson)": "era5_micro8_sstoff",
        "MP9 (Milbrandt)": "era5_micro9_sstoff", "MP10 (Morrison)": "era5_micro10_sstoff",
        "MP28 (Aerosol-aware)": "era5_micro28new_sstoff"}

# dogrulama noktalari: (ad, lat, lon, gun)
CHECKS = [("Bozkurt/Mamatlar", 41.7947, 34.1275, "20210811"),
          ("Devrekani", 41.7728, 34.0442, "20210810"),
          ("Ayancik", 41.9244, 34.5811, "20210811"),
          ("Sinop", 42.0299, 35.1541, "20210812")]


def grid():
    nc = Dataset(D02)
    LA = np.asarray(nc.variables["XLAT"][0])
    LO = np.asarray(nc.variables["XLONG"][0])
    nc.close()
    return LA, LO


def verify(LA, LO):
    print("=" * 82)
    print("1) BIRIM HATASI DOGRULAMASI  (ham HDF5 <-> .nc)")
    print("=" * 82)
    x = xr.open_dataset(NCF)["IMERG_precip_hourly"]
    print(f"  {'nokta':20s} {'gun':10s} {'ham dogru':>10s} {'.nc':>10s} {'oran':>7s}")
    print("  " + "-" * 62)
    ratios = []
    for name, la, lo, day in CHECKS:
        fs = sorted(glob.glob(os.path.join(CAL, "sat", f"3B-HHR-L*.3IMERG.{day}-*.HDF5")))
        d = Dataset(fs[0]); g = d.groups["Grid"]
        ilat = np.asarray(g.variables["lat"][:]); ilon = np.asarray(g.variables["lon"][:])
        d.close()
        iy = int(np.argmin(np.abs(ilat - la))); ix = int(np.argmin(np.abs(ilon - lo)))
        r = []
        for f in fs:
            d = Dataset(f)
            v = float(np.asarray(d.groups["Grid"].variables["precipitation"][0, ix, iy]))
            d.close()
            r.append(np.nan if v < -1000 else v)
        true_mm = np.nansum(r) * 0.5
        dd = (LA - la) ** 2 + (LO - lo) ** 2
        i, j = np.unravel_index(np.argmin(dd), dd.shape)
        ds = f"{day[:4]}-{day[4:6]}-{day[6:]}"
        nc_mm = float(np.nansum(x.sel(time=slice(ds + "T00", ds + "T23")).values[:, i, j]))
        ratios.append(nc_mm / true_mm if true_mm > 0 else np.nan)
        print(f"  {name:20s} {ds:10s} {true_mm:10.2f} {nc_mm:10.2f} {ratios[-1]:7.3f}")
    print(f"\n  >>> ortalama oran = {np.nanmean(ratios):.4f}  "
          f"(beklenen 2.000 -> duzeltme carpani 0.5)")
    x.close()
    return float(np.nanmean(ratios))


def gauge_check(LA, LO):
    print("\n" + "=" * 82)
    print("2) DUZELTME SONRASI: IMERG vs YAGIS OLCERLER")
    print("=" * 82)
    x = xr.open_dataset(NCF)["IMERG_precip_hourly"]
    tot = x.sel(time=slice(*WIN)).sum("time").values * 0.5      # DUZELTILMIS
    x.close()
    c = pd.read_csv(os.path.join(ROOT, "merged_obs_wrf_era5_micro28_sstoff.csv"))
    g = (c.groupby("Istasyon_Adi")
           .agg(lat=("Enlem", "first"), lon=("Boylam", "first"), obs=("precip_mm", "sum"))
           .sort_values("obs", ascending=False))
    print(f"  {'istasyon':24s} {'olcum':>8s} {'IMERG(duz)':>11s} {'oran':>7s}")
    print("  " + "-" * 54)
    rs = []
    for n, r in g.head(8).iterrows():
        dd = (LA - r.lat) ** 2 + (LO - r.lon) ** 2
        i, j = np.unravel_index(np.argmin(dd), dd.shape)
        rs.append(tot[i, j] / r.obs)
        print(f"  {n:24s} {r.obs:8.1f} {tot[i,j]:11.1f} {rs[-1]:7.2f}")
    allr = []
    for n, r in g.iterrows():
        if r.obs < 20:
            continue
        dd = (LA - r.lat) ** 2 + (LO - r.lon) ** 2
        i, j = np.unravel_index(np.argmin(dd), dd.shape)
        allr.append(tot[i, j] / r.obs)
    print(f"\n  ortanca oran (obs>20mm, {len(allr)} istasyon) = {np.nanmedian(allr):.2f}")
    print(f"  D02 icinde IMERG maksimumu = {np.nanmax(tot):.1f} mm")
    return tot


def scores(LA, LO, factor):
    print("\n" + "=" * 82)
    print(f"3) TABLE 2 SKORLARI -- IMERG x {factor} ile yeniden hesap")
    print("=" * 82)
    x = xr.open_dataset(NCF)["IMERG_precip_hourly"]
    GT = x["time"].values.astype("datetime64[s]")
    GV = np.asarray(x.values) * factor
    x.close()
    box = (LA >= BOX["lat"][0]) & (LA <= BOX["lat"][1]) & \
          (LO >= BOX["lon"][0]) & (LO <= BOX["lon"][1])
    out = {}
    print(f"  {'Scheme':22s} | {'Total(mm)':>10s} | {'POD':>7s} | {'FAR':>7s} | {'TSSa':>7s}")
    print("  " + "-" * 66)
    for name, run in RUNS.items():
        fs = sorted(glob.glob(os.path.join(CAL, run, "wrfout_d02*")))
        ts, acc = [], []
        for f in fs:
            nc = Dataset(f)
            ts += ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]
            acc.append(np.asarray(nc.variables["RAINC"][:]) + np.asarray(nc.variables["RAINNC"][:]))
            nc.close()
        a = np.concatenate(acc, 0)
        t = np.array(ts, dtype="datetime64[s]")
        dif = np.diff(a, axis=0)
        h = np.where(dif >= 0, dif, 0.0)
        _, iw, ig = np.intersect1d(t[:-1], GT, return_indices=True)
        W = (h[iw] >= THRESH).astype(np.int64)
        G = (GV[ig] >= THRESH).astype(np.int64)
        A = ((W == 1) & (G == 1)).sum(0); B = ((W == 1) & (G == 0)).sum(0)
        C = ((W == 0) & (G == 1)).sum(0); D = ((W == 0) & (G == 0)).sum(0)
        POD = A / (A + C + EPS); FAR = B / (A + B + EPS)
        TSS = POD - ALPHA * (B / (B + D + EPS))
        bm = lambda f: float(np.nanmean(np.where(box, f, np.nan)))
        vals = (float(np.max(np.where(box, a[-1], -1))), bm(POD), bm(FAR), bm(TSS))
        out[name] = vals
        print(f"  {name:22s} | {vals[0]:10.2f} | {vals[1]:7.3f} | {vals[2]:7.3f} | {vals[3]:7.3f}")
    return out


if __name__ == "__main__":
    LA, LO = grid()
    ratio = verify(LA, LO)
    gauge_check(LA, LO)
    old = scores(LA, LO, 1.0)
    new = scores(LA, LO, 0.5)
    print("\n" + "=" * 82)
    print("4) KARSILASTIRMA: hatali IMERG (x1) vs duzeltilmis (x0.5)")
    print("=" * 82)
    print(f"  {'Scheme':22s} | {'POD hatali->duz':>22s} | {'FAR':>22s} | {'TSSa':>22s}")
    print("  " + "-" * 96)
    for k in RUNS:
        o, n = old[k], new[k]
        print(f"  {k:22s} | {o[1]:9.3f} -> {n[1]:9.3f} | {o[2]:9.3f} -> {n[2]:9.3f} | "
              f"{o[3]:9.3f} -> {n[3]:9.3f}")
