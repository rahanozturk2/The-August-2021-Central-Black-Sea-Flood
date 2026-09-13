# -*- coding: utf-8 -*-
"""
02_csv_vs_wrfout.py
Iki MP28 CSV'sinden hangisi MEVCUT era5_micro28new_sstoff wrfout ciktisiyla
tutarli, onu belirler. Istasyon grid noktalarindan saatlik yagis cikarilir.
"""
import os, sys, io
import numpy as np, pandas as pd
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import ROOT, DATA, OBS
RUN  = os.path.join(ROOT, "Calisma", "era5_micro28new_sstoff")
CSVS = {"micro28":    os.path.join(ROOT, "merged_obs_wrf_era5_micro28_sstoff.csv"),
        "micro28new": os.path.join(ROOT, "merged_obs_wrf_era5_micro28new_sstoff.csv")}


def times_of(nc):
    return ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]


# --- istasyon grid indeksleri (CSV'deki wrf_lat/lon ile birebir) ---
ref = pd.read_csv(CSVS["micro28new"])
stn = ref.groupby("Istasyon_No").first()[["Istasyon_Adi", "wrf_lat", "wrf_lon"]]

f0 = sorted(f for f in os.listdir(RUN) if f.startswith("wrfout_d02"))
nc = Dataset(os.path.join(RUN, f0[0]))
LAT = nc.variables["XLAT"][0, :, :]; LON = nc.variables["XLONG"][0, :, :]
nc.close()

idx = {}
for sid, r in stn.iterrows():
    d = (LAT - r.wrf_lat) ** 2 + (LON - r.wrf_lon) ** 2
    iy, ix = np.unravel_index(np.argmin(d), d.shape)
    idx[sid] = (int(iy), int(ix))

# --- kumulatif yagis serisi ---
rows = {}
for fn in f0:
    nc = Dataset(os.path.join(RUN, fn))
    ts = times_of(nc)
    rc = nc.variables["RAINC"][:]; rn = nc.variables["RAINNC"][:]
    for sid, (iy, ix) in idx.items():
        rows.setdefault(sid, {"t": [], "a": []})
        rows[sid]["t"].extend(ts)
        rows[sid]["a"].extend(np.asarray(rc[:, iy, ix]) + np.asarray(rn[:, iy, ix]))
    nc.close()

rec = []
for sid, d in rows.items():
    a = np.asarray(d["a"], float)
    h = np.diff(a, prepend=a[0]); h = np.where(h < 0, 0, h)
    for t, v in zip(d["t"], h):
        rec.append((sid, t, float(v)))
wrf = pd.DataFrame(rec, columns=["Istasyon_No", "datetime", "precip_wrfout"])

print("=" * 78)
print("MEVCUT wrfout (era5_micro28new_sstoff) vs CSV DOSYALARI")
print("=" * 78)
for name, path in CSVS.items():
    c = pd.read_csv(path)[["Istasyon_No", "datetime", "precip_wrf"]]
    m = c.merge(wrf, on=["Istasyon_No", "datetime"])
    dif = (m.precip_wrf - m.precip_wrfout).abs()
    print(f"\n  {name:12s} eslesen satir = {len(m)}")
    print(f"      max|fark| = {dif.max():.6g}")
    print(f"      ort|fark| = {dif.mean():.6g}")
    print(f"      >0.01 mm farkli satir = {(dif > 0.01).sum()} ({100*(dif>0.01).mean():.1f}%)")
    print(f"      korelasyon = {np.corrcoef(m.precip_wrf, m.precip_wrfout)[0,1]:.6f}")
    print(f"      >>> {'UYUYOR (bu CSV bu run''dan)' if dif.max() < 0.05 else 'UYMUYOR (baska run''dan uretilmis)'}")
