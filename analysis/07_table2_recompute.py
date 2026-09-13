# -*- coding: utf-8 -*-
"""
07_table2_recompute.py
Table 2'yi (max total precip, POD, FAR, TSS_alpha) bes MP semasi icin
DOGRUDAN mevcut wrfout ciktilarindan yeniden hesaplar.
Boylece diskte olmayan/karisan ara ciktilar devre disi kalir.
"""
import os, sys, io, json
from glob import glob
import numpy as np, xarray as xr
from netCDF4 import Dataset
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import CAL, DATA, OBS, IDEAL
GPM = os.path.join(CAL, "IMERG_WRFgrid_hourly.nc")
OUT = DATA
THRESH, ALPHA, EPS = 1.0, 0.25, 1e-9
BOX = dict(lat=(41.5, 42.25), lon=(33.0, 35.5))     # skor kutusu (CELL 149)

SCHEMES = {"MP6 (WSM6)": "era5_micro6_sstoff", "MP8 (Thompson)": "era5_micro8_sstoff",
           "MP9 (Milbrandt)": "era5_micro9_sstoff", "MP10 (Morrison)": "era5_micro10_sstoff",
           "MP28 (Thompson aerosol-aware)": "era5_micro28new_sstoff"}

_g = xr.open_dataarray(GPM)
GT = _g["time"].values.astype("datetime64[s]"); GV = np.asarray(_g.values); _g.close()

rows = []
for name, run in SCHEMES.items():
    files = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
    times, acc = [], []
    for f in files:
        nc = Dataset(f)
        times += ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]
        acc.append(np.asarray(nc.variables["RAINC"][:]) + np.asarray(nc.variables["RAINNC"][:]))
        if f is files[0]:
            LAT = np.asarray(nc.variables["XLAT"][0]); LON = np.asarray(nc.variables["XLONG"][0])
        nc.close()
    a = np.concatenate(acc, 0); t = np.array(times, dtype="datetime64[s]")
    dif = np.diff(a, axis=0); h = np.where(dif >= 0, dif, 0.0); t = t[:-1]

    box = (LAT >= BOX["lat"][0]) & (LAT <= BOX["lat"][1]) & \
          (LON >= BOX["lon"][0]) & (LON <= BOX["lon"][1])

    total = a[-1]                                   # olay toplami (mm)
    tmax_box = float(np.max(np.where(box, total, -1)))
    iy, ix = np.unravel_index(np.argmax(np.where(box, total, -1)), total.shape)

    _, iw, ig = np.intersect1d(t, GT, return_indices=True)
    W = (h[iw] >= THRESH).astype(np.int64); G = (GV[ig] >= THRESH).astype(np.int64)
    A = ((W == 1) & (G == 1)).sum(0); B = ((W == 1) & (G == 0)).sum(0)
    C = ((W == 0) & (G == 1)).sum(0); D = ((W == 0) & (G == 0)).sum(0)
    POD = A / (A + C + EPS); FAR = B / (A + B + EPS)
    TSS = POD - ALPHA * (B / (B + D + EPS))

    rows.append(dict(scheme=name, run=run,
                     max_total_precip_mm=round(tmax_box, 1),
                     max_lat=round(float(LAT[iy, ix]), 3), max_lon=round(float(LON[iy, ix]), 3),
                     POD=round(float(np.nanmean(np.where(box, POD, np.nan))), 3),
                     FAR=round(float(np.nanmean(np.where(box, FAR, np.nan))), 3),
                     TSS_alpha=round(float(np.nanmean(np.where(box, TSS, np.nan))), 3)))

hdr = f"{'Scheme':32s} | {'Max total (mm)':>14s} | {'POD':>6s} | {'FAR':>6s} | {'TSSa':>6s} | max @ (lat, lon)"
print("=" * len(hdr)); print("TABLE 2  (yeniden hesap, kaynak: mevcut wrfout_d02 + IMERG)")
print(f"box: lat {BOX['lat']}, lon {BOX['lon']} | esik {THRESH} mm/h | alpha {ALPHA}")
print("=" * len(hdr)); print(hdr); print("-" * len(hdr))
for r in rows:
    print(f"{r['scheme']:32s} | {r['max_total_precip_mm']:14.1f} | {r['POD']:6.3f} | "
          f"{r['FAR']:6.3f} | {r['TSS_alpha']:6.3f} | ({r['max_lat']}, {r['max_lon']})")

os.makedirs(OUT, exist_ok=True)
with open(os.path.join(OUT, "table2_recomputed.json"), "w", encoding="utf-8") as f:
    json.dump(rows, f, indent=2, ensure_ascii=False)
print(f"\nkaydedildi -> {os.path.join(OUT,'table2_recomputed.json')}")
