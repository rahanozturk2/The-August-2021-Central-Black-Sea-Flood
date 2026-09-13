# -*- coding: utf-8 -*-
"""
03_csv_provenance.py
Merged CSV'lerdeki precip_wrf/t2m_wrf sutunlarinin hangi run + hangi domainden
uretildigini tarar. Aday: 3 MP28 run x {d01,d02}.
Karsilastirma T2 uzerinden yapilir (yagis gibi birikimli/faz kaymali degil, en temiz iz).
"""
import os, sys, io
import numpy as np, pandas as pd
from netCDF4 import Dataset
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import ROOT, DATA, OBS
CAL  = os.path.join(ROOT, "Calisma")
RUNS = ["era5_micro28_sstoff", "era5_micro28new_sstoff",
        "era5_micro28new_sston", "era5_micro28_sstoff_mountainoff"]
CSVS = {"micro28":    "merged_obs_wrf_era5_micro28_sstoff.csv",
        "micro28new": "merged_obs_wrf_era5_micro28new_sstoff.csv"}

def times_of(nc):
    return ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]

def extract(run, dom, stn):
    """stn: DataFrame index=Istasyon_No, cols wrf_lat, wrf_lon -> T2 & saatlik yagis"""
    d = os.path.join(CAL, run)
    files = sorted(f for f in os.listdir(d) if f.startswith(f"wrfout_{dom}"))
    if not files: return None
    nc = Dataset(os.path.join(d, files[0]))
    LAT = nc.variables["XLAT"][0]; LON = nc.variables["XLONG"][0]; nc.close()
    idx = {}
    for sid, r in stn.iterrows():
        dd = (LAT - r.wrf_lat) ** 2 + (LON - r.wrf_lon) ** 2
        iy, ix = np.unravel_index(np.argmin(dd), dd.shape)
        idx[sid] = (int(iy), int(ix), float(np.sqrt(dd[iy, ix])))
    acc = {s: {"t": [], "a": [], "T2": []} for s in idx}
    for fn in files:
        nc = Dataset(os.path.join(d, fn))
        ts = times_of(nc)
        rc = nc.variables["RAINC"][:]; rn = nc.variables["RAINNC"][:]; t2 = nc.variables["T2"][:]
        for sid, (iy, ix, _) in idx.items():
            acc[sid]["t"].extend(ts)
            acc[sid]["a"].extend(np.asarray(rc[:, iy, ix]) + np.asarray(rn[:, iy, ix]))
            acc[sid]["T2"].extend(np.asarray(t2[:, iy, ix]))
        nc.close()
    rec = []
    for sid, v in acc.items():
        a = np.asarray(v["a"], float)
        h = np.diff(a, prepend=a[0]); h = np.where(h < 0, 0, h)
        for t, p, T in zip(v["t"], h, v["T2"]):
            rec.append((sid, t, float(p), float(T) - 273.15))
    mdist = np.mean([v[2] for v in idx.values()])
    return pd.DataFrame(rec, columns=["Istasyon_No","datetime","p_x","t2_x"]), mdist

print("="*92)
print("CSV PROVENANCE TARAMASI  (T2 = birincil iz, precip = ikincil)")
print("="*92)
for cname, cfile in CSVS.items():
    c = pd.read_csv(os.path.join(ROOT, cfile))
    stn = c.groupby("Istasyon_No").first()[["wrf_lat","wrf_lon"]]
    print(f"\n########## CSV: {cfile}  ({len(c)} satir, {len(stn)} istasyon)")
    print(f"{'run':34s} {'dom':4s} {'gridMesafe':>10s} {'T2 max|d|':>10s} {'T2 ort|d|':>10s} {'P max|d|':>9s} {'P ort|d|':>9s}")
    print("-"*92)
    for run in RUNS:
        for dom in ("d01","d02"):
            try:
                out = extract(run, dom, stn)
            except Exception as e:
                print(f"{run:34s} {dom:4s}  HATA {e}"); continue
            if out is None: continue
            x, mdist = out
            m = c.merge(x, on=["Istasyon_No","datetime"]).dropna(subset=["t2m_wrf","t2_x","precip_wrf","p_x"])
            if not len(m): continue
            dt = (m.t2m_wrf - m.t2_x).abs(); dp = (m.precip_wrf - m.p_x).abs()
            flag = "  <== ESLESME" if dt.max() < 0.05 else ""
            print(f"{run:34s} {dom:4s} {mdist:10.4f} {dt.max():10.4f} {dt.mean():10.4f} {dp.max():9.3f} {dp.mean():9.4f}{flag}")
