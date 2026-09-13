# -*- coding: utf-8 -*-
"""
06_scores_matrix.py
Her *_scores.nc dosyasini TUM run klasorlerine karsi test eder.
Amac: (a) yontem dogrulamasi, (b) hangi skor dosyasi hangi run'dan geldi.
"""
import os, sys, io
from glob import glob
import numpy as np, xarray as xr
from netCDF4 import Dataset
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import CAL, DATA, OBS, IDEAL
GPM = os.path.join(CAL, "IMERG_WRFgrid_hourly.nc")
THRESH, ALPHA, EPS = 1.0, 0.25, 1e-9

SCORES = ["mp6_sstoff_scores.nc", "mp8_sstoff_scores.nc", "mp9_sstoff_scores.nc",
          "mp10_sstoff_scores.nc", "mp28new_sstoff_scores.nc", "mp28new_sston_scores.nc"]
RUNS = ["era5_micro6_sstoff", "era5_micro8_sstoff", "era5_micro9_sstoff",
        "era5_micro10_sstoff", "era5_micro28new_sstoff", "era5_micro28new_sston",
        "era5_micro28_sstoff_mountainoff", "era5_1008_micro9_sstoff"]

_g = xr.open_dataarray(GPM)
GT = _g["time"].values.astype("datetime64[s]"); GV = np.asarray(_g.values); _g.close()

cache = {}
def scores_of(run):
    if run in cache: return cache[run]
    files = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
    if not files: cache[run] = None; return None
    times, acc = [], []
    for f in files:
        nc = Dataset(f)
        times += ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]
        acc.append(np.asarray(nc.variables["RAINC"][:]) + np.asarray(nc.variables["RAINNC"][:]))
        nc.close()
    a = np.concatenate(acc, 0); t = np.array(times, dtype="datetime64[s]")
    h = np.where(np.diff(a, axis=0) >= 0, np.diff(a, axis=0), 0.0); t = t[:-1]
    _, iw, ig = np.intersect1d(t, GT, return_indices=True)
    W = (h[iw] >= THRESH).astype(np.int64); G = (GV[ig] >= THRESH).astype(np.int64)
    A = ((W == 1) & (G == 1)).sum(0); B = ((W == 1) & (G == 0)).sum(0)
    C = ((W == 0) & (G == 1)).sum(0); D = ((W == 0) & (G == 0)).sum(0)
    POD = A / (A + C + EPS); FAR = B / (A + B + EPS)
    cache[run] = (POD, FAR, POD - ALPHA * (B / (B + D + EPS)))
    return cache[run]

print("=" * 84)
print("SKOR DOSYASI  ->  KAYNAK RUN TARAMASI   (POD max|fark|)")
print("=" * 84)
for sc in SCORES:
    p = os.path.join(CAL, sc)
    if not os.path.exists(p): print(f"\n{sc}: yok"); continue
    ref = xr.open_dataset(p); rp = ref["POD"].values; ref.close()
    print(f"\n### {sc}   (ort POD = {np.nanmean(rp):.4f})")
    best = []
    for run in RUNS:
        r = scores_of(run)
        if r is None: continue
        d = float(np.nanmax(np.abs(rp - r[0])))
        best.append((d, run, float(np.nanmean(r[0]))))
    for d, run, mp in sorted(best):
        tag = "   <== KAYNAK" if d < 1e-9 else ""
        print(f"    {run:34s} POD max|d|={d:8.5f}  ortPOD={mp:.4f}{tag}")
