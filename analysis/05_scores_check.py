# -*- coding: utf-8 -*-
"""
05_scores_check.py
Table 2'nin girdisi olan mp28new_sstoff_scores.nc, MEVCUT era5_micro28new_sstoff
ciktisindan mi uretilmis? CELL 16 mantigini birebir yeniden kurar.
"""
import os, sys, io
from glob import glob
import numpy as np, xarray as xr
from netCDF4 import Dataset
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import CAL, DATA, OBS, IDEAL
GPM = os.path.join(CAL, "IMERG_WRFgrid_hourly.nc")
THRESH, ALPHA, EPS = 1.0, 0.25, 1e-9

CASES = [("mp28new_sstoff_scores.nc", "era5_micro28new_sstoff"),
         ("mp28new_sstoff_scores.nc", "era5_micro28_sstoff"),
         ("mp28new_sstoff_scores.nc", "era5_micro28new_sston")]


def wrf_hourly(run):
    files = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
    times, acc = [], []
    for f in files:
        nc = Dataset(f)
        times += ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]
        acc.append(np.asarray(nc.variables["RAINC"][:]) + np.asarray(nc.variables["RAINNC"][:]))
        nc.close()
    a = np.concatenate(acc, axis=0)
    t = np.array(times, dtype="datetime64[s]")
    # CELL 16: diff(dim=Time, label="lower") -> ileri fark, erken zamana etiketli
    h = np.diff(a, axis=0)
    h = np.where(h >= 0, h, 0.0)
    return t[:-1], h


for ref_name, run in CASES:
    ref = xr.open_dataset(os.path.join(CAL, ref_name))
    t, h = wrf_hourly(run)
    g = xr.open_dataarray(GPM)
    gt = g["time"].values.astype("datetime64[s]")
    common, iw, ig = np.intersect1d(t, gt, return_indices=True)
    W = (h[iw] >= THRESH).astype(np.int64)
    G = (np.asarray(g.values)[ig] >= THRESH).astype(np.int64)
    a_ = ((W == 1) & (G == 1)).sum(0); b_ = ((W == 1) & (G == 0)).sum(0)
    c_ = ((W == 0) & (G == 1)).sum(0); d_ = ((W == 0) & (G == 0)).sum(0)
    POD = a_ / (a_ + c_ + EPS); FAR = b_ / (a_ + b_ + EPS)
    TSS = POD - ALPHA * (b_ / (b_ + d_ + EPS))
    dp = np.abs(ref["POD"].values - POD); df = np.abs(ref["FAR"].values - FAR)
    dt_ = np.abs(ref["TSS_alpha"].values - TSS)
    print(f"\n### {ref_name}  <->  {run}   (ortak {len(common)} saat)")
    print(f"    POD max|d|={np.nanmax(dp):.6g}  FAR max|d|={np.nanmax(df):.6g}  TSS max|d|={np.nanmax(dt_):.6g}")
    print(f"    ref ort POD={float(ref['POD'].mean()):.4f} | yeniden hesap POD={POD.mean():.4f}")
    print(f"    >>> {'ESLESIYOR' if np.nanmax(dp) < 1e-6 else 'ESLESMIYOR'}")
    ref.close(); g.close()
