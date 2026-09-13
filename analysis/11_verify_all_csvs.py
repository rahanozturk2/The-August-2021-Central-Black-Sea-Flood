# -*- coding: utf-8 -*-
"""
11_verify_all_csvs.py -- bes semanin merged CSV'si kendi run'iyla tutuyor mu?

Taylor diyagramlari bu CSV'lerden uretiliyor. MP28'de bir CSV'nin diskteki hicbir
run ile tutmadigi tespit edilmisti; ayni kontrol bes sema icin de yapilir.

Iz olarak T2 kullanilir: birikimli degil, faz kaymasi yok, tam esitlik beklenir.
"""
import os
import sys
import io
from glob import glob

import numpy as np
import pandas as pd
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import ROOT, DATA, OBS
CAL = os.path.join(ROOT, "Calisma")

PAIRS = [
    ("MP6",  "merged_obs_wrf_era5_micro6_sstoff.csv",     "era5_micro6_sstoff"),
    ("MP8",  "merged_obs_wrf_era5_micro8_sstoff.csv",     "era5_micro8_sstoff"),
    ("MP9",  "merged_obs_wrf_era5_micro9_sstoff.csv",     "era5_micro9_sstoff"),
    ("MP10", "merged_obs_wrf_era5_micro10_sstoff.csv",    "era5_micro10_sstoff"),
    ("MP28", "merged_obs_wrf_era5_micro28_sstoff.csv",    "era5_micro28new_sstoff"),
    ("MP28*", "merged_obs_wrf_era5_micro28new_sstoff.csv", "era5_micro28new_sstoff"),
]


def times_of(nc):
    return ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]


def extract(run, stn):
    """Istasyon grid noktalarinda T2, 10 m ruzgar hizi ve saatlik yagis."""
    files = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
    nc = Dataset(files[0])
    LAT = np.asarray(nc.variables["XLAT"][0])
    LON = np.asarray(nc.variables["XLONG"][0])
    nc.close()

    idx = {}
    for sid, r in stn.iterrows():
        d = (LAT - r.wrf_lat) ** 2 + (LON - r.wrf_lon) ** 2
        iy, ix = np.unravel_index(np.argmin(d), d.shape)
        idx[sid] = (int(iy), int(ix))

    rows = []
    for f in files:
        nc = Dataset(f)
        ts = times_of(nc)
        T2 = nc.variables["T2"][:]
        U10 = nc.variables["U10"][:]
        V10 = nc.variables["V10"][:]
        RC = nc.variables["RAINC"][:]
        RN = nc.variables["RAINNC"][:]
        for sid, (iy, ix) in idx.items():
            t2 = np.asarray(T2[:, iy, ix]) - 273.15
            ws = np.hypot(np.asarray(U10[:, iy, ix]), np.asarray(V10[:, iy, ix]))
            ac = np.asarray(RC[:, iy, ix]) + np.asarray(RN[:, iy, ix])
            for k, t in enumerate(ts):
                rows.append((sid, t, float(t2[k]), float(ws[k]), float(ac[k])))
        nc.close()

    df = pd.DataFrame(rows, columns=["Istasyon_No", "datetime", "t2_x", "ws_x", "acc_x"])
    df = df.sort_values(["Istasyon_No", "datetime"])
    df["p_x"] = df.groupby("Istasyon_No")["acc_x"].diff()
    df.loc[df.p_x < 0, "p_x"] = 0.0
    return df


if __name__ == "__main__":
    ref = pd.read_csv(os.path.join(ROOT, PAIRS[0][1]))
    stn = ref.groupby("Istasyon_No").first()[["wrf_lat", "wrf_lon"]]

    cache = {}
    print("=" * 88)
    print("MERGED CSV -> RUN DOGRULAMASI  (iz: T2, tam esitlik beklenir)")
    print("=" * 88)
    print(f"  {'sema':6s} {'CSV':46s} {'T2 max|fark|':>13s}  sonuc")
    print("  " + "-" * 84)
    for tag, csv, run in PAIRS:
        p = os.path.join(ROOT, csv)
        if not os.path.exists(p):
            print(f"  {tag:6s} {csv:46s} {'dosya yok':>13s}")
            continue
        if run not in cache:
            cache[run] = extract(run, stn)
        c = pd.read_csv(p)[["Istasyon_No", "datetime", "t2m_wrf", "wspd_wrf", "precip_wrf"]]
        m = c.merge(cache[run], on=["Istasyon_No", "datetime"]).dropna(
            subset=["t2m_wrf", "t2_x"])
        d = (m.t2m_wrf - m.t2_x).abs().max()
        ok = "TUTUYOR" if d < 1e-3 else "TUTMUYOR  <-- kullanma"
        print(f"  {tag:6s} {csv:46s} {d:13.6f}  {ok}")
        dw = (m.wspd_wrf - m.ws_x).abs().max()
        print(f"  {'':6s} {'  (10 m ruzgar hizi kontrolu)':46s} {dw:13.6f}")
