# -*- coding: utf-8 -*-
# EN: Verification of the 10-m wind direction (Fig. 6d). Needs the MGM records; the station pairs are not redistributed.
"""
34_wind_dir.py -- Rev1: 10 m ruzgar YONU dogrulamasi.

Merged CSV'lerde gozlenen yon (wdir_deg) var ama model yonu yok. Burada her sema icin
d02 wrfout'tan U10/V10 istasyonun en yakin grid noktasinda (CSV'deki wrf_lat/wrf_lon)
okunur, COSALPHA/SINALPHA ile yer koordinatina dondurulur ve meteorolojik yon hesaplanir.

Istatistik: gozlenen hiz >= 2 m/s olan saatler (durgun havada yon anlamsiz);
fark d = ((model - gozlem + 180) mod 360) - 180.
Cikti: notes/wind_dir_pairs.csv, notes/wind_dir_stats.json
"""
import os, json
from glob import glob
import numpy as np
import pandas as pd
from netCDF4 import Dataset

from paths import ROOT, DATA, OBS
CAL = os.path.join(ROOT, "Calisma")
HERE = os.path.dirname(os.path.abspath(__file__))
SCHEMES = {"MP6": ("merged_obs_wrf_era5_micro6_sstoff.csv", "era5_micro6_sstoff"),
           "MP8": ("merged_obs_wrf_era5_micro8_sstoff.csv", "era5_micro8_sstoff"),
           "MP9": ("merged_obs_wrf_era5_micro9_sstoff.csv", "era5_micro9_sstoff"),
           "MP10": ("merged_obs_wrf_era5_micro10_sstoff.csv", "era5_micro10_sstoff"),
           "MP28": ("merged_obs_wrf_era5_micro28_sstoff.csv", "era5_micro28new_sstoff")}
WIN = ("2021-08-09 00:00:00", "2021-08-13 00:00:00")
WS_MIN = 2.0


def model_series(run):
    U, V, T = [], [], []
    for f in sorted(glob(os.path.join(CAL, run, "wrfout_d02*"))):
        nc = Dataset(f)
        ca = np.asarray(nc["COSALPHA"][0]); sa = np.asarray(nc["SINALPHA"][0])
        u = np.asarray(nc["U10"][:]); v = np.asarray(nc["V10"][:])
        U.append(u * ca - v * sa); V.append(v * ca + u * sa)
        T += ["".join(r.astype(str)).replace("_", " ") for r in nc["Times"][:]]
        if not U[1:]:
            LAT = np.asarray(nc["XLAT"][0]); LON = np.asarray(nc["XLONG"][0])
        nc.close()
    return np.concatenate(U), np.concatenate(V), T, LAT, LON


def circ_stats(d):
    d = np.asarray(d, float)
    return dict(n=int(d.size), mae=float(np.abs(d).mean()),
                bias=float(np.degrees(np.arctan2(np.sin(np.radians(d)).mean(), np.cos(np.radians(d)).mean()))),
                within45=float(100 * (np.abs(d) <= 45).mean()))


def main():
    rows = []
    for sch, (csv, run) in SCHEMES.items():
        d = pd.read_csv(os.path.join(ROOT, csv))
        d = d[(d.datetime >= WIN[0]) & (d.datetime <= WIN[1])]
        U, V, T, LAT, LON = model_series(run)
        tix = {t: i for i, t in enumerate(T)}
        for sid, g in d.groupby("Istasyon_No"):
            g = g[g.wdir_deg.notna() & g.wspd_ms.notna()]
            if len(g) < 24:
                continue
            la, lo = g.wrf_lat.iloc[0], g.wrf_lon.iloc[0]
            iy, ix = np.unravel_index(np.argmin((LAT - la) ** 2 + (LON - lo) ** 2), LAT.shape)
            for _, r in g.iterrows():
                k = tix.get(r.datetime)
                if k is None:
                    continue
                u, v = U[k, iy, ix], V[k, iy, ix]
                rows.append(dict(scheme=sch, station=int(sid), name=r.Istasyon_Adi, datetime=r.datetime,
                                 wdir_obs=float(r.wdir_deg), wspd_obs=float(r.wspd_ms),
                                 wdir_wrf=float((270 - np.degrees(np.arctan2(v, u))) % 360),
                                 wspd_wrf=float(np.hypot(u, v)), wspd_csv=float(r.wspd_wrf)))
        print(sch, "tamam")
    P = pd.DataFrame(rows)
    P["diff"] = (P.wdir_wrf - P.wdir_obs + 180) % 360 - 180
    P.to_csv(os.path.join(DATA, "wind_dir_pairs.csv"), index=False)
    print("hiz kontrolu (wrfout vs CSV) maks fark:", float((P.wspd_wrf - P.wspd_csv).abs().max()))
    S = {}
    for sch, g in P.groupby("scheme"):
        gg = g[g.wspd_obs >= WS_MIN]
        S[sch] = dict(all=circ_stats(gg["diff"]), n_stations=int(gg.station.nunique()))
        for nm in ("TÜRKELİ", "İNEBOLU KAR"):
            S[sch][nm] = circ_stats(gg[gg.name == nm]["diff"])
        print(sch, S[sch])
    json.dump(S, open(os.path.join(DATA, "wind_dir_stats.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
