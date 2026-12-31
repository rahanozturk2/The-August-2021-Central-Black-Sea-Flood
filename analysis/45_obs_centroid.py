# -*- coding: utf-8 -*-
# EN: Precipitation centroid of IMERG and of both MP28 runs (Section 4.3).
"""45_obs_centroid.py -- Rev2: faz toplaminin centroid'i (Bolum 4.3 tanimi: tum kara,
esiksiz, yagis agirlikli ortalama enlem) IMERG icin; kontrol ve Mountain-OFF ayni kodla."""
import os, sys, json, numpy as np, xarray as xr
from glob import glob
from netCDF4 import Dataset
from paths import CAL, DATA, OBS, IDEAL; H = os.path.dirname(os.path.abspath(__file__)); T0, T1 = "2021-08-10_12:00:00", "2021-08-11_15:00:00"
def acc(run):
    g = {}
    for f in sorted(glob(os.path.join(CAL, run, "wrfout_d02*"))):
        nc = Dataset(f); T = ["".join(x.astype(str)) for x in nc["Times"][:]]
        for t in (T0, T1):
            if t in T: k = T.index(t); g[t] = np.asarray(nc["RAINNC"][k] + nc["RAINC"][k], dtype=float); L = [np.asarray(nc[v][0], dtype=float) for v in ("XLAT", "XLONG", "LANDMASK")]
        nc.close()
    return g[T1] - g[T0], *L
on, LAT, LON, LM = acc("era5_micro28new_sstoff"); off, _, _, LMo = acc("era5_micro28_sstoff_mountainoff"); land = LM == 1
im = xr.open_dataarray(os.path.join(DATA, "IMERG_LateRun_V07B_hourly_D02grid.nc")).sel(time=slice("2021-08-10T12", "2021-08-11T14")); print("IMERG saat", im.time.size, "land mask ayni", bool((LM == LMo).all())); io = np.asarray(im.sum("time"))
box = land & (LON >= 33) & (LON <= 35.5) & (LAT >= 41); inn = np.zeros_like(land); inn[25:-25, 25:-25] = True
out = {}
for m, M in (("tum kara", land), ("kara kutusu", box), ("kara, kenardan 25 nokta iceride", land & inn)):
    for n, P in (("ON", on), ("OFF", off), ("IMERG", io)):
        ok = M & np.isfinite(P); c = float((P[ok] * LAT[ok]).sum() / P[ok].sum()); lo = float((P[ok] * LON[ok]).sum() / P[ok].sum()); out[f"{m}|{n}"] = [round(c, 3), round(lo, 3), round(float(P[ok].sum()) / 1e6, 3)]
    a = out; print(m, {n: a[f"{m}|{n}"] for n in ("ON", "OFF", "IMERG")}, "IMERG-ON km", round((a[f"{m}|IMERG"][0] - a[f"{m}|ON"][0]) * 111, 1))
json.dump(out, open(os.path.join(DATA, "obs_centroid.json"), "w"), indent=1)
