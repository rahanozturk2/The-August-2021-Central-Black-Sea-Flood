# -*- coding: utf-8 -*-
"""
18_onoff.py -- Mountain-ON eksi Mountain-OFF fark alanlari (Fig. 12 verisi).

(a) olay toplam yagisi farki
(b) 3000 m AMSL'de dusey hiz farki, 11 Agu 10:00 UTC

Kontrol edilen iddialar (§3.3, paragraf 90-91):
  - "orographic enhancement factor exceeding 350 mm in the impact zone"
  - "rain shadow ... relative increase over the interior basin"
  - "maximum vertical velocity difference of dw = 14.46 m/s"

Eski figurdeki sunum sorunu: plot_delta_w_map.py'de renk siniri
  vlim = max(3.0, dom_p95)
yani 95. persentilden geliyor. Metin ise maksimumu aliniyor. Bu yuzden
figurun colorbar'i +-2.7 civarinda doyuyor ama metin 14.46 diyor.
"""
import os
import sys
import io
import json
from glob import glob

import numpy as np
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import CAL, DATA, OBS, IDEAL
OUT = os.path.join(DATA, "onoff.json")
ON, OFF = "era5_micro28new_sstoff", "era5_micro28_sstoff_mountainoff"
FILE = "wrfout_d02_2021-08-11_00_00_00"
WHEN = "2021-08-11 10:00:00"
ZTGT = 3000.0
BOX = dict(lat=(41.5, 42.0), lon=(33.0, 35.5))
G = 9.81


def times_of(nc):
    return ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]


def total(run):
    f = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))[-1]
    nc = Dataset(f)
    t = (np.asarray(nc.variables["RAINC"][-1]) +
         np.asarray(nc.variables["RAINNC"][-1]))
    nc.close()
    return t


def w_at(run, when, ztgt):
    nc = Dataset(os.path.join(CAL, run, FILE))
    k = times_of(nc).index(when)
    W = np.asarray(nc.variables["W"][k])
    PH = np.asarray(nc.variables["PH"][k])
    PHB = np.asarray(nc.variables["PHB"][k])
    LAT = np.asarray(nc.variables["XLAT"][0])
    LON = np.asarray(nc.variables["XLONG"][0])
    LM = np.asarray(nc.variables["LANDMASK"][0])
    HG = np.asarray(nc.variables["HGT"][0])
    nc.close()
    z = (PH + PHB) / G                       # staggered
    wm = 0.5 * (W[:-1] + W[1:])
    zm = 0.5 * (z[:-1] + z[1:])
    ny, nx = LAT.shape
    out = np.full((ny, nx), np.nan)
    for j in range(ny):
        for i in range(nx):
            col = zm[:, j, i]
            if ztgt < col[0] or ztgt > col[-1]:
                continue
            out[j, i] = np.interp(ztgt, col, wm[:, j, i])
    return out, LAT, LON, LM, HG


if __name__ == "__main__":
    # ---------- (a) yagis farki ----------
    pon, poff = total(ON), total(OFF)
    dp = pon - poff
    won, LAT, LON, LM, HG = w_at(ON, WHEN, ZTGT)
    woff, _, _, _, _ = w_at(OFF, WHEN, ZTGT)
    dw = won - woff

    box = ((LAT >= BOX["lat"][0]) & (LAT <= BOX["lat"][1]) &
           (LON >= BOX["lon"][0]) & (LON <= BOX["lon"][1]))

    print("=" * 74)
    print("(a) OLAY TOPLAM YAGISI FARKI  (ON - OFF)")
    print("=" * 74)
    i = np.unravel_index(np.nanargmax(dp), dp.shape)
    j = np.unravel_index(np.nanargmin(dp), dp.shape)
    print(f"  domain max : {dp[i]:+8.1f} mm @ {LAT[i]:.3f}N {LON[i]:.3f}E "
          f"({'kara' if LM[i] > .5 else 'deniz'})")
    print(f"  domain min : {dp[j]:+8.1f} mm @ {LAT[j]:.3f}N {LON[j]:.3f}E "
          f"({'kara' if LM[j] > .5 else 'deniz'})")
    kmax = np.unravel_index(np.nanargmax(np.where(LM > .5, dp, -9e9)), dp.shape)
    print(f"  KARA max   : {dp[kmax]:+8.1f} mm @ {LAT[kmax]:.3f}N {LON[kmax]:.3f}E")
    for th in (200, 300, 350, 400):
        print(f"    > {th} mm artis: {int(((dp > th) & (LM > .5)).sum()):5d} kara grid, "
              f"{int(((dp > th) & (LM < .5)).sum()):5d} deniz grid")
    neg = (dp < -50) & (LM > .5)
    print(f"  yagis golgesi (< -50 mm, kara): {int(neg.sum())} grid, "
          f"en dusuk {np.nanmin(dp[LM > .5]):+.1f} mm")
    if neg.any():
        print(f"    bu bolgenin enlem araligi {LAT[neg].min():.2f}-{LAT[neg].max():.2f}N, "
              f"ortalama arazi {HG[neg].mean():.0f} m")

    print("\n" + "=" * 74)
    print(f"(b) 3000 m AMSL'DE DUSEY HIZ FARKI  ({WHEN})")
    print("=" * 74)
    i = np.unravel_index(np.nanargmax(dw), dw.shape)
    j = np.unravel_index(np.nanargmin(dw), dw.shape)
    print(f"  domain max : {dw[i]:+7.2f} m/s @ {LAT[i]:.3f}N {LON[i]:.3f}E")
    print(f"  domain min : {dw[j]:+7.2f} m/s @ {LAT[j]:.3f}N {LON[j]:.3f}E")
    v = dw[np.isfinite(dw)]
    print(f"  |dw| p95={np.percentile(np.abs(v),95):.2f}  "
          f"p99={np.percentile(np.abs(v),99):.2f}  "
          f"p99.9={np.percentile(np.abs(v),99.9):.2f}  std={v.std():.2f}")
    b = dw[box & np.isfinite(dw)]
    print(f"  kutu ici   : max {b.max():+.2f}  min {b.min():+.2f}  "
          f"|dw| p99 {np.percentile(np.abs(b),99):.2f}")
    print(f"\n  >>> metindeki 14.46 m/s ile karsilastirma:")
    print(f"      domain max = {dw[i]:.2f}  |  kutu max = {b.max():.2f}  "
          f"|  |domain min| = {abs(dw[j]):.2f}")

    json.dump(dict(lat=LAT.tolist(), lon=LON.tolist(), land=LM.tolist(),
                   hgt=HG.tolist(), dprecip=dp.tolist(),
                   dw=np.where(np.isnan(dw), None, dw).tolist(), when=WHEN),
              open(OUT, "w", encoding="utf-8"))
    print(f"\n  kaydedildi -> {OUT}")
