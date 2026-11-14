# -*- coding: utf-8 -*-
"""
13_fig7_series.py -- Figure 7 icin saatlik yagis serilerini cikarir ve onbellege alir.

UC farkli tanim hesaplanir; hangisinin kullanilacagi bilincli bir secim olmali:

  (A) SABIT NOKTA : her semanin kendi "olay toplami en yuksek" grid noktasi bulunur,
                    seri O noktadan alinir.   <-- eski notebook'un yaptigi budur
  (B) DOMAIN MAX  : her saatte kutu icindeki EN YUKSEK saatlik yagis.
  (C) BOZKURT     : Bozkurt/Mamatlar olcerinin grid noktasi (gozlemle birebir
                    ayni konum -> en adil zamanlama karsilastirmasi).

Manuscript caption'i "domain-maximum hourly precipitation" diyor ama eski figur
(A) ile uretilmis. Bu tutarsizlik burada belgelenir.
"""
import os
import sys
import io
import json
from glob import glob

import numpy as np
import pandas as pd
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import ROOT, DATA, OBS
CAL = os.path.join(ROOT, "Calisma")
OUT = os.path.join(DATA, "fig7_series.json")

RUNS = {
    "MP6 (WSM6)":      "era5_micro6_sstoff",
    "MP8 (Thompson)":  "era5_micro8_sstoff",
    "MP9 (Milbrandt)": "era5_micro9_sstoff",
    "MP10 (Morrison)": "era5_micro10_sstoff",
    "MP28 (aerosol-aware Thompson)": "era5_micro28new_sstoff",
}

# Rev1 (2026-11-14): (A) noktasi artik KARA uzerinde, ruzgar ustu yamacta ve gozlenen
# maksimumun (Bozkurt/Devrekani) cevresinde aranir. Eski kutu (41.5-42.0N, 33.5-35.0E,
# kara+deniz) MP9 icin noktayi 34.65E'ye kaydiriyordu; Table 2'nin eski kutusu ise dort
# semada maksimumu denize (~35.5E) dusuruyordu. Eski onbellek: notes/fig7_series_OLDBOX.json
BOX = dict(lat=(41.7, 42.25), lon=(33.5, 34.5))     # + LANDMASK == 1
BOZKURT = (41.7947, 34.1275)


def times_of(nc):
    return ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]


def load(run):
    files = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
    ts, acc, LAT, LON = [], [], None, None
    for i, f in enumerate(files):
        nc = Dataset(f)
        ts += times_of(nc)
        acc.append(np.asarray(nc.variables["RAINC"][:]) +
                   np.asarray(nc.variables["RAINNC"][:]))
        if i == 0:
            LAT = np.asarray(nc.variables["XLAT"][0])
            LON = np.asarray(nc.variables["XLONG"][0])
            LM = np.asarray(nc.variables["LANDMASK"][0])
        nc.close()
    a = np.concatenate(acc, 0)
    h = np.diff(a, axis=0)
    h = np.where(h >= 0, h, 0.0)          # saatlik yagis, sol kenar etiketli
    return ts[:-1], h, a[-1] - a[0], LAT, LON, LM


if __name__ == "__main__":
    out = {}
    print(f"  {'sema':32s} {'tanim':10s} {'pik (mm/h)':>11s}  zaman")
    print("  " + "-" * 76)
    for name, run in RUNS.items():
        ts, h, tot, LAT, LON, LM = load(run)
        box = ((LAT >= BOX["lat"][0]) & (LAT <= BOX["lat"][1]) &
               (LON >= BOX["lon"][0]) & (LON <= BOX["lon"][1]) & (LM == 1))

        # (A) sabit nokta: olay toplami en yuksek grid
        iy, ix = np.unravel_index(np.argmax(np.where(box, tot, -1)), tot.shape)
        sA = h[:, iy, ix]

        # (B) her saatte kutu icindeki maksimum
        sB = np.where(box[None, :, :], h, -np.inf).reshape(h.shape[0], -1).max(1)

        # (C) Bozkurt olcerinin grid noktasi
        d = (LAT - BOZKURT[0]) ** 2 + (LON - BOZKURT[1]) ** 2
        by, bx = np.unravel_index(np.argmin(d), d.shape)
        sC = h[:, by, bx]

        out[name] = dict(
            times=ts,
            A=dict(series=sA.tolist(), lat=float(LAT[iy, ix]), lon=float(LON[iy, ix]),
                   j=int(iy), i=int(ix), total=float(tot[iy, ix]),
                   peak=float(sA.max()), peak_time=ts[int(np.argmax(sA))]),
            B=dict(series=sB.tolist(),
                   peak=float(sB.max()), peak_time=ts[int(np.argmax(sB))]),
            C=dict(series=sC.tolist(), lat=float(LAT[by, bx]), lon=float(LON[by, bx]),
                   peak=float(sC.max()), peak_time=ts[int(np.argmax(sC))]),
        )
        for tag in "ABC":
            d_ = out[name][tag]
            loc = f"  @ {d_['lat']:.3f}N {d_['lon']:.3f}E" if "lat" in d_ else ""
            print(f"  {name:32s} {tag:10s} {d_['peak']:11.1f}  {d_['peak_time']}{loc}")
        print()

    # gozlem
    c = pd.read_csv(os.path.join(OBS, "mgm_hourly_precip_high_impact_stations.csv"))
    c["dt"] = pd.to_datetime(c["datetime"])
    for st in ["BOZKURT/MAMATLAR KÖYÜ", "DEVRAKANİ/KUZ KÖYÜ"]:
        g = c[c.Istasyon_Adi == st]
        i = g.precip_mm.idxmax()
        print(f"  GOZLEM {st:24s} pik {g.loc[i,'precip_mm']:5.1f} mm/h @ {g.loc[i,'datetime']}")
        out.setdefault("_obs", {})[st] = dict(
            times=[str(x) for x in g.datetime], series=g.precip_mm.tolist(),
            peak=float(g.loc[i, "precip_mm"]), peak_time=str(g.loc[i, "datetime"]))

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(out, f)
    print(f"\n  kaydedildi -> {OUT}")
