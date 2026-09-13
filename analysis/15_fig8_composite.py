# -*- coding: utf-8 -*-
"""
15_fig8_composite.py -- hidrometeor profilleri icin KOSULLU KOMPOZIT.

NEDEN: tek bir grid noktasinda tek bir anlik profil, konvektif hucreler saat-alti
olcekte gelip gittigi icin gurultudur. Pike gore hizalanmis karsilastirma bile
kararsiz cikti (graupel orani t+0'da 0.65, t+1'de 1.78, t+2'de 0.01).

YONTEM: analiz kutusu icinde, saatlik yagisi esigi asan TUM grid noktalarinin
profilleri ortak yukseklik seviyelerine interpole edilip ortalanir. Boylece
"yagis ureten konvektif sutun" icin sema basina tek, saglam bir profil elde edilir.

Esik ve zaman penceresi degistirilerek sonucun dayanikliligi test edilir.
"""
import os
import sys
import io
import json

import numpy as np
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import CAL, DATA, OBS, IDEAL
OUT = os.path.join(DATA, "fig8_composite.json")
FILE = "wrfout_d02_2021-08-11_00_00_00"

RUNS = {"MP28": "era5_micro28new_sstoff", "MP8": "era5_micro8_sstoff"}
SP = ["QCLOUD", "QRAIN", "QSNOW", "QGRAUP", "QICE"]
BOX = dict(lat=(41.5, 42.0), lon=(33.5, 35.0))

ZLEV = np.arange(0.5, 14.01, 0.25)          # ortak yukseklik gridi, km AMSL
WINDOWS = {"11 Ağu 04-14 UTC": (4, 14), "11 Ağu 06-12 UTC": (6, 12)}
THRESHOLDS = [5.0, 10.0, 20.0]


def load(run):
    nc = Dataset(os.path.join(CAL, run, FILE))
    LAT = np.asarray(nc.variables["XLAT"][0])
    LON = np.asarray(nc.variables["XLONG"][0])
    box = ((LAT >= BOX["lat"][0]) & (LAT <= BOX["lat"][1]) &
           (LON >= BOX["lon"][0]) & (LON <= BOX["lon"][1]))
    ys, xs = np.where(box)
    y0, y1, x0, x1 = ys.min(), ys.max() + 1, xs.min(), xs.max() + 1

    acc = (np.asarray(nc.variables["RAINC"][:, y0:y1, x0:x1]) +
           np.asarray(nc.variables["RAINNC"][:, y0:y1, x0:x1]))
    hourly = np.diff(acc, axis=0)                       # sol kenar etiketli
    hourly = np.where(hourly >= 0, hourly, 0.0)

    ph = np.asarray(nc.variables["PH"][:, :, y0:y1, x0:x1])
    phb = np.asarray(nc.variables["PHB"][:, :, y0:y1, x0:x1])
    zw = (ph + phb) / 9.81
    z = 0.5 * (zw[:, :-1] + zw[:, 1:]) / 1000.0         # (t, k, y, x) km

    p = (np.asarray(nc.variables["P"][:, :, y0:y1, x0:x1]) +
         np.asarray(nc.variables["PB"][:, :, y0:y1, x0:x1]))
    th = np.asarray(nc.variables["T"][:, :, y0:y1, x0:x1]) + 300.0
    T = th * (p / 1e5) ** (287.05 / 1004.5) - 273.15

    q = {s: np.asarray(nc.variables[s][:, :, y0:y1, x0:x1]) * 1000.0 for s in SP}
    nc.close()
    return hourly, z, T, q


def composite(hourly, z, T, q, hours, thr):
    """Esigi asan sutunlarin ortak yukseklik gridinde ortalamasi."""
    acc = {s: np.zeros_like(ZLEV) for s in SP}
    accT = np.zeros_like(ZLEV)
    n = 0
    for k in range(*hours):
        if k >= hourly.shape[0]:
            break
        sel = hourly[k] >= thr
        if not sel.any():
            continue
        ys, xs = np.where(sel)
        for yy, xx in zip(ys, xs):
            zc = z[k, :, yy, xx]
            for s in SP:
                acc[s] += np.interp(ZLEV, zc, q[s][k, :, yy, xx],
                                    left=np.nan, right=np.nan)
            accT += np.interp(ZLEV, zc, T[k, :, yy, xx], left=np.nan, right=np.nan)
            n += 1
    if n == 0:
        return None
    prof = {s: (acc[s] / n) for s in SP}
    Tm = accT / n
    zfr = float(np.interp(0.0, Tm[::-1], ZLEV[::-1]))
    return prof, Tm, zfr, n


if __name__ == "__main__":
    raw = {r: load(RUNS[r]) for r in RUNS}
    results = {}

    print("DAYANIKLILIK TESTI -- esik ve pencere degistirilerek\n")
    for wname, hrs in WINDOWS.items():
        for thr in THRESHOLDS:
            line = f"  {wname} | esik {thr:4.0f} mm/h |"
            vals = {}
            for r in RUNS:
                out = composite(*raw[r], hrs, thr)
                if out is None:
                    continue
                prof, Tm, zfr, n = out
                vals[r] = (np.nanmax(prof["QGRAUP"]), np.nanmax(prof["QSNOW"]),
                           np.nanmax(prof["QCLOUD"]), zfr, n)
                results[f"{wname}|{thr}|{r}"] = dict(
                    z=ZLEV.tolist(), n=n, z_freezing=zfr,
                    **{s: np.nan_to_num(prof[s]).tolist() for s in SP})
            if len(vals) == 2:
                g = vals["MP28"][0] / max(1e-9, vals["MP8"][0])
                c = vals["MP28"][2] / max(1e-9, vals["MP8"][2])
                sn = vals["MP28"][1] / max(1e-9, vals["MP8"][1])
                print(f"{line} n={vals['MP28'][4]:5d}/{vals['MP8'][4]:5d} | "
                      f"graupel {vals['MP28'][0]:.2f}/{vals['MP8'][0]:.2f}={g:4.2f}  "
                      f"cloud {vals['MP28'][2]:.2f}/{vals['MP8'][2]:.2f}={c:4.2f}  "
                      f"snow {vals['MP28'][1]:.2f}/{vals['MP8'][1]:.2f}={sn:4.2f}")

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(results, f)
    print(f"\nkaydedildi -> {OUT}")
