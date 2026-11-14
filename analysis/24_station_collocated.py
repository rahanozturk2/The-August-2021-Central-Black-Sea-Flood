# -*- coding: utf-8 -*-
"""
24_station_collocated.py -- Rev1 (Hakem 1, madde 5): istasyonla AYNI NOKTADA karsilastirma.

Her sema icin Bozkurt/Mamatlar ve Devrekani/Kuz olcerlerine en yakin grid noktasindaki
saatlik yagis (sol kenar etiketli: accum(t+1) - accum(t)), gozlemle birlikte.
Istatistikler: olay toplami (tum simulasyon), pencere (10 Agu 12 - 11 Agu 18 UTC) icinde
korelasyon, RMSE, toplam ve pik.
Cikti: notes/station_collocated.json
"""
import os, sys, io, json
from glob import glob
import numpy as np
import pandas as pd
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import ROOT, DATA, OBS
CAL = os.path.join(ROOT, "Calisma")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(DATA, "station_collocated.json")
RUNS = {
    "MP6 (WSM6)": "era5_micro6_sstoff",
    "MP8 (Thompson)": "era5_micro8_sstoff",
    "MP9 (Milbrandt)": "era5_micro9_sstoff",
    "MP10 (Morrison)": "era5_micro10_sstoff",
    "MP28 (aerosol-aware Thompson)": "era5_micro28new_sstoff",
}
GAUGES = {"Bozkurt": ("BOZKURT/MAMATLAR KÖYÜ", 41.7947, 34.1275),
          "Devrekani": ("DEVRAKANİ/KUZ KÖYÜ", 41.7728, 34.0442)}
WIN = ("2021-08-10 12:00", "2021-08-11 18:00")


def main():
    obs_csv = pd.read_csv(os.path.join(ROOT, "merged_obs_wrf_era5_micro28_sstoff.csv"))
    obs_csv["dt"] = pd.to_datetime(obs_csv["datetime"])
    out = {"_window": WIN}
    for g, (key, la, lo) in GAUGES.items():
        o = obs_csv[obs_csv.Istasyon_Adi == key].set_index("dt").precip_mm
        out[g] = {"obs": dict(times=[str(t) for t in o.index], series=o.tolist(),
                              total=float(o.sum()))}
    for name, run in RUNS.items():
        files = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
        nc = Dataset(files[0]); LAT = np.asarray(nc["XLAT"][0]); LON = np.asarray(nc["XLONG"][0]); nc.close()
        pts = {}
        for g, (key, la, lo) in GAUGES.items():
            d = (LAT - la) ** 2 + ((LON - lo) * np.cos(np.radians(la))) ** 2
            pts[g] = np.unravel_index(np.argmin(d), d.shape)
        ts, acc = [], {g: [] for g in GAUGES}
        for f in files:
            nc = Dataset(f)
            ts += ["".join(r.astype(str)).replace("_", " ") for r in nc["Times"][:]]
            for g, (j, i) in pts.items():
                acc[g].append(np.asarray(nc["RAINNC"][:, j, i] + nc["RAINC"][:, j, i]))
            nc.close()
        t = pd.to_datetime(ts[:-1])
        for g, (j, i) in pts.items():
            a = np.concatenate(acc[g]); h = np.clip(np.diff(a), 0, None)
            out[g][name] = dict(times=[str(x) for x in t], series=h.tolist(), total=float(a[-1] - a[0]),
                                j=int(j), i=int(i), lat=float(LAT[j, i]), lon=float(LON[j, i]))
    # istatistik
    w0, w1 = pd.Timestamp(WIN[0]), pd.Timestamp(WIN[1])
    for g in GAUGES:
        o = pd.Series(out[g]["obs"]["series"], index=pd.to_datetime(out[g]["obs"]["times"]))
        ow = o[(o.index >= w0) & (o.index <= w1)]
        out[g]["obs"].update(win_total=float(ow.sum()), peak=float(ow.max()), peak_time=str(ow.idxmax()))
        print(f"\n{g}: gozlem olay toplami {out[g]['obs']['total']:.1f} mm, pencere {ow.sum():.1f} mm, pik {ow.max():.1f} @ {ow.idxmax()}")
        print(f"  {'sema':32s} {'nokta':>16s} {'olay top.':>9s} {'pencere':>8s} {'r':>5s} {'RMSE':>5s} {'pik':>5s}  pik saati")
        for name in RUNS:
            s = pd.Series(out[g][name]["series"], index=pd.to_datetime(out[g][name]["times"]))
            idx = ow.index.intersection(s.index)
            r = float(np.corrcoef(s[idx], ow[idx])[0, 1])
            rmse = float(np.sqrt(((s[idx] - ow[idx]) ** 2).mean()))
            sw = s[idx]
            out[g][name].update(r=r, rmse=rmse, win_total=float(sw.sum()), peak=float(sw.max()),
                                peak_time=str(sw.idxmax()))
            d = out[g][name]
            print(f"  {name:32s} {d['lat']:.3f}N {d['lon']:.3f}E {d['total']:9.1f} {d['win_total']:8.1f} "
                  f"{r:5.2f} {rmse:5.1f} {d['peak']:5.1f}  {d['peak_time'][5:16]}")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(out, f)
    print(f"\nkaydedildi -> {OUT}")


if __name__ == "__main__":
    main()
