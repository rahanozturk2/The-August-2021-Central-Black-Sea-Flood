# -*- coding: utf-8 -*-
# EN: Correlations and totals of the two precipitation episodes (Section 4.1.2).
"""
35_episode_r.py -- Rev1: Fig 7 serileri icin epizot bazinda korelasyon ve toplamlar.
E1 = 10 Ag 00:00-24:00 UTC, E2 = 11 Ag 00:00 - 13 Ag 00:00 UTC (11 ve 12 Ag).
Seriler sol kenar etiketli (fig07_hyetograph.py); zaman damgasiyla eslenir.
Karsilastirma icin Table 2 penceresi (10 Ag 12 - 11 Ag 18, 30 saat) de verilir.
Cikti: notes/episode_r.json
"""
import os, json
from paths import DATA
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(DATA, "fig7_series.json"), encoding="utf-8"))
OBS = {"Bozkurt": "BOZKURT/MAMATLAR KÖYÜ", "Devrekani": "DEVRAKANİ/KUZ KÖYÜ"}
WIN = {"E1 (10 Aug)": ("2021-08-10 00:00", "2021-08-11 00:00"),
       "E2 (11-12 Aug)": ("2021-08-11 00:00", "2021-08-13 00:00"),
       "Table 2 (10 Aug 12 - 11 Aug 18)": ("2021-08-10 12:00", "2021-08-11 18:00")}


def ser(times, vals):
    return pd.Series(np.asarray(vals, float), index=pd.to_datetime(times))


obs = {k: ser(D["_obs"][v]["times"], D["_obs"][v]["series"]) for k, v in OBS.items()}
out = {}
for w, (a, b) in WIN.items():
    out[w] = {}
    print(f"\n{w}")
    for k, o in obs.items():
        oo = o[(o.index >= a) & (o.index < b)]
        print(f"  gozlem {k:10s} toplam {oo.sum():6.1f} mm  (n={oo.notna().sum()})")
        out[w][f"obs_{k}"] = float(oo.sum())
    for name, v in D.items():
        if name == "_obs":
            continue
        m = ser(v["times"], v["A"]["series"])
        m = m[(m.index >= a) & (m.index < b)]
        row = dict(total=float(m.sum()))
        for k, o in obs.items():
            j = pd.concat([m, o], axis=1, join="inner").dropna()
            row[f"r_{k}"] = float(np.corrcoef(j.iloc[:, 0], j.iloc[:, 1])[0, 1])
            row[f"n_{k}"] = int(len(j))
        out[w][name.split()[0]] = row
        print(f"  {name.split()[0]:5s} toplam {row['total']:6.1f}  r Bozkurt {row['r_Bozkurt']:.2f}  "
              f"r Devrekani {row['r_Devrekani']:.2f}  (n={row['n_Bozkurt']})")
json.dump(out, open(os.path.join(DATA, "episode_r.json"), "w", encoding="utf-8"), indent=1)
