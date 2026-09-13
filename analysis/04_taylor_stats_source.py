# -*- coding: utf-8 -*-
"""
04_taylor_stats_source.py
ciktilar/statistics_mp28newsstoff.csv (Taylor diyagramlarinin girdisi)
hangi merged CSV'den uretilmis? Notebook CELL 167 ile birebir yeniden hesaplar.
"""
import os, sys, io
import numpy as np, pandas as pd
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import ROOT, DATA, OBS
REF  = os.path.join(ROOT, "Calisma", "ciktilar", "statistics_mp28newsstoff.csv")
CSVS = {"micro28":    "merged_obs_wrf_era5_micro28_sstoff.csv",
        "micro28new": "merged_obs_wrf_era5_micro28new_sstoff.csv"}


def stats(obs, mod):
    obs = np.asarray(obs, float); mod = np.asarray(mod, float)
    v = np.isfinite(obs) & np.isfinite(mod)
    if v.sum() == 0:
        return dict.fromkeys(["corr", "std_obs", "std_mod"], np.nan)
    o, m = obs[v], mod[v]
    return {"corr": np.corrcoef(o, m)[0, 1], "std_obs": np.std(o), "std_mod": np.std(m)}


def build(path):
    d = pd.read_csv(path)
    rec = []
    for sid, g in d.groupby("Istasyon_No"):
        r = {"Istasyon_No": sid}
        for tag, oc, mc in (("t2m", "temp_C", "t2m_wrf"),
                            ("wspd", "wspd_ms", "wspd_wrf"),
                            ("precip", "precip_mm", "precip_wrf")):
            s = stats(g[oc], g[mc])
            r[f"corr_{tag}"] = s["corr"]
            r[f"std_obs_{tag}"] = s["std_obs"]
            r[f"std_mod_{tag}"] = s["std_mod"]
        rec.append(r)
    return pd.DataFrame(rec).sort_values("Istasyon_No").reset_index(drop=True)


ref = pd.read_csv(REF).sort_values("Istasyon_No").reset_index(drop=True)
cols = [c for c in ref.columns if c.startswith(("corr_", "std_obs_", "std_mod_")) and not c.endswith("_norm")]

print("=" * 78)
print("TAYLOR GIRDISI: ciktilar/statistics_mp28newsstoff.csv")
print(f"  {len(ref)} istasyon | ortalama corr_t2m={ref.corr_t2m.mean():.4f} "
      f"corr_precip={ref.corr_precip.mean():.4f}")
print("=" * 78)

for name, f in CSVS.items():
    got = build(os.path.join(ROOT, f))
    m = ref.merge(got, on="Istasyon_No", suffixes=("_ref", "_got"))
    worst, tot = 0.0, 0
    for c in cols:
        d = (m[c + "_ref"] - m[c + "_got"]).abs()
        worst = max(worst, np.nanmax(d.values)); tot += int((d > 1e-6).sum())
    print(f"\n  {name:12s} max|fark|={worst:.6g}  farkli hucre={tot}")
    print(f"      corr_t2m ort={got.corr_t2m.mean():.4f}  corr_precip ort={got.corr_precip.mean():.4f}")
    print(f"      >>> {'KAYNAK BUDUR' if worst < 1e-6 else 'kaynak degil'}")
