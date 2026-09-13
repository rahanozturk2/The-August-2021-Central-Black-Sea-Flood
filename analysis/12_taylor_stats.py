# -*- coding: utf-8 -*-
"""
12_taylor_stats.py -- Taylor istatistiklerinin sifirdan hesabi ve makale ile
karsilastirilmasi.

Kaynak: run'lariyla dogrulanmis merged CSV'ler (bkz. 11_verify_all_csvs.py).
MP28 icin "new" OLMAYAN dosya kullanilir; "new" olan diskteki hicbir kosumla
tutmuyor.

Iki farkli toplama yontemi hesaplanir:
  (A) istasyon-basi istatistiklerin ORTALAMASI  -> makalenin alintiladigi sayilar
  (B) tum istasyon-saatlerin havuzlanmasi        -> tek bir global istatistik
"""
import os
import sys
import io
import json

import numpy as np
import pandas as pd

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import ROOT, DATA, OBS
OUT = DATA

SCHEMES = {
    "MP6 (WSM6)":      "merged_obs_wrf_era5_micro6_sstoff.csv",
    "MP8 (Thompson)":  "merged_obs_wrf_era5_micro8_sstoff.csv",
    "MP9 (Milbrandt)": "merged_obs_wrf_era5_micro9_sstoff.csv",
    "MP10 (Morrison)": "merged_obs_wrf_era5_micro10_sstoff.csv",
    "MP28 (Aerosol)":  "merged_obs_wrf_era5_micro28_sstoff.csv",
}

VARS = [("t2m",   "temp_C",    "t2m_wrf",    "2-m temperature"),
        ("wspd",  "wspd_ms",   "wspd_wrf",   "10-m wind speed"),
        ("precip", "precip_mm", "precip_wrf", "Hourly precipitation")]

WIN = ("2021-08-09 00:00:00", "2021-08-13 00:00:00")
MIN_N = 24          # bir istasyonun sayilmasi icin gereken en az gecerli saat


def per_station(df, oc, mc):
    """Her istasyon icin corr, std_obs, std_mod, bias, rmse."""
    rec = []
    for sid, g in df.groupby("Istasyon_No"):
        o = g[oc].to_numpy(float)
        m = g[mc].to_numpy(float)
        v = np.isfinite(o) & np.isfinite(m)
        if v.sum() < MIN_N:
            continue
        o, m = o[v], m[v]
        so, sm = o.std(), m.std()
        if so == 0 or sm == 0:
            continue
        rec.append(dict(sid=sid, corr=float(np.corrcoef(o, m)[0, 1]),
                        std_obs=float(so), std_mod=float(sm),
                        ratio=float(sm / so), bias=float((m - o).mean()),
                        rmse=float(np.sqrt(((m - o) ** 2).mean()))))
    return pd.DataFrame(rec)


def pooled(df, oc, mc):
    """Tum istasyon-saatler havuzlanmis tek istatistik."""
    o = df[oc].to_numpy(float)
    m = df[mc].to_numpy(float)
    v = np.isfinite(o) & np.isfinite(m)
    o, m = o[v], m[v]
    return dict(corr=float(np.corrcoef(o, m)[0, 1]),
                std_obs=float(o.std()), std_mod=float(m.std()),
                ratio=float(m.std() / o.std()),
                bias=float((m - o).mean()),
                rmse=float(np.sqrt(((m - o) ** 2).mean())), n=int(v.sum()))


if __name__ == "__main__":
    res = {}
    for tag, oc, mc, label in VARS:
        print("\n" + "=" * 92)
        print(f"{label.upper()}   (obs: {oc}  model: {mc})")
        print("=" * 92)
        print(f"  {'sema':18s} | {'(A) istasyon ortalamasi':^34s} | {'(B) havuzlanmis':^30s}")
        print(f"  {'':18s} | {'corr':>8s} {'std orani':>10s} {'n_ist':>6s}     | "
              f"{'corr':>8s} {'std orani':>10s} {'n':>7s}")
        print("  " + "-" * 88)
        for name, csv in SCHEMES.items():
            d = pd.read_csv(os.path.join(ROOT, csv))
            d["dt"] = pd.to_datetime(d["datetime"])
            d = d[(d.dt >= WIN[0]) & (d.dt <= WIN[1])]
            ps = per_station(d, oc, mc)
            pl = pooled(d, oc, mc)
            res.setdefault(tag, {})[name] = dict(
                mean_corr=float(ps["corr"].mean()), mean_ratio=float(ps["ratio"].mean()),
                mean_bias=float(ps["bias"].mean()), mean_rmse=float(ps["rmse"].mean()),
                n_stations=int(len(ps)),
                p50_corr=float(ps["corr"].median()),
                corr_q25=float(ps["corr"].quantile(.25)),
                corr_q75=float(ps["corr"].quantile(.75)),
                pooled=pl,
                stations=ps[["sid", "corr", "ratio"]].to_dict("records"))
            print(f"  {name:18s} | {ps["corr"].mean():8.3f} {ps["ratio"].mean():10.3f} "
                  f"{len(ps):6d}     | {pl['corr']:8.3f} {pl['ratio']:10.3f} {pl['n']:7d}")

    print("\n" + "=" * 92)
    print("MAKALEDEKI IDDIALAR ILE KARSILASTIRMA (§3.1.1, paragraf 54-55)")
    print("=" * 92)
    claims = {"t2m": ("all the schemes give correlation coefficients between 0.74 and 0.75",
                      (0.74, 0.75)),
              "wspd": ("correlation about 0.42", (0.42, 0.42)),
              "precip": ("the lowest correlations (0.17-0.22)", (0.17, 0.22))}
    for tag, (txt, rng) in claims.items():
        vals = [res[tag][s]["mean_corr"] for s in SCHEMES]
        print(f"\n  {tag:7s} iddia: \"{txt}\"")
        print(f"          hesap: {min(vals):.3f} - {max(vals):.3f}   "
              f"({', '.join(f'{v:.3f}' for v in vals)})")
        ok = (min(vals) >= rng[0] - 0.02) and (max(vals) <= rng[1] + 0.02)
        print(f"          -> {'TUTUYOR' if ok else 'TUTMUYOR, metin guncellenmeli'}")

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "taylor_stats.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, ensure_ascii=False)
    print(f"\nkaydedildi -> {os.path.join(OUT, 'taylor_stats.json')}")
