# -*- coding: utf-8 -*-
"""
08_verify_tables.py -- Manuscript Table 1 ve Table 2 dogrulamasi.

TABLE 1: MGM istasyon olay toplamlari.
  Kaynak adaylari:
    (A) ham MGM dosyasi  Makale_/2025052602A0-yagis_mm.xlsx
    (B) analiz veri seti merged_obs_wrf_era5_micro28_sstoff.csv
  Farkli zaman pencereleri denenir; hangisi tabloyu veriyor bulunur.

TABLE 2: bes MP semasi icin olay maksimumu + POD/FAR/TSS_alpha.
  (a) mevcut *_scores.nc dosyalarina CELL 149'un kutu-ortalamasi uygulanir
      -> manuscript'teki sayilar yeniden uretiliyor mu?
  (b) skorlar wrfout'lardan SIFIRDAN hesaplanir -> dogru sayilar ne?
"""
import os
import sys
import io
from glob import glob

import numpy as np
import pandas as pd
import xarray as xr
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import ROOT, DATA, OBS
CAL = os.path.join(ROOT, "Calisma")
GPM = os.path.join(CAL, "IMERG_WRFgrid_hourly.nc")

THRESH, ALPHA, EPS = 1.0, 0.25, 1e-9
BOX = dict(lat=(41.5, 42.25), lon=(33.0, 35.5))     # CELL 149 skor kutusu

# ----------------------------------------------------------------- TABLE 1
TABLE1 = [
    ("BOZKURT/MAMATLAR KÖYÜ", 460.5), ("DEVRAKANİ/KUZ KÖYÜ", 391.5),
    ("AYANCIK", 334.0), ("İNEBOLU KAR", 283.8), ("AYANCIK/ÇANGAL", 241.0),
    ("TÜRKELİ", 228.2), ("AYANCIK/AKÖREN KÖYÜ", 221.8),
]

# ----------------------------------------------------------------- TABLE 2
TABLE2 = {  # manuscript degerleri: (total, POD, FAR, TSSa)
    "MP6 (WSM6)":          (484.58, 0.262, 0.223, 0.247),
    "MP8 (Thompson)":      (463.71, 0.235, 0.213, 0.221),
    "MP9 (Milbrandt)":     (482.52, 0.246, 0.190, 0.234),
    "MP10 (Morrison)":     (480.64, 0.262, 0.227, 0.247),
    "MP28 (Aerosol-aware)": (501.99, 0.277, 0.195, 0.262),
}
SCORE_NC = {
    "MP6 (WSM6)": "mp6_sstoff_scores.nc", "MP8 (Thompson)": "mp8_sstoff_scores.nc",
    "MP9 (Milbrandt)": "mp9_sstoff_scores.nc", "MP10 (Morrison)": "mp10_sstoff_scores.nc",
    "MP28 (Aerosol-aware)": "mp28new_sstoff_scores.nc",
}
RUNS = {
    "MP6 (WSM6)": "era5_micro6_sstoff", "MP8 (Thompson)": "era5_micro8_sstoff",
    "MP9 (Milbrandt)": "era5_micro9_sstoff", "MP10 (Morrison)": "era5_micro10_sstoff",
    "MP28 (Aerosol-aware)": "era5_micro28new_sstoff",
}


def hr(t):
    print("\n" + "=" * 86)
    print(t)
    print("=" * 86)


# =====================================================================
#  TABLE 1
# =====================================================================
def table1():
    hr("TABLE 1 -- MGM istasyon olay toplamlari")

    raw = pd.read_excel(os.path.join(ROOT, "Makale_", "2025052602A0-yagis_mm.xlsx"))
    raw = raw.dropna(subset=["YIL", "AY", "GUN", "SAAT"]).copy()
    raw["dt"] = pd.to_datetime(dict(year=raw.YIL.astype(int), month=raw.AY.astype(int),
                                    day=raw.GUN.astype(int), hour=raw.SAAT.astype(int)))
    print(f"  ham MGM dosyasi : {raw.dt.min()} -> {raw.dt.max()}  "
          f"({raw.Istasyon_No.nunique()} istasyon, {len(raw)} kayit)")

    mrg = pd.read_csv(os.path.join(ROOT, "merged_obs_wrf_era5_micro28_sstoff.csv"))
    mrg["dt"] = pd.to_datetime(mrg.datetime)
    print(f"  analiz CSV      : {mrg.dt.min()} -> {mrg.dt.max()}  "
          f"({mrg.Istasyon_No.nunique()} istasyon, {len(mrg)} kayit)")

    windows = {
        "tam dosya":        (None, None),
        "09 Ağu 00 - 12 Ağu 23": ("2021-08-09 00", "2021-08-12 23"),
        "09 Ağu 00 - 13 Ağu 00": ("2021-08-09 00", "2021-08-13 00"),
        "10 Ağu 00 - 12 Ağu 23": ("2021-08-10 00", "2021-08-12 23"),
    }

    srcs = {"HAM MGM xlsx": (raw, "TOPLAM_YAGIS_OMGI_mm"),
            "analiz CSV":   (mrg, "precip_mm")}

    best = None
    for sname, (df, col) in srcs.items():
        for wname, (a, b) in windows.items():
            d = df if a is None else df[(df.dt >= a) & (df.dt <= b)]
            tot = d.groupby("Istasyon_Adi")[col].sum()
            diffs, got = [], []
            for nm, ref in TABLE1:
                v = float(tot.get(nm, np.nan))
                got.append(v)
                diffs.append(abs(v - ref))
            md = np.nanmax(diffs)
            nexact = int(np.sum(np.array(diffs) < 0.05))
            print(f"  {sname:14s} | {wname:22s} | max|fark|={md:7.2f} | tam eslesen {nexact}/7")
            if best is None or md < best[0]:
                best = (md, sname, wname, got)

    md, sname, wname, got = best
    print(f"\n  >>> en iyi eslesme: {sname} / {wname}  (max|fark| = {md:.2f} mm)")
    print(f"\n  {'Station':26s} {'Table 1':>9s} {'hesap':>9s} {'fark':>8s}")
    print("  " + "-" * 56)
    for (nm, ref), v in zip(TABLE1, got):
        flag = "" if abs(v - ref) < 0.05 else "   <-- UYUSMUYOR"
        print(f"  {nm:26s} {ref:9.1f} {v:9.1f} {v-ref:8.1f}{flag}")
    return best


# =====================================================================
#  TABLE 2
# =====================================================================
_g = xr.open_dataarray(GPM)
GT = _g["time"].values.astype("datetime64[s]")
GV = np.asarray(_g.values)
_g.close()


def fresh_scores(run):
    """wrfout'lardan skor alanlari + olay maksimumu (CELL 16 mantigi)."""
    files = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
    times, acc, LAT, LON = [], [], None, None
    for i, f in enumerate(files):
        nc = Dataset(f)
        times += ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]
        acc.append(np.asarray(nc.variables["RAINC"][:]) + np.asarray(nc.variables["RAINNC"][:]))
        if i == 0:
            LAT = np.asarray(nc.variables["XLAT"][0])
            LON = np.asarray(nc.variables["XLONG"][0])
        nc.close()
    a = np.concatenate(acc, 0)
    t = np.array(times, dtype="datetime64[s]")
    dif = np.diff(a, axis=0)
    h = np.where(dif >= 0, dif, 0.0)
    _, iw, ig = np.intersect1d(t[:-1], GT, return_indices=True)
    W = (h[iw] >= THRESH).astype(np.int64)
    G = (GV[ig] >= THRESH).astype(np.int64)
    A = ((W == 1) & (G == 1)).sum(0); B = ((W == 1) & (G == 0)).sum(0)
    C = ((W == 0) & (G == 1)).sum(0); D = ((W == 0) & (G == 0)).sum(0)
    POD = A / (A + C + EPS); FAR = B / (A + B + EPS)
    TSS = POD - ALPHA * (B / (B + D + EPS))
    return POD, FAR, TSS, a[-1], LAT, LON


def boxmean(field, LAT, LON):
    m = (LAT >= BOX["lat"][0]) & (LAT <= BOX["lat"][1]) & \
        (LON >= BOX["lon"][0]) & (LON <= BOX["lon"][1])
    return float(np.nanmean(np.where(m, field, np.nan)))


def table2():
    hr("TABLE 2 -- (a) mevcut *_scores.nc dosyalari manuscript'i veriyor mu?")
    print(f"  {'Scheme':22s} | {'kaynak dosya':26s} | {'POD':>16s} | {'FAR':>16s} | {'TSSa':>16s}")
    print("  " + "-" * 106)
    for name, nc in SCORE_NC.items():
        p = os.path.join(CAL, nc)
        ds = xr.open_dataset(p)
        LAT = ds["lat"].values; LON = ds["lon"].values
        vals = [boxmean(ds[v].values, LAT, LON) for v in ("POD", "FAR", "TSS_alpha")]
        ds.close()
        ref = TABLE2[name][1:]
        cells = " | ".join(f"{v:6.3f} (ms {r:5.3f})" for v, r in zip(vals, ref))
        ok = all(abs(v - r) < 0.0015 for v, r in zip(vals, ref))
        print(f"  {name:22s} | {nc:26s} | {cells}  {'OK' if ok else '<-- FARKLI'}")

    hr("TABLE 2 -- (b) wrfout'lardan SIFIRDAN hesap (dogru degerler)")
    print(f"  {'Scheme':22s} | {'Total (mm)':>12s} | {'POD':>7s} | {'FAR':>7s} | {'TSSa':>7s}")
    print("  " + "-" * 70)
    out = {}
    for name, run in RUNS.items():
        POD, FAR, TSS, tot, LAT, LON = fresh_scores(run)
        m = (LAT >= BOX["lat"][0]) & (LAT <= BOX["lat"][1]) & \
            (LON >= BOX["lon"][0]) & (LON <= BOX["lon"][1])
        vals = (float(np.max(np.where(m, tot, -1))), boxmean(POD, LAT, LON),
                boxmean(FAR, LAT, LON), boxmean(TSS, LAT, LON))
        out[name] = vals
        r = TABLE2[name]
        d = [vals[i] - r[i] for i in range(4)]
        print(f"  {name:22s} | {vals[0]:12.2f} | {vals[1]:7.3f} | {vals[2]:7.3f} | {vals[3]:7.3f}")
        print(f"  {'  (manuscript)':22s} | {r[0]:12.2f} | {r[1]:7.3f} | {r[2]:7.3f} | {r[3]:7.3f}"
              f"   fark: {d[0]:+.2f} / {d[1]:+.3f} / {d[2]:+.3f} / {d[3]:+.3f}")
    return out


if __name__ == "__main__":
    table1()
    table2()
