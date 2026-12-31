# -*- coding: utf-8 -*-
# EN: Quality checks of the rain-gauge records (Section 2.5). Needs the MGM records, which are not redistributed.
"""51_gauge_quality.py -- Rev2. MGM saatlik yagis: (1) saat basina dakikalik kayit sayisi,
(2) negatif/yinelenen/asiri deger, (3) hep sifir kaydeden istasyonlar: komsu istasyon ve IMERG ile karsilastirma,
(4) dusuk kayit sayili saatler ve sifir istasyonlar cikarilinca hangi sonuc degisir (yanlilik icin istasyon listesi)."""
import os, re, json, warnings, numpy as np, pandas as pd
from paths import DATA
from netCDF4 import Dataset
warnings.filterwarnings("ignore"); from paths import ROOT, CAL, DATA; B = os.path.join(ROOT, "gozlem_verileri"); f = [x for x in os.listdir(B) if "kayıt sayısı" in x][0]
r = pd.read_excel(os.path.join(B, f)); s = r.TOPLAM_YAGIS_OMGI_mm.astype(str).str.split(); r["mm"] = pd.to_numeric(s.str[0], errors="coerce"); r["k"] = pd.to_numeric(s.str[1], errors="coerce")
r = r.dropna(subset=["YIL", "SAAT"]); r["Istasyon_No"] = pd.to_numeric(r.Istasyon_No, errors="coerce"); r["t"] = pd.to_datetime(dict(year=r.YIL, month=r.AY, day=r.GUN, hour=r.SAAT))
c = pd.read_csv(os.path.join(ROOT, "merged_obs_wrf_era5_micro28_sstoff.csv")); c["t"] = pd.to_datetime(c.datetime)
m = c.merge(r[["Istasyon_No", "t", "mm", "k"]], on=["Istasyon_No", "t"], how="left"); print("satir", len(m), "eslesen", int(m.mm.notna().sum()), "deger farki >0.05:", int(((m.mm - m.precip_mm).abs() > .05).sum()))
k = m.k; print("kayit sayisi: >=54 %.1f%%, 30-53 %.1f%%, <30 %.1f%%, 0 %.1f%%, yok %.1f%%; maks %s" % tuple([100 * x for x in ((k >= 54).mean(), ((k >= 30) & (k < 54)).mean(), (k < 30).mean(), (k == 0).mean(), k.isna().mean())] + [k.max()]))
w = m[m.precip_mm >= 1]; print("yagisli saatler (>=1 mm) n", len(w), ">=54: %.1f%%, <30: %d saat" % (100 * (w.k >= 54).mean(), (w.k < 30).sum()))
g = m.groupby("Istasyon_No").agg(ad=("Istasyon_Adi", "first"), la=("Enlem", "first"), lo=("Boylam", "first"), z=("Rakim", "first"), n=("precip_mm", "count"), mx=("precip_mm", "max"), s=("precip_mm", "sum"), k=("k", "median"), dus=("k", lambda x: int((x < 30).sum()))).reset_index()
print("dusuk kayitli saati olan istasyonlar:"); print(g[g.dus > 0][["Istasyon_No", "ad", "n", "s", "k", "dus"]].sort_values("dus", ascending=False).head(12).to_string(index=False))
W = Dataset(os.path.join(CAL, "geo_em.d02.nc")); 
try: la, lo = np.asarray(W["XLAT_M"][0]), np.asarray(W["XLONG_M"][0])
except Exception: la, lo = np.asarray(W["XLAT"][0]), np.asarray(W["XLONG"][0])
I = Dataset(os.path.join(CAL, "IMERG_WRFgrid_hourly_FIXED.nc")); tv = I["time"]; print("IMERG zaman", tv.units if "units" in tv.ncattrs() else "", tv[0], tv[-1])
from netCDF4 import num2date
try: tt = [str(x)[:19] for x in num2date(tv[:], tv.units)]
except Exception: tt = [str(x) for x in pd.to_datetime(np.asarray(tv[:]))]
i0 = next(i for i, x in enumerate(tt) if x.startswith("2021-08-09 00")); T = np.nansum(np.ma.filled(I["IMERG_precip_hourly"][i0:i0 + 96], np.nan), 0); im = lambda a, b: float(T[np.unravel_index(((la - a) ** 2 + ((lo - b) * .75) ** 2).argmin(), la.shape)])
print("en dusuk toplamli istasyonlar:")
for _, x in g.sort_values("s").head(10).iterrows():
    q = np.hypot((g.la - x.la) * 111, (g.lo - x.lo) * 83.5); o = q.sort_values().index[1:4]; print("  %-24s %.2fN %.2fE %5.0f m n=%d top %.1f kayit med %s | IMERG %.0f | %s" % (x.ad[:24], x.la, x.lo, x.z, x.n, x.s, x.k, im(x.la, x.lo), "; ".join("%s %.0f km %.1f" % (g.ad[i][:12], q[i], g.s[i]) for i in o)))
g.to_json(os.path.join(DATA, "gauge_quality.json"), orient="records", force_ascii=False)
