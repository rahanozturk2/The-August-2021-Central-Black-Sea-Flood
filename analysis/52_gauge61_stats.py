# -*- coding: utf-8 -*-
# EN: Variogram, cross-validation and gauge density with 66 and with the 61 valid rain gauges (Sections 2.5 and 3).
"""52_gauge61_stats.py -- 61 gecerli yagis istasyonu (hep-sifir 5 kayit haric) ile: varyogram, LOO, kriging maks., yogunluk, en yakin komsu; 66 ile yan yana."""
import os, sys, json, numpy as np, pandas as pd
from paths import DATA
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from netCDF4 import Dataset
import fig05_obs_precip as F
# event totals of data/obs; stations with valid_precip = 0 have a total of zero
S = pd.read_csv(F.TOTALS).rename(columns={"n_hours": "n"})
nc = Dataset(F.D02); LAT, LON, LM = (np.asarray(nc[v][0]) for v in ("XLAT_M", "XLONG_M", "LANDMASK")); nc.close(); la0, lo0 = float(LAT.mean()), float(LON.mean()); gx, gy = F.km_xy(LAT, LON, la0, lo0); out = {}
bx = lambda a, o: (a >= 41.5) & (a <= 42.25) & (o >= 33) & (o <= 35.5); land = LM > .5
for nm, s in (("66", S), ("61", S[S.tot > 0])):
    x, y = F.km_xy(s.lat.values, s.lon.values, la0, lo0); v = s.tot.values.astype(float); p, *_ = F.fit_variogram(x, y, v); e = []
    for k in range(len(v)):
        m = np.arange(len(v)) != k; q, *_ = F.fit_variogram(x[m], y[m], v[m]); e.append(max(0, F.ordinary_kriging(x[m], y[m], v[m], x[k:k + 1], y[k:k + 1], q)[0]))
    e = np.array(e); d = e - v; hi = v >= 200; K = np.clip(F.ordinary_kriging(x, y, v, gx, gy, p), 0, None); dm = np.min([np.hypot(gx - a, gy - b) for a, b in zip(x, y)], 0); K = np.where(land & (dm <= F.MASK_KM), K, np.nan); j = np.unravel_index(np.nanargmax(K), K.shape)
    H = np.hypot(x[:, None] - x[None], y[:, None] - y[None]); np.fill_diagonal(H, 1e9); b = bx(s.lat.values, s.lon.values); Ab = int((land & bx(LAT, LON)).sum()); A = int(land.sum())
    out[nm] = dict(n=len(v), saat97=int((s.n == 97).sum()), diger=sorted(s.n[s.n < 97].tolist()), sill=p[1], menzil=p[2], r=np.corrcoef(e, v)[0, 1], rmse=(d ** 2).mean() ** .5, bias=d.mean(), bias200=d[hi].mean(), n200=int(hi.sum()), kmax=np.nanmax(K), kyer=[float(LAT[j]), float(LON[j])], kmpg=A / len(v), per1000=1000 * len(v) / A, kutu=int(b.sum()), kutukm=Ab / b.sum(), kutualan=Ab, enyakin=float(np.median(H.min(1))), enyakin_kutu=float(np.median(H[b].min(1))), kapsam=float(np.isfinite(K).sum() / land.sum()))
    out[nm + "K"] = K
for k in out["66"]: print("%-13s 66: %-32s 61: %s" % (k, np.round(out["66"][k], 3), np.round(out["61"][k], 3)))
D = out.pop("61K") - out.pop("66K"); print("kriging farki (mm): ort %.1f maks %.0f; |fark|>50 mm alan %d km2" % (np.nanmean(D), np.nanmax(D), (np.abs(D) > 50).sum()))
json.dump(out, open(os.path.join(DATA, "gauge61_stats.json"), "w"), default=float)
