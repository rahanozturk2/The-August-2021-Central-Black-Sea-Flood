# -*- coding: utf-8 -*-
# EN: Pattern of the vertical-velocity difference at 3000 m along the coastal ridge (Section 4.3).
"""46_dw_dipole.py -- Rev2: 3000 m AMSL'de dw (ON-OFF) deseni kiyi sirtinda duzenli mi?
Enlem bantlari (33.0-35.5E) ve her sutunda sirt tepesine gore konum; ayrica kontrol olay toplami maksimumu."""
import os, numpy as np
from glob import glob
from netCDF4 import Dataset
from paths import CAL, DATA, OBS, IDEAL
def get(run, hh):
    for f in sorted(glob(os.path.join(CAL, run, "wrfout_d02*"))):
        nc = Dataset(f); T = ["".join(x.astype(str)) for x in nc["Times"][:]]; t = f"2021-08-11_{hh:02d}:00:00"
        if t in T:
            k = T.index(t); z = np.asarray(nc["PH"][k] + nc["PHB"][k]) / 9.81; w = np.asarray(nc["W"][k]); r = [np.asarray(nc[v][0]) for v in ("XLAT", "XLONG", "LANDMASK", "HGT")]; nc.close()
            i = (z < 3000).sum(0) - 1; g = lambda a, j: np.take_along_axis(a, j[None], 0)[0]; z0, z1 = g(z, i), g(z, i + 1); f_ = (3000 - z0) / (z1 - z0)
            return g(w, i) * (1 - f_) + g(w, i + 1) * f_, *r
        nc.close()
for hh in (9, 10, 11):
    on, LAT, LON, LM, H = get("era5_micro28new_sstoff", hh); off, *_ = get("era5_micro28_sstoff_mountainoff", hh); d = on - off
    if hh == 10: m = np.unravel_index(d.argmax(), d.shape); print("maks dw", d.max(), LAT[m], LON[m])
    C = (LON >= 33) & (LON <= 35.5); print(hh, "enlem bandi ort. dw:", {f"{a:.1f}": round(float(d[C & (LAT >= a) & (LAT < a + .1)].mean()), 3) for a in np.arange(41.2, 42.1, .1)})
    rel = {}
    for i in range(LON.shape[1]):
        if not (33.0 <= LON[150, i] <= 35.2): continue
        s = np.where((LAT[:, i] > 41.6) & (LAT[:, i] < 42.0) & (LM[:, i] == 1))[0]; c = s[H[s, i].argmax()]
        for a in range(-25, 26): rel.setdefault(a, []).append(d[c + a, i])
    b = lambda a, e: round(float(np.mean([np.mean(rel[k]) for k in range(a, e)])), 3); print("   sirta gore (km, + kuzey/ruzgar ustu): 0..10", b(0, 11), " 10..20", b(10, 21), " -10..0", b(-10, 0), " -20..-10", b(-20, -10))
fs = sorted(glob(os.path.join(CAL, "era5_micro28new_sstoff", "wrfout_d02*"))); a = Dataset(fs[-1]); P = np.asarray(a["RAINNC"][-1] + a["RAINC"][-1]); P0 = Dataset(fs[0]); P = P - np.asarray(P0["RAINNC"][0] + P0["RAINC"][0])
q = np.where(LM == 1, P, -1); j = np.unravel_index(q.argmax(), q.shape); print("kara maks olay toplami", q.max(), LAT[j], LON[j], "| tum alan maks", P.max())
# guclu farklarin yeri (10 UTC): |dw| >= 5 m/s noktalar, 33.0-35.5E, kara
on, LAT, LON, LM, H = get("era5_micro28new_sstoff", 10); off, *_ = get("era5_micro28_sstoff_mountainoff", 10); d = on - off
L = (LM == 1) & (LON >= 33) & (LON <= 35.5) & (LAT >= 41); W = L & (LAT >= 41.7)
print("dw>=+5:", int((L & (d >= 5)).sum()), "kuzeyde(>=41.7N)", int((W & (d >= 5)).sum()), "| dw<=-5:", int((L & (d <= -5)).sum()), "kuzeyde", int((W & (d <= -5)).sum()), "| alan payi", round(W.sum() / L.sum(), 2))
print("dw>=+3:", int((L & (d >= 3)).sum()), "kuzeyde", int((W & (d >= 3)).sum()), "| dw<=-3:", int((L & (d <= -3)).sum()), "kuzeyde", int((W & (d <= -3)).sum()))
