# -*- coding: utf-8 -*-
# EN: Maxima over land and sea, 10-m wind over sea and land, coastal convergence (Sections 4.1.2, 4.2 and 4.3).
"""47_rhetoric_checks.py -- Rev2: metindeki kesin iddialarin sayisal kontrolu.
(1) bes semanin tum D02 / kara maks. olay toplami, (2) ON-OFF farkinin maks. yeri, (3) deniz/kara 10 m ruzgari ON ve OFF,
(4) kiyi yakinsamasinin yeri ve surekliligi (34.0-34.6E ort.), (5) analiz noktasi cevresinde saatlik yagis."""
import os, json, numpy as np
from glob import glob
from netCDF4 import Dataset
from concurrent.futures import ThreadPoolExecutor
from paths import CAL, DATA, OBS, IDEAL
R = {"MP6": "era5_micro6_sstoff", "MP8": "era5_micro8_sstoff", "MP9": "era5_micro9_sstoff", "MP10": "era5_micro10_sstoff", "MP28": "era5_micro28new_sstoff", "OFF": "era5_micro28_sstoff_mountainoff"}
def load(run, wind=False):
    P, T, U, V = [], [], [], []; g = None
    for f in sorted(glob(os.path.join(CAL, run, "wrfout_d02*"))):
        nc = Dataset(f); T += ["".join(x.astype(str)) for x in nc["Times"][:]]; P.append(np.asarray(nc["RAINNC"][:] + nc["RAINC"][:]))
        if wind: U.append(np.asarray(nc["U10"][:])); V.append(np.asarray(nc["V10"][:]))
        if g is None: g = [np.asarray(nc[v][0]) for v in ("XLAT", "XLONG", "LANDMASK", "HGT")]
        nc.close()
    return T, np.concatenate(P), (np.concatenate(U) if wind else None), (np.concatenate(V) if wind else None), g
D = {k: load(v, k in ("MP28", "OFF")) for k, v in R.items()}
LAT, LON, LM, H = D["MP28"][4]; out = {}
for k in R:
    T, P, *_ = D[k]; i0 = T.index("2021-08-09_00:00:00"); i1 = T.index("2021-08-13_00:00:00") if "2021-08-13_00:00:00" in T else len(T) - 1
    E = P[i1] - P[i0]; j = np.unravel_index(E.argmax(), E.shape); q = np.where(LM == 1, E, -1); m = np.unravel_index(q.argmax(), q.shape)
    print(k, T[i0], T[i1], "D02 maks %.1f (%.2fN %.2fE, kara=%d) | kara maks %.1f (%.2fN %.2fE)" % (E[j], LAT[j], LON[j], LM[j], q[m], LAT[m], LON[m])); out[k] = [float(E[j]), float(q[m])]; D[k] = (*D[k], E)
d = D["MP28"][5] - D["OFF"][5]; j = np.unravel_index(d.argmax(), d.shape); q = np.where(LM == 1, d, -999); m = np.unravel_index(q.argmax(), q.shape)
print("ON-OFF maks: tum %.0f (%.2f,%.2f) kara %.0f (%.2f,%.2f)" % (d[j], LAT[j], LON[j], q[m], LAT[m], LON[m]))
def hr(T, s): return T.index(s)
from scipy.ndimage import distance_transform_edt as edt
sea = LM == 0; ds = edt(sea); dl = edt(~sea); C = (LON >= 33.5) & (LON <= 35.0) & (LAT > 41.5)
for k in ("MP28", "OFF"):
    T, P, U, V = D[k][:4]; t = hr(T, "2021-08-11_10:00:00"); s = np.hypot(U[t], V[t])
    print(k, "10UTC tum deniz %.1f tum kara %.1f | kiyi 33.5-35E: deniz 30-55km %.1f, deniz 0-15km %.1f, kara 0-15km %.1f" % (s[sea].mean(), s[~sea].mean(), s[C & sea & (ds >= 30) & (ds <= 55)].mean(), s[C & sea & (ds <= 15)].mean(), s[C & ~sea & (dl <= 15)].mean()))
B = (LON >= 34.0) & (LON <= 34.6); cols = np.where((LON[150] >= 34.0) & (LON[150] <= 34.6))[0]
coast = {i: np.where(sea[:, i] & (LAT[:, i] > 41.7))[0].min() for i in cols}
print("saat | ON: maks yakinsama yeri(km, + deniz) ve degeri (1e-4/s), P analiz kutusu | OFF: ayni")
for t0 in ["2021-08-10_%02d:00:00" % h for h in range(14, 24)] + ["2021-08-11_%02d:00:00" % h for h in range(0, 15)]:
    row = [t0[8:13]]
    for k in ("MP28", "OFF"):
        T, P, U, V = D[k][:4]; t = hr(T, t0); div = np.gradient(U[t], 1000., axis=1) + np.gradient(V[t], 1000., axis=0)
        rel = np.arange(-20, 41); prof = np.array([np.mean([div[coast[i] + a, i] for i in cols]) for a in rel]); prof = np.convolve(prof, np.ones(5) / 5, "same")[2:-2]; r = rel[2:-2]
        b = (abs(LAT - 41.82) < .041) & (abs(LON - 34.32) < .054); p = (P[t + 1] - P[t])[b].mean()
        n = (r >= -5) & (r <= 20); row.append("%4d km %6.1f | kiyi -5..20: %5.1f | P %5.1f" % (r[prof.argmin()], prof.min() * -1e4, prof[n].mean() * -1e4, p))
    print("  ||  ".join(row))
fr = json.load(open(os.path.join(DATA, "froude.json"))); print(fr["fr"].keys()); t = np.array(fr["times"]); K = [k for k in fr["fr"] if "1655" in k or "1500" in k]
for k in K:
    F = np.array(fr["fr"][k]); U = np.array(fr["U"]); N = np.array(fr["N"])
    for a, b in (("2021-08-09 00", "2021-08-10 12"), ("2021-08-10 12", "2021-08-10 23"), ("2021-08-11 06", "2021-08-11 15")):
        s = (t >= a) & (t < b); print(k, a, b, "Fr med %.2f (%.2f-%.2f) U med %.1f (%.1f-%.1f) N med %.4f" % (np.median(F[s]), F[s].min(), F[s].max(), np.median(U[s]), U[s].min(), U[s].max(), np.median(N[s])))
json.dump(out, open(os.path.join(DATA, "rhetoric_checks.json"), "w"))
