# -*- coding: utf-8 -*-
"""
26_froude_sensitivity.py -- Rev1 (Hakem 1, madde 7): Froude sayisinin ortalama
derinligine ve kararlilik tanimina duyarliligi.

Kesit ve yontem 16_froude.py ile ayni (34.32E, 41.95-42.90N, 0.05 derece, saatlik;
U = katman ortalamasi -V; N^2 = g/th_mean * en kucuk kareler d(th)/dz; h = 1655 m).
Degisenler:
  derinlik : 0-1000, 0-1655, 0-2500 m (yer ustu)
  kararlilik: kuru theta, sanal theta_v, esdeger theta_e (yaklasik:
              th * exp(Lv q / (cp T)); doymus ortam icin nemli kararliligin kaba olcusu)
N^2 <= 0 olan hucreler disarida birakilir ve orani raporlanir.
"""
import os, sys, io, json
from glob import glob
import numpy as np
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
from paths import CAL, DATA, OBS, IDEAL
RUN = "era5_micro28new_sstoff"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "notes", "froude_sensitivity.json")
LON0, LATS, H, G = 34.32, np.arange(41.95, 42.95, 0.05), 1655.0, 9.81
DEPTHS = (1000.0, 1655.0, 2500.0)
LV, CP = 2.5e6, 1004.0


def main():
    files = sorted(glob(os.path.join(CAL, RUN, "wrfout_d02*")))
    nc = Dataset(files[0]); LAT = np.asarray(nc["XLAT"][0]); LON = np.asarray(nc["XLONG"][0]); nc.close()
    j = int(np.argmin(np.abs(LON[LAT.shape[0] // 2, :] - LON0)))
    ii = [int(np.argmin(np.abs(LAT[:, j] - la))) for la in LATS]
    Z, TH, TV, TE, V, T = [], [], [], [], [], []
    for f in files:
        nc = Dataset(f)
        T += ["".join(r.astype(str)) for r in nc["Times"][:]]
        zw = (np.asarray(nc["PH"][:, :, ii, j]) + np.asarray(nc["PHB"][:, :, ii, j])) / G
        hgt = np.asarray(nc["HGT"][0, ii, j])
        Z.append(0.5 * (zw[:, :-1] + zw[:, 1:]) - hgt[None, None, :])
        th = np.asarray(nc["T"][:, :, ii, j]) + 300.0
        p = np.asarray(nc["P"][:, :, ii, j]) + np.asarray(nc["PB"][:, :, ii, j])
        qv = np.asarray(nc["QVAPOR"][:, :, ii, j])
        tk = th * (p / 1e5) ** 0.2857
        TH.append(th); TV.append(th * (1 + 0.61 * qv)); TE.append(th * np.exp(LV * qv / (CP * tk)))
        v = np.asarray(nc["V"][:, :, :, j]); V.append(0.5 * (v[:, :, ii] + v[:, :, [k + 1 for k in ii]]))
        nc.close()
    Z, V = np.concatenate(Z), np.concatenate(V)
    STAB = {"dry theta": np.concatenate(TH), "theta_v": np.concatenate(TV), "theta_e": np.concatenate(TE)}
    nt, _, nl = Z.shape
    out = {}
    print(f"{nt} saat x {nl} enlem = {nt*nl} hucre")
    print(f"{'kararlilik':10s} {'derinlik':>8s} | {'N2<=0 %':>7s} | {'Fr min':>6s} {'medyan':>6s} {'max':>6s} | {'Fr>1 hucre':>10s}")
    for sk, S in STAB.items():
        for D in DEPTHS:
            fr = np.full((nt, nl), np.nan); bad = 0
            for t in range(nt):
                for L in range(nl):
                    m = (Z[t, :, L] >= 0) & (Z[t, :, L] <= D)
                    if m.sum() < 3:
                        continue
                    s = S[t, m, L]
                    N2 = G / s.mean() * np.polyfit(Z[t, m, L], s, 1)[0]
                    if N2 <= 0:
                        bad += 1; continue
                    fr[t, L] = np.mean(-V[t, m, L]) / (np.sqrt(N2) * H)
            key = f"{sk}|{D:.0f}"
            out[key] = dict(frac_unstable=bad / (nt * nl), fr_min=float(np.nanmin(fr)),
                            fr_med=float(np.nanmedian(fr)), fr_max=float(np.nanmax(fr)),
                            n_gt1=int(np.nansum(fr > 1)), n_valid=int(np.sum(~np.isnan(fr))))
            o = out[key]
            print(f"{sk:10s} {D:8.0f} | {100*o['frac_unstable']:7.1f} | {o['fr_min']:6.2f} {o['fr_med']:6.2f} {o['fr_max']:6.2f} | {o['n_gt1']:4d}/{o['n_valid']}")
    json.dump(out, open(OUT, "w", encoding="utf-8"), indent=1)
    print(f"kaydedildi -> {OUT}")


if __name__ == "__main__":
    main()
