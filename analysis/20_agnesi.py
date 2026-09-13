# -*- coding: utf-8 -*-
"""
20_agnesi.py -- idealize 2D kuru Agnesi kosumunun analizi (Fig. 14 verisi).

Devir notundaki sorular:
  1) Akis hangi yonden giriyor?
  2) Arazi gercekten Agnesi mi (hm=1655, a=5.37 km)?
  3) w maksimumu 2.0 m/s mi?
  4) Yukselis dagin hangi tarafinda? Metin "lee-side subsidence" diyor ama
     mevcut figurde yukselis lee tarafinda gorunuyor.
  5) Kuru kosum icin Fr kac?
  6) Dikey faz yapisi gercekten upstream tilt gosteriyor mu?
"""
import os
import sys
import io
import json

import numpy as np
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import CAL, DATA, OBS, IDEAL
FILE = IDEAL
OUT = os.path.join(DATA, "agnesi.json")
G = 9.81
HM_PUB, A_PUB = 1655.0, 5.37      # makalede belirtilen


def main():
    nc = Dataset(FILE)
    ts = ["".join(r.astype(str)) for r in nc.variables["Times"][:]]
    j = 0                                      # 2D: y ekseninde tek sutun
    HGT = np.asarray(nc.variables["HGT"][0, j, :])
    nt = len(ts)

    W = np.asarray(nc.variables["W"][:, :, j, :])
    PH = np.asarray(nc.variables["PH"][:, :, j, :])
    PHB = np.asarray(nc.variables["PHB"][:, :, j, :])
    TH = np.asarray(nc.variables["T"][:, :, j, :]) + 300.0
    U = np.asarray(nc.variables["U"][:, :, j, :])
    U = 0.5 * (U[:, :, :-1] + U[:, :, 1:])
    P = (np.asarray(nc.variables["P"][:, :, j, :]) +
         np.asarray(nc.variables["PB"][:, :, j, :]))
    nc.close()

    nx = HGT.size
    x = np.arange(nx) * 1.0                    # km (dx = 1 km)
    wm = 0.5 * (W[:, :-1] + W[:, 1:])
    zs = (PH + PHB) / G
    zm = 0.5 * (zs[:, :-1] + zs[:, 1:])

    print("=" * 76)
    print("1) ARAZI")
    print("=" * 76)
    ipk = int(np.argmax(HGT))
    print(f"  domain {nx} km, zirve {HGT[ipk]:.1f} m @ x = {x[ipk]:.0f} km")
    # Agnesi uydurmasi
    from scipy.optimize import curve_fit
    f = lambda xx, hm, a, xc: hm / (1 + ((xx - xc) / a) ** 2)
    p, _ = curve_fit(f, x, HGT, p0=[HGT.max(), 5.0, x[ipk]], maxfev=40000)
    print(f"  uydurma: hm = {p[0]:.1f} m, a = {p[1]:.2f} km, xc = {p[2]:.1f} km")
    print(f"  makalede: hm = {HM_PUB:.0f} m, a = {A_PUB:.2f} km  "
          f"-> sapma {100*(p[0]-HM_PUB)/HM_PUB:+.1f}% / {100*(p[1]-A_PUB)/A_PUB:+.1f}%")

    print("\n" + "=" * 76)
    print("2) AKIS YONU ve UPSTREAM PROFIL")
    print("=" * 76)
    k = nt - 1
    up = 20                                     # dagdan uzak upstream sutun
    zl = zm[k, :, up]
    m = (zl - HGT[up] >= 0) & (zl - HGT[up] <= 1500)
    ubar = float(U[k, m, up].mean())
    print(f"  son adim {ts[k]}")
    print(f"  x={x[up]:.0f} km'de 0-1500 m ortalama U = {ubar:+.2f} m/s")
    print(f"  -> akis {'SOLDAN saga (+x)' if ubar > 0 else 'SAGDAN sola (-x)'} giriyor")
    print(f"  -> dagin UPSTREAM tarafi x {'<' if ubar > 0 else '>'} {x[ipk]:.0f} km")

    thl = TH[k, m, up]
    zll = zl[m]
    slope = np.polyfit(zll, thl, 1)[0]
    N2 = G / thl.mean() * slope
    N = np.sqrt(N2) if N2 > 0 else np.nan
    print(f"  N = {N:.4f} s^-1,  U = {abs(ubar):.2f} m/s")
    for hh, lab in ((p[0], "uydurulan hm"), (HM_PUB, "makaledeki hm")):
        print(f"  Fr = U/(N*h) = {abs(ubar)/(N*hh):.3f}   ({lab} = {hh:.0f} m)")

    print("\n" + "=" * 76)
    print("3) DUSEY HIZ ALANI")
    print("=" * 76)
    print(f"  {'zaman':10s} {'w max':>8s} {'x@max':>7s} {'w min':>8s} {'x@min':>7s}")
    print("  " + "-" * 46)
    for t in range(0, nt, 3):
        iz, ix = np.unravel_index(np.argmax(wm[t]), wm[t].shape)
        jz, jx = np.unravel_index(np.argmin(wm[t]), wm[t].shape)
        print(f"  {ts[t][11:16]:10s} {wm[t][iz,ix]:+8.2f} {x[ix]:7.0f} "
              f"{wm[t][jz,jx]:+8.2f} {x[jx]:7.0f}")
    iz, ix = np.unravel_index(np.argmax(wm[k]), wm[k].shape)
    jz, jx = np.unravel_index(np.argmin(wm[k]), wm[k].shape)
    print(f"\n  SON ADIM (yari-kararli hal):")
    print(f"    w max {wm[k][iz,ix]:+.2f} m/s @ x={x[ix]:.0f} km, z={zm[k,iz,ix]:.0f} m")
    print(f"    w min {wm[k][jz,jx]:+.2f} m/s @ x={x[jx]:.0f} km, z={zm[k,jz,jx]:.0f} m")
    side = lambda xx: ("UPSTREAM" if (xx < x[ipk]) == (ubar > 0) else "LEE")
    print(f"    -> yukselis {side(x[ix])} tarafta, alcalma {side(x[jx])} tarafta")
    print(f"    metin: 'negative vertical velocity core immediately downstream of "
          f"the peak' -> {'TUTUYOR' if side(x[jx])=='LEE' else 'TUTMUYOR'}")

    # zirveye yakin bolgede w isareti
    print(f"\n  Zirve civari (x = {x[ipk]-10:.0f} - {x[ipk]+10:.0f} km), son adim:")
    for xx in range(int(x[ipk]) - 10, int(x[ipk]) + 11, 2):
        col = wm[k][:, xx]
        print(f"    x={xx:3d} km ({'upstream' if side(xx)=='UPSTREAM' else 'lee    '}) "
              f"w: max {col.max():+6.2f}  min {col.min():+6.2f}  "
              f"yuzeye yakin {col[2]:+6.2f}")

    json.dump(dict(x=x.tolist(), hgt=HGT.tolist(), times=ts,
                   w=wm[k].tolist(), z=zm[k].tolist(), th=TH[k].tolist(),
                   u_upstream=ubar, N=float(N), fit=dict(hm=p[0], a=p[1], xc=p[2])),
              open(OUT, "w", encoding="utf-8"))
    print(f"\n  kaydedildi -> {OUT}")


if __name__ == "__main__":
    main()
