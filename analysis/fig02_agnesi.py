# -*- coding: utf-8 -*-
"""
fig02_agnesi.py -- Figure 2: 34.32E arazi kesiti ve Agnesi tepe uydurmasi.

Mevcut figure_2.jpg'nin yerine gecer. Iki duzeltme icerir:
  1) Mesafe ekseninin baslangici belirsizdi ("northern boundary of the domain"
     deniyordu ama oyle degil). Burada baslangic acikca 42.2551N olarak
     etiketlenir ve ust eksende enlem karsiligi verilir.
  2) Kiyi cizgisi isaretlenir; boylece 'windward slope' okuyucu icin belli olur.

Arazi kaynagi: kontrol run'inin kendi HGT alani (era5_micro28new_sstoff, d02).
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from netCDF4 import Dataset
from scipy.optimize import curve_fit

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import use_style, save, BASE

from paths import CAL, DATA, OBS, IDEAL
RUN = os.path.join(CAL, "era5_micro28new_sstoff")
NCF = os.path.join(RUN, "wrfout_d02_2021-08-11_00_00_00")

XSEC_LON = 34.32
LAT0 = 42.2551          # mesafe ekseninin sifir noktasi
XMAX = 95.0             # kesit uzunlugu (km)
MASK = (50.0, 60.0)     # Agnesi fit maskesi (km)

# Idealize 2D run'da FIILEN kullanilan Agnesi parametreleri (manuscript s2.4).
# Figur bunlari gosterir; bagimsiz yeniden-fit dogrulama olarak basilir.
HM_USED, A_USED = 1655.0, 5.37
DEG = "\u00b0"
KM_PER_DEG = 111.19


def agnesi(x, hm, a, xc):
    return hm / (1.0 + ((x - xc) / a) ** 2)


def profile():
    nc = Dataset(os.path.join(DATA, "wrf_static_d02.nc"))
    H = np.asarray(nc.variables["HGT"][0])
    LA = np.asarray(nc.variables["XLAT"][0])
    LO = np.asarray(nc.variables["XLONG"][0])
    LM = np.asarray(nc.variables["LANDMASK"][0])
    nc.close()

    j = int(np.argmin(np.abs(LO[LA.shape[0] // 2, :] - XSEC_LON)))
    o = np.argsort(-LA[:, j])                      # kuzeyden guneye
    lat, h, lm = LA[o, j], H[o, j], LM[o, j]
    d = (LAT0 - lat) * KM_PER_DEG                  # 42.2551N'den guneye km
    sel = (d >= -0.5) & (d <= XMAX + 0.5)
    return d[sel], h[sel], lm[sel], lat[sel], float(LO[:, j].mean())


def main():
    use_style()
    d, h, lm, lat, lon_used = profile()

    # --- Agnesi uydurmasi (yalnizca 50-60 km maskesi) ---
    m = (d >= MASK[0]) & (d <= MASK[1])
    p0 = [1650.0, 5.0, d[m][np.argmax(h[m])]]
    popt, _ = curve_fit(agnesi, d[m], h[m], p0=p0, maxfev=20000)
    hm_ref, a_ref, xc = popt
    hm, a = HM_USED, A_USED          # figurde ideal run'in parametreleri gosterilir
    print(f"  kullanilan boylam        : {lon_used:.4f}{DEG}E")
    print(f"  bagimsiz yeniden-fit     : hm = {hm_ref:.1f} m, a = {a_ref:.2f} km, "
          f"xc = {xc:.2f} km")
    print(f"  idealize run parametresi : hm = {hm:.0f} m, a = {a:.2f} km"
          f"   (sapma {100*(hm_ref-hm)/hm:+.1f}% / {100*(a_ref-a)/a:+.1f}%)")

    icoast = int(np.argmax(lm > 0.5))
    d_coast = d[icoast]
    ipk = int(np.argmax(h))
    print(f"  kiyi cizgisi             : {d_coast:.1f} km  ({lat[icoast]:.4f}{DEG}N)")
    print(f"  sirt zirvesi (model)     : {h[ipk]:.0f} m @ {d[ipk]:.1f} km "
          f"({lat[ipk]:.4f}{DEG}N)")

    xf = np.linspace(0, XMAX, 600)
    hf = agnesi(xf, hm, a, xc)

    # ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(16.5, 9.0))

    # deniz bandi
    ax.axvspan(0, d_coast, color="#CFE4F2", zorder=0)
    ax.text(d_coast / 2, 190, "Black Sea", fontsize=BASE - 1, style="italic",
            color="#1B4F72", ha="center", va="center", zorder=3)

    # fit maskesi
    ax.axvspan(MASK[0], MASK[1], color="#9CC79C", alpha=0.40, zorder=1,
               label="Fitting window (50" + "\u2013" + "60 km)")

    # arazi
    ax.fill_between(d, 0, h, color="#C9C3B8", zorder=2)
    ax.plot(d, h, color="#111111", lw=2.8, zorder=4, label="WRF model terrain")

    # Agnesi
    ax.plot(xf, hf, color="#D62828", lw=3.6, ls="--", zorder=5,
            label=f"Agnesi fit ($h_m$ = {hm:.0f} m, $a$ = {a:.2f} km)")

    # kiyi cizgisi
    ax.axvline(d_coast, color="#1B4F72", lw=2.2, ls="-.", zorder=4)
    ax.annotate("Coastline", xy=(d_coast, 640), xytext=(d_coast - 13.5, 1120),
                fontsize=BASE - 3, fontweight="bold", color="#1B4F72", ha="center",
                bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="#1B4F72",
                          lw=1.8, alpha=0.95),
                arrowprops=dict(arrowstyle="-|>", lw=2.0, color="#1B4F72",
                                shrinkA=0, shrinkB=4), zorder=7)

    # akis yonu
    ax.annotate("", xy=(28, 2110), xytext=(5, 2110),
                arrowprops=dict(arrowstyle="-|>", lw=3.4, color="#1B4F72"), zorder=6)
    ax.text(16.5, 2185, "Northerly inflow", fontsize=BASE - 3, fontweight="bold",
            color="#1B4F72", ha="center", va="bottom", zorder=6)

    # zirve isareti
    ax.annotate(f"Ridge crest\n{h[ipk]:.0f} m", xy=(d[ipk], h[ipk]),
                xytext=(78.0, 1520), fontsize=BASE - 3, fontweight="bold",
                ha="center",
                bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="#111111",
                          lw=1.8, alpha=0.95),
                arrowprops=dict(arrowstyle="-|>", lw=2.0, color="#111111",
                                shrinkA=0, shrinkB=5), zorder=7)

    # windward yamac: kiyidan zirveye yatay aciklik cubugu
    ax.annotate("", xy=(d[ipk], 1830), xytext=(d_coast, 1830),
                arrowprops=dict(arrowstyle="<|-|>", lw=2.6, color="#7A4E1D"),
                zorder=6)
    ax.text((d_coast + d[ipk]) / 2, 1890,
            f"Windward slope ({d[ipk] - d_coast:.0f} km)", fontsize=BASE - 4,
            fontweight="bold", color="#7A4E1D", ha="center", va="bottom", zorder=6,
            path_effects=[pe.withStroke(linewidth=4.0, foreground="white")])

    ax.set_xlim(0, XMAX)
    ax.set_ylim(0, 2400)
    ax.set_xlabel("Distance southward from 42.2551" + DEG + "N along 34.32" + DEG
                  + "E (km)", fontsize=BASE)
    ax.set_ylabel("Terrain elevation (m)", fontsize=BASE)
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="center left", bbox_to_anchor=(0.015, 0.60),
              fontsize=BASE - 3, framealpha=0.95)

    # ust eksen: enlem
    sec = ax.secondary_xaxis(
        "top",
        functions=(lambda x: LAT0 - x / KM_PER_DEG,
                   lambda y: (LAT0 - y) * KM_PER_DEG))
    sec.set_xlabel("Latitude (" + DEG + "N)", fontsize=BASE, labelpad=10)
    sec.set_xticks([42.2, 42.0, 41.8, 41.6, 41.4])
    sec.tick_params(labelsize=BASE - 3)

    fig.tight_layout()
    save(fig, "figure_02_agnesi")
    plt.close(fig)


if __name__ == "__main__":
    main()
