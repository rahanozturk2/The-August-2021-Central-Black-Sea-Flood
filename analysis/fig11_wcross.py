# -*- coding: utf-8 -*-
"""
fig11_wcross.py -- Figure 11: 34.32E boyunca dusey hiz ve potansiyel sicaklik kesiti.

Kontrol kosumu (MP28), 11 Agustos 2021 10:00 UTC.

Yonelim Fig. 2 ile AYNI: sol = kuzey (acik deniz), sag = guney (ic kesim).
Kuzeyli akis soldan gelir. Ust eksende Fig. 2'nin mesafe olcegi (42.2551N'den
guneye km) verilir, boylece iki figur dogrudan ustuste okunabilir.

Devir notundaki "18 m/s vs 7 m/s" tutarsizligi: kesit boyunca maksimum w saatten
saate cok degisiyor (09:00'da 22.3, 10:00'da 13.5, 11:00'da 7.5 m/s). Farkli
figurler farkli saatlerden alinmis. Burada metnin belirttigi saat kullanilir.
"""
import os
import sys
import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import use_style, save, BASE
from paths import DATA

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(DATA, "wcross.json")

LAT0 = 42.2551          # Fig. 2'nin mesafe ekseninin sifir noktasi
KM_PER_DEG = 111.19
COAST = 41.9493
CREST = 41.7425
XLIM = (42.30, 41.20)   # sol = kuzey
ZTOP = 12.0
DEG = "°"

WLEV = np.arange(-6, 14.1, 1.0)
THLEV = np.arange(280, 360, 2)


def main():
    use_style()
    D = json.load(open(CACHE, encoding="utf-8"))
    z = np.array(D["zlev"]) / 1000.0
    S = D["ON"]
    lat = np.array(S["lat"])
    hgt = np.array(S["hgt"]) / 1000.0
    w = np.array([[np.nan if v is None else v for v in row] for row in S["w"]])
    th = np.array([[np.nan if v is None else v for v in row] for row in S["th"]])

    fig, ax = plt.subplots(figsize=(18.5, 10.4))

    norm = TwoSlopeNorm(vmin=WLEV[0], vcenter=0.0, vmax=WLEV[-1])
    cf = ax.contourf(lat, z, w, levels=WLEV, cmap="RdBu_r", norm=norm,
                     extend="both", zorder=2)
    cl = ax.contour(lat, z, th, levels=THLEV, colors="#111111", linewidths=1.0,
                    alpha=0.75, zorder=3)
    ax.clabel(cl, levels=THLEV[::3], fmt="%d K", fontsize=BASE - 8, inline=True)

    ax.fill_between(lat, 0, hgt, color="#6B5B4B", zorder=5)
    ax.plot(lat, hgt, color="#2E2013", lw=2.0, zorder=6)

    ax.axvline(COAST, color="#1B4F72", lw=2.2, ls="-.", zorder=7)
    ax.text(COAST + 0.012, ZTOP * 0.955, "coastline", rotation=90, fontsize=BASE - 6,
            color="#1B4F72", fontweight="bold", ha="right", va="top", zorder=8)
    ax.axvline(CREST, color="#3A2A1A", lw=1.8, ls=":", zorder=7)
    ax.text(CREST - 0.012, ZTOP * 0.955, "ridge crest", rotation=90,
            fontsize=BASE - 6, color="#3A2A1A", fontweight="bold",
            ha="right", va="top", zorder=8)

    iz, ix = np.unravel_index(np.nanargmax(w), w.shape)
    jz, jx = np.unravel_index(np.nanargmin(w), w.shape)
    ax.annotate(f"updraft core\n{w[iz,ix]:+.1f} m s$^{{-1}}$\n"
                f"{lat[ix]:.2f}{DEG}N, {z[iz]:.1f} km",
                xy=(lat[ix], z[iz]), xytext=(42.20, 9.3), fontsize=BASE - 5,
                fontweight="bold", ha="left", zorder=9,
                bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#B2182B",
                          lw=2.0, alpha=0.96),
                arrowprops=dict(arrowstyle="-|>", lw=2.2, color="#B2182B",
                                shrinkA=0, shrinkB=6))
    ax.annotate(f"lee-side subsidence\n{w[jz,jx]:+.1f} m s$^{{-1}}$\n"
                f"{lat[jx]:.2f}{DEG}N, {z[jz]:.1f} km",
                xy=(lat[jx], z[jz]), xytext=(41.53, 6.6), fontsize=BASE - 5,
                fontweight="bold", ha="left", zorder=9,
                bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#2166AC",
                          lw=2.0, alpha=0.96),
                arrowprops=dict(arrowstyle="-|>", lw=2.2, color="#2166AC",
                                shrinkA=0, shrinkB=6))

    ax.annotate("", xy=(42.10, 11.3), xytext=(42.28, 11.3),
                arrowprops=dict(arrowstyle="-|>", lw=3.2, color="#1B4F72"), zorder=8)
    ax.text(42.19, 11.45, "northerly inflow", fontsize=BASE - 5, fontweight="bold",
            color="#1B4F72", ha="center", va="bottom", zorder=8)

    ax.set_xlim(*XLIM)
    ax.set_ylim(0, ZTOP)
    ax.set_xlabel("Latitude along 34.32" + DEG + "E (" + DEG + "N)", fontsize=BASE)
    ax.set_ylabel("Height (km above mean sea level)", fontsize=BASE)
    ax.grid(True, ls=":", alpha=0.35)

    sec = ax.secondary_xaxis("top",
                             functions=(lambda x: (LAT0 - x) * KM_PER_DEG,
                                        lambda d: LAT0 - d / KM_PER_DEG))
    sec.set_xlabel("Distance southward from 42.2551" + DEG + "N (km)  "
                   "— same axis as Fig. 2", fontsize=BASE - 2, labelpad=10)
    sec.tick_params(labelsize=BASE - 5)

    cb = fig.colorbar(cf, ax=ax, orientation="vertical", pad=0.015, aspect=26,
                      ticks=np.arange(-6, 14.1, 2))
    cb.set_label("Vertical velocity  w (m s$^{-1}$)", fontsize=BASE)
    cb.ax.tick_params(labelsize=BASE - 5)

    fig.tight_layout()
    save(fig, "figure_11_w_cross")
    plt.close(fig)

    print(f"  w max {w[iz,ix]:+.2f} m/s @ {lat[ix]:.3f}N {z[iz]:.2f} km")
    print(f"  w min {w[jz,jx]:+.2f} m/s @ {lat[jx]:.3f}N {z[jz]:.2f} km")


if __name__ == "__main__":
    main()
