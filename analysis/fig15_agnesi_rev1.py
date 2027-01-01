# -*- coding: utf-8 -*-
"""
fig15_agnesi_rev1.py -- Figure 15 of revision 1: idealize 2D kuru Agnesi kosumunun w ve theta kesiti.

Fig. 11 (gercek vaka) ile ayni tasarim dili: w golgeli, izentroplar siyah,
arazi kahverengi, akis soldan. Boylece iki figur zihinsel olarak ust uste
okunabiliyor. Ust eksende "zirveden uzaklik" verilir; Fig. 11'de zirve
41.7425N'de.

DIKKAT -- olcek farki:
  Bu figurun renk olcegi +-6 m/s. Fig. 11'inki -6...+14 m/s. Kuru kosumun
  yukselisi (+2.6) gercek vakanin besde biri; ayni olcek kullanilsaydi
  yapinin tamami solgun kalirdi. Caption'da belirtiliyor.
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
CACHE = os.path.join(DATA, "agnesi.json")

WLEV = np.arange(-6, 6.01, 0.5)
THLEV = np.arange(280, 400, 2)
ZTOP = 12.0
XLIM = (60.0, 145.0)


def main():
    use_style()
    D = json.load(open(CACHE, encoding="utf-8"))
    x = np.array(D["x"], float)
    hgt = np.array(D["hgt"], float) / 1000.0
    w = np.array(D["w"], float)
    z = np.array(D["z"], float) / 1000.0
    th = np.array(D["th"], float)
    xc = D["fit"]["xc"]

    # Grid arazi-takipli: her sutunu ORTAK yukseklik gridine interpole et.
    # (Aksi halde arazi ile alan arasinda yapay bosluk kalir.)
    zc = np.arange(0.0, ZTOP + 0.001, 0.05)
    wi = np.full((zc.size, x.size), np.nan)
    ti = np.full((zc.size, x.size), np.nan)
    for i in range(x.size):
        m = zc >= hgt[i]
        wi[m, i] = np.interp(zc[m], z[:, i], w[:, i])
        ti[m, i] = np.interp(zc[m], z[:, i], th[:, i])
    w, th = wi, ti

    fig, ax = plt.subplots(figsize=(18.5, 10.2))
    norm = TwoSlopeNorm(vmin=WLEV[0], vcenter=0.0, vmax=WLEV[-1])
    cf = ax.contourf(x, zc, w, levels=WLEV, cmap="RdBu_r", norm=norm,
                     extend="both", zorder=2)
    cl = ax.contour(x, zc, th, levels=THLEV, colors="#111111", linewidths=1.0,
                    alpha=0.75, zorder=3)
    ax.clabel(cl, levels=THLEV[::4], fmt="%d K", fontsize=BASE - 8, inline=True)

    ax.fill_between(x, 0, hgt, color="#6B5B4B", zorder=5)
    ax.plot(x, hgt, color="#2E2013", lw=2.0, zorder=6)
    ax.axvline(xc, color="#3A2A1A", lw=1.8, ls=":", zorder=6)
    ax.text(xc - 1.2, ZTOP * 0.955, "crest", rotation=90, fontsize=BASE - 6,
            color="#3A2A1A", fontweight="bold", ha="right", va="top", zorder=8)

    iz, ix = np.unravel_index(np.nanargmax(w), w.shape)
    jz, jx = np.unravel_index(np.nanargmin(w), w.shape)
    ax.annotate(f"maximum ascent\n{w[iz,ix]:+.2f} m s$^{{-1}}$\n"
                f"{x[ix]-xc:+.0f} km from crest, {zc[iz]:.1f} km",
                xy=(x[ix], zc[iz]), xytext=(120.0, 8.6), fontsize=BASE - 5,
                fontweight="bold", ha="left", zorder=9,
                bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#B2182B",
                          lw=2.0, alpha=0.96),
                arrowprops=dict(arrowstyle="-|>", lw=2.2, color="#B2182B",
                                shrinkA=0, shrinkB=6))
    ax.annotate(f"lee-side subsidence\n{w[jz,jx]:+.2f} m s$^{{-1}}$\n"
                f"{x[jx]-xc:+.0f} km from crest, {zc[jz]:.1f} km",
                xy=(x[jx], zc[jz]), xytext=(112.0, 4.4), fontsize=BASE - 5,
                fontweight="bold", ha="left", zorder=9,
                bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#2166AC",
                          lw=2.0, alpha=0.96),
                arrowprops=dict(arrowstyle="-|>", lw=2.2, color="#2166AC",
                                shrinkA=0, shrinkB=6))

    # windward yamacta ne kadar zayif oldugu
    wd = w[:, (x >= xc - 14) & (x < xc)]
    wd = wd[np.isfinite(wd)]
    ax.text(xc - 7, 9.6, f"windward slope\nmax ascent only {wd.max():+.2f} m s$^{{-1}}$",
            fontsize=BASE - 5, fontweight="bold", ha="center", va="center",
            zorder=9, color="#5A4A22",
            bbox=dict(boxstyle="round,pad=0.32", fc="#FFFBEC", ec="#8A7A42",
                      lw=2.0, alpha=0.96))

    ax.annotate("", xy=(74.0, 11.2), xytext=(62.0, 11.2),
                arrowprops=dict(arrowstyle="-|>", lw=3.2, color="#1B4F72"), zorder=8)
    ax.text(68.0, 11.35, "inflow", fontsize=BASE - 5, fontweight="bold",
            color="#1B4F72", ha="center", va="bottom", zorder=8)

    ax.set_xlim(*XLIM)
    ax.set_ylim(0, ZTOP)
    ax.set_xlabel("Distance along the 2-D domain (km)", fontsize=BASE)
    ax.set_ylabel("Height (km)", fontsize=BASE)
    ax.grid(True, ls=":", alpha=0.35)

    sec = ax.secondary_xaxis("top", functions=(lambda v: v - xc, lambda d: d + xc))
    sec.set_xlabel("Distance from the crest (km)", fontsize=BASE - 2, labelpad=10)
    sec.tick_params(labelsize=BASE - 5)

    cb = fig.colorbar(cf, ax=ax, orientation="vertical", pad=0.015, aspect=26,
                      ticks=np.arange(-6, 6.1, 2))
    cb.set_label("Vertical velocity  w (m s$^{-1}$)", fontsize=BASE)
    cb.ax.tick_params(labelsize=BASE - 5)

    fig.tight_layout()
    save(fig, os.path.join("previous_versions", "figure_15_agnesi_rev1"))
    plt.close(fig)

    print(f"  w max {w[iz,ix]:+.2f} @ {x[ix]-xc:+.0f} km from crest, {zc[iz]:.2f} km")
    print(f"  w min {w[jz,jx]:+.2f} @ {x[jx]-xc:+.0f} km from crest, {zc[jz]:.2f} km")
    print(f"  windward (crest-14..crest): max {wd.max():+.2f}, min {wd.min():+.2f}")
    print(f"  upstream U = {D['u_upstream']:.2f} m/s (son adim), N = {D['N']:.4f}")


if __name__ == "__main__":
    main()
