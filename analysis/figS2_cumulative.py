# -*- coding: utf-8 -*-
"""
figS2_cumulative.py -- Figure S2: yuksek etki bolgesindeki MGM istasyonlarinda
birikimli yagis.

Manuscript §3 paragraf 45 su an soyle diyor:
  "The cumulative precipitation curves recorded at the MGM stations inside the
   high-impact zone are given in the supplementary material (Fig. S1)."
...ama boyle bir figur yoktu. Bu onu uretir.

Istasyonlar: Table 1'in yedisi (hepsi 41.5-42.25N / 33.0-35.5E kutusunda).
Pencere: 9 Agu 00:00 - 13 Agu 00:00 UTC -- model periyodu, Table 1 ile ayni.
Yerlesim: tek sutun, alt alta, ORTAK x ve y ekseni (buyukluk farki gorunsun).
Her panelde birikimli egri (koyu) + saatlik yagis (acik sutunlar, sag eksen).
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import use_style, save, BASE

from paths import ROOT, DATA, OBS
CSV = os.path.join(OBS, "mgm_hourly_precip_high_impact_stations.csv")
WIN = ("2021-08-09 00:00:00", "2021-08-13 00:00:00")

# Table 1 sirasi (olay toplamina gore azalan)
STATIONS = ["BOZKURT/MAMATLAR KÖYÜ", "DEVRAKANİ/KUZ KÖYÜ", "AYANCIK",
            "İNEBOLU KAR", "AYANCIK/ÇANGAL", "TÜRKELİ", "AYANCIK/AKÖREN KÖYÜ"]
PRETTY = {"BOZKURT/MAMATLAR KÖYÜ": "Bozkurt / Mamatlar Köyü",
          "DEVRAKANİ/KUZ KÖYÜ": "Devrekani / Kuz Köyü",
          "AYANCIK": "Ayancık",
          "İNEBOLU KAR": "İnebolu KAR",
          "AYANCIK/ÇANGAL": "Ayancık / Çangal",
          "TÜRKELİ": "Türkeli",
          "AYANCIK/AKÖREN KÖYÜ": "Ayancık / Akören Köyü"}
CUM_C, BAR_C = "#1F5C8B", "#9DBDD6"
DEG = "°"


def main():
    use_style()
    d = pd.read_csv(CSV)
    d["dt"] = pd.to_datetime(d["datetime"])
    d = d[(d.dt >= WIN[0]) & (d.dt <= WIN[1])]

    n = len(STATIONS)
    fig, axes = plt.subplots(n, 1, figsize=(15.0, 17.5), sharex=True, sharey=True)

    ymax = 0
    for name in STATIONS:
        ymax = max(ymax, d[d.Istasyon_Adi == name].precip_mm.sum())
    ymax = 10 * np.ceil(ymax * 1.10 / 10)

    for ax, name in zip(axes, STATIONS):
        g = d[d.Istasyon_Adi == name].sort_values("dt")
        t = g.dt.to_numpy()
        p = g.precip_mm.to_numpy(float)
        cum = np.cumsum(p)

        axb = ax.twinx()
        axb.bar(t + pd.Timedelta(minutes=30), p, width=1 / 26, color=BAR_C,
                edgecolor="#6C8FA6", lw=0.5, zorder=1)
        axb.set_ylim(0, 80)          # en yuksek saatlik 75.3 mm/h (Ayancik)
        axb.set_yticks([0, 25, 50, 75])
        axb.tick_params(axis="y", labelsize=BASE - 8, colors="#4E7A93")
        axb.grid(False)

        ax.fill_between(t, 0, cum, color=CUM_C, alpha=0.16, zorder=3)
        ax.plot(t, cum, color=CUM_C, lw=3.4, zorder=4)
        ax.set_ylim(0, ymax)
        ax.set_yticks(np.arange(0, ymax + 1, 150))
        ax.set_zorder(axb.get_zorder() + 1)
        ax.patch.set_visible(False)
        ax.grid(True, ls=":", alpha=0.45)
        ax.tick_params(axis="y", labelsize=BASE - 6)

        el = int(g.Rakim.iloc[0])
        la, lo = g.Enlem.iloc[0], g.Boylam.iloc[0]
        ax.text(0.012, 0.93, f"{PRETTY[name]}", transform=ax.transAxes,
                ha="left", va="top", fontsize=BASE - 4, fontweight="bold", zorder=6)
        ax.text(0.012, 0.60, f"{la:.3f}{DEG}N, {lo:.3f}{DEG}E · {el} m",
                transform=ax.transAxes, ha="left", va="top",
                fontsize=BASE - 8, color="#444444", zorder=6)
        ax.text(0.988, 0.93, f"{cum[-1]:.1f} mm", transform=ax.transAxes,
                ha="right", va="top", fontsize=BASE - 4, fontweight="bold",
                color=CUM_C, zorder=6,
                bbox=dict(boxstyle="round,pad=0.26", fc="white", ec=CUM_C,
                          lw=1.6, alpha=0.95))

    axes[-1].xaxis.set_major_locator(mdates.HourLocator(interval=12))
    axes[-1].xaxis.set_minor_locator(mdates.HourLocator(interval=3))
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H:%M"))
    axes[-1].tick_params(axis="x", labelsize=BASE - 5)
    axes[-1].set_xlim(pd.Timestamp(WIN[0]), pd.Timestamp(WIN[1]))
    axes[-1].set_xlabel("Time (UTC)", fontsize=BASE)

    fig.text(0.018, 0.55, "Cumulative precipitation (mm)", rotation=90,
             va="center", ha="center", fontsize=BASE, color=CUM_C)
    fig.text(0.982, 0.55, "Hourly precipitation (mm h$^{-1}$)", rotation=90,
             va="center", ha="center", fontsize=BASE - 2, color="#4E7A93")
    fig.subplots_adjust(left=0.093, right=0.925, top=0.985, bottom=0.055,
                        hspace=0.09)

    save(fig, "figure_S2_cumulative")
    plt.close(fig)

    print(f"  {'istasyon':26s} {'toplam':>8s} {'pik saat':>18s} {'pik':>7s}")
    print("  " + "-" * 64)
    for name in STATIONS:
        g = d[d.Istasyon_Adi == name].sort_values("dt")
        i = int(g.precip_mm.to_numpy().argmax())
        print(f"  {PRETTY[name]:26s} {g.precip_mm.sum():8.1f} "
              f"{str(g.dt.iloc[i])[5:16]:>18s} {g.precip_mm.iloc[i]:7.1f}")


if __name__ == "__main__":
    main()
