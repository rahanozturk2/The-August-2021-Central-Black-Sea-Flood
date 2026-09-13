# -*- coding: utf-8 -*-
"""
fig07_hyetograph.py -- Figure 7: olay boyunca saatlik yagis siddeti.

Gri sutunlar : Bozkurt/Mamatlar olcerinin saatlik kaydi (en yuksek olay toplami)
Renkli cizgi : bes mikrofizik semasi, her birinin kutu icindeki "olay toplami en
               yuksek" grid noktasindan alinan saatlik seri

ZAMAN KONVANSIYONU (kritik):
  Butun seriler SOL KENAR etiketlidir -- "10:00" etiketi 10:00-11:00 UTC arasinda
  dusen yagisi gosterir.

  MGM'nin konvansiyonu ampirik olarak belirlendi: MGM saatlik yagisi, zaman
  konvansiyonu kanitlanmis IMERG'e karsi kaydirilarak test edildi. Korelasyon tam
  kaymasiz noktada zirve yapiyor (ortanca 0.542; -1 saatte 0.463, +1 saatte 0.464)
  -> MGM de IMERG gibi SOL KENAR.

  Model saatlik yagisi bu yuzden ILERI fark ile hesaplanir:
      P(t) = accum(t+1) - accum(t)
  Bu, merged CSV'lerdeki precip_wrf ile birebir ayni konvansiyondur.

  DIKKAT: eski figur GERI fark kullaniyordu, yani model cizgileri gozleme gore
  bir saat GEC ciziliyordu. Metindeki tum model pik saatleri bu yuzden bir saat
  ileri yazilmis (bkz. out/CORRECTIONS_for_manuscript.md).
"""
import os
import sys
import json

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import use_style, save, BASE
from paths import DATA

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(DATA, "fig7_series.json")

STYLE = {
    "MP6 (WSM6)":      dict(color="#E69F00", ls="--", lw=2.2),
    "MP8 (Thompson)":  dict(color="#0072B2", ls="--", lw=2.2),
    "MP9 (Milbrandt)": dict(color="#009E73", ls="--", lw=2.2),
    "MP10 (Morrison)": dict(color="#CC79A7", ls="--", lw=2.2),
    "MP28 (aerosol-aware Thompson)": dict(color="#D55E00", ls="-", lw=4.2),
}
CONTROL = "MP28 (aerosol-aware Thompson)"
BOZ = "BOZKURT/MAMATLAR KÖYÜ"
DEV = "DEVRAKANİ/KUZ KÖYÜ"

XLIM = ("2021-08-10 00:00", "2021-08-12 00:00")


def main():
    use_style()
    with open(CACHE, encoding="utf-8") as f:
        D = json.load(f)

    obs = D["_obs"][BOZ]
    ot = pd.to_datetime(obs["times"])
    ov = np.asarray(obs["series"], float)
    dev = D["_obs"][DEV]
    dt_ = pd.to_datetime(dev["times"])
    dv = np.asarray(dev["series"], float)

    fig, ax = plt.subplots(figsize=(19.5, 9.4))

    # Butun seriler SOL KENAR etiketli: "h" etiketi h..h+1 saatini gosterir.
    # Bu yuzden hepsi ilgili saatin ORTASINA cizilir; sutunlar saati tam kaplar.
    HALF = pd.Timedelta(minutes=30)
    Q1, Q3 = pd.Timedelta(minutes=15), pd.Timedelta(minutes=45)
    W = 0.5 / 24.0                       # yarim saat genisliginde ikili sutun

    ax.bar(ot + Q1, ov, width=W, color="#8A8A8A", alpha=0.75, edgecolor="#3A3A3A",
           lw=0.7, zorder=2, label="Observed, Bozkurt/Mamatlar")
    ax.bar(dt_ + Q3, dv, width=W, color="#C8C8C8", alpha=0.75, edgecolor="#6A6A6A",
           lw=0.7, zorder=2, label="Observed, Devrekani/Kuz")

    for name, st in STYLE.items():
        t = pd.to_datetime(D[name]["times"]) + HALF
        v = np.asarray(D[name]["A"]["series"], float)
        ax.plot(t, v, color=st["color"], ls=st["ls"], lw=st["lw"],
                alpha=1.0 if name == CONTROL else 0.85,
                zorder=6 if name == CONTROL else 4, label=name)

    i = int(np.argmax(dv))

    mp = D[CONTROL]["A"]
    pt = pd.to_datetime(mp["peak_time"])
    nxt = (pt + pd.Timedelta(hours=1)).strftime("%H:%M")
    ax.annotate(f"MP28 peak  {mp['peak']:.1f} mm h$^{{-1}}$\n"
                f"{pt.strftime('%d %b')}, {pt.strftime('%H:%M')}–{nxt} UTC",
                xy=(pt + HALF, mp["peak"]),
                xytext=(pd.Timestamp("2021-08-10 04:40"), 64),
                fontsize=BASE - 4, fontweight="bold", ha="center", zorder=9,
                bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#D55E00",
                          lw=2.0, alpha=0.96),
                arrowprops=dict(arrowstyle="-|>", lw=2.2, color="#D55E00",
                                shrinkA=0, shrinkB=8))
    onx = (dt_[i] + pd.Timedelta(hours=1)).strftime("%H:%M")
    ax.annotate(f"Highest observed rate  {dv[i]:.1f} mm h$^{{-1}}$\n"
                f"Devrekani, {dt_[i].strftime('%d %b')}, "
                f"{dt_[i].strftime('%H:%M')}–{onx} UTC\n"
                f"— the same hour as the MP28 peak",
                xy=(dt_[i] + Q3, dv[i]),
                xytext=(pd.Timestamp("2021-08-11 18:10"), 44),
                fontsize=BASE - 4, fontweight="bold", ha="center", zorder=9,
                bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#333333",
                          lw=2.0, alpha=0.96),
                arrowprops=dict(arrowstyle="-|>", lw=2.2, color="#333333",
                                shrinkA=0, shrinkB=8))

    ax.set_xlim(pd.Timestamp(XLIM[0]), pd.Timestamp(XLIM[1]))
    ax.set_ylim(0, 78)
    ax.set_ylabel("Hourly precipitation (mm h$^{-1}$)", fontsize=BASE)
    ax.set_xlabel("Time (UTC)", fontsize=BASE)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H:%M"))
    ax.xaxis.set_major_locator(mdates.HourLocator(interval=6))
    ax.xaxis.set_minor_locator(mdates.HourLocator(interval=1))
    ax.tick_params(axis="x", labelsize=BASE - 4)
    ax.grid(True, ls=":", alpha=0.45)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.145), ncol=4,
              fontsize=BASE - 6, framealpha=0.96, columnspacing=1.4,
              handletextpad=0.6)

    fig.subplots_adjust(left=0.062, right=0.985, top=0.965, bottom=0.255)
    save(fig, "figure_07_hyetograph")
    plt.close(fig)

    print(f"  {'sema':32s} {'pik (mm/h)':>11s}  zaman (sol kenar)")
    print("  " + "-" * 70)
    for name in STYLE:
        a = D[name]["A"]
        print(f"  {name:32s} {a['peak']:11.1f}  {a['peak_time']}")
    print(f"  {'GOZLEM Bozkurt':32s} {obs['peak']:11.1f}  {obs['peak_time']}")
    print(f"  {'GOZLEM Devrekani':32s} {dev['peak']:11.1f}  {dev['peak_time']}")


if __name__ == "__main__":
    main()
