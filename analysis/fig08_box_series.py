# -*- coding: utf-8 -*-
"""
fig08_box_series.py -- Rev1 Figure 8: bes mikrofizik semasi, her biri kendi kara
maksimumunda 9 x 9 km kutu ortalamasi. Veri: notes/fig8_box9_all.json
(23_fig8_box_series.py).

Paneller: (a) saatlik yagis, (b) bulut suyu, (c) kar, (d) graupel (+ MP9 icin dolu),
(e) bulut damlasi sayisi: MP9 ve MP28 tahmin ediyor (medyan, bulutlu noktalar);
MP6, MP8, MP10 sabit deger kullaniyor (WRF v4.4.1 kaynak kodu: WSM6 xncr = 300,
Thompson Nt_c = 100, Morrison ndcnst = 250 cm-3).
"""
import os, sys, json
from paths import DATA
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import use_style, save, BASE, SCHEMES

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(DATA, "fig8_box9_all.json"), encoding="utf-8"))
KEY = {"MP6": "MP6 (WSM6)", "MP8": "MP8 (Thompson)", "MP9": "MP9 (Milbrandt)",
       "MP10": "MP10 (Morrison)", "MP28": "MP28 (Aerosol)"}
LABEL = {"MP6": "MP6 (WSM6)", "MP8": "MP8 (Thompson)", "MP9": "MP9 (Milbrandt–Yau)",
         "MP10": "MP10 (Morrison)", "MP28": "MP28 (aerosol-aware Thompson)"}
FIXED_NC = {"MP6": 300.0, "MP8": 100.0, "MP10": 250.0}
XLIM = (pd.Timestamp("2021-08-10 12:00"), pd.Timestamp("2021-08-11 15:00"))
EPIS = [("2021-08-10 16:00", "2021-08-10 22:00"), ("2021-08-11 05:00", "2021-08-11 11:00")]
HALF = pd.Timedelta(minutes=30)


def sty(k):
    c = SCHEMES[KEY[k]]["color"]
    return dict(color=c, ls="-" if k == "MP28" else "--", lw=4.0 if k == "MP28" else 2.4,
                zorder=6 if k == "MP28" else 4)


def series(k, key):
    t = pd.to_datetime(D[k]["times"])
    v = np.array([np.nan if x is None else x for x in D[k][key]], float)
    return t, v


def main():
    use_style()
    fig, axs = plt.subplots(5, 1, figsize=(16, 15.5), sharex=True,
                            gridspec_kw=dict(height_ratios=[1.15, 1, 1, 1, 0.85]))
    order = ["MP6", "MP8", "MP9", "MP10", "MP28"]
    for k in order:
        t, v = series(k, "rain")
        axs[0].plot(t + HALF, v, label=k, **sty(k))
    axs[0].set_ylabel("Precipitation\n(mm h$^{-1}$)")

    for ax, keys, lab in ((axs[1], ("QCLOUD",), "Cloud water\n(kg m$^{-2}$)"),
                          (axs[2], ("QSNOW",), "Snow\n(kg m$^{-2}$)"),
                          (axs[3], ("QGRAUP", "QHAIL"), "Graupel (+hail)\n(kg m$^{-2}$)")):
        for k in order:
            t, v = series(k, keys[0])
            for extra in keys[1:]:
                v = v + series(k, extra)[1]
            ax.plot(t, v, marker="o", ms=4, **sty(k))
        ax.set_ylabel(lab)

    for k in ("MP9", "MP28"):
        t, v = series(k, "NC")
        axs[4].plot(t, v, marker="o", ms=4, **sty(k))
    for k, val in FIXED_NC.items():
        s = sty(k)
        axs[4].axhline(val, color=s["color"], ls=":", lw=2.6)
        axs[4].text(XLIM[1] - pd.Timedelta(minutes=20), val + 6 if val > 100 else val - 8, f"{k} fixed {val:.0f}",
                    color=s["color"], ha="right", va="bottom" if val > 100 else "top", fontsize=BASE - 2, fontweight="bold")
    axs[4].set_ylabel("Cloud droplet\nnumber (cm$^{-3}$)")
    axs[4].set_ylim(0, 370)

    for i, ax in enumerate(axs):
        for a, b in EPIS:
            ax.axvspan(pd.Timestamp(a), pd.Timestamp(b), color="0.88", alpha=0.6, zorder=0)
        ax.grid(True, ls=":", alpha=0.5)
        if ax is not axs[0] and ax is not axs[4]:
            ax.set_ylim(bottom=0)
        ax.text(0.008, 0.93, f"({'abcde'[i]})", transform=ax.transAxes, fontsize=BASE,
                fontweight="bold", va="top", ha="left",
                bbox=dict(boxstyle="round,pad=0.15", fc="w", ec="none", alpha=0.85))
    axs[0].set_ylim(0, 60); top = 60
    axs[0].text(pd.Timestamp("2021-08-10 19:00"), top * 0.97, "episode 1", ha="center", va="top",
                fontsize=BASE - 2, style="italic")
    axs[0].text(pd.Timestamp("2021-08-11 08:00"), top * 0.97, "episode 2", ha="center", va="top",
                fontsize=BASE - 2, style="italic")
    hl = axs[0].get_legend_handles_labels()
    axs[2].legend(*hl, loc="upper center", ncol=2, fontsize=BASE - 2, framealpha=0.95,
                  columnspacing=1.0, handlelength=1.8)
    for ax in axs:
        ax.tick_params(labelsize=BASE - 2)
        ax.yaxis.label.set_size(BASE)

    axs[-1].set_xlim(*XLIM)
    axs[-1].xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H:%M"))
    axs[-1].xaxis.set_major_locator(mdates.HourLocator(interval=3))
    axs[-1].xaxis.set_minor_locator(mdates.HourLocator(interval=1))
    axs[-1].set_xlabel("Time (UTC)")
    fig.align_ylabels(axs)
    fig.subplots_adjust(left=0.13, right=0.98, top=0.985, bottom=0.08, hspace=0.08)
    save(fig, "figure_08_box_series")
    plt.close(fig)
    print("ok")


if __name__ == "__main__":
    main()
