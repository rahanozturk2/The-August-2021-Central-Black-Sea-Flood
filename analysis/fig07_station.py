# -*- coding: utf-8 -*-
"""
fig07_station.py -- Rev1: istasyonla ayni noktada saatlik yagis (Bozkurt ve Devrekani).
Veri: notes/station_collocated.json (24_station_collocated.py).
Cikti: out/fig7_bozkurt.png, out/fig7_Devre.png
"""
import os, sys, json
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
D = json.load(open(os.path.join(DATA, "station_collocated.json"), encoding="utf-8"))
STYLE = {
    "MP6 (WSM6)":      dict(color="#E69F00", ls="--", lw=2.4),
    "MP8 (Thompson)":  dict(color="#0072B2", ls="--", lw=2.4),
    "MP9 (Milbrandt)": dict(color="#009E73", ls="--", lw=2.4),
    "MP10 (Morrison)": dict(color="#CC79A7", ls="--", lw=2.4),
    "MP28 (aerosol-aware Thompson)": dict(color="#D55E00", ls="-", lw=4.2),
}
TITLE = {"Bozkurt": "Bozkurt/Mamatlar", "Devrekani": "Devrekani/Kuz"}
STEM = {"Bozkurt": "fig7_bozkurt", "Devrekani": "fig7_Devre"}
HALF = pd.Timedelta(minutes=30)


def one(g):
    d = D[g]
    fig, ax = plt.subplots(figsize=(19.5, 9.4))
    ot = pd.to_datetime(d["obs"]["times"])
    ax.bar(ot + HALF, d["obs"]["series"], width=0.85 / 24, color="#9A9A9A", alpha=0.8,
           edgecolor="#3A3A3A", lw=0.7, zorder=2,
           label=f"Observed, {TITLE[g]} (event total {d['obs']['total']:.1f} mm)")
    for name, st in STYLE.items():
        s = d[name]
        t = pd.to_datetime(s["times"]) + HALF
        short = name.split(" ")[0]
        ax.plot(t, s["series"], color=st["color"], ls=st["ls"], lw=st["lw"],
                zorder=6 if short == "MP28" else 4,
                label=f"{short}: total {s['total']:.0f} mm, r = {s['r']:.2f}")
    ax.set_xlim(pd.Timestamp("2021-08-10 00:00"), pd.Timestamp("2021-08-12 00:00"))
    ax.set_ylim(0, 70)
    ax.set_ylabel("Hourly precipitation (mm h$^{-1}$)")
    ax.set_xlabel("Time (UTC)")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H:%M"))
    ax.xaxis.set_major_locator(mdates.HourLocator(interval=6))
    ax.xaxis.set_minor_locator(mdates.HourLocator(interval=1))
    ax.grid(True, ls=":", alpha=0.45)
    ax.text(0.01, 0.97, f"Model at the grid point nearest to the {TITLE[g]} gauge "
            f"({d['MP28 (aerosol-aware Thompson)']['lat']:.3f}°N, {d['MP28 (aerosol-aware Thompson)']['lon']:.3f}°E)\n"
            f"r: 10 Aug 12:00 – 11 Aug 18:00 UTC",
            transform=ax.transAxes, va="top", fontsize=BASE - 4,
            bbox=dict(boxstyle="round,pad=0.3", fc="w", ec="0.5", alpha=0.95))
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.145), ncol=3, fontsize=BASE - 6,
              framealpha=0.96, columnspacing=1.2)
    fig.subplots_adjust(left=0.062, right=0.985, top=0.965, bottom=0.27)
    save(fig, STEM[g])
    plt.close(fig)


if __name__ == "__main__":
    use_style()
    for g in ("Bozkurt", "Devrekani"):
        one(g)
    print("ok")
