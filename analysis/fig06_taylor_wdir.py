# -*- coding: utf-8 -*-
"""
fig06_taylor_wdir.py -- Figure 6: Taylor diagrams (a-c, drawing functions in fig06_taylor.py) and the errors of
the 10-m wind direction (d, from 34_wind_dir.py).
"""
import os, sys, json
from paths import DATA
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fig06_taylor as F6
from cikofig import use_style, save, BASE

# histogram of the direction errors (34_wind_dir.py); the station pairs contain MGM data and are not redistributed
HI = json.load(open(os.path.join(DATA, "wind_dir_hist.json"), encoding="utf-8"))
S = json.load(open(os.path.join(DATA, "wind_dir_stats.json"), encoding="utf-8"))
SHORT = dict(zip(F6.SCHEMES, ["MP6", "MP8", "MP9", "MP10", "MP28"]))


def taylor(ax, tag, oc, mc, label, smax, dr):
    F6.frame(ax, smax, dr)
    for name, cfg in F6.SCHEMES.items():
        p = F6.per_station(cfg["csv"], oc, mc)
        keep = p[:, 1] <= smax
        ax.plot(np.arccos(p[keep, 0]), p[keep, 1], ls="none", marker="o", ms=4, mfc=cfg["color"],
                mec="none", alpha=0.2, zorder=3)
        r, s = p[:, 0].mean(), p[:, 1].mean()
        ax.plot(np.arccos(r), s, ls="none", marker=cfg["marker"], ms=28 if name == F6.CONTROL else 17,
                mfc=cfg["color"], mec="k", mew=1.8, zorder=8, label=SHORT[name])
    # yakinlastirma kutusu (orijinal Fig 6 ile ayni)
    means = {n: (F6.per_station(c["csv"], oc, mc)[:, 0].mean(), F6.per_station(c["csv"], oc, mc)[:, 1].mean())
             for n, c in F6.SCHEMES.items()}
    xs = [s * r for r, s in means.values()]; ys = [s * np.sin(np.arccos(r)) for r, s in means.values()]
    cx, cy = np.mean(xs), np.mean(ys); half = max(max(np.ptp(xs), np.ptp(ys)) * 0.95, 0.012)
    ins = ax.inset_axes([0.02, 0.03, 0.34, 0.34])
    for n, c in F6.SCHEMES.items():
        r, s = means[n]
        ins.plot(s * r, s * np.sin(np.arccos(r)), ls="none", marker=c["marker"], ms=20 if n == F6.CONTROL else 13,
                 mfc=c["color"], mec="k", mew=1.5)
    ins.set_xlim(cx - half, cx + half); ins.set_ylim(cy - half, cy + half)
    ins.set_xticks([]); ins.set_yticks([]); ins.set_facecolor("#FBFBFB")
    ax.set_title(f"({tag})  {label}", fontsize=BASE, fontweight="bold", pad=46)


def main():
    use_style()
    fig = plt.figure(figsize=(20, 19))
    for k, pan in enumerate(F6.PANELS):
        ax = fig.add_subplot(2, 2, k + 1, projection="polar")
        taylor(ax, *pan)
    ax = fig.add_subplot(2, 2, 4)
    bins = np.arange(-180, 181, 15)
    for name, cfg in F6.SCHEMES.items():
        sh = SHORT[name]
        h = np.array(HI[sh])
        st = S[sh]["all"]
        ax.step(bins[:-1] + 7.5, 100 * h / h.sum(), where="mid", color=cfg["color"],
                lw=4 if sh == "MP28" else 2.2, label=f"{sh}: {st['mae']:.0f}°, {st['bias']:+.0f}°")
    ax.axvline(0, color="k", lw=1.2); ax.axvspan(-45, 45, color="0.92", zorder=0)
    ax.set_xlim(-180, 180); ax.set_xticks(range(-180, 181, 45))
    ax.set_xlabel("Direction error, model − observed (°)", fontsize=BASE)
    ax.set_ylabel("Share of hours (%)", fontsize=BASE); ax.tick_params(labelsize=BASE - 2)
    ax.legend(fontsize=BASE - 2, title="MAE, bias", title_fontsize=BASE - 2, loc="upper right", framealpha=0.95, handlelength=1.2, borderpad=0.3, labelspacing=0.25)
    ax.set_ylim(0, 24)
    ax.set_title("(d)  10-m wind direction", fontsize=BASE, fontweight="bold", loc="left", pad=14)
    ax.grid(True, ls=":", alpha=0.5)
    h, l = fig.axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=5, fontsize=BASE, bbox_to_anchor=(0.5, 0.0))
    fig.subplots_adjust(left=0.06, right=0.97, top=0.93, bottom=0.115, hspace=0.34, wspace=0.25)
    save(fig, "figure_06_taylor_diagrams"); plt.close(fig)


if __name__ == "__main__":
    main()
