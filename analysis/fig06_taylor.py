# -*- coding: utf-8 -*-
"""
fig06_taylor.py -- Figure 6: uc degisken icin Taylor diyagramlari.

Panel (a) 2-m sicaklik, (b) 10 m ruzgar hizi, (c) saatlik yagis.
Her panelde bes mikrofizik semasi ust uste; her sema ayri renk VE ayri marker.
Her panelin sol alt kosesinde, bes semanin kumelendigi bolgeyi buyuten bir
yakinlastirma kutusu var -- semalar ayirt edilemeyecek kadar yakin oldugu icin.

Istatistik: her istasyon icin ayri hesaplanan (korelasyon, std_model/std_obs)
degerlerinin istasyonlar uzerinden ORTALAMASI. Makale metninin (§3.1.1)
alintiladigi buyukluk budur. Kucuk seffaf noktalar tek tek istasyonlardir.

Kaynak: run'lariyla dogrulanmis merged CSV'ler (11_verify_all_csvs.py).
MP28 icin "new" OLMAYAN dosya kullanilir; "new" olan hicbir kosumla tutmuyor.
"""
import os
import sys
import json

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import use_style, save, BASE

from paths import ROOT, DATA, OBS

SCHEMES = {
    "MP6 (WSM6)":      dict(csv="merged_obs_wrf_era5_micro6_sstoff.csv",
                            color="#E69F00", marker="o"),
    "MP8 (Thompson)":  dict(csv="merged_obs_wrf_era5_micro8_sstoff.csv",
                            color="#0072B2", marker="s"),
    "MP9 (Milbrandt)": dict(csv="merged_obs_wrf_era5_micro9_sstoff.csv",
                            color="#009E73", marker="^"),
    "MP10 (Morrison)": dict(csv="merged_obs_wrf_era5_micro10_sstoff.csv",
                            color="#CC79A7", marker="D"),
    "MP28 (aerosol-aware Thompson)": dict(csv="merged_obs_wrf_era5_micro28_sstoff.csv",
                                          color="#D55E00", marker="*"),
}
CONTROL = "MP28 (aerosol-aware Thompson)"

PANELS = [("a", "temp_C", "t2m_wrf", "2-m temperature", 1.6, 0.5),
          ("b", "wspd_ms", "wspd_wrf", "10-m wind speed", 2.5, 0.5),
          ("c", "precip_mm", "precip_wrf", "Hourly precipitation", 1.6, 0.5)]

WIN = ("2021-08-09 00:00:00", "2021-08-13 00:00:00")
MIN_N = 24
CORR_TICKS = [0.0, 0.2, 0.4, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99]
GREEN = "#5E8C61"


def per_station(csv, oc, mc):
    # Per-station (R, sigma_model/sigma_obs) pairs are shipped with the repo
    # (data/processed/taylor_per_station.json); the full merged station files
    # are only needed to recompute them (see data/obs/README.md).
    cache = os.path.join(DATA, "taylor_per_station.json")
    if os.path.exists(cache):
        return np.array(json.load(open(cache, encoding="utf-8"))[csv][oc])
    d = pd.read_csv(os.path.join(ROOT, csv))
    d["dt"] = pd.to_datetime(d["datetime"])
    d = d[(d.dt >= WIN[0]) & (d.dt <= WIN[1])]
    out = []
    for _, g in d.groupby("Istasyon_No"):
        o = g[oc].to_numpy(float)
        m = g[mc].to_numpy(float)
        v = np.isfinite(o) & np.isfinite(m)
        if v.sum() < MIN_N:
            continue
        o, m = o[v], m[v]
        if o.std() == 0 or m.std() == 0:
            continue
        out.append((float(np.corrcoef(o, m)[0, 1]), float(m.std() / o.std())))
    return np.array(out)


def frame(ax, smax, dr):
    """Taylor cercevesi: yaricap = std orani, aci = arccos(R)."""
    th = np.linspace(0, np.pi / 2, 300)

    # merkezlenmis RMSD cemberleri (referans (1,0) etrafinda)
    for c in np.arange(dr, 2.6, dr):
        a = np.linspace(0, np.pi, 400)
        x, y = 1.0 + c * np.cos(a), c * np.sin(a)
        rr, tt = np.hypot(x, y), np.arctan2(y, x)
        k = (rr <= smax) & (tt >= 0) & (tt <= np.pi / 2)
        if k.sum() > 3:
            ax.plot(tt[k], rr[k], color=GREEN, lw=1.0, alpha=0.55, zorder=1)

    # sabit std orani yaylari
    for t in np.arange(dr, smax + 1e-9, dr):
        ax.plot(th, np.full_like(th, t), color="0.78", lw=0.9, ls=":", zorder=1)
    ax.plot(th, np.ones_like(th), color="#111111", lw=2.0, ls="--", zorder=2)

    # sabit korelasyon isinlari + arc disinda etiket
    for r in CORR_TICKS:
        a = np.arccos(r)
        ax.plot([a, a], [0, smax], color="0.78", lw=0.9, ls=":", zorder=1)
        ax.text(a, smax * 1.07, f"{r:g}", fontsize=BASE - 6, ha="center",
                va="center", zorder=4)
    ax.text(np.deg2rad(44), smax * 1.25, "Correlation", fontsize=BASE - 1,
            ha="center", va="center", rotation=-46, zorder=4)

    ax.set_thetamin(0)
    ax.set_thetamax(90)
    ax.set_rlim(0, smax)
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks(np.arange(dr, smax + 1e-9, dr))
    ax.set_yticklabels([f"{t:g}" for t in np.arange(dr, smax + 1e-9, dr)],
                       fontsize=BASE - 6)
    ax.set_rlabel_position(0)
    ax.tick_params(axis="y", pad=1)
    ax.plot(0, 1.0, marker="o", ms=15, mfc="#111111", mec="white", mew=2.0, zorder=9)


def main():
    use_style()
    fig = plt.figure(figsize=(23.0, 9.6))
    rows_all = []

    for k, (tag, oc, mc, label, smax, dr) in enumerate(PANELS):
        ax = fig.add_subplot(1, 3, k + 1, projection="polar")
        frame(ax, smax, dr)

        pts_all, means = {}, {}
        for name, cfg in SCHEMES.items():
            p = per_station(cfg["csv"], oc, mc)
            pts_all[name] = p
            means[name] = (float(p[:, 0].mean()), float(p[:, 1].mean()))
            keep = p[:, 1] <= smax
            ax.plot(np.arccos(p[keep, 0]), p[keep, 1], ls="none", marker="o",
                    ms=4.0, mfc=cfg["color"], mec="none", alpha=0.20, zorder=3)
            rows_all.append((label, name, means[name][0], means[name][1],
                             len(p), int((~keep).sum())))

        for name, cfg in SCHEMES.items():
            r, s = means[name]
            ax.plot(np.arccos(r), s, ls="none", marker=cfg["marker"],
                    ms=30 if name == CONTROL else 18, mfc=cfg["color"],
                    mec="#111111", mew=1.8, zorder=8,
                    label=name if k == 0 else None)

        # --- yakinlastirma kutusu: bes semanin kumesi ---
        xs = [s * np.cos(np.arccos(r)) for r, s in means.values()]
        ys = [s * np.sin(np.arccos(r)) for r, s in means.values()]
        cx, cy = np.mean(xs), np.mean(ys)
        half = max(max(np.ptp(xs), np.ptp(ys)) * 0.95, 0.012)
        ins = ax.inset_axes([0.02, 0.03, 0.34, 0.34])
        for name, cfg in SCHEMES.items():
            r, s = means[name]
            ins.plot(s * np.cos(np.arccos(r)), s * np.sin(np.arccos(r)), ls="none",
                     marker=cfg["marker"], ms=22 if name == CONTROL else 14,
                     mfc=cfg["color"], mec="#111111", mew=1.6)
        ins.set_xlim(cx - half, cx + half)
        ins.set_ylim(cy - half, cy + half)
        ins.set_xticks([]); ins.set_yticks([])
        ins.grid(False)
        ins.set_facecolor("#FBFBFB")
        for sp in ins.spines.values():
            sp.set_linewidth(1.6); sp.set_edgecolor("#111111")
        ins.set_title("all five schemes", fontsize=BASE - 7, pad=3)

        ax.set_title(f"({tag})  {label}", fontsize=BASE + 1, fontweight="bold", pad=34)

    h, l = fig.axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=5, fontsize=BASE - 4, frameon=True,
               framealpha=0.96, bbox_to_anchor=(0.5, 0.005), handletextpad=0.5,
               columnspacing=1.5)
    fig.subplots_adjust(left=0.05, right=0.985, top=0.86, bottom=0.17, wspace=0.30)
    for xc in (0.180, 0.517, 0.855):
        fig.text(xc, 0.128, "Normalised standard deviation", fontsize=BASE - 2,
                 ha="center", va="center")

    print(f"  {'degisken':22s} {'sema':32s} {'corr':>7s} {'std orani':>10s} {'n_ist':>6s}")
    print("  " + "-" * 84)
    for label, name, r, s, n, off in rows_all:
        note = f"   ({off} istasyon cerceve disi)" if off else ""
        print(f"  {label:22s} {name:32s} {r:7.3f} {s:10.3f} {n:6d}{note}")

    save(fig, "figure_06_taylor")
    plt.close(fig)


if __name__ == "__main__":
    main()
