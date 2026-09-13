# -*- coding: utf-8 -*-
"""
fig08_hydrometeors.py -- Figure 8: hidrometeor karisim orani dusey profilleri.

YONTEM (eski notebook ile ayni, dogrulandi):
  Her sema icin
    1) analiz kutusu icinde olay toplami en yuksek grid noktasi bulunur,
    2) O NOKTADA sutun-maksimum QRAIN'in pik yaptigi zaman adimi secilir,
    3) profil o (nokta, zaman) ikilisinden alinir.
  Yani her sema KENDI en siddetli yagmur sutunu aninda gosterilir. Bu, iki semanin
  konvektif dongusu ayni fazda olmadigi icin dogru tercihtir ve QRAIN degerlerini
  otomatik olarak esitler (MP28 3.13, MP8 3.15 g/kg -> eslesmis karsilastirma).

  Secilen anlar: MP28 -> 11 Agu 10:00 UTC, MP8 -> 11 Agu 09:00 UTC.
  Eski caption ikisinin de 10:00 oldugunu soyluyordu; duzeltildi.

Manuscript §3.1.3 sayilari bu yontemle birebir uretiliyor:
  MP28 QGRAUP 1.53 ("1.54"), QSNOW 3.05 ("3.05")
  MP8  QGRAUP 0.58 ("0.58"), QSNOW 2.66 ("2.66")
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from netCDF4 import Dataset

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import use_style, save, BASE

from paths import CAL, DATA, OBS, IDEAL
FILE = "wrfout_d02_2021-08-11_00_00_00"
BOX = dict(lat=(41.5, 42.0), lon=(33.5, 35.0))

RUNS = {
    "MP28": dict(run="era5_micro28new_sstoff", ls="-", lw=3.8,
                 label="MP28 (aerosol-aware Thompson)"),
    "MP8":  dict(run="era5_micro8_sstoff", ls="--", lw=2.8,
                 label="MP8 (standard Thompson)"),
}
SPECIES = [("QCLOUD", "#D55E00", "Cloud water"),
           ("QRAIN",  "#0072B2", "Rain"),
           ("QSNOW",  "#56B4E9", "Snow"),
           ("QGRAUP", "#009E73", "Graupel")]
ZTOP = 13.0


def peak_profile(run):
    """Eski notebook mantigi: max-toplam noktasi + max sutun-QRAIN zamani."""
    nc = Dataset(os.path.join(CAL, run, FILE))
    LAT = np.asarray(nc.variables["XLAT"][0])
    LON = np.asarray(nc.variables["XLONG"][0])
    tot = (np.asarray(nc.variables["RAINC"][-1]) +
           np.asarray(nc.variables["RAINNC"][-1]))
    box = ((LAT >= BOX["lat"][0]) & (LAT <= BOX["lat"][1]) &
           (LON >= BOX["lon"][0]) & (LON <= BOX["lon"][1]))
    iy, ix = np.unravel_index(np.argmax(np.where(box, tot, -1)), tot.shape)

    qr = np.asarray(nc.variables["QRAIN"][:, :, iy, ix])
    k = int(np.argmax(qr.max(axis=1)))
    ts = ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]

    zw = (np.asarray(nc.variables["PH"][k, :, iy, ix]) +
          np.asarray(nc.variables["PHB"][k, :, iy, ix])) / 9.81
    z = 0.5 * (zw[:-1] + zw[1:]) / 1000.0
    p = (np.asarray(nc.variables["P"][k, :, iy, ix]) +
         np.asarray(nc.variables["PB"][k, :, iy, ix]))
    th = np.asarray(nc.variables["T"][k, :, iy, ix]) + 300.0
    T = th * (p / 1e5) ** (287.05 / 1004.5) - 273.15
    q = {s: np.asarray(nc.variables[s][k, :, iy, ix]) * 1000.0 for s, _, _ in SPECIES}
    nc.close()
    return dict(z=z, T=T, q=q, when=ts[k], lat=float(LAT[iy, ix]),
                lon=float(LON[iy, ix]), zfr=float(np.interp(0.0, T[::-1], z[::-1])))


def main():
    use_style()
    P = {t: peak_profile(c["run"]) for t, c in RUNS.items()}

    fig, ax = plt.subplots(figsize=(12.6, 11.2))
    zfm = float(np.mean([P[t]["zfr"] for t in P]))
    ax.axhspan(zfm, ZTOP, color="#EAF2F8", alpha=0.6, zorder=0)
    ax.axhline(zfm, color="#555555", lw=2.0, ls=(0, (6, 3)), zorder=3)
    ax.text(0.985, zfm + 0.15, f"0 °C level ({zfm:.1f} km)", transform=ax.get_yaxis_transform(),
            ha="right", va="bottom", fontsize=BASE - 5, color="#333333",
            style="italic", zorder=5)

    for tag, cfg in RUNS.items():
        d = P[tag]
        for s, col, _ in SPECIES:
            ax.plot(d["q"][s], d["z"], color=col, ls=cfg["ls"], lw=cfg["lw"],
                    alpha=1.0 if tag == "MP28" else 0.9, zorder=4)

    # graupel ve yagmur maksimumlarinin yuksekligi (metinde geciyor)
    dg = P["MP28"]["q"]["QGRAUP"]; zz = P["MP28"]["z"]
    ig = int(np.argmax(dg)); ir = int(np.argmax(P["MP28"]["q"]["QRAIN"]))
    ax.annotate(f"MP28 graupel core\n{dg[ig]:.2f} g kg$^{{-1}}$ at {zz[ig]:.1f} km",
                xy=(dg[ig], zz[ig]), xytext=(1.95, 8.2), fontsize=BASE - 5,
                fontweight="bold", ha="left", zorder=9,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#009E73",
                          lw=1.8, alpha=0.96),
                arrowprops=dict(arrowstyle="-|>", lw=2.0, color="#009E73",
                                shrinkA=0, shrinkB=6))
    ax.annotate(f"rain maximum\n{zz[ir]:.1f} km",
                xy=(P["MP28"]["q"]["QRAIN"][ir], zz[ir]), xytext=(1.75, 1.5),
                fontsize=BASE - 5, fontweight="bold", ha="left", zorder=9,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#0072B2",
                          lw=1.8, alpha=0.96),
                arrowprops=dict(arrowstyle="-|>", lw=2.0, color="#0072B2",
                                shrinkA=0, shrinkB=6))

    ax.set_xlim(0, 3.45)
    ax.set_ylim(0, ZTOP)
    ax.set_xlabel("Mixing ratio (g kg$^{-1}$)", fontsize=BASE)
    ax.set_ylabel("Height (km above mean sea level)", fontsize=BASE)
    ax.grid(True, ls=":", alpha=0.45)

    hs = [plt.Line2D([], [], color=c, lw=3.4) for _, c, _ in SPECIES]
    ls_ = [n for _, _, n in SPECIES]
    for t, c in RUNS.items():
        hs.append(plt.Line2D([], [], color="#444444", lw=3.4, ls=c["ls"]))
        ls_.append(f"{c['label']}, {P[t]['when'][11:16]} UTC")
    ax.legend(hs, ls_, loc="upper center", bbox_to_anchor=(0.5, -0.10), ncol=2,
              fontsize=BASE - 6, framealpha=0.96, handlelength=2.6, borderpad=0.6,
              columnspacing=1.6)

    fig.subplots_adjust(left=0.105, right=0.985, top=0.975, bottom=0.235)
    save(fig, "figure_08_hydrometeors")
    plt.close(fig)

    for t in P:
        d = P[t]
        print(f"  {t:5s}  {d['when']}  {d['lat']:.3f}N {d['lon']:.3f}E  "
              f"0C={d['zfr']:.2f} km")
        for s, _, nm in SPECIES:
            i = int(np.argmax(d["q"][s]))
            print(f"        {nm:12s} max {d['q'][s][i]:6.3f} g/kg @ {d['z'][i]:5.2f} km")


if __name__ == "__main__":
    main()
