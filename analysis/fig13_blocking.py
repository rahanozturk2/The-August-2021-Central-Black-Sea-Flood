# -*- coding: utf-8 -*-
"""
fig13_blocking.py -- Rev1 yeni figur: bloklama izleri, Mountain-ON vs Mountain-OFF,
11 Agustos 2021 09:00 UTC (yagis: 09-10 UTC).

(a) ON  10 m ruzgar + yagis      (b) OFF ayni
(c) ON - OFF deniz seviyesi basinci, yalniz deniz (karada SLP indirgemesi guvenilmez)
(d) 34.0-34.6 E ortalamasi, enleme gore 10 m kuzeyli (-v) ve kiyiya paralel (u) bilesen
Fonksiyonlar 27_blocking_frames.py'den alinir.
"""
import os, sys, importlib.util
import numpy as np
from netCDF4 import Dataset
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cikofig import use_style, save, BASE
spec = importlib.util.spec_from_file_location("bf", os.path.join(HERE, "27_blocking_frames.py"))
bf = importlib.util.module_from_spec(spec); spec.loader.exec_module(bf)

T = "2021-08-11_09:00:00"
# without the raw wrfout files, the hourly surface fields of this repository are used
from paths import DATA
PUBLIC = {k: os.path.join(DATA, "hourly", f"wrf_d02_hourly_{n}.nc") for k, n in (("ON", "MP28"), ("OFF", "MP28_mountain_off"))}
RAW = bool(bf.index(bf.RUNS["ON"]))
EXT = (32.8, 36.2, 41.2, 42.8)
BAND = (34.0, 34.6)


def get(k):
    if not RAW:
        h = int((np.datetime64(T.replace("_", "T")) - np.datetime64("2021-08-09T00:00:00")) / np.timedelta64(1, "h"))
        with Dataset(PUBLIC[k]) as d:
            return tuple(np.asarray(d[v][h], dtype=float) for v in ("U10", "V10", "SLP", "PRECIP_1H"))
    ix = bf.index(bf.RUNS[k])
    pos = [i for i, (t, _, _) in enumerate(ix) if t == T][0]
    _, f, kk = ix[pos]; _, fn, kn = ix[pos + 1]
    return bf.fields(f, kk, fn, kn)


def main():
    use_style()
    nc = Dataset(bf.index(bf.RUNS["ON"])[0][1] if RAW else PUBLIC["ON"])
    LAT, LON, HGT, LM = (np.asarray(nc[v][0] if RAW else nc[v][:]) for v in ("XLAT", "XLONG", "HGT", "LANDMASK")); nc.close()
    F = {k: get(k) for k in ("ON", "OFF")}

    fig = plt.figure(figsize=(22, 17))
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 0.04], hspace=0.22, wspace=0.12)
    sk = (slice(None, None, 10), slice(None, None, 10))
    for c, k in enumerate(("ON", "OFF")):
        ax = fig.add_subplot(gs[0, c])
        u, v, slp, pr = F[k]
        cf = ax.pcolormesh(LON, LAT, np.hypot(u, v), cmap="viridis", vmin=0, vmax=14, shading="auto")
        ax.contour(LON, LAT, LM, [0.5], colors="w", linewidths=1.8)
        ax.contour(LON, LAT, HGT, [500, 1000, 1500], colors="0.85", linewidths=0.9,
                   linestyles="-" if k == "ON" else "--")
        ax.contour(LON, LAT, pr, [10, 30], colors=["#ff4fd8", "#ff0000"], linewidths=[1.8, 2.8])
        ax.quiver(LON[sk], LAT[sk], u[sk], v[sk], color="w", scale=220, width=0.0028)
        ax.axvline(BAND[0], color="w", ls=":", lw=1.4); ax.axvline(BAND[1], color="w", ls=":", lw=1.4)
        ax.set_xlim(EXT[:2]); ax.set_ylim(EXT[2:]); ax.set_aspect(1 / np.cos(np.radians(41.9)))
        ax.set_title(f"({'ab'[c]}) Mountain-{k}: 10-m wind and precipitation", fontsize=BASE - 2, loc="left")
        ax.set_xlabel("Longitude (°E)")
        if c == 0:
            ax.set_ylabel("Latitude (°N)")
    cax = fig.add_subplot(gs[0, 2]); fig.colorbar(cf, cax=cax).set_label("10-m wind speed (m s$^{-1}$)")

    ax = fig.add_subplot(gs[1, 0])
    d = np.where(LM == 0, F["ON"][2] - F["OFF"][2], np.nan)
    cd = ax.pcolormesh(LON, LAT, d, cmap="RdBu_r", vmin=-1.5, vmax=1.5, shading="auto")
    ax.contourf(LON, LAT, LM, [0.5, 1.5], colors=["0.82"])
    ax.contour(LON, LAT, LM, [0.5], colors="k", linewidths=1.6)
    du, dv = F["ON"][0] - F["OFF"][0], F["ON"][1] - F["OFF"][1]
    m = (LM == 0)[sk]
    ax.quiver(LON[sk][m], LAT[sk][m], du[sk][m], dv[sk][m], color="k", scale=160, width=0.0028)
    ax.set_xlim(EXT[:2]); ax.set_ylim(EXT[2:]); ax.set_aspect(1 / np.cos(np.radians(41.9)))
    ax.set_title("(c) ON − OFF: SLP and 10-m wind (sea)", fontsize=BASE - 2, loc="left")
    ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
    cb = fig.colorbar(cd, ax=ax, orientation="horizontal", pad=0.12, shrink=0.8, aspect=35)
    cb.set_label("ΔSLP (hPa)")

    ax = fig.add_subplot(gs[1, 1:])
    band = (LON >= BAND[0]) & (LON <= BAND[1])
    jrows = range(LAT.shape[0])
    lat_r = np.array([LAT[j][band[j]].mean() if band[j].any() else np.nan for j in jrows])
    sea_r = np.array([(LM[j][band[j]] == 0).mean() if band[j].any() else np.nan for j in jrows])
    for k, ls in (("ON", "-"), ("OFF", "--")):
        u, v = F[k][0], F[k][1]
        nn = np.array([(-v[j][band[j]]).mean() if band[j].any() else np.nan for j in jrows])
        uu = np.array([u[j][band[j]].mean() if band[j].any() else np.nan for j in jrows])
        lw = 3.6 if k == "ON" else 2.6
        ax.plot(lat_r, nn, color="#0072B2", ls=ls, lw=lw, label=f"{k}: northerly component (−v)")
        ax.plot(lat_r, uu, color="#D55E00", ls=ls, lw=lw, label=f"{k}: along-coast component (u)")
    coast = lat_r[np.nanargmin(np.abs(sea_r - 0.5))]
    ax.axvline(coast, color="k", ls="-.", lw=1.6); ax.text(coast - 0.01, -1.5, "coast", fontsize=BASE - 5)
    ax.axhline(0, color="0.5", lw=1)
    ax.set_xlim(42.8, 41.2)
    ax.set_ylim(-2, 14)
    ax.set_xlabel("Latitude (°N)   (flow from left to right)")
    ax.set_ylabel("10-m wind (m s$^{-1}$)")
    ax.set_title(f"(d) 10-m wind averaged over {BAND[0]:.2f}°E–{BAND[1]:.2f}°E", fontsize=BASE - 2, loc="left")
    ax.legend(fontsize=BASE - 6, loc="upper left", ncol=2, framealpha=0.95)
    ax.grid(True, ls=":", alpha=0.5)
    fig.suptitle("11 August 2021, 09:00 UTC (precipitation 09:00–10:00 UTC)", fontsize=BASE, y=0.94)
    save(fig, "figure_13_blocking")
    plt.close(fig)
    print("ok")


if __name__ == "__main__":
    main()
