# -*- coding: utf-8 -*-
"""
fig15_agnesi.py -- Figure 15: vertical velocity and potential temperature of the
dry and the moist idealized 2-D run, at the time of the strongest windward ascent
of the moist run (23 h). Input: idealized_agnesi_moist_dry.nc.
"""
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from netCDF4 import Dataset

from cikofig import use_style, save
from paths import DATA

F = 24
RED, BLUE, GREEN, BROWN = "#B2182B", "#2166AC", "#1B7837", "#6B5B4B"


def main():
    use_style()
    plt.rcParams.update({"font.size": F, "axes.titlesize": F + 1, "axes.labelsize": F,
                         "xtick.labelsize": F - 2, "ytick.labelsize": F - 2})
    n = Dataset(os.path.join(DATA, "idealized_agnesi_moist_dry.nc"))
    x, h = np.asarray(n["x"][:]), np.asarray(n["terrain"][:]) / 1e3
    k = int(np.abs(np.asarray(n["time"][:]) - 23.).argmin())
    wind, lee = (x >= -14) & (x < 0), (x > 0) & (x < 15)
    zc, lev = np.arange(0, 12.01, .04), np.arange(-12, 12.1, 1)
    fig, axes = plt.subplots(1, 2, figsize=(24, 10.5), sharey=True, gridspec_kw=dict(wspace=.06))
    for a, r, title in zip(axes, ("dry", "moist"), ("(a) Dry run", "(b) Moist run")):
        z, w, th = (np.asarray(n[r][v][k], float) for v in ("z", "w", "theta"))
        z = z / 1e3
        grid = lambda v: np.array([np.where(zc >= h[i], np.interp(zc, z[:, i], v[:, i]), np.nan)
                                   for i in range(x.size)]).T
        cf = a.contourf(x, zc, grid(w), lev, cmap="RdBu_r", norm=TwoSlopeNorm(0, -12, 12), extend="both")
        a.contour(x, zc, grid(th), np.arange(280, 400, 2), colors="#111", linewidths=.9, alpha=.6)
        if r == "moist":
            a.contour(x, zc, grid(np.asarray(n[r]["qhyd"][k], float)), [.1], colors=GREEN, linewidths=3)
        a.fill_between(x, 0, h, color=BROWN, zorder=5)
        a.axvline(0, color="k", ls=":", lw=1.8)
        a.set(xlim=(-40, 30), ylim=(0, 12), xlabel="Distance from the crest (km)", title=title)
        a.set_xticks(range(-30, 21, 10))
        a.grid(False)
        for m, pick, col, name, pos in ((wind, np.argmax, RED, "windward ascent", (-27, 10.3)),
                                        (lee, np.argmin, BLUE, "lee-side\nsubsidence", (8, 9.9))):
            q = np.where(z < 12, w, 0)[:, m]
            j, i = np.unravel_index(pick(q), q.shape)
            sign = "−" if q[j, i] < 0 else "+"
            a.annotate(name + "\n" + sign + f"{abs(q[j, i]):.1f} m s$^{{-1}}$", xy=(x[m][i], z[:, m][j, i]),
                       xytext=pos, color=col, fontsize=F - 2, va="center", zorder=8,
                       bbox=dict(boxstyle="round,pad=.3", fc="white", ec=col, lw=2.5, alpha=.95),
                       arrowprops=dict(arrowstyle="-|>", color=col, lw=3, mutation_scale=26))
    n.close()
    axes[0].set_ylabel("Height (km)")
    axes[0].annotate("", xy=(-25, .75), xytext=(-38, .75), zorder=6,
                     arrowprops=dict(arrowstyle="-|>", lw=4, color="#1B4F72", mutation_scale=30))
    axes[0].text(-24, .78, "inflow", color="#1B4F72", va="center", fontsize=F - 2, zorder=6)
    cb = fig.colorbar(cf, ax=axes, pad=.012, aspect=24, ticks=np.arange(-12, 13, 4))
    cb.set_label("Vertical velocity (m s$^{-1}$)")
    save(fig, "figure_15_agnesi", dpi=270)
    plt.close(fig)


if __name__ == "__main__":
    main()
