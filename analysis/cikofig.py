# -*- coding: utf-8 -*-
"""
cikofig.py -- Makale figurleri icin ortak stil temeli.

Kullanim:
    from cikofig import use_style, save
    use_style()
    ...
    save(fig, "figure_06_taylor")     # out/ altina PNG + PDF yazar

Standart (Ra): temel fontsize 20, tum metin akademik Ingilizce, her ogesi okunur.
"""
import os
import matplotlib as mpl
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "figures")

BASE = 20  # Ra standardi

RC = {
    # --- tipografi ---
    "font.size":            BASE,
    "font.family":          "DejaVu Sans",
    "axes.titlesize":       BASE + 2,
    "axes.labelsize":       BASE,
    "xtick.labelsize":      BASE - 2,
    "ytick.labelsize":      BASE - 2,
    "legend.fontsize":      BASE - 2,
    "legend.title_fontsize": BASE - 1,
    "figure.titlesize":     BASE + 4,
    "axes.titleweight":     "bold",

    # --- cizgi / marker: kucultuldugunde de gorunur kalsin ---
    "lines.linewidth":      2.5,
    "lines.markersize":     9,
    "patch.linewidth":      1.2,

    # --- eksen ve tick'ler ---
    "axes.linewidth":       1.4,
    "xtick.major.width":    1.4,
    "ytick.major.width":    1.4,
    "xtick.major.size":     7,
    "ytick.major.size":     7,
    "xtick.minor.size":     4,
    "ytick.minor.size":     4,
    "xtick.direction":      "out",
    "ytick.direction":      "out",

    # --- grid ---
    "axes.grid":            True,
    "grid.linestyle":       ":",
    "grid.alpha":           0.45,
    "grid.linewidth":       1.0,

    # --- legend ---
    "legend.frameon":       True,
    "legend.framealpha":    0.92,
    "legend.edgecolor":     "0.3",
    "legend.borderpad":     0.6,

    # --- cikti ---
    "figure.dpi":           110,
    "savefig.dpi":          300,
    "savefig.bbox":         "tight",
    "savefig.pad_inches":   0.15,
    "figure.facecolor":     "white",
    "savefig.facecolor":    "white",
    "pdf.fonttype":         42,   # dergi sarti: gomulu TrueType, outline degil
    "ps.fonttype":          42,
}

# Bes MP semasi icin tek kaynak: renk + marker + cizgi stili.
# Renkler renk korligunde de ayrilir; marker sekli tek basina da ayirt eder.
SCHEMES = {
    "MP6 (WSM6)":       dict(color="#E69F00", marker="o", ls="--"),
    "MP8 (Thompson)":   dict(color="#0072B2", marker="s", ls="--"),
    "MP9 (Milbrandt)":  dict(color="#009E73", marker="^", ls="--"),
    "MP10 (Morrison)":  dict(color="#CC79A7", marker="D", ls="--"),
    "MP28 (Aerosol)":   dict(color="#D55E00", marker="*", ls="-"),   # kontrol: duz + kalin
}
CONTROL = "MP28 (Aerosol)"

# Mountain-ON / OFF deneyleri
EXPERIMENTS = {
    "Mountain-ON":  dict(color="#0072B2", marker="o", ls="-"),
    "Mountain-OFF": dict(color="#D55E00", marker="s", ls="--"),
}


def use_style():
    """rcParams'i makale standardina ayarlar."""
    mpl.rcParams.update(RC)


def style_for(name, emphasise_control=True):
    """Sema adi -> plot kwargs. Kontrol run'i kalin cizilir."""
    s = dict(SCHEMES.get(name, dict(color="0.4", marker="o", ls="-")))
    s["linewidth"] = 4.0 if (emphasise_control and name == CONTROL) else 2.2
    s["alpha"] = 1.0 if name == CONTROL else 0.85
    s["zorder"] = 5 if name == CONTROL else 3
    return s


def panel_label(ax, text, dx=0.015, dy=0.975, **kw):
    """(a), (b) ... panel etiketi -- sol ust, cerceveli."""
    kw.setdefault("fontsize", BASE + 1)
    kw.setdefault("fontweight", "bold")
    ax.text(dx, dy, text, transform=ax.transAxes, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.3", alpha=0.9), **kw)


def save(fig, stem, pdf=False, dpi=None):
    """out/ altina PNG (+PDF) yazar, yollari dondurur.

    out/ yalnizca teslim edilecek dosyalari icerir (figurler + CORRECTIONS).
    Teknik spec ve denetim belgeleri ciko/notes/ altindadir.
    """
    os.makedirs(OUT, exist_ok=True)
    paths = []
    p = os.path.join(OUT, stem + ".png")
    fig.savefig(p, dpi=dpi) if dpi else fig.savefig(p)
    paths.append(p)
    if pdf:
        p2 = os.path.join(OUT, stem + ".pdf")
        fig.savefig(p2); paths.append(p2)
    for p in paths:
        print(f"  kaydedildi -> {p}")
    return paths


# ---------------------------------------------------------------------------
# ORTAK YAGIS RENK SKALASI
# Fig. 5 (Kriging + IMERG) ve Fig. 9 (model toplam yagisi) ayni skalayi kullanir,
# boylece paneller dogrudan karsilastirilabilir.
#
# Kapsanan maksimumlar:  Kriging 457.5 mm | IMERG 350.7 mm | model MP28 502.0 mm
# ---------------------------------------------------------------------------
import numpy as _np
from matplotlib.colors import LinearSegmentedColormap as _LSC, BoundaryNorm as _BN

PRECIP_LEVELS = _np.array([0, 5, 10, 25, 50, 75, 100, 150, 200,
                           250, 300, 350, 400, 450, 500, 550])

_PRECIP_COLORS = [
    "#FFFFFF", "#D9F0FA", "#AADCF2", "#74C4E8", "#3F9BD9", "#2A6CBF",
    "#3AA65C", "#7CC24B", "#C6DE49", "#F5E13F", "#F7B32B", "#EF7B22",
    "#E0452C", "#B01E28", "#7B1350",
]
PRECIP_CMAP = _LSC.from_list("precip_total", _PRECIP_COLORS, N=256)
PRECIP_CMAP.set_over("#4A0A33")

PRECIP_NORM = _BN(PRECIP_LEVELS, ncolors=256, extend="max")
PRECIP_LABEL = "Event total precipitation (mm)"


def precip_kwargs():
    """contourf/pcolormesh icin ortak yagis skalasi argumanlari."""
    return dict(levels=PRECIP_LEVELS, cmap=PRECIP_CMAP, norm=PRECIP_NORM, extend="max")


# ---------------------------------------------------------------------------
# ORTAK ARAZI RENK SKALASI  (Fig. 1 ve arazi karsilastirma figuru)
# ---------------------------------------------------------------------------
TERRAIN_LEVELS = _np.array([0, 100, 200, 400, 600, 800, 1000, 1250,
                            1500, 1750, 2000, 2250, 2500, 2750])
TERRAIN_CMAP = _LSC.from_list("kure_terrain", [
    "#4F8B55", "#79A95E", "#A8C36A", "#D8D389", "#CBA968",
    "#B08350", "#8E6440", "#A98D7C", "#F0EAE4"], N=256)
TERRAIN_NORM = _BN(TERRAIN_LEVELS, ncolors=256, extend="max")
OCEAN_C = "#CFE4F2"
LANDBG_C = "#E8E3DB"
