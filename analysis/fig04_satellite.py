# -*- coding: utf-8 -*-
"""
fig04_satellite.py -- Figure 4: uydu goruntulerinin tek figurde birlestirilmesi.

Girdi: Makale/fig_sep/figure_4[a-d]_sat_*.png  (Meteologix ekran goruntuleri)

Yapilanlar:
  1) Beyaz cerceve otomatik bulunur, harita alani kirpilir (dordu de 836x679).
  2) Ust arayuz butonlari (sol ust arac cubugu + sag ust paylas dugmesi) ve
     alttaki OpenStreetMap atif seridi kirpilir.
  3) Istege bagli ROI kirpmasi (CROP_FRAC) ile Karadeniz/Anadolu one alinir.
  4) 2x2 panel, (a)-(d) etiketleri ve UTC zaman damgalari eklenir.

DIKKAT -- kaynak tutarsizligi:
  (a) ve (d) "Satellite HD", (b) ve (c) "Satellite nature" urunudur.
  Bu iki urun farkli renk kompozitleridir; panel gorunumleri bu yuzden esit degil.
  Kalici cozum dordunu de ayni katmandan yeniden indirmektir. Bu script mevcut
  goruntulerle en iyi birlesimi uretir, urun farkini gideremez.
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import use_style, save, BASE

# Orijinal ekran goruntuleri burada. fig_sep'teki figure_4a..4d dosyalari bunlarin
# kopyalariydi ve yeni figurler kopyalanirken uzerlerine yazildi; kaynak burasi saglam.
from paths import CAL
SRC = os.path.join(CAL, "era5_params_sst_x", "sat")

# Manuscript'in anlattigi dort asama. Urun adlari otomatik tespit edildi
# (alt seritteki yazi genisligi: 183 px = "Satellite HD", 226 px = "Satellite nature").
PANELS = [
    ("a", "sat_2021081012.png", "10 August 2021, 12:00 UTC", "Satellite HD"),
    ("b", "sat_2021081018.png", "10 August 2021, 18:00 UTC", "Satellite nature"),
    ("c", "sat_2021081100.png", "11 August 2021, 00:00 UTC", "Satellite nature"),
    ("d", "sat_2021081109.png", "11 August 2021, 09:00 UTC", "Satellite HD"),
]

# Ayni klasordeki 12 goruntunun urun dagilimi (3 saatlik araliklarla):
#   Satellite HD     : 10 Agu 06, 09, 12, 15 | 11 Agu 06, 09, 12, 15 UTC
#   Satellite nature : 10 Agu 18, 21         | 11 Agu 00, 03        UTC
# HD gunduz, nature gece saatlerinde. Tek urunle tutarli bir dortlu ancak
# gunduz saatlerinden secilebilir (bkz. notes/figure_04_SPEC.md).

UI_TOP = 46        # ust arac cubugu yuksekligi (harita ustunden, px)
ATTRIB_BOTTOM = 18  # alttaki OSM atif seridi (px)

# ROI: harita alaninin hangi kismi kalsin (sol, ust, sag, alt) oranlari
CROP_FRAC = (0.00, 0.00, 0.78, 0.82)


def map_area(path):
    """Beyaz cerceveyi atip harita dikdortgenini dondurur."""
    im = Image.open(path).convert("RGB")
    a = np.asarray(im).astype(int)
    nonwhite = a.sum(2) < 720
    frac = nonwhite.mean(1)
    rows = np.where(frac > 0.9)[0]           # tam dolu harita satirlari
    cols = np.where(nonwhite.any(0))[0]
    top, bot = int(rows.min()), int(rows.max())
    left, right = int(cols.min()), int(cols.max())
    return im.crop((left, top, right + 1, bot + 1))


def clean(path):
    m = map_area(path)
    w, h = m.size
    m = m.crop((0, UI_TOP, w, h - ATTRIB_BOTTOM))      # arayuz + atif seridi
    w, h = m.size
    l, t, r, b = CROP_FRAC
    return m.crop((int(l * w), int(t * h), int(r * w), int(b * h)))


def main():
    use_style()
    imgs = []
    for tag, fn, when, prod in PANELS:
        im = clean(os.path.join(SRC, fn))
        imgs.append((tag, im, when, prod))
        print(f"  ({tag}) {fn:32s} -> {im.size[0]}x{im.size[1]}   [{prod}]")

    tw = min(i[1].size[0] for i in imgs)
    th = min(i[1].size[1] for i in imgs)
    imgs = [(t, im.resize((tw, th), Image.LANCZOS), w, p) for t, im, w, p in imgs]

    ar = th / tw
    fig, axes = plt.subplots(2, 2, figsize=(19.0, 19.0 * ar * 1.06))
    for ax, (tag, im, when, prod) in zip(axes.ravel(), imgs):
        ax.imshow(np.asarray(im), interpolation="lanczos", aspect="equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.grid(False)
        for s in ax.spines.values():
            s.set_linewidth(2.0)
            s.set_edgecolor("#111111")
        ax.text(0.018, 0.975, f"({tag})", transform=ax.transAxes, va="top", ha="left",
                fontsize=BASE + 2, fontweight="bold", zorder=5,
                bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#111111",
                          lw=2.0, alpha=0.95))
        ax.text(0.982, 0.975, when, transform=ax.transAxes, va="top", ha="right",
                fontsize=BASE - 3, fontweight="bold", zorder=5,
                bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#111111",
                          lw=1.6, alpha=0.95))

    fig.subplots_adjust(left=0.008, right=0.992, top=0.992, bottom=0.008,
                        wspace=0.018, hspace=0.018)
    # kaynak paneller 652x504 px; 300 dpi 4x bos buyutme olurdu
    save(fig, "figure_04_satellite", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
