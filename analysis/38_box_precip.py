# -*- coding: utf-8 -*-
# EN: Precipitation volumes of the land box and the sea box (Section 4.3).
"""
38_box_precip.py -- Rev1: Fig 14 icin iki kutuda yogunlasma fazi yagis hacmi (10 Ag 12:00 - 11 Ag 14:00
UTC saat basi etiketli, yani 15:00'e kadar birikim; 29_redistribution.load ile ayni).
  Kara kutusu : 33-35E, >= 41N, yalniz kara (LANDMASK = 1)
  Deniz kutusu: 33-36E, yalniz deniz (LANDMASK = 0), d02'nin kuzey ve dogu kenarindan 10 grid noktasi iceride
Hacim km3 = sum(mm * alan km2) * 1e-6. Cikti: notes/box_precip.json
"""
import os, sys, io, json, importlib.util
from paths import DATA
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAND = dict(lon=(33.0, 35.5), lat_min=41.0)
SEA = dict(lon=(33.0, 36.0), margin=10)


def masks(LAT, LON, LM):
    ny, nx = LAT.shape
    land = (LM == 1) & (LON >= LAND["lon"][0]) & (LON <= LAND["lon"][1]) & (LAT >= LAND["lat_min"])
    inner = np.zeros_like(LM, bool); inner[: ny - SEA["margin"], : nx - SEA["margin"]] = True   # kuzey + dogu
    sea = (LM == 0) & (LON >= SEA["lon"][0]) & (LON <= SEA["lon"][1]) & inner
    return land, sea


def main():
    # 29_redistribution stdout'u sarar; fig14 bu modulu import ettiginde iki kez sarilmasin diye burada yuklenir
    spec = importlib.util.spec_from_file_location("rd", os.path.join(HERE, "29_redistribution.py"))
    rd = importlib.util.module_from_spec(spec); spec.loader.exec_module(rd)
    out ={"LAND": LAND, "SEA": SEA, "phase": rd.PHASE}
    for k, run in rd.RUNS.items():
        h, T, LAT, LON, LM, AREA = rd.load(run)
        land, sea = masks(LAT, LON, LM)
        tot = h.sum(0)
        r = {}
        for nm, m in (("land", land), ("sea", sea)):
            r[nm] = dict(km3=float((tot * AREA)[m].sum() * 1e-6), mean_mm=float(np.average(tot[m], weights=AREA[m])),
                         area_km2=float(AREA[m].sum()), max_mm=float(tot[m].max()))
        out[k] = r
        print(f"{k:9s} kara {r['land']['km3']:.3f} km3 (ort {r['land']['mean_mm']:.0f} mm, {r['land']['area_km2']:.0f} km2) | "
              f"deniz {r['sea']['km3']:.3f} km3 (ort {r['sea']['mean_mm']:.0f} mm, {r['sea']['area_km2']:.0f} km2)")
        if k == "MP28 ON":
            ny, nx = LAT.shape
            out["sea_top_lat"] = float(LAT[ny - SEA["margin"] - 1, :].min())
            out["sea_east_lon"] = float(LON[:, nx - SEA["margin"] - 1].min())
            print(f"  deniz kutusu ust sinir ~{out['sea_top_lat']:.2f}N, dogu indeks siniri lon >= {out['sea_east_lon']:.2f}E")
    json.dump(out, open(os.path.join(DATA, "box_precip.json"), "w", encoding="utf-8"), indent=1)


if __name__ == "__main__":
    main()
