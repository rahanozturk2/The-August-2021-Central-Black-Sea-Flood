# -*- coding: utf-8 -*-
"""
14_fig8_profiles.py -- Figure 8 icin hidrometeor profillerini cikarir ve
manuscript'teki sayilarla karsilastirir.

Eski figur (notebook CELL 155) profilleri ELLE GOMULU dizilerden ciziyordu.
Burada dogrudan wrfout'tan cikarilir.

Iki konum secenegi test edilir:
  (S) ORTAK nokta  : MP28'in maksimum yagis grid noktasi, her iki sema icin ayni
  (K) KENDI noktasi: her sema kendi maksimum yagis grid noktasinda
Manuscript'teki sayilari hangisinin verdigi belirlenir.
"""
import os
import sys
import io
import json

import numpy as np
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import CAL, DATA, OBS, IDEAL
OUT = os.path.join(DATA, "fig8_profiles.json")

RUNS = {"MP28": "era5_micro28new_sstoff", "MP8": "era5_micro8_sstoff"}
FILE = "wrfout_d02_2021-08-11_00_00_00"
BOX = dict(lat=(41.5, 42.0), lon=(33.5, 35.0))
SPECIES = ["QRAIN", "QSNOW", "QGRAUP", "QCLOUD", "QICE"]

# manuscript §3.1.3, paragraf 71
CLAIMS = {"MP28": dict(QGRAUP=1.54, QSNOW=3.05),
          "MP8":  dict(QGRAUP=0.58, QSNOW=2.66)}


def times_of(nc):
    return ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]


def max_point(run):
    """Kutu icinde olay toplami en yuksek grid noktasi."""
    from glob import glob
    fs = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
    nc = Dataset(fs[-1])
    tot = (np.asarray(nc.variables["RAINC"][-1]) +
           np.asarray(nc.variables["RAINNC"][-1]))
    LAT = np.asarray(nc.variables["XLAT"][0])
    LON = np.asarray(nc.variables["XLONG"][0])
    nc.close()
    box = ((LAT >= BOX["lat"][0]) & (LAT <= BOX["lat"][1]) &
           (LON >= BOX["lon"][0]) & (LON <= BOX["lon"][1]))
    iy, ix = np.unravel_index(np.argmax(np.where(box, tot, -1)), tot.shape)
    return int(iy), int(ix), float(LAT[iy, ix]), float(LON[iy, ix])


def profile(run, iy, ix, when):
    nc = Dataset(os.path.join(CAL, run, FILE))
    ts = times_of(nc)
    k = ts.index(when)

    ph = np.asarray(nc.variables["PH"][k, :, iy, ix])
    phb = np.asarray(nc.variables["PHB"][k, :, iy, ix])
    zw = (ph + phb) / 9.81                       # w-seviyeleri, m AMSL
    z = 0.5 * (zw[:-1] + zw[1:]) / 1000.0        # kutle seviyeleri, km AMSL

    p = (np.asarray(nc.variables["P"][k, :, iy, ix]) +
         np.asarray(nc.variables["PB"][k, :, iy, ix]))
    th = np.asarray(nc.variables["T"][k, :, iy, ix]) + 300.0
    temp = th * (p / 100000.0) ** (287.05 / 1004.5) - 273.15   # C

    q = {v: np.asarray(nc.variables[v][k, :, iy, ix]) * 1000.0   # g/kg
         for v in SPECIES if v in nc.variables}
    hgt = float(nc.variables["HGT"][k, iy, ix])
    nc.close()

    # 0 C seviyesi (yukaridan asagi ilk isaret degisimi)
    zfr = float(np.interp(0.0, temp[::-1], z[::-1]))
    return dict(z=z.tolist(), temp=temp.tolist(), hgt=hgt, z_freezing=zfr,
                **{v: q[v].tolist() for v in q})


if __name__ == "__main__":
    pts = {r: max_point(RUNS[r]) for r in RUNS}
    print("Maksimum yagis grid noktalari:")
    for r, (iy, ix, la, lo) in pts.items():
        print(f"  {r:6s} (iy={iy}, ix={ix})  {la:.3f}N {lo:.3f}E")

    WHEN = "2021-08-11 10:00:00"
    out = {}
    for tag, use_own in (("K", True), ("S", False)):
        lbl = "kendi noktasi" if use_own else "ortak nokta (MP28'inki)"
        print(f"\n{'='*72}\n{lbl.upper()}   ({WHEN})\n{'='*72}")
        print(f"  {'sema':6s} {'QRAIN':>8s} {'QSNOW':>8s} {'QGRAUP':>8s} "
              f"{'QCLOUD':>8s} {'0C (km)':>9s}")
        print("  " + "-" * 56)
        store = {}
        for r in RUNS:
            iy, ix, la, lo = pts[r] if use_own else pts["MP28"]
            pr = profile(RUNS[r], iy, ix, WHEN)
            pr["lat"], pr["lon"] = (la, lo) if use_own else (pts["MP28"][2], pts["MP28"][3])
            store[r] = pr
            print(f"  {r:6s} {max(pr['QRAIN']):8.3f} {max(pr['QSNOW']):8.3f} "
                  f"{max(pr['QGRAUP']):8.3f} {max(pr['QCLOUD']):8.3f} "
                  f"{pr['z_freezing']:9.2f}")
        # manuscript ile karsilastir
        print("\n  manuscript ile fark:")
        ok = True
        for r, cl in CLAIMS.items():
            for v, ref in cl.items():
                got = max(store[r][v])
                d = abs(got - ref)
                if d > 0.02:
                    ok = False
                print(f"    {r:5s} {v:7s} makale={ref:5.2f}  hesap={got:6.3f}  "
                      f"fark={d:5.3f}{'  <-- uyusmuyor' if d > 0.02 else ''}")
        print(f"  >>> {'BU KONUM MAKALEYI VERIYOR' if ok else 'bu konum degil'}")
        out[tag] = store

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(dict(when=WHEN, points={k: list(v) for k, v in pts.items()},
                       profiles=out), f)
    print(f"\nkaydedildi -> {OUT}")
