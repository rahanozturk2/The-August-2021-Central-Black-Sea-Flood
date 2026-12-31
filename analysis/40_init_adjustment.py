# -*- coding: utf-8 -*-
# EN: Adjustment of the surface pressure and the vertical velocity in the first hours (Section 2.3).
"""
40_init_adjustment.py -- Rev2: arazi duzlestirildikten sonra baslangic uyumu.
MP28 Mountain-ON ve Mountain-OFF, D02, ilk 12 saat (saatlik cikti):
  dps  : |PSFC(t) - PSFC(t-1h)| alan ortalamasi (hPa), tum D02
  wrms : W'nin karekok ortalamasi (m/s), model seviyeleri 15-35 (deniz uzerinde ~1.6-12 km)
"""
import os, json
from glob import glob
import numpy as np
from netCDF4 import Dataset
from paths import CAL, DATA, OBS, IDEAL
RUNS = {"ON": "era5_micro28new_sstoff", "OFF": "era5_micro28_sstoff_mountainoff"}
OUT = os.path.join(DATA, "init_adjustment.json")
res = {}
for n, run in RUNS.items():
    nc = Dataset(sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))[0])
    ps = np.asarray(nc["PSFC"][:13], dtype=float)
    res[n] = {"time": ["".join(r.astype(str)) for r in nc["Times"][:13]],
              "dps": [None] + [float(np.abs(ps[i] - ps[i - 1]).mean() / 100) for i in range(1, 13)],
              "wrms": [float(np.sqrt((np.asarray(nc["W"][i, 15:35], dtype=float) ** 2).mean())) for i in range(13)]}
    nc.close()
json.dump(res, open(OUT, "w"), indent=1)
for i in range(1, 13):
    print(res["ON"]["time"][i], *(f"{res[n][v][i]:.3f}" for v in ("dps", "wrms") for n in ("ON", "OFF")))
