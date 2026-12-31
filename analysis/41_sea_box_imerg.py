# -*- coding: utf-8 -*-
# EN: Land-box and sea-box volumes compared with IMERG (Section 5).
"""
41_sea_box_imerg.py -- Rev2: kara ve deniz kutusunda yogunlasma fazi
yagis hacmi (km3), MP28 ON / OFF ve IMERG Late (FIXED, WRF gridinde). Kutular 38_box_precip.py ile ayni.
KD deniz: deniz kutusunun >= 42.4N ve >= 35.0E kismi. Her hucre 1 km2. Cikti: notes/sea_box_imerg.json
"""
import importlib.util, json, os
from glob import glob
import numpy as np
from netCDF4 import Dataset, num2date
from paths import CAL, DATA, OBS, IDEAL; HERE = os.path.dirname(os.path.abspath(__file__))
s = importlib.util.spec_from_file_location("bp", os.path.join(HERE, "38_box_precip.py")); bp = importlib.util.module_from_spec(s); s.loader.exec_module(bp)
T0, T1 = "2021-08-10_12:00:00", "2021-08-11_15:00:00"
P = {}
for k, run in (("MP28 ON", "era5_micro28new_sstoff"), ("MP28 OFF", "era5_micro28_sstoff_mountainoff")):
    A = {}
    for f in sorted(glob(os.path.join(CAL, run, "wrfout_d02*"))):
        with Dataset(f) as d:
            q = ["".join(r.astype(str)) for r in d["Times"][:]]
            for T in (T0, T1):
                if T in q: A[T] = d["RAINNC"][q.index(T)].astype(float)
            LA, LO, LM = [np.asarray(d[v][0]) for v in ("XLAT", "XLONG", "LANDMASK")]
    P[k] = A[T1] - A[T0]
with Dataset(os.path.join(DATA, "IMERG_LateRun_V07B_hourly_D02grid.nc")) as n:
    ts = [str(x)[:16] for x in num2date(n["time"][:], n["time"].units)]
    P["IMERG"] = np.asarray(n["precip"][ts.index("2021-08-10 12:00"):ts.index("2021-08-11 14:00") + 1], float).sum(0)
land, sea = bp.masks(LA, LO, LM); ne = sea & (LA >= 42.4) & (LO >= 35.0)
out = {k: {m: float(np.nansum(p[x]) / 1e6) for m, x in (("land", land), ("sea", sea), ("sea_NE", ne), ("sea_rest", sea & ~ne))} for k, p in P.items()}
out["NE_share_of_ON_OFF_sea_increase"] = (out["MP28 ON"]["sea_NE"] - out["MP28 OFF"]["sea_NE"]) / (out["MP28 ON"]["sea"] - out["MP28 OFF"]["sea"])
json.dump(out, open(os.path.join(DATA, "sea_box_imerg.json"), "w"), indent=1); print(json.dumps(out, indent=1))
