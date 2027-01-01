# -*- coding: utf-8 -*-
# EN: Water budget of the land box (Table S8).
"""44_landbox_budget.py -- Rev2: su butcesi, KARA KUTUSU
(kara, 33.0-35.5E, >=41.0N; Bolum 4.3 ile ayni) ve ayni 27 saat. Yontem 31_moisture_budget.py ile ayni;
fark: hacim = kutu, yuzler = kutu ile disarisi arasindaki her hucre yuzu; yogusma urunleri de sayilir."""
import os, json, numpy as np
from glob import glob
from concurrent.futures import ProcessPoolExecutor
from netCDF4 import Dataset
from paths import CAL, DATA, OBS, IDEAL; HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = {"ON": "era5_micro28new_sstoff", "OFF": "era5_micro28_sstoff_mountainoff"}
T0, T1, G, DX, DT = "2021-08-10_12:00:00", "2021-08-11_15:00:00", 9.81, 1000.0, 3600.0
HYD = ["QCLOUD", "QRAIN", "QICE", "QSNOW", "QGRAUP"]
def one(a):
    f, k = a; nc = Dataset(f); g = lambda v: np.asarray(nc[v][k], dtype=float)
    LAT, LON, LM = g("XLAT"), g("XLONG"), g("LANDMASK") == 1
    B = LM & (LON >= 33.0) & (LON <= 35.5) & (LAT >= 41.0); ny, nx = B.shape
    assert not (B[0].any() or B[-1].any() or B[:, 0].any() or B[:, -1].any())
    dp = np.abs(np.gradient(g("P") + g("PB"), axis=0)) / G; U, V = g("U"), g("V"); r = {}
    su = B[:, 1:].astype(int) - B[:, :-1].astype(int); sv = B[1:].astype(int) - B[:-1].astype(int)   # + : kutuya giris
    cu = ~(LM[:, 1:] & LM[:, :-1]); cv = ~(LM[1:] & LM[:-1])                                          # kiyi yuzu
    for n, q in (("vap", g("QVAPOR")), ("cond", sum(g(h) for h in HYD))):
        m = q * dp; Fu = (.5 * (m[:, :, 1:] + m[:, :, :-1]) * U[:, :, 1:-1]).sum(0) * su * DX; Fv = (.5 * (m[:, 1:] + m[:, :-1]) * V[:, 1:-1]).sum(0) * sv * DX
        r[n + "_coast"] = Fu[cu].sum() + Fv[cv].sum(); r[n + "_other"] = Fu[~cu].sum() + Fv[~cv].sum(); r[n + "_W"] = m.sum(0)[B].sum() * DX * DX
    r["E"] = g("QFX")[B].sum() * DX * DX; r["acc"] = (g("RAINNC") + g("RAINC"))[B].sum() * DX * DX; r["area_km2"] = int(B.sum())
    nc.close(); return {k: float(v) for k, v in r.items()}
if __name__ == "__main__":
    jobs = []
    for n, d in RUNS.items():
        for f in sorted(glob(os.path.join(CAL, d, "wrfout_d02*"))):
            nc = Dataset(f); T = ["".join(x.astype(str)) for x in nc["Times"][:]]; nc.close()
            jobs += [(n, t, (f, k)) for k, t in enumerate(T) if T0 <= t <= T1]
    with ProcessPoolExecutor(8) as e: R = list(e.map(one, [j[2] for j in jobs]))
    out = {}
    for n in RUNS:
        s = [r for j, r in sorted(zip(jobs, R), key=lambda z: z[0][1]) if j[0] == n]; assert len(s) == 28
        for lab, w in (("left", np.r_[np.ones(27), 0]), ("trapz", np.r_[.5, np.ones(26), .5])):
            fl = lambda k: float(sum(w[i] * s[i][k] for i in range(28)) * DT / 1e12); d = lambda k: (s[-1][k] - s[0][k]) / 1e12
            b = {k: fl(k) for k in ("vap_coast", "vap_other", "cond_coast", "cond_other", "E")}; b |= dict(dW_vap=d("vap_W"), dW_cond=d("cond_W"), P=d("acc"))
            b["net_vap"] = b["vap_coast"] + b["vap_other"]; b["net_cond"] = b["cond_coast"] + b["cond_other"]
            b["residual"] = b["net_vap"] + b["net_cond"] + b["E"] - b["dW_vap"] - b["dW_cond"] - b["P"]; b["area_km2"] = s[0]["area_km2"]
            out[f"{n} {lab}"] = b; print(n, lab, {k: round(v, 3) for k, v in b.items()})
    json.dump(out, open(os.path.join(DATA, "landbox_budget.json"), "w"), indent=1)
