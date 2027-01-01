# -*- coding: utf-8 -*-
# EN: Precipitation of the intensification phase: latitude bands, land totals and centroid definitions (Table S7).
"""
29_redistribution.py -- Rev1: yeniden dagilim olculerinin
acik tanimlari ve MP28 Mountain-ON ile Mountain-OFF'un dogrudan karsilastirmasi.

Ortak tanimlar
  donem  : yogunlasma fazi, 10 Agu 12:00 - 11 Agu 14:00 UTC (saatlik birikimler, sol kenar
           etiketli: son saat 14:00-15:00), yani 27 saat
  maske  : ic domain (D02), yalniz kara noktalari (LANDMASK = 1)
  alan   : her grid hucresi ~1 km2; ayrica harita faktoru ile alan agirlikli surum
           (alan = dx*dy / MAPFAC_M^2) hesaplanir, farkin ihmal edilebilir oldugu gosterilir

1) Enlem bantlari: faz toplami yagisin karadaki toplamina orani
   kiyi 41.8-42.0N, sirt 41.6-41.8N, gecis 41.2-41.6N, ic kesim < 41.2N
2) Kara uzerindeki toplam yagis hacmi (km3) ve ON/OFF orani
3) Centroid, iki tanim:
   (a) saatlik centroid'lerin ortalamasi: her saat >= 5 mm/h kara noktalarinin yagis
       agirlikli merkezi (en az 20 nokta), sonra faz boyunca basit ortalama (makaledeki tanim)
   (b) birikmis yagisin centroid'i: faz toplami yagisin (tum kara noktalari) yagis
       agirlikli merkezi; ayrica faz toplami >= 50 mm olan noktalarla
"""
import os, sys, io, json
from glob import glob
import numpy as np
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
from paths import CAL, DATA, OBS, IDEAL
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(DATA, "redistribution.json")
RUNS = {"MP6 ON": "era5_micro6_sstoff", "MP8 ON": "era5_micro8_sstoff", "MP9 ON": "era5_micro9_sstoff",
        "MP10 ON": "era5_micro10_sstoff", "MP28 ON": "era5_micro28new_sstoff",
        "MP28 OFF": "era5_micro28_sstoff_mountainoff"}
PHASE = ("2021-08-10 12:00:00", "2021-08-11 14:00:00")
BANDS = {"coast >=41.8N": (41.8, 90), "ridge 41.6-41.8N": (41.6, 41.8),
         "transition 41.2-41.6N": (41.2, 41.6), "interior <41.2N": (-90, 41.2)}
THR_H, MIN_PTS, THR_ACC, KM = 5.0, 20, 50.0, 111.19


PUBLIC = {v: k.replace(" ON", "").replace("MP28 OFF", "MP28_mountain_off") for k, v in RUNS.items()}


def load_public(run):
    """Same output as load(), from the hourly fields of this repository (no wrfout needed)."""
    from paths import REPO
    nc = Dataset(os.path.join(DATA, "hourly", f"wrf_d02_hourly_{PUBLIC[run]}.nc"))
    h = np.asarray(nc["PRECIP_1H"][:]); LAT, LON, LM = (np.asarray(nc[v][:]) for v in ("XLAT", "XLONG", "LANDMASK")); nc.close()
    T = [str(np.datetime64("2021-08-09T00:00:00") + np.timedelta64(k, "h")).replace("T", " ") for k in range(len(h))]
    g = Dataset(os.path.join(REPO, "model", "geo_em", "geo_em.d02.nc")); MF = np.asarray(g["MAPFAC_M"][0]); DX = float(g.DX); g.close()
    idx = [k for k, t in enumerate(T) if PHASE[0] <= t <= PHASE[1]]
    return h[idx], [T[k] for k in idx], LAT, LON, LM, (DX / 1000.0) ** 2 / MF ** 2


def load(run):
    T, A = [], []
    files = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
    if not files:
        return load_public(run)
    for f in files:
        nc = Dataset(f)
        T += ["".join(r.astype(str)).replace("_", " ") for r in nc["Times"][:]]
        A.append(np.asarray(nc["RAINNC"][:] + nc["RAINC"][:]))
        if f == files[0]:
            LAT = np.asarray(nc["XLAT"][0]); LON = np.asarray(nc["XLONG"][0])
            LM = np.asarray(nc["LANDMASK"][0]); MF = np.asarray(nc["MAPFAC_M"][0]); DX = float(nc.DX)
        nc.close()
    h = np.clip(np.diff(np.concatenate(A), axis=0), 0, None); T = T[:-1]
    idx = [k for k, t in enumerate(T) if PHASE[0] <= t <= PHASE[1]]
    return h[idx], [T[k] for k in idx], LAT, LON, LM, (DX / 1000.0) ** 2 / MF ** 2


def dist_km(a, b):
    la = np.radians(0.5 * (a[0] + b[0]))
    return float(np.hypot((a[0] - b[0]) * KM, (a[1] - b[1]) * KM * np.cos(la)))


def main():
    res = {"phase": PHASE, "bands": {k: list(v) for k, v in BANDS.items()}}
    for name, run in RUNS.items():
        h, T, LAT, LON, LM, AREA = load(run)
        land = LM == 1
        tot = h.sum(0)
        r = {"n_hours": len(T)}
        # 1-2) bantlar ve hacim
        for wname, w in (("unweighted", np.ones_like(AREA)), ("area_weighted", AREA)):
            vol = float((tot * w)[land].sum())
            r[f"land_volume_{wname}"] = vol * (1e-6 if wname == "area_weighted" else 1e-6)   # mm*km2 -> km3
            r[f"band_frac_{wname}"] = {b: float((tot * w)[land & (LAT >= lo) & (LAT < hi)].sum() / vol)
                                       for b, (lo, hi) in BANDS.items()}
        # 3a) saatlik centroid ortalamasi
        cs = []
        for k in range(h.shape[0]):
            p = np.where(land & (h[k] >= THR_H), h[k], 0.0)
            if (p > 0).sum() >= MIN_PTS:
                cs.append(((p * LAT).sum() / p.sum(), (p * LON).sum() / p.sum()))
        cs = np.array(cs)
        r["centroid_hourly_mean"] = [float(cs[:, 0].mean()), float(cs[:, 1].mean())]
        r["n_hourly_centroids"] = int(len(cs))
        # 3b) birikmis yagisin centroid'i
        for lab, m in (("all_land", land), (f"acc>={THR_ACC:.0f}mm", land & (tot >= THR_ACC))):
            p = np.where(m, tot, 0.0)
            r[f"centroid_accumulated_{lab}"] = [float((p * LAT).sum() / p.sum()), float((p * LON).sum() / p.sum())]
        res[name] = r
        print(f"{name}: hacim {r['land_volume_unweighted']:.2f} km3 | saatlik ort. centroid {r['centroid_hourly_mean'][0]:.3f}N "
              f"| birikmis (tum kara) {r['centroid_accumulated_all_land'][0]:.3f}N | birikmis (>=50 mm) {r[f'centroid_accumulated_acc>={THR_ACC:.0f}mm'][0]:.3f}N")
    on, off = res["MP28 ON"], res["MP28 OFF"]
    comp = {}
    for key in ("centroid_hourly_mean", "centroid_accumulated_all_land", f"centroid_accumulated_acc>={THR_ACC:.0f}mm"):
        comp[key] = dict(MP28_ON_vs_OFF_km=dist_km(on[key], off[key]),
                         MP28_ON_vs_OFF_lat_km=float((on[key][0] - off[key][0]) * KM),
                         ON_spread_lat_km=float((max(res[n][key][0] for n in RUNS if "ON" in n) -
                                                 min(res[n][key][0] for n in RUNS if "ON" in n)) * KM),
                         ON_mean_vs_OFF_lat_km=float((np.mean([res[n][key][0] for n in RUNS if "ON" in n]) - off[key][0]) * KM))
    comp["land_volume_ratio_OFF_ON"] = {w: off[f"land_volume_{w}"] / on[f"land_volume_{w}"] for w in ("unweighted", "area_weighted")}
    res["comparison"] = comp
    json.dump(res, open(OUT, "w", encoding="utf-8"), indent=1)
    print("\nMP28 ON vs MP28 OFF:")
    for k, v in comp.items():
        print(f"  {k}: " + ", ".join(f"{a} = {b:.2f}" for a, b in v.items()))
    print("\nBant oranlari (ON / OFF):")
    for w in ("unweighted", "area_weighted"):
        print(f"  {w}: " + "; ".join(f"{b} {on[f'band_frac_{w}'][b]*100:.1f}% / {off[f'band_frac_{w}'][b]*100:.1f}%" for b in BANDS))
    print(f"\nkaydedildi -> {OUT}")


if __name__ == "__main__":
    main()
