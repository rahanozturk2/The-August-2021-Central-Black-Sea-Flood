# -*- coding: utf-8 -*-
"""
25_verif_scores.py -- Rev1 (Hakem 1, madde 4 ve 5): kategorik skorlarin yeniden hesabi.

A) MAKALEDEKI KURGU: 1 km, IMERG_WRFgrid_hourly_FIXED.nc, esik 1 mm/h, 96 saat
   (9 Agu 00 - 12 Agu 23 UTC, sol kenar). Her grid noktasinda zaman boyunca a,b,c,d;
   (i) makaledeki gibi nokta-basina skor -> kutu ortalamasi, (ii) havuzlanmis sayilar.
   Skorlar: POD, FAR, POFD, FBI (frequency bias), TSS (= POD - POFD), TSSa (a = 0.25).

B) ESLESIK COZUNURLUK: model saatlik yagisi IMERG'in KENDI 0.1 derece hucrelerine alan
   ortalamasi ile toplanir (ham 3B-HHR-L V07B; saatlik = iki yarim saatin ortalamasi,
   birim mm/h). Esikler ve birikim sureleri birden fazla. Havuzlanmis sayilar.

C) FSS (Roberts & Lean 2008), 0.1 derece gridde, kare pencere n = 1,3,5,7,9 hucre,
   saatlik esikler. Tum saatler uzerinden toplanmis (aggregate) FSS.
   Kullanisli beceri esigi: FSS_useful = 0.5 + f0/2 (f0 = gozlenen olay orani).

Kutu: 41.5-42.25N, 33.0-35.5E (Table 2 skor kutusu).
"""
import os, sys, io, json
from glob import glob
import numpy as np
import xarray as xr
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import CAL, DATA, OBS, IDEAL
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(DATA, "verif_scores.json")
RUNS = {"MP6": "era5_micro6_sstoff", "MP8": "era5_micro8_sstoff", "MP9": "era5_micro9_sstoff",
        "MP10": "era5_micro10_sstoff", "MP28": "era5_micro28new_sstoff"}
BOX = dict(lat=(41.5, 42.25), lon=(33.0, 35.5))
T0, NH = np.datetime64("2021-08-09T00:00:00"), 96
HOURS = T0 + np.arange(NH) * np.timedelta64(1, "h")
ALPHA = 0.25
B_SETS = {1: [1.0, 5.0, 10.0], 6: [5.0, 20.0, 50.0], 24: [20.0, 50.0, 100.0]}   # sure (h): esikler (mm)
FSS_THR = [1.0, 5.0, 10.0]
FSS_N = [1, 3, 5, 7, 9]


def scores(a, b, c, d):
    a, b, c, d = map(float, (a, b, c, d))
    pod = a / (a + c) if a + c else np.nan
    far = b / (a + b) if a + b else np.nan
    pofd = b / (b + d) if b + d else np.nan
    fbi = (a + b) / (a + c) if a + c else np.nan
    return dict(a=int(a), b=int(b), c=int(c), d=int(d), POD=pod, FAR=far, POFD=pofd, FBI=fbi,
                TSS=pod - pofd, TSSa=pod - ALPHA * pofd)


def load_model(run):
    fs = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
    T, A = [], []
    for f in fs:
        nc = Dataset(f)
        T += ["".join(r.astype(str)).replace("_", "T") for r in nc["Times"][:]]
        A.append(np.asarray(nc["RAINNC"][:] + nc["RAINC"][:]))
        if f == fs[0]:
            LAT = np.asarray(nc["XLAT"][0]); LON = np.asarray(nc["XLONG"][0])
        nc.close()
    a = np.concatenate(A); t = np.array(T, dtype="datetime64[s]")
    h = np.clip(np.diff(a, axis=0), 0, None); t = t[:-1]
    idx = np.array([int(np.where(t == x)[0][0]) for x in HOURS])
    return h[idx], LAT, LON


def load_imerg_native():
    fs = sorted(glob(os.path.join(CAL, "sat", "3B-HHR-L*.HDF5")))
    d = Dataset(fs[0]); g = d.groups["Grid"]
    ilat = np.asarray(g["lat"][:]); ilon = np.asarray(g["lon"][:]); d.close()
    jy = np.where((ilat > BOX["lat"][0]) & (ilat < BOX["lat"][1]))[0]
    ix = np.where((ilon > BOX["lon"][0]) & (ilon < BOX["lon"][1]))[0]
    by_start = {}
    for f in fs:
        s = os.path.basename(f).split(".")[4]           # 20210809-S003000-E005959
        day, st = s.split("-")[0], s.split("-")[1][1:]
        by_start[f"{day[:4]}-{day[4:6]}-{day[6:]}T{st[:2]}:{st[2:4]}"] = f
    out = np.full((NH, jy.size, ix.size), np.nan)
    for k, hh in enumerate(HOURS):
        base = str(hh)[:13]
        v = []
        for mm in ("00", "30"):
            d = Dataset(by_start[f"{base}:{mm}"])
            p = np.asarray(d.groups["Grid"]["precipitation"][0])[np.ix_(ix, jy)].T   # (lat, lon)
            d.close()
            v.append(np.where(p < 0, np.nan, p))
        out[k] = np.nanmean(v, axis=0)                   # mm/h, saat ortalamasi = saatlik mm
    return out, ilat[jy], ilon[ix]


def to_cells(field, LAT, LON, clat, clon):
    """1 km alanini 0.1 derece hucrelere alan ortalamasi ile toplar. field: (t, y, x)."""
    iy = np.floor((LAT - (clat[0] - 0.05)) / 0.1).astype(int)
    ix = np.floor((LON - (clon[0] - 0.05)) / 0.1).astype(int)
    ok = (iy >= 0) & (iy < clat.size) & (ix >= 0) & (ix < clon.size)
    cell = iy * clon.size + ix
    cnt = np.bincount(cell[ok], minlength=clat.size * clon.size)
    out = np.empty((field.shape[0], clat.size, clon.size))
    for k in range(field.shape[0]):
        s = np.bincount(cell[ok], weights=field[k][ok], minlength=clat.size * clon.size)
        out[k] = (s / np.maximum(cnt, 1)).reshape(clat.size, clon.size)
    return out, cnt.reshape(clat.size, clon.size)


def accum(x, n):
    m = x.shape[0] // n
    return x[: m * n].reshape(m, n, *x.shape[1:]).sum(1)


def fss(fc, ob, thr, n, valid):
    from scipy.ndimage import uniform_filter
    num = den = 0.0; nobs = ntot = 0
    for k in range(fc.shape[0]):
        bf = ((fc[k] >= thr) & valid).astype(float); bo = ((ob[k] >= thr) & valid).astype(float)
        pf = uniform_filter(bf, size=n, mode="constant"); po = uniform_filter(bo, size=n, mode="constant")
        num += ((pf - po) ** 2)[valid].sum(); den += (pf ** 2 + po ** 2)[valid].sum()
        nobs += bo[valid].sum(); ntot += valid.sum()
    return (1 - num / den if den else np.nan), nobs / ntot


def main():
    res = {"A": {}, "B": {}, "C": {}}
    # --- A: makaledeki kurgu
    g = xr.open_dataarray(os.path.join(CAL, "IMERG_WRFgrid_hourly_FIXED.nc"))
    gt = g["time"].values.astype("datetime64[s]")
    gi = np.array([int(np.where(gt == x)[0][0]) for x in HOURS])
    GV = np.asarray(g.values)[gi]; g.close()
    imn, clat, clon = load_imerg_native()

    for name, run in RUNS.items():
        h, LAT, LON = load_model(run)
        box = (LAT >= BOX["lat"][0]) & (LAT <= BOX["lat"][1]) & (LON >= BOX["lon"][0]) & (LON <= BOX["lon"][1])
        W = h >= 1.0; O = GV >= 1.0
        a = (W & O).sum(0); b = (W & ~O).sum(0); c = (~W & O).sum(0); d = (~W & ~O).sum(0)
        eps = 1e-9
        per = dict(POD=float(np.mean((a / (a + c + eps))[box])), FAR=float(np.mean((b / (a + b + eps))[box])),
                   POFD=float(np.mean((b / (b + d + eps))[box])))
        per["TSS"] = per["POD"] - per["POFD"]; per["TSSa"] = per["POD"] - ALPHA * per["POFD"]
        pooled = scores(a[box].sum(), b[box].sum(), c[box].sum(), d[box].sum())
        res["A"][name] = dict(per_point_mean=per, pooled=pooled)

        # --- B: 0.1 derece
        mc, cnt = to_cells(h, LAT, LON, clat, clon)
        valid = cnt >= 80                       # tam kapli hucre: 88-107 adet 1 km nokta
        res["B"].setdefault("_cells", int(valid.sum()))
        res["B"][name] = {}
        for nh, thrs in B_SETS.items():
            fm, fo = accum(mc, nh), accum(imn, nh)
            for thr in thrs:
                W = (fm >= thr) & valid; O = (fo >= thr) & valid
                V = np.broadcast_to(valid, W.shape)
                res["B"][name][f"{nh}h>={thr:g}mm"] = scores((W & O).sum(), (W & ~O).sum(),
                                                              (~W & O & V).sum(), (~W & ~O & V).sum())
        # --- C: FSS
        res["C"][name] = {}
        for thr in FSS_THR:
            for n in FSS_N:
                v, f0 = fss(mc, imn, thr, n, valid)
                res["C"][name][f">={thr:g}|n={n}"] = v
                res["C"].setdefault("_f0", {})[f">={thr:g}"] = f0
        print(f"{name} tamam")

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, default=float)

    # --- ozet
    print("\nA) MAKALEDEKI KURGU (1 km, >=1 mm/h, 96 h)")
    print(f"  {'':5s} | nokta-basi ort.: {'POD':>5s} {'FAR':>5s} {'POFD':>5s} {'TSS':>6s} {'TSSa':>6s} | havuz: {'POD':>5s} {'FAR':>5s} {'POFD':>5s} {'FBI':>5s} {'TSS':>6s}")
    for n, r in res["A"].items():
        p, q = r["per_point_mean"], r["pooled"]
        print(f"  {n:5s} | {'':16s} {p['POD']:5.3f} {p['FAR']:5.3f} {p['POFD']:5.3f} {p['TSS']:6.3f} {p['TSSa']:6.3f} | "
              f"{'':6s} {q['POD']:5.3f} {q['FAR']:5.3f} {q['POFD']:5.3f} {q['FBI']:5.2f} {q['TSS']:6.3f}")
    print(f"\nB) 0.1 DERECE (IMERG kendi gridi), {res['B']['_cells']} hucre, havuzlanmis")
    keys = list(res["B"]["MP28"].keys())
    for k in keys:
        print(f"  {k}")
        for n in RUNS:
            q = res["B"][n][k]
            print(f"     {n:5s} POD {q['POD']:5.3f} FAR {q['FAR']:5.3f} POFD {q['POFD']:6.4f} FBI {q['FBI']:5.2f} TSS {q['TSS']:6.3f}   (a={q['a']}, b={q['b']}, c={q['c']}, d={q['d']})")
    print("\nC) FSS (0.1 derece, saatlik)")
    for thr in FSS_THR:
        f0 = res["C"]["_f0"][f">={thr:g}"]
        print(f"  >= {thr:g} mm/h   (gozlenen olay orani f0 = {f0:.3f}, kullanisli esik = {0.5 + f0 / 2:.3f})")
        print("     " + "      ".join(f"n={n}({n*10}km)" for n in FSS_N))
        for name in RUNS:
            print(f"     {name:5s} " + "  ".join(f"{res['C'][name][f'>={thr:g}|n={n}']:12.3f}" for n in FSS_N))
    print(f"\nkaydedildi -> {OUT}")


if __name__ == "__main__":
    main()
