# -*- coding: utf-8 -*-
# EN: Block resampling of the TSS (Table S8).
"""43_tss_bootstrap.py -- Rev2: TSS'in zaman-blok yeniden orneklemesi (0.1 derece, kutu).
Bloklar 6 / 12 saat; ayni bloklar butun semalarda (eslesik). %95 aralik ve sema farklari."""
import os, sys, json, itertools, importlib.util, numpy as np
from paths import DATA
from concurrent.futures import ProcessPoolExecutor
H = os.path.dirname(os.path.abspath(__file__))
def mod():
    s = importlib.util.spec_from_file_location("v25", os.path.join(H, "25_verif_scores.py")); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
def hourly(name):
    v = mod(); h, LAT, LON = v.load_model(v.RUNS[name]); im = np.load(os.path.join(DATA, "_imn.npz"))
    mc, cnt = v.to_cells(h, LAT, LON, im["la"], im["lo"]); ok = cnt >= 80; r = {}
    for t in (1., 5., 10.):
        F, O = mc[:, ok] >= t, im["g"][:, ok] >= t
        r[t] = np.stack([(F & O).sum(1), (F & ~O).sum(1), (~F & O).sum(1), (~F & ~O).sum(1)], 1)
    return name, r
def tss(n): a, b, c, d = np.moveaxis(n, -1, 0).astype(float); return a/(a+c) - b/(b+d)
if __name__ == "__main__":
    v = mod(); g, la, lo = v.load_imerg_native(); np.savez(os.path.join(DATA, "_imn.npz"), g=g, la=la, lo=lo)
    with ProcessPoolExecutor(5) as e: R = dict(e.map(hourly, v.RUNS))
    os.remove(os.path.join(DATA, "_imn.npz")); rng = np.random.default_rng(1); out = {}
    for t in (1., 5., 10.):
        for L in (6, 12):
            nb = 96 // L; pick = rng.integers(0, nb, (10000, nb)); S = {}
            for k in R: S[k] = tss(R[k][t].reshape(nb, L, 4).sum(1)[pick].sum(1))
            o = {k: [float(tss(R[k][t].sum(0)))] + [float(q) for q in np.nanpercentile(S[k], [2.5, 97.5])] for k in S}
            df = {f"{p}-{q}": [float(x) for x in np.nanpercentile(S[p] - S[q], [2.5, 97.5])] for p, q in itertools.combinations(S, 2)}
            out[f">={t:g} mm, {L} h"] = dict(tss=o, diff=df)
            print(f">={t:g} mm blok {L} h:", {k: tuple(round(x, 3) for x in z) for k, z in o.items()}, "\n   sifiri icermeyen fark:", {k: [round(x, 3) for x in z] for k, z in df.items() if z[0] > 0 or z[1] < 0})
    json.dump(out, open(os.path.join(DATA, "tss_bootstrap.json"), "w"), indent=1)
