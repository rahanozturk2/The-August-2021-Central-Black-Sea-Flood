# -*- coding: utf-8 -*-
# EN: Centroid restricted to the land box (Table S4).
"""
39_centroid_box.py -- Rev1: Fig 14 centroid'inin kara kutusu icinde hesaplanmasi.
Yontem 30_redistribution_extra.py h5_mean ile ayni (faz saatleri, saatlik >= 5 mm/h kara noktalari,
en az 20 nokta, agirlikli merkez, saatlerin basit ortalamasi); tek fark noktalarin kara kutusuyla
(38_box_precip.LAND) sinirlanmasi. Cikti: notes/centroid_box.json
"""
import os, json, importlib.util
from paths import DATA
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def mod(name, fn):
    s = importlib.util.spec_from_file_location(name, os.path.join(HERE, fn))
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


def main():
    rx = mod("rx", "30_redistribution_extra.py")      # stdout'u bir kez sarar
    bp = mod("bp", "38_box_precip.py")
    X = json.load(open(os.path.join(DATA, "redistribution_extra.json"), encoding="utf-8"))
    out = {}
    for name in ("MP28 ON", "MP28 OFF", "MP6 ON", "MP8 ON", "MP9 ON", "MP10 ON"):
        T, A, LAT, LON, LM = rx.load(rx.RUNS[name])
        box, _ = bp.masks(LAT, LON, LM)
        h = np.clip(np.diff(A, axis=0), 0, None); th = T[:-1]
        idx = [k for k, t in enumerate(th) if rx.PHASE[0] <= t <= rx.PHASE[1]]
        cs = []
        for k in idx:
            p = np.where(box & (h[k] >= 5.0), h[k], 0.0)
            if (p > 0).sum() >= 20:
                cs.append(rx.wcent(p, LAT, LON))
        cs = np.array(cs)
        out[name] = dict(lat=float(cs[:, 0].mean()), lon=float(cs[:, 1].mean()), n_hours=int(len(cs)),
                         all_land=X[name]["centroids"]["h5_mean"])
        print(f"{name:9s} kutu ici {out[name]['lat']:.3f}N {out[name]['lon']:.3f}E ({len(cs)} saat) | "
              f"tum kara {out[name]['all_land'][0]:.3f}N {out[name]['all_land'][1]:.3f}E")

    def d(a, b):
        la = np.radians(0.5 * (a[0] + b[0]))
        return (a[0] - b[0]) * rx.KM, float(np.hypot((a[0] - b[0]) * rx.KM, (a[1] - b[1]) * rx.KM * np.cos(la)))
    on_all = out["MP28 ON"]["all_land"]; on_box = (out["MP28 ON"]["lat"], out["MP28 ON"]["lon"])
    off_box = (out["MP28 OFF"]["lat"], out["MP28 OFF"]["lon"])
    for lab, a, b in (("ON tum kara - OFF kutu", on_all, off_box), ("ON kutu - OFF kutu", on_box, off_box)):
        dl, dd = d(a, b); out[lab] = dict(dlat_km=dl, dist_km=dd)
        print(f"{lab}: enlem farki {dl:.0f} km, toplam uzaklik {dd:.0f} km")
    ons = [out[n]["lat"] for n in out if n.endswith("ON") and isinstance(out[n], dict) and "lat" in out[n]]
    print(f"bes ON kosusu kutu ici enlem yayilimi: {(max(ons) - min(ons)) * rx.KM:.0f} km")
    json.dump(out, open(os.path.join(DATA, "centroid_box.json"), "w", encoding="utf-8"), indent=1)


if __name__ == "__main__":
    main()
