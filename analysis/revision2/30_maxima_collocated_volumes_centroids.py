import sys, json, numpy as np, csv
from netCDF4 import Dataset
R = sys.argv[1]  # repo root
P = R + '/data/processed/'
runs = ['MP6','MP8','MP9','MP10','MP28','MP28_mountain_off']
H = {}
for r in runs:
    d = Dataset(P + f'hourly/wrf_d02_hourly_{r}.nc')
    H[r] = np.asarray(d['PRECIP_1H'][:]).astype(float)
    if r == 'MP28':
        LAT = np.asarray(d['XLAT'][:]); LON = np.asarray(d['XLONG'][:]); LM = np.asarray(d['LANDMASK'][:]) > 0.5
        tp = d['time_precip']; tpv = tp[:]
        print('time_precip units', getattr(tp,'units',''), tpv[:3], tpv[-1])
    if r == 'MP28_mountain_off':
        LMoff = np.asarray(d['LANDMASK'][:]) > 0.5
    d.close()
print('landmask equal ON/OFF', (LM == LMoff).all())
out = {}
# A search-region maxima
reg = LM & (LAT > 41.7) & (LON >= 33.5) & (LON <= 34.5)
for r in runs[:5]:
    tot = H[r].sum(0); m = np.where(reg, tot, -1); k = np.unravel_index(m.argmax(), m.shape)
    out.setdefault('maxima', {})[r] = (round(float(m.max()), 2), round(float(LAT[k]), 3), round(float(LON[k]), 3))
    # unrestricted land max
    out.setdefault('landmax_unrestricted', {})[r] = round(float(np.where(LM, tot, -1).max()), 2)
    out.setdefault('allmax', {})[r] = round(float(tot.max()), 2)
# B collocated
st = list(csv.DictReader(open(R + '/data/obs/mgm_hourly_precip_high_impact_stations.csv', encoding='utf-8')))
names = {}
for row in st:
    names.setdefault(row['Istasyon_Adi'], (float(row['Enlem']), float(row['Boylam']), []))[2].append(float(row['precip_mm']) if row['precip_mm'] != '' else np.nan)
coll = {}
for n, (la, lo, ser) in names.items():
    dist = (LAT - la) ** 2 + ((LON - lo) * np.cos(np.deg2rad(la))) ** 2
    k = np.unravel_index(dist.argmin(), dist.shape)
    obs = np.array(ser)
    coll[n] = dict(obs=round(float(np.nansum(obs)), 1), nobs=int(np.sum(~np.isnan(obs))), n=len(obs),
                   **{r: round(float(H[r][:, k[0], k[1]].sum()), 1) for r in runs})
out['collocated'] = coll
# C volumes, phase labels: hours since 9 Aug 00 -> 10 Aug 12 = 36 ; 11 Aug 14 = 62
ph = slice(36, 63)
ny, nx = LAT.shape
landbox = LM & (LON >= 33.0) & (LON <= 35.5) & (LAT > 41.0)
J, I = np.indices(LAT.shape)
seabox = (~LM) & (LON >= 33.0) & (LON <= 36.0) & (J < ny - 10) & (I < nx - 10)
for r in runs:
    acc = H[r][ph].sum(0)  # mm -> 1e-3 m * 1e6 m2 = 1e3 m3 per cell; km3 = 1e9 m3
    out.setdefault('vol_km3', {})[r] = (round(float(acc[landbox].sum() * 1e3 / 1e9), 3), round(float(acc[seabox].sum() * 1e3 / 1e9), 3))
# D centroids
def cent(r, base, thr=5.0, minpts=20):
    las = []
    for k in range(ph.start, ph.stop):
        p = np.where(base & (H[r][k] >= thr), H[r][k], 0.0)
        if (p > 0).sum() < minpts: continue
        las.append(float((p * LAT).sum() / p.sum()))
    return np.mean(las), len(las)
def acc_cent(r, base):
    a = np.where(base, H[r][ph].sum(0), 0.0)
    return float((a * LAT).sum() / a.sum())
C = {}
for r in runs:
    C[r] = dict(land5=cent(r, LM), box5=cent(r, landbox), land1=cent(r, LM, 1.0), land10=cent(r, LM, 10.0),
                box1=cent(r, landbox, 1.0), box10=cent(r, landbox, 10.0),
                acc_land=acc_cent(r, LM), acc_box=acc_cent(r, landbox))
out['centroids'] = {r: {k: (round(v[0], 3), v[1]) if isinstance(v, tuple) else round(v, 3) for k, v in d.items()} for r, d in C.items()}
json.dump(out, open('revision2_results.json', 'w'), indent=1, ensure_ascii=False)
print(json.dumps(out, indent=1, ensure_ascii=False))
