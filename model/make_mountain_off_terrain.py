# -*- coding: utf-8 -*-
"""make_mountain_off_terrain.py -- terrain of the Mountain-OFF experiment (Section 2.3).

    python make_mountain_off_terrain.py <folder with the control geo_em files> <output folder>

The three functions are the ones used for the paper (analysis/notebooks/MountainMeteo_Fon.ipynb):
  1. D01: land between 40.00-42.25N and 32.00-36.00E is set to about 10 m, and blended linearly with the original
     terrain over 25 grid points (75 km) outside this area;
  2. D02: the modified terrain is interpolated from D01 (land points only);
  3. all points with LANDMASK = 0 are set to zero elevation (this includes inland lakes).
The flat surface carries a small random roughness (std = 1 m before a Gaussian smoothing with sigma = 3). The random
numbers were not seeded, so a new run differs from the files in geo_em_mountain_off/ by a few tenths of a metre.
"""
import os, shutil, sys
import numpy as np
import xarray as xr
from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter, distance_transform_edt


def modify_hgt_box_d01(path, outpath, box, value, std=15, smooth_sigma=0.75,
                       hgt_min=None, hgt_max=None, transition=5):
    ds = xr.open_dataset(path)
    hgt = ds["HGT_M"].copy()
    
    # --- YENİ EKLENEN KISIM: LANDMASK OKUMA ---
    # LANDMASK genelde (Time, Lat, Lon) formatındadır, ilk zamanı alıyoruz.
    # Kara = 1, Deniz = 0
    landmask = ds["LANDMASK"][0, :, :].values 
    
    lat = ds["XLAT_M"][0, :, :]
    lon = ds["XLONG_M"][0, :, :]

    lat_min, lat_max, lon_min, lon_max = box
    
    # Maske: Kutu sınırları içinde kalan yerler
    box_mask = (lat > lat_min) & (lat < lat_max) & (lon > lon_min) & (lon < lon_max)

    # Random yüzey üret
    random_field = np.random.normal(loc=value, scale=std, size=lat.shape)

    # Gaussian smoothing
    smooth_field = gaussian_filter(random_field, sigma=smooth_sigma)

    # Sınır uygula
    if hgt_min is not None or hgt_max is not None:
        smooth_field = np.clip(
            smooth_field,
            hgt_min if hgt_min is not None else -np.inf,
            hgt_max if hgt_max is not None else np.inf,
        )

    # Orijinal değerler
    orig_vals = hgt.values[0].copy()

    # Maskenin dışına olan mesafeler (transition bandı için)
    # Burada sadece kutu maskesini kullanıyoruz ki geçiş yumuşak olsun
    dist_out = distance_transform_edt(~box_mask.values)

    # Ağırlık: kutu içi = 1, dışı (>=transition) = 0
    weights = np.clip(1 - dist_out / transition, 0, 1)

    # Yeni alan: lineer karışım (Blended field)
    # Bu aşamada denizler de matematiksel olarak karışır ama aşağıda düzelteceğiz.
    blended = (1 - weights) * orig_vals + weights * smooth_field
    
    # --- KRİTİK DÜZELTME: SADECE KARALARI DEĞİŞTİR ---
    # Mantık: 
    # 1. Kutu içindeyse VE Karaysa -> blended (değiştirilmiş) değeri al.
    # 2. Değilse (Denizse veya Kutu dışıysa) -> orig_vals (orijinal) değeri al.
    
    final_hgt = np.where((weights > 0) & (landmask == 1), blended, orig_vals)

    # Değerleri ata
    hgt.values[0][:] = final_hgt

    ds["HGT_M"].values = hgt.values
    ds.to_netcdf(outpath)
    ds.close()
    
    # D02 fonksiyonuna göndermek için maskelenmiş veriyi değil,
    # hesaplanmış 'blended' verisini veya final veriyi döndürebiliriz.
    # Ancak enterpolasyon yaparken D02'nin kendi landmask'ini kullanmak en doğrusudur.
    return lat.values, lon.values, hgt.values[0]

def apply_to_d02(path_d02, outpath, lat_d01, lon_d01, hgt_mod_d01):
    ds = xr.open_dataset(path_d02)
    hgt = ds["HGT_M"]
    
    # D02 için de LANDMASK okuyoruz
    landmask_d02 = ds["LANDMASK"][0, :, :].values
    hgt_orig_d02 = hgt.values[0].copy()
    
    lat = ds["XLAT_M"][0, :, :].values
    lon = ds["XLONG_M"][0, :, :].values

    # d01 verilerini griddata için hazırla
    points = np.column_stack((lon_d01.ravel(), lat_d01.ravel()))
    values = hgt_mod_d01.ravel()

    # d02 gridine interpolasyon
    # Bu işlem D01'deki düzleşmiş dağları D02 gridine taşır
    hgt_interpolated = griddata(points, values, (lon, lat), method="linear")
    
    # NaN değerleri temizle (varsa orijinali koy)
    hgt_interpolated = np.where(np.isnan(hgt_interpolated), hgt_orig_d02, hgt_interpolated)

    # --- KRİTİK DÜZELTME D02: SADECE KARALARI GÜNCELLE ---
    # Eğer D02 noktasında deniz varsa (landmask == 0), orijinal veriyi koru.
    # Eğer kara varsa, D01'den gelen düzleştirilmiş veriyi kullan.
    
    final_hgt_d02 = np.where(landmask_d02 == 1, hgt_interpolated, hgt_orig_d02)

    hgt.values[0][:] = final_hgt_d02
    ds.to_netcdf(outpath)
    ds.close()


def clean_sea_points(path):
    print(f"Temizleniyor: {path}")
    
    # Dosyayı aç
    ds = xr.open_dataset(path)
    
    # Verileri al
    hgt = ds["HGT_M"].values
    landmask = ds["LANDMASK"].values
    
    # --- TEMİZLİK OPERASYONU ---
    # Kural 1: Eğer LANDMASK < 0.5 (Deniz) ise, HGT_M = 0 olmalı.
    # Smoothing yüzünden denize taşan 3-5 metrelik hataları siler.
    
    # Önce kaç noktanın hatalı olduğuna bakalım (Meraklısına istatistik)
    sea_points = (landmask[0] < 0.5)
    bad_sea_heights = (sea_points) & (hgt[0] > 0.1) # 10 cm'den yüksek denizler
    count = np.count_nonzero(bad_sea_heights)
    print(f"  -> Bulunan hatalı deniz noktası (HGT > 0): {count} adet")
    
    if count > 0:
        # Düzeltme: Denizi 0'a eşitle
        hgt[0] = np.where(sea_points, 0.0, hgt[0])
        
        # Kural 2: Karada negatif yükseklik kalmasın (Yine smoothing hatası olabilir)
        # hgt[0] = np.where((hgt[0] < 0), 0.0, hgt[0]) 
        
        # Kaydet
        ds["HGT_M"].values = hgt
        ds.to_netcdf(path + "_fixed.nc") # Geçici kaydet
        ds.close()
        
        # Orijinalin üzerine yaz
        shutil.move(path + "_fixed.nc", path)
        print("  -> DÜZELTİLDİ ve Kaydedildi.")
    else:
        ds.close()
        print("  -> Dosya zaten temiz, sorun yok.")


if __name__ == "__main__":
    src, out = sys.argv[1:3]
    os.makedirs(out, exist_ok=True)
    f = {d: (os.path.join(src, f"geo_em.{d}.nc"), os.path.join(out, f"geo_em.{d}.nc")) for d in ("d01", "d02")}
    lat, lon, hgt = modify_hgt_box_d01(*f["d01"], (40, 42.25, 32.0, 36), 10, std=1, smooth_sigma=3, hgt_min=5, transition=25)
    apply_to_d02(*f["d02"], lat, lon, hgt)
    for d in f:
        clean_sea_points(f[d][1])
