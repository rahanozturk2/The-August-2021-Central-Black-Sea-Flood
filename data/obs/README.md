# Station products derived from the MGM rain-gauge records

The hourly automatic-station records of the Turkish State Meteorological
Service (MGM, Meteoroloji Genel Müdürlüğü) were obtained for this study and
are not redistributed here. The two files in this directory are the products
that appear in the paper, derived from those records.

## `mgm_event_totals.csv`

Event total precipitation of the 66 stations in the merged station set
(Kastamonu, Sinop, Çankırı and Çorum provinces), accumulated over the
simulation period 9 August 2021 00:00 UTC – 13 August 2021 00:00 UTC
(97 hourly labels, left-edge convention; the 13 August 00:00 label is zero at
every station). Used for Table 1 and the kriging map of Fig. 5a.

| column | meaning |
|---|---|
| `Istasyon_No` | MGM station number |
| `Istasyon_Adi` | station name as written in the MGM station list |
| `lat`, `lon` | degrees N / E |
| `elev_m` | station elevation, m |
| `n_hours` | number of hourly records in the window |
| `tot` | event total, mm |
| `valid_precip` | 1: used in Fig. 5a; 0: excluded |

Five stations recorded no precipitation at any hour, although the gauges
1–19 km from them measured 49–167 mm: Cide Kuzey Mendirek Feneri, İnebolu Kuzey
Mendirek Feneri, Sinop İnceburun Fener, Gerze Köşkburnu Feneri and Ilgaz
Toprak. Their totals are listed as zero with `valid_precip = 0` and are not
used (61 valid rain gauges).

The station with the second-highest total is listed by MGM as
"DEVRAKANİ/KUZ KÖYÜ" (station 19030, 41.7728°N 34.0442°E, 1431 m); the
district is Devrekani and the paper writes Devrekani. A different MGM station
named "DEVREKANİ" (17618, 41.5996°N, 1050 m) exists in the same district and
recorded 143.2 mm.

## `mgm_hourly_precip_high_impact_stations.csv`

Hourly precipitation (mm, left-edge labelled UTC) of the seven stations of
Table 1 inside the high-impact zone, 9 August 00:00 – 13 August 00:00 UTC:
Bozkurt/Mamatlar (19032), Devrekani/Kuz (19030), Ayancık (19039), İnebolu Kar
(18911), Ayancık/Çangal (19040), Türkeli (18551), Ayancık/Akören (18546).
Used for Fig. 7 (Bozkurt, Devrekani) and Fig. S2 (all seven).

Time convention: the value at hour *h* is the total measured between *h* and
*h*+1 (MGM's hourly file lists 60 one-minute records under each hour label).
