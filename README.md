# Orographic Control on the Location of Extreme Precipitation: The August 2021 Central Black Sea Flood

Analysis code, processed data and figures for the manuscript

> Öztürk, R., [second author], Tan, E. — *Orographic Control on the Location of
> Extreme Precipitation: The August 2021 Central Black Sea Flood* (in preparation,
> Istanbul Technical University).

Between 9 and 12 August 2021 an extreme precipitation event on the northern
slopes of the Küre Mountains (Kastamonu–Sinop, Turkey) produced 457.5 mm at
Bozkurt/Mamatlar and caused a catastrophic flood. The event was simulated with
WRF v4.4.1 at 1 km, five microphysics schemes were tested, the terrain was
removed in a Mountain-OFF experiment, and an idealized two-dimensional dry
simulation with a fitted Agnesi hill was used to isolate the mechanical
response of the flow.

## Repository layout

```
analysis/         Python scripts that produce every figure and table of the paper
  fig*.py           one script per figure (Fig. 1-14, S1, S2)
  00-22_*.py        verification and extraction scripts (run against the raw WRF output)
  cikofig.py        shared style (fonts, colour scales) and output helper
  paths.py          where the scripts look for data (see "Raw model output" below)
  notebooks/        original Jupyter notebooks used during the study
  legacy/           earlier stand-alone plotting scripts
data/
  processed/        fields extracted from the WRF output, corrected IMERG, statistics
  obs/              station products derived from the MGM rain-gauge records
model/
  namelists/        WRF namelist.input of the control run and the microphysics runs
  geo_em/           WPS static files of both domains
  idealized_2d/     complete output of the idealized 2-D dry Agnesi-hill run
figures/            the figures of the manuscript (PNG)
```

## Reproducing the figures

```
pip install -r requirements.txt
cd analysis
python fig10_froude.py        # -> ../figures/figure_10_froude.png
```

Thirteen of the fifteen figures are built entirely from files in this
repository:

| script | figure | input in the repository |
|---|---|---|
| `fig01_domain.py` | Fig. 1 domains and terrain | `data/processed/wrf_static_d0?.nc` |
| `fig02_agnesi.py` | Fig. 2 Agnesi fit along 34.32°E | `wrf_static_d02.nc` |
| `fig04_satellite.py` | Fig. 4 satellite sequence | Meteologix screenshots (not redistributed, see below) |
| `fig05_obs_precip.py` | Fig. 5 kriging of the gauges + IMERG | `data/obs/mgm_event_totals.csv`, `IMERG_LateRun_V07B_hourly_D02grid.nc` |
| `fig06_taylor.py` | Fig. 6 Taylor diagrams | `taylor_per_station.json` |
| `fig07_hyetograph.py` | Fig. 7 hyetograph | `fig7_series.json` |
| `fig08_hydrometeors.py` | Fig. 8 hydrometeor profiles | raw wrfout (3-D fields) |
| `fig09_precip_wind.py` | Fig. 9 total precipitation and 10-m wind | `wrf_d02_surface_fields.nc` |
| `fig10_froude.py` | Fig. 10 Froude number | `froude.json` |
| `fig11_wcross.py` | Fig. 11 vertical velocity cross-section | `wcross.json` |
| `fig12_onoff.py` | Fig. 12 Mountain-ON minus OFF | `onoff.json`, `wrf_static_d02.nc` |
| `fig13_centroid.py` | Fig. 13 precipitation centroid | `centroid.json`, `wrf_static_d02.nc` |
| `fig14_agnesi.py` | Fig. 14 idealized 2-D cross-section | `agnesi.json` |
| `fig_terrain_onoff.py` | Fig. S1 terrain of the two experiments | `wrf_static_d0?.nc` |
| `figS2_cumulative.py` | Fig. S2 cumulative gauge curves | `data/obs/mgm_hourly_precip_high_impact_stations.csv` |

The JSON caches in `data/processed/` were written by the numbered extraction
scripts (`13_fig7_series.py` → `fig7_series.json`, `16_froude.py` →
`froude.json`, `17_wcross.py` → `wcross.json`, `18_onoff.py` → `onoff.json`,
`19_centroid.py` → `centroid.json`, `20_agnesi.py` → `agnesi.json`,
`22_make_public_fields.py` → the `wrf_*.nc` files). Re-running those requires
the raw WRF output.

## Raw model output

The six WRF runs (five microphysics schemes plus Mountain-OFF, two domains,
hourly output for 9–13 August 2021) amount to about 85 GB and do not fit on
GitHub. They are available from the corresponding author on request.

For every run, the hourly surface fields of the inner domain are included in
`data/processed/hourly/wrf_d02_hourly_<RUN>.nc` (about 40 MB each; RUN = MP6,
MP8, MP9, MP10, MP28, MP28_mountain_off): 10-m wind (U10, V10), 2-m
temperature (T2) and sea-level pressure (SLP) at every full hour, and hourly
precipitation (PRECIP_1H, left-edge labelled), together with latitude,
longitude, terrain height and land mask. They were extracted with
`analysis/28_make_public_hourly.py`. The SLP is reduced from the lowest model
level and is not reliable over elevated terrain.

Scripts that need the full output expect it to be unpacked as

```
<ROOT>/Calisma/era5_micro28new_sstoff/wrfout_d0[12]_2021-08-1?_00_00_00   MP28, control
<ROOT>/Calisma/era5_micro28_sstoff_mountainoff/…                            MP28, Mountain-OFF
<ROOT>/Calisma/era5_micro6_sstoff/…   era5_micro8_sstoff/…   era5_micro9_sstoff/…   era5_micro10_sstoff/…
```

and reads `<ROOT>` from the environment variable `BLACKSEA_ROOT`.

The idealized 2-D run (WRF v4.6.1, dry, Agnesi hill h = 1655 m, a = 5.37 km,
upstream sounding from the control run at 42.2°N, 34.3°E, 11 August 09:00 UTC)
is small and is included in full as `model/idealized_2d/wrfout_d01_0001`.

## Observations

* **MGM rain gauges.** The hourly records of the Turkish State Meteorological
  Service are not redistributed. `data/obs/` contains only the products that
  appear in the paper: the event totals of the 66 stations of the merged
  station set (Table 1, Fig. 5a) and the hourly precipitation of the seven
  high-impact stations (Fig. 7, Fig. S2). See `data/obs/README.md`.
* **GPM IMERG Late Run V07B.** `data/processed/IMERG_LateRun_V07B_hourly_D02grid.nc`
  is the half-hourly product regridded to the 1-km WRF grid and summed to
  hourly accumulations. The first version of this file, produced in the
  notebook, summed the two half-hourly *rates* instead of averaging them, so
  every value was exactly twice too large; `analysis/09_imerg_fix.py`
  documents the check against the raw HDF5 files and
  `10_make_imerg_fixed.py` the correction. The file here is the corrected one.
  The original product is available from NASA GES DISC.
* **ERA5** initial and boundary conditions are available from the Copernicus
  Climate Data Store.
* **Satellite images (Fig. 4)** are screenshots from meteologix.com and are
  not redistributed; the script that assembles the figure is included.

## Model configuration

WRF v4.4.1, two domains (D01 3 km 198×180, D02 1 km 297×297, 45 levels,
ERA5 0.25° 6-hourly IC/BC), 9 August 2021 00 UTC to 13 August 00 UTC, YSU PBL,
MM5 surface layer, Noah LSM, RRTM/Dudhia radiation, no cumulus scheme,
`sst_update = 0`. The five microphysics runs differ only in `mp_physics`
(6, 8, 9, 10, 28); the control run is MP28 (aerosol-aware Thompson). The
namelists are in `model/namelists/`; see `model/README.md` for the terrain
modification of the Mountain-OFF experiment.

## Conventions used throughout

* All hourly series (gauges, IMERG, model) are **left-edge labelled**: the
  value at 10:00 is the accumulation between 10:00 and 11:00 UTC. Model hourly
  precipitation is therefore the *forward* difference of RAINC + RAINNC.
* The analysis point is the model maximum of event precipitation,
  41.823°N 34.324°E. The Froude number is calculated at 20 latitudes along
  34.32°E between the coastline and 42.9°N.
* Fr = U/(N h) with U the northerly (cross-barrier) component averaged over the
  lowest 1655 m, N the dry Brunt–Väisälä frequency from the least-squares slope
  of θ over the same layer, and h = 1655 m.

## Revision 1 (November 2026)

Changes made in response to the reviewers of the first submission:

| item | scripts | output |
|---|---|---|
| Event maxima of all schemes now taken over land on the windward slopes (land points north of 41.7°N, 33.5–34.5°E); in the first submission four schemes took their maximum from an offshore grid point | `13_fig7_series.py` (changed) | `fig7_series.json` (previous version kept as `fig7_series_OLDBOX.json`), `figures/figure_07_hyetograph_rev1.png` |
| Station-collocated comparison at Bozkurt/Mamatlar and Devrekani/Kuz | `24_station_collocated.py`, `fig07_station.py` | `station_collocated.json`, `figures/fig7_bozkurt.png`, `fig7_Devre.png` |
| Categorical scores on the native 0.1° IMERG grid (POD, FAR, POFD, frequency bias, standard TSS, contingency counts) and fractions skill score | `25_verif_scores.py` | `verif_scores.json` |
| Hydrometeor structure of all five schemes, 9 km × 9 km box around each maximum (new Fig. 8) | `23_fig8_box_series.py`, `fig08_box_series.py` | `fig8_box9_all.json`, `figures/figure_08_rev1.png` |
| Sensitivity of the Froude number to the averaging depth and to the stability definition | `26_froude_sensitivity.py` | `froude_sensitivity.json` |
| Low-level blocking diagnostics, Mountain-ON vs Mountain-OFF (new Fig. 13 and animations) | `27_blocking_frames.py`, `fig_blocking.py` | `blocking_series.json`, `figures/figure_blocking_rev1.png` |
| Hourly surface fields of all runs | `28_make_public_hourly.py` | `data/processed/hourly/` |
| Namelists of MP9 and Mountain-OFF added; `model/geo_em/` corrected (see `model/README.md`) | – | `model/namelists/`, `model/geo_em/`, `model/geo_em_mountain_off/` |

The numbered scripts 23–28 read the raw WRF output; the `fig*.py` scripts run
from the files in `data/processed/`.

## Requirements

Python ≥ 3.11 with numpy, pandas, scipy, xarray, netCDF4, matplotlib,
cartopy, pillow (see `requirements.txt`). Cartopy downloads Natural Earth
coastlines on first use.

## License

Code: MIT (see `LICENSE`). Processed data and figures: CC BY 4.0. The WRF
model is public domain; ERA5 and IMERG are subject to their providers' terms.
