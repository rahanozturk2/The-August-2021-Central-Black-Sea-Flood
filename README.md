# Orographic Control on the Location of Extreme Precipitation: The August 2021 Central Black Sea Flood

Analysis code, processed data and figures for the manuscript

> Öztürk, R., Türkmen, D., Tan, E., Kadıoğlu, M. — *Orographic Control on the
> Location of Extreme Precipitation: The August 2021 Central Black Sea Flood*
> (under review, Atmospheric Research).

This is version 2.0 of the repository. It belongs to the second revision of the
manuscript; figure, table and section numbers below are those of that version.

Between 9 and 12 August 2021 an extreme precipitation event on the northern
slopes of the Küre Mountains (Kastamonu–Sinop, Turkey) produced 457.5 mm at
Bozkurt/Mamatlar and caused a catastrophic flood. The event was simulated with
WRF v4.4.1 at 1 km, five microphysics schemes were tested, the regional terrain
was flattened in a Mountain-OFF experiment, and idealized two-dimensional
simulations with a fitted Agnesi hill, with dry and with moist air, were used to
examine the role of moist convection in the windward ascent.

## Repository layout

```
analysis/         Python scripts that produce the figures and tables of the paper
  fig*.py           one script per figure
  00-55_*.py        verification and diagnostic scripts (most read the raw WRF output)
  revision2/        maxima, box volumes, centroids and event-period scores from the files of this repository
  cikofig.py        shared style (fonts, colour scales) and output helper
  paths.py          where the scripts look for data (see "Raw model output" below)
  notebooks/        original Jupyter notebooks used during the study
  legacy/           earlier stand-alone plotting scripts
data/
  processed/        fields and statistics extracted from the WRF output, corrected IMERG
  obs/              station products derived from the MGM rain-gauge records
model/
  namelists/        WRF namelist.input of the control run and the microphysics runs
  geo_em/, geo_em_mountain_off/   WPS static files with the original and the flattened terrain
  make_mountain_off_terrain.py    script of the terrain modification
  idealized_2d/     input soundings, namelists and hill code of the idealized 2-D runs
figures/            all figures of the manuscript and the supplement (PNG); earlier versions in
                    previous_versions/, figures of the first response letter in response_revision1/
```

## Reproducing the figures

```
pip install -r requirements.txt
cd analysis
python fig10_froude.py        # -> ../figures/figure_10_froude.png
```

All figures except Figs. 3 and 4 are built entirely from files in this repository:

| script | figure | input in the repository |
|---|---|---|
| `fig01_domain.py` | Fig. 1 domains and terrain | `wrf_static_d0?.nc` |
| `fig02_agnesi.py` | Fig. 2 Agnesi fit along 34.32°E | `wrf_static_d02.nc` |
| – | Fig. 3 synoptic maps | image from wetter3.de (see "Observations") |
| `fig04_satellite.py` | Fig. 4 satellite sequence | Meteologix screenshots (see "Observations") |
| `fig05_obs_precip.py` | Fig. 5 kriging of the gauges and IMERG | `data/obs/mgm_event_totals.csv`, `IMERG_LateRun_V07B_hourly_D02grid.nc` |
| `fig06_taylor_wdir.py` | Fig. 6 Taylor diagrams and wind-direction errors | `taylor_per_station.json`, `wind_dir_hist.json`, `wind_dir_stats.json` |
| `fig07_hyetograph.py` | Fig. 7 hyetographs and positions of the maxima | `fig7_series.json`, `wrf_static_d02.nc` |
| `fig08_box_series.py` | Fig. 8 hydrometeor paths around the maxima | `fig8_box9_all.json` |
| `fig09_precip_wind.py` | Fig. 9 total precipitation and 10-m wind | `wrf_d02_surface_fields.nc` |
| `fig10_froude.py` | Fig. 10 Froude number | `froude.json` |
| `fig11_wcross.py` | Fig. 11 vertical-velocity cross-section | `wcross.json` |
| `fig12_onoff.py` | Fig. 12 Mountain-ON minus Mountain-OFF | `onoff.json`, `wrf_static_d02.nc` |
| `fig13_blocking.py` | Fig. 13 low-level flow in both runs | `hourly/wrf_d02_hourly_MP28*.nc` |
| `fig14_redistribution.py` | Fig. 14 precipitation and vapour transport | `redistribution_extra.json`, `moisture_budget.json`, `ivt_mean_MP28_*.npz`, `hourly/` |
| `fig15_agnesi.py` | Fig. 15 idealized 2-D dry and moist run | `idealized_agnesi_moist_dry.nc` |
| `fig_terrain_onoff.py` | Fig. S1 terrain of the two experiments | `wrf_static_d0?.nc` |
| `figS2_cumulative.py` | Fig. S2 cumulative gauge curves | `data/obs/mgm_hourly_precip_high_impact_stations.csv` |

`fig13_centroid.py`, `fig08_hydrometeors.py` and `fig15_agnesi_rev1.py` (with
`20_agnesi.py` → `agnesi.json`) belong to earlier versions of the manuscript and
are kept for reference.

The derived fields in `data/processed/` were written by the numbered scripts,
for example `16_froude.py` → `froude.json`, `17_wcross.py` → `wcross.json`,
`18_onoff.py` → `onoff.json`,
`23_fig8_box_series.py` → `fig8_box9_all.json`, `31_moisture_budget.py` →
`moisture_budget.json` and `ivt_mean_*.npz`. Re-running most of them requires
the raw WRF output.

## Raw model output

The six WRF runs (five microphysics schemes plus Mountain-OFF, two domains,
output every hour in D02 and every 3 h in D01, 9–13 August 2021) amount to
about 85 GB and do not fit on GitHub. They are available from the corresponding author on request.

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

The idealized 2-D runs (WRF v4.6.1, Agnesi hill h = 1655 m, a = 5.37 km,
upstream sounding from the control run at 42.25°N, 34.32°E, 11 August 10:00 UTC)
are included with their inputs in `model/idealized_2d/` and with their output
every 10 min (height, vertical velocity, wind, potential temperature, water
vapour, cloud and precipitation particles, precipitation) in
`data/processed/idealized_agnesi_moist_dry.nc`.

## Observations

* **MGM rain gauges.** The hourly records of the Turkish State Meteorological
  Service are not redistributed. `data/obs/` contains only the products that
  appear in the paper: the event totals of the 66 stations of the merged
  station set (Table 1, Fig. 5a; the five stations without a valid rain
  record are flagged) and the hourly precipitation of the seven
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
* **Satellite images (Fig. 4)** are from Meteologix (https://meteologix.com).
  The assembled figure is `figures/figure_04_satellite.png`.
* **Synoptic maps (Fig. 3)** are from wetter3.de (GFS analysis):
  `figures/figure_03_synoptic.png`.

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
| Event maxima of all schemes now taken over land on the windward slopes (land points north of 41.7°N, 33.5–34.5°E); in the first submission four schemes took their maximum from an offshore grid point | `13_fig7_series.py` (changed) | `fig7_series.json` (previous version kept as `fig7_series_OLDBOX.json`), `figures/previous_versions/figure_07_hyetograph_rev1.png` |
| Station-collocated comparison at Bozkurt/Mamatlar and Devrekani/Kuz | `24_station_collocated.py`, `fig07_station.py` | `station_collocated.json`, `figures/previous_versions/fig7_bozkurt.png`, `fig7_Devre.png` |
| Categorical scores on the native 0.1° IMERG grid (POD, FAR, POFD, frequency bias, standard TSS, contingency counts) and fractions skill score | `25_verif_scores.py` | `verif_scores.json` |
| Hydrometeor structure of all five schemes, 9 km × 9 km box around each maximum (new Fig. 8) | `23_fig8_box_series.py`, `fig08_box_series.py` | `fig8_box9_all.json`, `figures/previous_versions/figure_08_rev1.png` |
| Sensitivity of the Froude number to the averaging depth and to the stability definition | `26_froude_sensitivity.py` | `froude_sensitivity.json` |
| Low-level blocking diagnostics, Mountain-ON vs Mountain-OFF (new Fig. 13 and animations) | `27_blocking_frames.py`, `fig13_blocking.py` | `blocking_series.json`, `figures/figure_13_blocking.png` |
| Hourly surface fields of all runs | `28_make_public_hourly.py` | `data/processed/hourly/` |
| Namelists of MP9 and Mountain-OFF added; `model/geo_em/` corrected (see `model/README.md`) | – | `model/namelists/`, `model/geo_em/`, `model/geo_em_mountain_off/` |

The numbered scripts 23–28 read the raw WRF output; the `fig*.py` scripts run
from the files in `data/processed/`.

## Revision 2 (version 2.0, December 2026)

| item | scripts | output |
|---|---|---|
| Rain gauges: five stations recorded no precipitation at any hour although their neighbours measured 49–167 mm; they are excluded from Fig. 5a and its cross-validation | `51_gauge_quality.py`, `52_gauge61_stats.py`, `fig05_obs_precip.py` | `gauge61_stats.json`, column `valid_precip` in `data/obs/mgm_event_totals.csv` |
| Wind-direction verification (Fig. 6d) | `34_wind_dir.py` | `wind_dir_stats.json`, `wind_dir_hist.json` |
| Correlations of the two precipitation episodes | `35_episode_r.py` | `episode_r.json` |
| Stability and Froude number: moist stability, sea area, single layers, parcels (Section 4.2) | `36_froude_moist.py`, `37_froude_area.py`, `49_bulk_n2_parcels.py`, `50_parcel_on_off.py` | `froude_moist.json`, `froude_area.json`, `bulk_n2_parcels.json`, `parcel_on_off.json` |
| Precipitation volumes and centroids (Section 4.3, Table S7) | `29_redistribution.py`, `30_redistribution_extra.py`, `38_box_precip.py`, `39_centroid_box.py`, `41_sea_box_imerg.py`, `45_obs_centroid.py`, `revision2/30_maxima_collocated_volumes_centroids.py` | `redistribution*.json`, `box_precip.json`, `centroid_box.json`, `sea_box_imerg.json`, `obs_centroid.json` |
| Water-vapour transport and water budgets (Fig. 14, Table S8) | `31_moisture_budget.py`, `44_landbox_budget.py` | `moisture_budget.json`, `ivt_mean_MP28_*.npz`, `landbox_budget.json` |
| Event-period scores (Table S3) and block resampling of the TSS (Table S5) | `revision2/31_verification_thresholds_event.py`, `43_tss_bootstrap.py` | `tss_bootstrap.json` |
| Aerosol fields of MP28 in both terrain runs (Table S2) | `48_aerosol_on_off.py` | `aerosol_on_off.json` |
| Initial adjustment, vertical-velocity pattern, extremes over land and sea | `40_init_adjustment.py`, `46_dw_dipole.py`, `47_rhetoric_checks.py` | `init_adjustment.json`, `rhetoric_checks.json` |
| Terrain modification as a stand-alone script | `model/make_mountain_off_terrain.py` | `model/geo_em_mountain_off/` |
| Inputs of the idealized dry run of revision 1 | – | `model/idealized_2d/revision1_dry/` |

Corrections to the documentation: the sounding of the idealized run was taken
at 10:00 UTC (not 09:00 UTC), and the limits of the flattened area were given
incorrectly (see `model/README.md`). The real-case runs did not change.

Added after version 2.0 (January 2027):

| item | scripts | output |
|---|---|---|
| Idealized 2-D runs with dry and with moist air over the same hill, and the moist run with the latent heating switched off (Sections 2.4 and 4.4, new Fig. 15) | `53_idealized_extract.py`, `54_idealized_stats.py`, `fig15_agnesi.py` | `model/idealized_2d/`, `idealized_agnesi_moist_dry.nc`, `idealized_stats.json`; previous figure in `figures/previous_versions/figure_15_agnesi_rev1.png` |
| Hourly windward ascent and lee-side subsidence of the control run along 34.32°E (Section 4.4) | `55_windward_ascent.py` | `windward_ascent.json` |

The scripts in `analysis/revision2/` read only files of this repository:

```
python analysis/revision2/30_maxima_collocated_volumes_centroids.py .
python analysis/revision2/31_verification_thresholds_event.py .
```

## Requirements

Python ≥ 3.11 with numpy, pandas, scipy, xarray, netCDF4, matplotlib,
cartopy, pillow (see `requirements.txt`). Cartopy downloads Natural Earth
coastlines on first use.

## License

Code: MIT (see `LICENSE`). Processed data and figures: CC BY 4.0. The WRF
model is public domain; ERA5 and IMERG are subject to their providers' terms.
