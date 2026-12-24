# Nationwide nighttime road traffic noise (Lnight) in Japan from open data

Code for the paper "Can national road traffic noise models identify priority areas for detailed exposure assessment? Evidence from 194 Japanese cities" (Daisuke Matsushita, ORCID 0000-0002-6765-9366; submitted for publication). It estimates the nighttime (22:00–06:00) road traffic noise exposure of every resident of Japan from public data only, checks the estimates against the national continuous monitoring of road traffic noise, and compares them with a residential facade model built on the PLATEAU 3D city models of 194 cities. A Japanese version of this file is in README_ja.md.

<p align="center"><img src="docs/images/map_municipal_p60.png" width="720" alt="Map of Japan showing, by municipality, the share of residents with nighttime road traffic noise (Lnight) of 60 dB or higher"></p>

*Share of residents with Lnight of 60 dB or higher from census roads, by municipality (national model, Fig. 2 of the paper; b and c enlarge the Tokyo and Osaka areas). Interactive map: https://m138.github.io/japan-night-road-noise/ The inset shows Okinawa Island. Map lines delineate study areas and do not necessarily depict accepted national boundaries.*

> Status: the paper is under review. The estimates are available in Zenodo (https://doi.org/10.5281/zenodo.25233012; CC BY 4.0), and this code is archived there (https://doi.org/10.5281/zenodo.25233151). The reference to the paper will be added when it is published.

## What the code does
- Uses about 96,000 segments of the 2021 Road Traffic Census as sources and calculates their nighttime sound power with ASJ RTN-Model 2018. In the main settings of the paper, the nighttime share of traffic comes from the hourly counts of all 47 prefectures pooled by regional block, and the speed is the measured daytime off-peak travel speed of each segment.
- Places receivers at a height of 4 m in the 2020 census small areas, at about one receiver per 10 residents (random seed 20261106). Receivers that fall on a carriageway are removed, and the population of the small area is divided among the remaining receivers. The national model has no building shielding.
- Matches the estimates with the measured nighttime LAeq of the continuous monitoring (fiscal years 2019–2023; 12,648 records) and corrects the mean error by regional block (ordinary roads) and by road type (expressways). Leave-one-prefecture-out cross-validation gives a root mean square error of 4.50 dB for ordinary roads and 5.79 dB for expressways.
- Summarizes, for small areas, municipalities and prefectures, the shares of residents at 45–65 dB or higher and the population-weighted mean Lnight. An estimated 5.0% of residents are exposed to 60 dB or higher (3.8–6.1% across the calculation range and propagation settings tested).
- Residential facade model: in 194 cities with PLATEAU building data (50.9 million residents), the population is allocated to residential buildings, and Lnight is calculated at receivers on every facade at nine heights with diffraction by buildings. The difference from the national model is split into steps (point sources, building centroids, most exposed facade, building shielding), and the two models are compared by threshold, evaluation height, city size and urban form, and by the ranking of 320 municipalities and wards.
- Allocation of residents among facades: the facade levels are kept for every receiver, and the residents of apartment buildings are divided among the noisier half of the receivers of their building or among all receivers by wall length, instead of being placed at the most exposed facade. The share at 60 dB or higher in the 194 cities is 6.4% at the most exposed facade, 3.7% with the noisier half, and 2.5% by wall length, whereas the municipal rankings change little.
- Checks of the comparison: results without the largest cities, agreement within small areas, and screening by simple indicators (population density, road density, vehicle-kilometers).
- Screening: municipalities or census small areas are ranked by the national model or by simple indicators, and the share of the residents at 60 dB or higher in the facade model who live in the selected areas is calculated. When small areas holding 30% of residents are selected by the national model, this share is 71–76% under the three allocations of residents (48–57% for municipalities). A common ranking across the 194 cities is compared with ranking within each city.
- Sensitivity analyses: calculation range, random seeds, ASJ RTN-Model 2023 coefficient, air absorption and ground effect, receivers on building land, correction methods, nighttime share and speed settings; for the facade model, buildings as boxes and the cap of the diffraction correction.

The analyses of the paper are in `analysis/` (see analysis/README.md). The scripts in `src/` with `run_all.sh`, `run_sensitivity.sh` and `run_detailed.sh` are the first version of the model (nighttime share from Osaka, posted speed limits); `src/noise_lib.py` keeps that behavior unless `PROFILE=block SPEED=travel` is set.

## Quick start with the first version of the model (Osaka only, about 3 minutes)
```
conda env create -f environment.yml && conda activate jnrn   # or: pip install -r requirements.txt (Python 3.13)
bash get_data.sh data 27        # download the inputs for Osaka (about 140 MB)
bash run_all.sh data out 27     # validation -> cross-validation -> exposure -> figures, tables and area summaries
```
Compare `out/` with `examples/osaka/` (outputs of the first version).

## Full run of the first version
```
bash get_data.sh data                           # all inputs (about 1 GB)
bash run_all.sh data out                        # main analysis for the whole country
bash run_sensitivity.sh data out                # sensitivity analyses
bash run_detailed.sh data out kansai.osm.pbf    # detailed models in three prefectures
```
- The national model takes from a few seconds to a few tens of seconds per prefecture (4 cores).
- run_detailed.sh needs an OpenStreetMap extract that covers the three prefectures. The Osaka local-road part also needs two files that get_data.sh does not download: `kasyo27.csv` (the segment table of the 2021 Road Traffic Census for Osaka, from the census web site of the Ministry of Land, Infrastructure, Transport and Tourism, converted to UTF-8) and `osaka_souon_2019_2023.csv` (the Osaka records of the continuous monitoring, fiscal years 2019–2023, taken from `data/tn`). Without them this part is skipped.

## Outputs of run_all.sh
| File | Content |
|---|---|
| data/nat/sa_XX.parquet | Small areas: population weight `w`, population at 45–65 dB or higher `w45`…`w65`, `wL` (population × Lnight with a 40 dB floor) |
| out/municipalities.csv, out/prefectures.csv | Shares of residents at 45–65 dB or higher (%) and mean Lnight (dB) |
| out/municipalities.gpkg | The same municipal values with polygons (JGD2011), for GIS |
| out/table2_accuracy.csv, out/table3_exposure_by_pref.csv | Accuracy and exposure by prefecture |
| out/fig1–3 (png, eps) | Validation scatter plot, residuals by prefecture and municipal map |

If you only need the estimates, download them from Zenodo (https://doi.org/10.5281/zenodo.25233012) instead of running the model.

## Files
| File | Content |
|---|---|
| src/noise_lib.py | Nighttime profile (`PROFILE=osaka\|national\|block`), speeds (`SPEED=limit\|travel`), source model (ASJ RTN-Model 2018; `ASJ_RTN=2023` switches to the 2023 coefficient), line-source integration |
| analysis/national/ | Validation, cross-validation, national exposure and sensitivity runs of the paper |
| analysis/facade/ | PLATEAU download, population allocation, point sources and facade levels with building diffraction, city and unit summaries |
| analysis/comparison/ | Stepwise comparison, exposure curves and crossing thresholds, rankings, candidate capture, urban form, facade-model sensitivity (building depth, diffraction cap, lateral diffraction, reflections), results without the largest cities, agreement within small areas, screening by simple indicators |
| analysis/allocation/ | Facade levels for every receiver and the allocation of residents among the facades of a building |
| analysis/screening/ | Selection of municipalities or census small areas for detailed assessment: share of the residents at 60 dB or higher in the facade model who live in the selected areas |
| analysis/figures/ | Figures of the paper and the supplementary comparison in three prefectures (file names keep the figure numbers of an earlier draft; see analysis/README.md) |
| src/validate_national.py, src/cv.py, src/cv2.py, src/noise_national.py | First version: validation, cross-validation and national receivers |
| src/make_figs_en.py (make_figs.py), src/export_areas.py | First version: figures and tables, municipal and prefectural summaries (CSV, GeoPackage) |
| src/sensitivity/, src/detailed/ | First version: sensitivity analyses and detailed models with OpenStreetMap buildings in Osaka, Hyogo and Wakayama |
| docs/ | Interactive municipal map (GitHub Pages) |

## Main assumptions and limitations
- National model: finite line sources over a hard half-space, without buildings, ground or barriers; the mean error is corrected with the monitoring data. Dense-graded asphalt and two vehicle classes; expressways use the steady-flow equation, ordinary roads the non-steady-flow equation.
- Facade model: point sources at 10 m spacing; diffraction over the most effective building only (capped at 20 dB); no reflections and no ground effect. It is a model, not a measurement, so the comparison shows how the estimates change with the evaluation, not which model is correct.
- Only roads covered by the census are included; most local roads are not.
- The validation uses roadside monitoring points only, so it does not test the effect of building shielding on dwellings behind the first row.
- The national estimates are meant for comparing areas and selecting areas for detailed assessment, not for predicting the level at a single dwelling. Similar exposed shares at one threshold do not show that the national model is valid at the dwelling.

## ASJ RTN-Model
The source coefficients follow Table 2.3 of Sakamoto (2020). This code is not an official implementation of the Acoustical Society of Japan.
- Sakamoto, S., 2020. Road traffic noise prediction model "ASJ RTN-Model 2018": report of the Research Committee on Road Traffic Noise. Acoust. Sci. Technol. 41, 529–589. https://doi.org/10.1250/ast.41.529
- Okada, Y., Anai, K., Itiki, T., Yamauchi, K., Yasuda, Y., Yokota, T., 2025. Road traffic noise prediction model "ASJ RTN-Model 2023": report of the Research Committee on Road Traffic Noise. Acoust. Sci. Technol. 46, 365–429. https://doi.org/10.1250/ast.e24.125

## Input data
See DATA_SOURCES.md. The inputs are not included in this repository; get_data.sh downloads them from their sources, and analysis/facade/fetch.py downloads the PLATEAU building data.

## License
- Code: MIT License (LICENSE)
- Estimates (Zenodo, https://doi.org/10.5281/zenodo.25233012): CC BY 4.0. Results derived from OpenStreetMap are shared under the attribution that the ODbL requires.

## Citation
- Paper: Matsushita, D. Can national road traffic noise models identify priority areas for detailed exposure assessment? Evidence from 194 Japanese cities. Submitted for publication.
- Estimates: Matsushita, D. (2026). Nighttime road traffic noise exposure in Japan: nationwide estimates and comparison with residential facade estimates across 194 cities (data) (Version 1.2.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25233012
- Code: Matsushita, D. (2026). japan-night-road-noise: nationwide nighttime road traffic noise (Lnight) model for Japan (Version 1.2.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25233151
