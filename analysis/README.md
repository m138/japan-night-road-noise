# Analyses of the paper

This folder holds the code of the analyses in the paper "Can national road traffic noise models identify priority areas for detailed exposure assessment? Evidence from 194 Japanese cities". The model library is `src/noise_lib.py`. The scripts are the ones used for the paper; each one states its purpose and usage in its first lines.

Figure numbers in the file names and headings below follow an earlier draft with five figures. In the submitted version, Fig. 1 here (example of the facade model) is Fig. S3, Fig. 2 (validation) is Fig. 1, Fig. 3 (municipal map) is Fig. 2, Fig. 4 (comparison) is Fig. 3, and Fig. 5 (urban form) is Fig. S4. Fig. 4 of the submitted version is drawn by `figures/fig_allocation.py`, Fig. 5 by `figures/fig_screening.py`, and Fig. S5 by `figures/fig_s5_city_difference.py`.

Main settings of the paper: the nighttime share of traffic by regional block from the hourly counts of all 47 prefectures, and the measured daytime off-peak travel speed of each census segment. Set them before every run:

```
export PROFILE=block SPEED=travel
```

Without these variables, `src/noise_lib.py` keeps the settings of the earlier version of the model (Osaka nighttime share, posted speed limit), which `run_all.sh` at the top of the repository uses.

## Working layout
The scripts were run with this layout under the home directory. Some scripts read these paths directly, so keep the same names.

| Path | Content |
|---|---|
| `~/data` | Inputs from `get_data.sh` (census segments, hourly counts in `zkn/`, small areas in `estat_all/`, monitoring data in `tn/`) |
| `~/noise_lib` | Link to `src/` of this repository: `ln -s "$(pwd)/src" ~/noise_lib` |
| `~/out` | Outputs of the national model (`val_block_travel.csv`, `nat_main/`, `sens/` …) |
| `~/plateau` | PLATEAU work folder; copy `analysis/facade/` to `~/plateau/code` (and `analysis/allocation/shieldD.py`, `tilesD.py`, `runD.sh` for section 5) |
| `~/results/plateauX` | Outputs of `facade/analyzeX.py` (city and unit values of the 194-city comparison) |
| `~/stepwise` | Work folder of the stepwise comparison (`decomp/`, `cap_work/`, `thick/work/`) |
| `~/thresholds` | Output of `comparison/thresholds/unit_curves.py` (`unit_curves.npz`) |
| `~/data_rev` | Inputs of the figure scripts: links `nat -> ~/out/nat_main`, `national_validation_points.csv -> ~/out/val_block_travel.csv`, `estat_all -> ~/data/estat_all`, `geo -> ~/data/geo` |

Two inputs come from companion repositories of the author:
- `TUNNELS7` (default `~/data/tunnels7.parquet`): underground expressway segments of the seven largest cities, `1_facade_noise/tunnels7.parquet` of https://github.com/m138/japan-facade-noise-sunlight (derived from Overture Maps / OpenStreetMap, ODbL).
- `BUILDING_CELLS` (default `~/data/building_cells.parquet`), only for the sensitivity run with receivers on building land (`PLACE=built`): written by `src/popalloc_building.py` of https://github.com/m138/japan-traffic-no2 (MLIT land-use mesh L03-b).

## 1. Roadside validation and cross-validation (Fig. 2)
```
python3 analysis/national/validate_rev.py ~/data ~/noise_lib ~/out/val_block_travel.csv
ASJ_RTN=2023 python3 analysis/national/validate_rev.py ~/data ~/noise_lib ~/out/val_block_travel_asj23.csv   # for the sensitivity runs
python3 analysis/national/cv_rev.py ~/out/val_block_travel.csv ~/out/cv_block_travel.csv                     # leave-one-prefecture-out, correction methods
python3 analysis/national/cv_more.py ~/out/val_block_travel.csv ~/out/rev2                                   # piecewise and distance terms, residual correlation
```
Other checks: `profile_lopo.py` (nighttime share applied outside the prefecture it comes from), `covid_check.py` (counts made during the 2021 state of emergency), `comparison/validate_allroads.py`, `comparison/cv_allroads.py`, `comparison/national_allroads.py` (all census sections within 200 m of a monitoring point), `comparison/calib520.py` (correction from points 5–20 m from the centre line), `comparison/thresholds/val_feas.py` (whether the monitoring points could test building screening).

## 2. National exposure (Fig. 3)
```
python3 analysis/national/national_rev.py ~/data ~/noise_lib ~/out/nat_main ~/out/val_block_travel.csv   # about 20 min per large prefecture
python3 analysis/national/agg_rev.py ~/out/nat_main ~/out/val_block_travel.csv main                         # national and municipal shares
bash analysis/national/run_sens.sh                                                                           # 500 m range and other random seeds
python3 analysis/national/ground_rev.py ~/data ~/noise_lib ~/out/val_block_travel.csv ~/out/val_block_travel_asj23.csv 20261106 200 ~/out/ground   # air absorption, ground effect
PLACE=built python3 analysis/national/national_rev.py ~/data ~/noise_lib ~/out/nat_built ~/out/val_block_travel.csv
python3 analysis/national/agg_rev2.py ~/out/sens ~/data/estat_all/shp ~/out/sens_summary                     # rank agreement, partial correlations
```
`comparison/sens_partial.py`, `sens_partial2.py`, `sens_calib_rows.py` and `rank_repr.py` add the density-adjusted rank statistics of the sensitivity runs.

## 3. Residential facade model with PLATEAU (Fig. 1)
Copy `analysis/facade/` to `~/plateau/code` and run from `~/plateau`.
- `fetch.py` downloads the CityGML building files of a city from the PLATEAU catalog and keeps height, storeys, usage and footprint (`parse_one.py`). The files are large; each one is deleted after parsing.
- `alloc.py` allocates the 2020 census population of each small area to residential buildings by residential floor area.
- `make_sources.py` writes 10 m point sources with the same source strength and correction as the national model (expressways 10 m high, underground segments removed).
- `tilesA.py` / `shieldA.py` compute the facade levels: receivers 0.3 m outside every wall at about 10 m spacing and nine heights; diffraction over the most effective building, capped at 20 dB.
- The seven largest cities were run first (`fetch_all.sh`, `queue.sh`, `run_city.sh`, compared by `compareA.py`); the other cities in `citylistX.txt` with `masterX.sh` or in bounded steps with `stepX.py` (compared by `compareX.py`). `mergeX.py` joins both and `analyzeX.py` writes the city and unit tables to `~/results/plateauX`. The 194 main cities are those where at least 90% of residents were allocated to buildings recorded as residential.

## 4. Stepwise comparison, thresholds and rankings (Figs 4 and 5)
- `comparison/decomp.py` (run by `run_decomp.sh` for each city) evaluates the facade source set at the national receivers (B) and at building centroids (B2); `agg_decomp.py` and `decomp_by_size.py` summarise the steps A → B → B2 → C → D.
- `comparison/curves_by_size.py`, `comparison/thresholds/unit_curves.py` and `analyze_curves.py`: exposure curves (0.1 dB steps), crossing thresholds by size class, per-floor values and rank agreement by threshold.
- `comparison/thresholds/capture_candidates.py` and `comparison/candidates/`: how many of the facade model's top 20% units fall within the national model's top candidates, and the population and residential buildings that the candidates hold.
- `comparison/thresholds/urban_form.py`, `urban_form_analysis.py`: building coverage, height, road density and the share of residents near roads.
- Sensitivity of the facade model: `comparison/building_depth/` (buildings as boxes instead of thin screens) and `comparison/diffraction_cap/` (caps of 10–25 dB). The treatment of shielded paths, lateral diffraction and reflections are in section 5.

## 5. Allocation of residents among facades and checks of the comparison
The facade model (D) places all residents of a building at its most exposed receiver. `analysis/allocation/` recalculates the levels at 4 m and keeps every receiver, then divides the residents among the receivers of their building.
```
cp analysis/allocation/shieldD.py analysis/allocation/tilesD.py analysis/allocation/runD.sh ~/plateau/code/
~/plateau/code/runD.sh osaka tokyo23 ...                        # receiver levels in ~/plateau/workD/<city>/tiles/*_rec.parquet (resumable)
python3 analysis/allocation/allocation.py ~/alloc $(cat cities.txt)   # shares and crossover thresholds for D, D1, D2; cities.txt lists the 194 main cities
python3 analysis/allocation/allocation_rank.py ~/alloc           # municipal rankings under each allocation
python3 analysis/allocation/allocation_shape.py ~/alloc $(cat cities.txt)   # which buildings account for the change
python3 analysis/allocation/alloc_curves.py ~/alloc/alloc_curves.npz        # the same allocations as threshold curves by city
python3 analysis/allocation/same_residents_A.py ~/stepwise/decomp ~/alloc/unit_curves_A_bld.npz   # national model for the residents allocated to buildings
python3 analysis/allocation/same_residents_check.py ~/alloc ~/alloc         # national model for all residents vs for the same residents
```
- D1: residents divided equally among the noisier half of the receivers of the building (median split; with an odd number of receivers, the one with the lowest level is left out first). D2: residents divided among all receivers in proportion to the wall length each receiver represents. `D1_apt` and `D2_apt` apply the rule to apartment buildings only (use 412 or 414, or four or more floors) and keep D for other buildings; these are the D1 and D2 of the paper. D1 approximates the rule of Commission Delegated Directive (EU) 2021/1226 for apartment buildings in which dwellings have more than one exposed facade or the number of exposed facades is unknown, and D2 the rule for dwellings with a single exposed facade; receiver placement is not that of CNOSSOS-EU.
- `shieldD.py` is `facade/shieldA.py` at a height of 4 m with one row per receiver (`gid`, `len` = wall length the receiver represents, `L0` without and `L1` with shielding). Levels on walls without a line of sight to a road are underestimated, because reflections, lateral diffraction and local roads are not included. `comparison/shielded_paths/` tests how much this changes D, D1 and D2.
- The national model (A) in `allocation.py` and `allocation_rank.py` covers all residents of the cities (50.9 million in the 194 cities), whereas D, D1 and D2 cover the residents allocated to residential buildings (50.7 million). `same_residents_A.py` rebuilds A without the receivers of small areas that have no building, and `same_residents_check.py` compares the two versions of A (shares, crossover thresholds and ranking metrics). The shares of A change by 0.07 points or less and the crossover thresholds by 0.03 dB or less.
- `comparison/exclude_cities.py`: pooled shares and crossover thresholds without Tokyo's 23 wards, Osaka or all wards, leave-one-city-out ranges, and each city's contribution to the difference between the models.
- `comparison/smallarea_agreement.py`: population-weighted mean absolute difference between the models within the same small areas, with a split-half estimate of the variability due to the random placement of the national receivers (seed 20261221).
- `comparison/screening_indicators.py`: capture of the facade model's top 20% when candidates are chosen by population density, census road density or vehicle-kilometers per km² instead of the national model.

### Allocation combined with receiver height (Table S6q)
The three allocations are repeated with the residents of each building distributed equally among its residential floors.
```
cp analysis/allocation/shieldF.py analysis/allocation/tilesF.py ~/plateau/code/
python3 ~/plateau/code/tilesF.py $(cat cities.txt)              # receiver levels at nine heights, apartment buildings only, in ~/plateau/workF/<city>/ (resumable, 4 workers)
python3 analysis/allocation/allocation_floor.py ~/alloc_floor $(cat cities.txt)   # shares, crossover thresholds and rankings at 4 m and at the residential floors
```
- `shieldF.py` gives the same building maxima as `facade/shieldA.py` and the same 4 m levels as `shieldD.py`. Receivers that cannot reach 54 dB even without shielding are not traced, so the results are valid at 55 dB and higher.
- Buildings other than apartment buildings keep the most exposed receiver, as in `D1_apt` and `D2_apt`.

### Shielded paths, lateral diffraction and first-order reflections (Tables S11c and S11d)
`analysis/comparison/shielded_paths/` recalculates the receiver levels of the five test areas of Text S4 with other caps on the diffraction correction, with diffraction around the sides of buildings, and with first-order reflections (image method), and repeats the three allocations.
```
python3 analysis/comparison/shielded_paths/check_paths.py                                            # simple layouts against values worked out by hand
python3 analysis/comparison/shielded_paths/tiles_paths.py 07201 10201 01205 13209 osaka:27115        # receiver levels in ~/stepwise/paths_work (less than 30 min on 4 cores)
python3 analysis/comparison/shielded_paths/site_reflections.py ~/out/val_block_travel.csv ~/stepwise/site_reflections   # increase by reflections at the monitoring sites of the 194 cities
python3 analysis/comparison/shielded_paths/alloc_paths.py ~/stepwise/site_reflections ~/alloc/alloc_paths.csv 07201 10201 01205 13209 osaka:27115
```
- `facade_paths.py` holds the calculation. Without the added paths it gives the same receiver levels as `allocation/shieldD.py` (column `Lc20`).
- The calibration offsets come from roadside measurements that already contain reflections from nearby buildings. The variants `refl_cal` and `sides_refl_cal` therefore lower all sources by the mean increase that first-order reflections cause at the monitoring sites of the regional block (0.8–1.1 dB).

## 6. Screening: selection of areas for detailed assessment (Table 3, Fig. 5, Table S14, Fig. S5)
`analysis/screening/` measures how many of the residents at or above 60 dB in the facade model (allocations D, D1 and D2) live in the areas selected by the national model or by simple indicators (the capture rate), for municipalities and for census small areas. The scripts read and write the folder `$SCREEN` (default `~/screening`). Run them in this order after sections 3 and 5:
```
export SCREEN=~/screening
python3 analysis/screening/smallarea_alloc.py              # residents at >=55/60/65 dB under D, D1, D2 by small area (smallarea_alloc.parquet)
python3 analysis/screening/smallarea_indicators.py         # area, census road length and vehicle-km inside each small area (smallarea_indicators.parquet)
python3 analysis/screening/facade_receivers.py             # facade receivers at 4 m by small area; buildings at >=60 dB with their position
python3 analysis/screening/capture_equal_cost.py           # capture at equal shares of residents or of residential buildings (capture_equal_cost.csv)
python3 analysis/screening/capture_by_city.py              # selection within each city; bootstrap over cities (capture_by_city.csv, boot.npy)
python3 analysis/screening/receivers_and_unselected.py     # equal numbers of facade receivers; residents at >=60 dB outside the selected small areas
python3 analysis/screening/scope_of_ranking.py             # common ranking across the 194 cities vs ranking within each city (national_vs_within_city.csv)
python3 analysis/screening/table3.py                       # cells of Table 3a
python3 analysis/screening/table_s14.py $SCREEN table_s14.md   # Table S14 as markdown
python3 analysis/screening/checks.py                       # other checks
python3 analysis/figures/fig_screening.py $SCREEN/capture_by_city.csv Figure_5.pdf
python3 analysis/figures/fig_s5_city_difference.py $SCREEN/capture_by_city.csv Figure_S5.pdf
```
- `screen_lib.py` holds the shared tables and functions. Areas are added in descending order of the ranking indicator (ties by population), and values at a given share of residents, buildings or receivers are interpolated linearly within the last area added.
- Ranking indicators: share of residents at or above the threshold in the national model, population density, census road density, and traffic density (vehicle-kilometers per km²); also rankings by the number of residents and per building. The number of residential buildings stands for the computing load of the detailed assessment, not for its cost.
- The 1,074 small areas without a residential building to which population was allocated stay in the ranking with no exposed resident in the facade model.

## 7. Figures
`analysis/figures/`: `fig1_3d/` (Fig. 1, see its README), `fig2_validation.py`, `fig3_map/` with `municipal_map_data.py` (Fig. 3), `fig4_comparison.py`, `fig5_urban_form.py`, `fig_allocation.py` (allocation among facades; inputs from section 5), `fig_screening.py` and `fig_s5_city_difference.py` (screening; inputs from section 6), and `fig_s2_three_prefectures.py` (supplementary comparison in Osaka, Hyogo and Wakayama with OpenStreetMap buildings, made by `national/detailed_rev.py`, `a2_dwelling_check.py` and `a2_polygon_size.py`; `osaka_eval_cmp.py` compares Osaka with the official area-wide assessment). Most figure scripts still draw Japanese labels; `fig1_3d/fig_facade3d.py` and `fig3_map/fig3_map_v2.py` take `en` for English labels.
