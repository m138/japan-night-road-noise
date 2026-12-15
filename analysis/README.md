# Analyses of the paper

This folder holds the code of the analyses in the paper "Nationwide modeling of nighttime road traffic noise exposure in Japan: Roadside validation and comparison with residential facade estimates across 194 cities". The model library is `src/noise_lib.py`. The scripts are the ones used for the paper; each one states its purpose and usage in its first lines.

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
| `~/plateau` | PLATEAU work folder; copy `analysis/facade/` to `~/plateau/code` |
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
- Sensitivity of the facade model: `comparison/building_depth/` (buildings as boxes instead of thin screens) and `comparison/diffraction_cap/` (caps of 10–25 dB).

## 5. Figures
`analysis/figures/`: `fig1_3d/` (Fig. 1, see its README), `fig2_validation.py`, `fig3_map/` with `municipal_map_data.py` (Fig. 3), `fig4_comparison.py`, `fig5_urban_form.py`, and `fig_s2_three_prefectures.py` (supplementary comparison in Osaka, Hyogo and Wakayama with OpenStreetMap buildings, made by `national/detailed_rev.py`, `a2_dwelling_check.py` and `a2_polygon_size.py`; `osaka_eval_cmp.py` compares Osaka with the official area-wide assessment). Most figure scripts still draw Japanese labels; `fig1_3d/fig_facade3d.py` and `fig3_map/fig3_map_v2.py` take `en` for English labels.
