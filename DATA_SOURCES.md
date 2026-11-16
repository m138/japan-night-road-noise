# Sources and terms of use of the input data

A Japanese version of this file is in DATA_SOURCES_ja.md.

| Data | Provider | Terms of use (as checked on 2026-11-08) | Credit to show when publishing |
|---|---|---|---|
| 2021 Road Traffic Census, section geometry (traffic_census_2021_converted.parquet) | GitHub: shiwaku/mlit-road-traffic-census-converter (release data-v1) | Conversion code and data under MIT. The original data are from the Ministry of Land, Infrastructure, Transport and Tourism (MLIT) under the Public Data License (version 1.0) | Source: MLIT, 2021 Road Traffic Census (令和3年度 全国道路・街路交通情勢調査), processed |
| Hourly traffic volumes (Osaka, zkntrf27.csv) | MLIT, Road Bureau | Government of Japan Standard Terms of Use (version 2.0; compatible with CC BY 4.0) | Source: MLIT, 2021 Road Traffic Census (令和3年度 全国道路・街路交通情勢調査), processed |
| 2020 Population Census, small-area boundaries | e-Stat (Statistics Bureau of Japan) | Government of Japan Standard Terms of Use (version 2.0; compatible with CC BY 4.0) | Source: e-Stat, 2020 Population Census small-area boundary data (令和2年国勢調査 小地域（町丁・字等別）境界データ), processed |
| Continuous monitoring of road traffic noise (souonYYYY.csv) | Primary source: Ministry of the Environment (Environmental Management Bureau). Obtained from Environmental GIS Plus (National Institute for Environmental Studies) | Free to use; credit required when publishing (terms on the Environmental GIS Plus download page) | Source: Ministry of the Environment, results of the continuous monitoring of road traffic noise (自動車騒音の常時監視結果), obtained from Environmental GIS Plus, National Institute for Environmental Studies, processed |

- The detailed models (Osaka, Hyogo and Wakayama) and the Osaka model with local roads use OpenStreetMap data (© OpenStreetMap contributors, ODbL 1.0). The building and road data are not redistributed; results derived from them are shared with the attribution that the ODbL requires. The national model does not use them.
- All of these data may be processed and redistributed if the source is credited. This repository does not include the input data; get_data.sh downloads them from their providers.
