#!/usr/bin/env bash
# Download all input data from their providers. Usage: bash get_data.sh DATA_DIR [prefecture code ...]
# Without prefecture codes, all of Japan (01-47) is downloaded.
set -euo pipefail
D=${1:?DATA_DIR}; shift || true
PREFS=${*:-$(seq -w 1 47)}
mkdir -p "$D"/geo "$D"/estat_all/zip "$D"/estat_all/shp "$D"/tn
# 1) 2021 Road Traffic Census section geometry (MIT; original data from MLIT, Public Data License 1.0)
curl -fL -o "$D"/geo/traffic_census_2021_converted.parquet \
  https://github.com/shiwaku/mlit-road-traffic-census-converter/releases/download/data-v1/traffic_census_2021_converted.parquet
# 2) Hourly traffic volumes (Osaka, 24-hour count sections), used for the nighttime share of traffic
curl -fL https://www.mlit.go.jp/road/census/r3/data/csv/zkntrf27.csv | iconv -f cp932 -t utf-8 > "$D"/census27.csv
# 2b) Hourly traffic volumes of all prefectures, used for the nighttime share by regional block (main settings of the paper;
#     all 47 files are needed even for a run on a few prefectures)
mkdir -p "$D"/zkn
for p in $(seq -w 1 47); do
  curl -fL --retry 5 --retry-delay 3 https://www.mlit.go.jp/road/census/r3/data/csv/zkntrf$p.csv | iconv -f cp932 -t utf-8 > "$D"/zkn/zkntrf$p.csv
done
# 3) 2020 Population Census small-area boundaries (with population, JGD2011, shapefile), e-Stat
for p in $PREFS; do
  curl -fL -o "$D"/estat_all/zip/$p.zip \
    "https://www.e-stat.go.jp/gis/statmap-search/data?dlserveyId=A002005212020&code=$p&coordSys=1&format=shape&downloadType=5&datum=2011"
  unzip -o -q "$D"/estat_all/zip/$p.zip -d "$D"/estat_all/shp
done
# 4) Continuous monitoring of road traffic noise (fiscal years 2019-2023), Environmental GIS Plus (NIES)
for y in 2019 2020 2021 2022 2023; do
  curl -fL --retry 5 --retry-delay 3 --retry-all-errors -o "$D"/tn/tn$y.zip https://tenbou.nies.go.jp/gisplus/tn/tn$y.zip
  unzip -o -q "$D"/tn/tn$y.zip -d "$D"/tn/tn$y
done
echo "done: $D"
