# 入力データの出典と利用条件

| データ | 公開元 | 利用条件（注記がなければ2026-11-08に確認） | 公表時の表示 |
|---|---|---|---|
| 道路交通センサス R3 区間線形（traffic_census_2021_converted.parquet） | GitHub: shiwaku/mlit-road-traffic-census-converter（release data-v1） | 変換コードとデータはMIT。元データは国土交通省で、公共データ利用規約（第1.0版）に基づく | 出典：国土交通省「令和3年度 全国道路・街路交通情勢調査」を加工 |
| 時間帯別交通量（47都道府県 zkntrf01.csv〜zkntrf47.csv。最初の版は大阪府 zkntrf27.csv のみ） | 国土交通省 道路局 | 政府標準利用規約（第2.0版、CC BY 4.0互換） | 出典：国土交通省「令和3年度 全国道路・街路交通情勢調査」を加工 |
| 令和2年国勢調査 小地域境界 | e-Stat（総務省統計局） | 政府標準利用規約（第2.0版、CC BY 4.0互換） | 出典：政府統計の総合窓口（e-Stat）「令和2年国勢調査 小地域（町丁・字等別）境界データ」を加工 |
| 自動車騒音の常時監視（souonYYYY.csv） | 一次出典は環境省（水・大気環境局 自動車環境対策課）。環境GIS＋（国立環境研究所）から取得 | 「自由に利用可。公表時はクレジット表示」（環境GIS＋のダウンロードページの利用規約） | 出典：環境省「自動車騒音の常時監視結果」（国立環境研究所 環境GIS＋より取得）を加工 |
| 3D都市モデル（PLATEAU）の建物（CityGML。外壁面モデル、194都市） | 国土交通省 Project PLATEAU（G空間情報センターで公開）。3D都市モデルのオープンデータの著作権は各地方公共団体に帰属 | PLATEAU Site Policy「3. コンテンツの利用」：公共データ利用規約（第1.0版）、CC BY 4.0互換（2026-12-15確認） | 出典：国土交通省「3D都市モデル（Project PLATEAU）」を加工 |
| 7大都市の地下の高速道路区間（tunnels7.parquet。外壁面モデル） | https://github.com/m138/japan-facade-noise-sunlight の 1_facade_noise/tunnels7.parquet（Overture Maps と OpenStreetMap から作成） | ODbL 1.0 | © OpenStreetMap contributors、Overture Maps Foundation |
| 土地利用細分メッシュ（L03-b。受音点を建物用地に置く感度分析のみ） | 国土交通省 国土数値情報 | オープンデータ、CC BY 4.0（国土数値情報ダウンロードサイトの利用規約、2026-12-15確認） | 出典：国土交通省「国土数値情報（土地利用細分メッシュデータ）」を加工 |

- 3府県（大阪府・兵庫県・和歌山県）の詳細版と大阪府の生活道路版はOpenStreetMap（© OpenStreetMap contributors、ODbL 1.0）を使います。建物・道路のデータそのものは配布せず、そこから得た結果はODbLの求める出典表示をつけて公開します。全国版には使いません。
- 論文で使ったデータの取得日：道路交通センサス、国勢調査の小地域、常時監視の結果は2026-11-08。PLATEAUの建物データ（PLATEAUのデータカタログに各都市の分として載っているファイル、2020〜2025年度版）と土地利用細分メッシュ（2021年版）は2026-12-14。OpenStreetMapは関西地方の2026-11-07の抽出（Geofabrik）。
- いずれも出典を表示すれば加工・再配布できます。このリポジトリは入力データを含めず、get_data.sh で公開元から、PLATEAUの建物データは analysis/facade/fetch.py で取得します。
- 英語版は DATA_SOURCES.md です。
