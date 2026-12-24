# 日本全国の夜間道路交通騒音（Lnight）推計モデル

公開データだけから、日本の全住民の夜間（22〜6時）道路交通騒音暴露を推計し、自動車騒音の常時監視の実測値で検証し、194都市の3D都市モデル（PLATEAU）による住宅外壁面モデルと比べるコードです。論文「Can national road traffic noise models identify priority areas for detailed exposure assessment? Evidence from 194 Japanese cities」（投稿中）の再現用です。英語版は README.md です。

<p align="center"><img src="docs/images/map_municipal_p60.png" width="720" alt="市区町村別の夜間道路交通騒音（Lnight）60 dB以上の人口割合の地図"></p>

*市区町村別の、センサス道路によるLnightが60 dB以上の住民の割合（全国モデル、論文の図2。bとcは東京圏と大阪圏の拡大）。拡大や指標の切り替えができるウェブ地図：https://m138.github.io/japan-night-road-noise/左上の枠は沖縄本島。*

> 作成：松下大輔（Daisuke Matsushita, ORCID 0000-0002-6765-9366）。論文は投稿中です。推計結果はZenodo（https://doi.org/10.5281/zenodo.25233012、CC BY 4.0）で公開し、このコードもZenodo（https://doi.org/10.5281/zenodo.25233151）に保存しています。論文の書誌情報は掲載後に追記します。

## できること
- 道路交通センサス（令和3年度）の約9.6万区間を音源として、ASJ RTN-Model 2018の式で夜間の音響パワーレベルを計算します。論文の主な設定では、夜間の交通量の割合は47都道府県の時間帯別交通量から地域ブロックごとに求め、速度は区間ごとの昼間非混雑時の実測旅行速度を使います。
- 令和2年国勢調査の小地域に、約10人に1点の受音点（高さ4 m、乱数シード20261106）を置いて、Lnightを計算します。車道上に落ちた受音点は除き、その小地域の人口は残りの受音点に割り振ります。全国モデルは建物の遮蔽を入れません。
- 常時監視の夜間LAeq（2019〜2023年度、12,648件）と照合し、平均誤差を補正します（一般道は地域ブロック別、自動車専用道路は道路種別）。都道府県単位の交差検証でRMSEは一般道4.50 dB、自動車専用道路5.79 dBです。
- 小地域・市区町村・都道府県ごとに、45〜65 dB以上の人口割合と人口加重平均Lnightを集計します。60 dB以上の住民は5.0%と推計され、計算範囲と伝搬条件による幅は3.8〜6.1%です。
- 住宅外壁面モデル：PLATEAUの建物データがある194都市（5,090万人）で、人口を住宅に配分し、すべての外壁面の受音点（9つの高さ）で建物の回折を入れてLnightを計算します。全国モデルとの差を段階ごと（点音源、建物の重心、最も騒がしい外壁面、建物の遮蔽）に分け、閾値、評価の高さ、都市の規模と形態、320市区町村の順位で比べます。
- 外壁面の間の住民の割り当て：外壁面の騒音を受音点ごとに残し、共同住宅の住民を、最も騒がしい外壁面に置く代わりに、建物の受音点のうち騒がしい側の半分に等分する場合と、壁の長さに比例してすべての受音点に分ける場合を計算します。194都市の60 dB以上の割合は、最も騒がしい外壁面では6.4%、騒がしい側の半分では3.7%、壁の長さに比例させると2.5%になります。市区町村の順位はほとんど変わりません。
- 比較の確認：最大の都市を除いた結果、同じ小地域の中での一致、簡単な指標（人口密度、道路密度、走行台キロ）による候補の選び方。
- 詳細評価の対象地域の選定：市区町村または小地域を全国モデルや簡単な指標の順に選び、外壁面モデルで60 dB以上の住民のうち、選んだ地域に住む人の割合を求めます。全国モデルで住民の30%を含む小地域を選ぶと、この割合は住民の3つの割り当てで71〜76%です（市区町村では48〜57%）。194都市に共通の順位と、各都市の中での順位も比べます。
- 感度分析：計算範囲、乱数シード、ASJ RTN-Model 2023の係数、空気吸収と地表面効果、建物用地への受音点配置、補正方法、夜間の割合と速度の設定。外壁面モデルでは建物を箱とした回折と回折補正の上限。

論文の解析は `analysis/` にあります（analysis/README.md、英語）。`src/` のスクリプトと `run_all.sh`・`run_sensitivity.sh`・`run_detailed.sh` はモデルの最初の版（夜間の割合は大阪府、速度は指定最高速度）です。`src/noise_lib.py` は `PROFILE=block SPEED=travel` を指定しない限り、最初の版と同じ計算をします。

## 最初の版の使い方
まず大阪府だけで試せます（約3分）。結果は examples/osaka/ と比べてください。
```
conda env create -f environment.yml && conda activate jnrn   # または pip install -r requirements.txt（Python 3.13）
bash get_data.sh data 27          # 大阪府の入力データ（約140 MB）
bash run_all.sh data out 27       # 照合 → 交差検証 → 暴露計算 → 図表・地域別集計
```
全国で実行する場合：
```
bash get_data.sh data                    # 全国の入力データ（約1 GB）
bash run_all.sh data out                 # 主解析
bash run_sensitivity.sh data out         # 感度分析
bash run_detailed.sh data out kansai.osm.pbf   # 3府県の詳細版
```
- 出力：`data/nat/sa_XX.parquet`（小地域）、`out/municipalities.csv`・`out/prefectures.csv`（45〜65 dB以上の割合と平均Lnight）、`out/municipalities.gpkg`（同じ値の市区町村ポリゴン、GIS用）、精度と都道府県別の暴露の表、図。
- 推計値だけが必要な場合は、モデルを動かさずにZenodo（https://doi.org/10.5281/zenodo.25233012）からダウンロードしてください。
- run_detailed.sh には3府県を含むOpenStreetMapの抽出ファイルが必要です。大阪府の生活道路版には、get_data.sh で取得しない2つのファイル（kasyo27.csv：道路交通センサスの大阪府の箇所別基本表、osaka_souon_2019_2023.csv：常時監視の大阪府の記録）も必要で、ない場合はその部分を飛ばします。

## ファイル
| ファイル | 内容 |
|---|---|
| src/noise_lib.py | 夜間の時間配分（`PROFILE=osaka\|national\|block`）、速度（`SPEED=limit\|travel`）、音源（ASJ RTN-Model 2018。`ASJ_RTN=2023` で2023年版の係数）、線音源の積分 |
| analysis/national/ | 論文の実測照合、交差検証、全国の暴露計算、感度分析 |
| analysis/facade/ | PLATEAUの取得、人口の配分、点音源、建物の回折を入れた外壁面の計算、都市・市区町村の集計 |
| analysis/comparison/ | 段階的な比較、暴露人口曲線と交差閾値、順位、候補の捕捉率、都市の形態、外壁面モデルの感度分析（建物の奥行き、回折の上限、側方回折、反射）、最大の都市を除いた結果、小地域の中での一致、簡単な指標による候補の選び方 |
| analysis/allocation/ | 受音点ごとの外壁面の騒音と、建物の外壁面の間の住民の割り当て |
| analysis/screening/ | 詳細評価の対象とする市区町村または小地域の選定：外壁面モデルで60 dB以上の住民のうち、選んだ地域に住む人の割合 |
| analysis/figures/ | 論文の図と、3府県の比較の補足図（ファイル名の図番号は以前の原稿のもの。analysis/README.md を参照） |
| src/validate_national.py, src/cv.py, src/cv2.py, src/noise_national.py | 最初の版：照合、交差検証、全国の受音点計算 |
| src/make_figs_en.py, src/make_figs.py, src/export_areas.py | 最初の版：図表、市区町村・都道府県の集計（CSV、GeoPackage） |
| src/sensitivity/, src/detailed/ | 最初の版：感度分析と、OpenStreetMapの建物を使う3府県の詳細版 |
| docs/ | 市区町村別のウェブ地図（GitHub Pages） |

## モデルの主な仮定と限界
- 全国モデル：半自由空間の有限長線音源で、建物・地表面・防音壁による減衰は入れていません。平均誤差は実測との照合で補正しています。音源は密粒舗装の式（2車種分類）で、自動車専用道路は定常、一般道は非定常の式を使います。
- 外壁面モデル：10 mごとの点音源で、回折は最も効く1棟だけ（上限20 dB）、反射と地表面効果は入れていません。実測ではなくモデルなので、比較が示すのは評価の仕方で推計がどう変わるかで、どちらが正しいかではありません。
- センサスの対象道路だけを含み、生活道路の多くは含みません。
- 検証は沿道の測定点だけで、道路から奥の住宅での建物の遮蔽の効果は確かめていません。
- 全国モデルの推計値は地域の比較と、詳細な評価をする地域の選定に向き、個々の住宅の騒音レベルの予測には向きません。一つの閾値で暴露人口割合が近いことは、住宅でのモデルの妥当性を示しません。

## ASJ RTN-Model 2018について
音源の係数は次の論文の表2.3によります。このコードは日本音響学会の公式実装ではありません。
Sakamoto S. Road traffic noise prediction model "ASJ RTN-Model 2018": Report of the Research Committee on Road Traffic Noise. Acoust Sci Tech. 2020;41(3):529–589. doi:10.1250/ast.41.529

## 入力データの出典と利用条件
DATA_SOURCES_ja.md を見てください。入力データ自体はこのリポジトリに含めず、get_data.sh で公開元から取得します。

## ライセンス
- コード：MIT License（LICENSE）
- 推計結果のデータ（Zenodo、https://doi.org/10.5281/zenodo.25233012）：CC BY 4.0。OpenStreetMapから派生した結果はODbLの求める出典表示をつけて公開します。

## 引用
- 論文：Matsushita, D. Can national road traffic noise models identify priority areas for detailed exposure assessment? Evidence from 194 Japanese cities. 投稿中。
- 推計結果：Matsushita, D. (2026). Nighttime road traffic noise exposure in Japan: nationwide estimates and comparison with residential facade estimates across 194 cities (data) (Version 1.2.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25233012
- コード：Matsushita, D. (2026). japan-night-road-noise: nationwide nighttime road traffic noise (Lnight) model for Japan (Version 1.2.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25233151
