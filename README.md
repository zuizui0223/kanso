# kanso — 乾燥生態学・森林動態

## 研究の軸

**森林の干ばつ応答は、北米・欧州・アジアでいつ現れ、どこまで続くのか。**

284bで蓄積した生態学的解析を分離した研究リポジトリ。観測過程の方法論そのものを主題とせず、森林成長、回復、死亡、更新、植物の応答履歴を中心にする。

- [生態学的結果の統合台帳](ECOLOGICAL_RESULTS.md)
- [研究方針と次の仮説](RESEARCH_DIRECTION.md)
- [移行・再現性の記録](MIGRATION.md)
- [元ファイル対応表](migration/source_manifest.json)（移行実行後）

## 最新の主解析：北半球の広域成長軌跡（2026-12-06）

ユーザーの「もっとマクロ」に対応し、研究の中心を北半球の観測年輪ネットワークへ移した。38か国・1,995年輪系列・455気候セル、9,483件の系列×干ばつ開始を追跡し、翌年以降の乾燥を除外せず、年次成長の偏差を北米・欧州・アジアで比較した。5年後まで完全な経路は8,664件。

3地域とも年次偏差の最低の点推定は開始の翌年。全体の年次偏差は開始年−0.0381、翌年−0.0604、5年後−0.0097 RWIで、最後の95%区間は0を含む。補助的な6年間累積は−0.1860 RWI-years［−0.2391, −0.1268］。5年後に年次が基準以上でも累積が基準未満の状態は等セル重み13.65%。アジアでは静穏年基準に変えると5年後の年次も負であり、回復完了や地域の回復速度順位は確定しない。

- [結果と生態学的解釈](docs/NOAA_NORTHERN_TRAJECTORY_RESULTS_20261206.md)
- [広域比較図 PDF](figures/noaa_northern_trajectory_20261206.pdf)・[SVG](figures/noaa_northern_trajectory_20261206.svg)・[PNG](figures/noaa_northern_trajectory_20261206.png)
- [新アウトカム計算前の固定仕様](docs/NOAA_NORTHERN_TRAJECTORY_PROTOCOL_20261206.md)
- [主資料と補助資料の選択](docs/MACRO_DATASET_DECISION_20261206.md)
- [全推定値 CSV](results/noaa_northern_trajectory_20261206_curves.csv)・[主結果 JSON](results/noaa_northern_trajectory_20261206.json)・[lag5の状態 JSON](results/noaa_northern_states_20261206.json)
- [主解析コード](scripts/analyze_noaa_northern_trajectory.py)・[状態集計コード](scripts/summarize_noaa_northern_states.py)・[独立検算](results/noaa_northern_trajectory_20261206_independent_audit.json)

対象は1940–2000年の資料を使う北半球観測ネットワーク。全球森林や現代の森林面積を代表しない。年輪指数を炭素量・材積に変換せず、過去の非再現判定も変更しない。

## 補助事例：実験の統合成果（2026-12-06）

スイスの混植収量と、別のライグラス実験の乾燥・回復収穫収支を、観測範囲を分けた4パネル図と英語原稿にまとめた。既存の探索的結果の統合であり、新しい実測解析や独立再現ではない。

- [統合図 PDF](figures/drought_performance_synthesis_20261206.pdf)・[SVG](figures/drought_performance_synthesis_20261206.svg)・[PNG](figures/drought_performance_synthesis_20261206.png)
- [統合原稿：Forage production during and after drought](manuscript/DROUGHT_PERFORMANCE_SYNTHESIS_20261206.md)
- [図の詳細キャプション](manuscript/DROUGHT_PERFORMANCE_FIGURE_CAPTION_20261206.md)
- [今回の結論と新規性の判定](docs/DROUGHT_PERFORMANCE_SYNTHESIS_DECISION_20261206.md)
- [図の数値 CSV](results/drought_performance_synthesis_20261206_figure_values.csv)・[原結果への対応 JSON](results/drought_performance_synthesis_source_values_20261206.json)・[描画コード](scripts/render_drought_performance_synthesis.py)

## 区分

- `docs/`, `results/`, `scripts/`, `config/`: 森林個体群動態、乾燥実験、年輪マクロ解析の原記録。
- `manuscript/`, `figures/`: 原記録の数値と対象範囲を保持した統合原稿・図。
- `archive/satellite/`: 衛星NDVIによる乾燥応答検証と、それに付随した観測品質の検証。生態学的解釈と方法論的監査を混同しない。
- `archive/other_ecology/`: 284b由来のカエルの研究記録。乾燥植物研究とは別系列で、既存の独立研究を置き換えない。
- `archive/284b-workflows/`: 元の実行設定。自動実行せずに保存する。

元の284bにある論文・封印済み結果・方法論の台帳は改変しない。旧コミットの結論はそのまま保持し、肯定的な探索結果、非再現、未解決を区別する。原資料のローカルZIPや期限付きActions artifactは、実体を回収できたものと所在のみ記録したものを区別する。
