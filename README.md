# kanso — 乾燥生態学・森林動態

## 研究の軸

**乾燥への抵抗性とその後の回復は、どのような条件で非同調になるのか。**

284bで蓄積した生態学的解析を分離した研究リポジトリ。観測過程の方法論そのものを主題とせず、森林成長、回復、死亡、更新、植物の応答履歴を中心にする。

- [生態学的結果の統合台帳](ECOLOGICAL_RESULTS.md)
- [研究方針と次の仮説](RESEARCH_DIRECTION.md)
- [移行・再現性の記録](MIGRATION.md)
- [元ファイル対応表](migration/source_manifest.json)（移行実行後）

## 最新の統合成果（2026-12-06）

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
