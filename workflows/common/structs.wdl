version 1.1

# 共通の struct（docs/architecture.md 4節）
# HealthOmics で省略可能な値（?）の扱いが未確認のため、メンバーはすべて省略不可にする。
# HealthOmics の start-run は空文字列のパラメータを受け付けない（2026-11-10 に確認。ValidationException）。
# そのため、無いことがある値は「0個か1個の配列」にし、無いときは空の配列（[]）で渡す。

# A（下流の再現）の1データ分の入力。scripts/make_run_inputs.py が config/datasets.yaml の downstream_input から作る
struct DatasetSpec {
  String geo_id
  # 解析条件のファイル（1行の JSON。scripts/make_run_inputs.py が datasets.yaml の analysis・expected_transitions から作り、
  # scripts/start_run.sh が S3 の run-inputs/ に置く。docs/methods.md 2節）。
  # 版3では文字列で渡していたが、HealthOmics のパラメータの値の上限（1024 文字）を超えたため、版4でファイルにした
  File analysis_config
  # spliced/unspliced の入ったファイル（h5ad / loom / loom.gz）
  File matrix
  # matrix の形式：h5ad / loom
  String matrix_format
  # 細胞型アノテーションの CSV（0個か1個）
  Array[File] annotation
  # 細胞型アノテーションの CSV の細胞IDの列（0個か1個。アノテーションが無ければ []）
  Array[String] annotation_cell_id
  # matrix の細胞IDから切り出す範囲 [開始, 終了]（Python の x[開始:終了]。不要なら []）
  Array[Int] cell_id_slice
  # 細胞型ラベルの列（matrix の obs か細胞型アノテーションの CSV の列。0個か1個。無ければ []）
  Array[String] label_column
}
