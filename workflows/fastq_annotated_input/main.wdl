version 1.1

# 本番：STARsolo の h5ad（fastq_compare の to_anndata の出力）と細胞型アノテーションの CSV（細胞 ID・ラベル・埋め込み）から、
# velocity_batch の入力の h5ad を作る（docs/architecture.md 2.3節。本番 GSE146736）。公開 h5ad の無い本番のデータ用。
# - 細胞型アノテーションの CSV は、論文の Seurat の rds などから取り出したもの（GSE146736 は workflows/seurat_labels の出力）。
# - 細胞 ID は、正規表現（名前付きグループ barcode）で16文字のバーコードにして、STARsolo の細胞名（バーコードの先頭16文字）と対応づける。
#   1試料に絞るのは sample_filter（["列=値"]。細胞型アノテーションの CSV の列）。STARsolo の細胞セットに無い細胞は除いて数を記録し、
#   その割合が max_missing_fraction を超えたら止める。
# - X は既定で STARsolo の spliced（練習 B と同じ。docs/reports/GSE132188/practiceB/summary.md）。layers は spliced・unspliced・
#   ambiguous・gene（Gene）。遺伝子は STARsolo の全遺伝子（var_names は遺伝子 ID）。
# 作った h5ad は S3 の inputs/<name>/ に写し、config/datasets.yaml の main_input に記録してから
# velocity_batch で流す（scripts/make_run_inputs.py velocity_batch --main）。
# scvelo イメージ（解析コードは src/rnavelocity/starsolo.py の annotated_input）。コンテナの URI は入力で受け取る。
# HealthOmics は空文字列のパラメータを受け付けないので、無いことのある値（sample_filter・color_column）は配列で受け取る。
# 版2（2026-11-24）：annotated_input のメモリを 16 → 8 GiB にした（GSE146736 の run で最大 0.9 GiB。Run Analyzer の推奨は 4 GiB。
#   細胞数の多いデータに余裕を残す。docs/architecture.md 12節）。タスクのコマンドは版1と同じ。
# 版3（2026-11-25）：試料を分けて STARsolo を流したデータ（GSE288441 の pool ごとの3試料）のために、STARsolo の h5ad を
#   配列（starsolo_h5ads）にし、試料の名前（starsolo_samples）と、試料・バーコード → 細胞 ID の表（cell_id_map。列 sample_id・cell_barcode・
#   cell_id_map_column）を受け取る。表があれば、試料ごとに細胞名を細胞 ID（GSE288441 は Well_ID）にしてから縦にまとめ、細胞型アノテーションの CSV の
#   細胞 ID とそのまま対応づける（cell_id_regex は使わない）。h5ad を1つ・表なしで渡せば版2と同じ。

workflow fastq_annotated_input {
  input {
    String geo_id
    String sample_id
    String name
    Array[File] starsolo_h5ads
    Array[String] starsolo_samples = []
    Array[File] cell_id_map = []
    String cell_id_map_column = "cell_id"
    File annotation_csv
    String cell_id_column
    String cell_id_regex = "^(?P<barcode>[ACGTN]{16})"
    Array[String] sample_filter = []
    String label_column
    Array[String] embedding_columns
    String embedding_key = "X_umap"
    Array[String] color_column = []
    Float max_missing_fraction = 0.05
    String x_source = "spliced"
    String container_scvelo
    String container_scvelo_digest
  }

  parameter_meta {
    geo_id: "GEO ID（記録用）"
    sample_id: "試料（記録用。例：GSM4405006）"
    name: "入力の名前（出力のファイル名と、velocity_batch の DatasetSpec の geo_id に使う。例：GSE146736_Female3）"
    starsolo_h5ads: "fastq_compare の <sample_id>.starsolo.<細胞セット>.h5ad（試料ごと。1試料なら1つ）"
    starsolo_samples: "starsolo_h5ads の試料の名前（同じ順。cell_id_map を使うときに必要。cell_id_map の sample_id と同じ名前）"
    cell_id_map: "試料・バーコード → 細胞 ID の表（タブ区切り。列 sample_id・cell_barcode・cell_id_map_column）。使わないなら []、使うなら1つ"
    cell_id_map_column: "cell_id_map の細胞 ID の列（例：well_id）"
    annotation_csv: "細胞型アノテーションの CSV（1行 = 1細胞。細胞 ID・ラベル・埋め込みの列）"
    cell_id_column: "細胞型アノテーションの CSV の細胞 ID の列"
    cell_id_regex: "細胞 ID から16文字のバーコードを取り出す正規表現（Python の re。名前付きグループ barcode）"
    sample_filter: "1試料に絞る条件（[\"列=値\", ...]。全て一致する行だけ使う。絞らないなら []）"
    label_column: "細胞型ラベルの列（細胞型アノテーションの CSV）"
    embedding_columns: "埋め込みの2列（細胞型アノテーションの CSV。例：[\"UMAP_1\", \"UMAP_2\"]）"
    embedding_key: "埋め込みを入れる obsm のキー（例：X_umap）"
    color_column: "クラスタの色の列（細胞型アノテーションの CSV。無ければ []、あれば [\"列名\"]）"
    max_missing_fraction: "細胞型アノテーションの CSV の細胞のうち STARsolo の細胞セットに無いものの割合の上限（超えたら止める）"
    x_source: "X にする行列：spliced（既定。練習 B と同じ）か gene（STARsolo の Gene）"
    container_scvelo: "scvelo イメージの URI（ECR、タグ付き）"
    container_scvelo_digest: "scvelo イメージのダイジェスト（記録用。scripts/start_run.sh が入れる）"
  }

  call annotated_input {
    input:
      geo_id = geo_id,
      sample_id = sample_id,
      name = name,
      starsolo_h5ads = starsolo_h5ads,
      starsolo_samples = starsolo_samples,
      cell_id_map = cell_id_map,
      cell_id_map_column = cell_id_map_column,
      annotation_csv = annotation_csv,
      cell_id_column = cell_id_column,
      cell_id_regex = cell_id_regex,
      sample_filter = sample_filter,
      label_column = label_column,
      embedding_columns = embedding_columns,
      embedding_key = embedding_key,
      color_column = color_column,
      max_missing_fraction = max_missing_fraction,
      x_source = x_source,
      container_scvelo = container_scvelo,
      container_scvelo_digest = container_scvelo_digest
  }

  output {
    File h5ad = annotated_input.h5ad
    File info = annotated_input.info
    File fraction_by_label_tsv = annotated_input.fraction_by_label_tsv
  }
}

# 出力：<name>.h5ad（velocity の入力）、<name>.annotated_input.json（細胞・遺伝子の数、除いた細胞の数、sha256、大きさ、
#       ラベルごとの細胞数など）、<name>.unspliced_fraction_by_<label_column>.tsv
task annotated_input {
  input {
    String geo_id
    String sample_id
    String name
    Array[File] starsolo_h5ads
    Array[String] starsolo_samples = []
    Array[File] cell_id_map = []
    String cell_id_map_column = "cell_id"
    File annotation_csv
    String cell_id_column
    String cell_id_regex
    Array[String] sample_filter
    String label_column
    Array[String] embedding_columns
    String embedding_key
    Array[String] color_column
    Float max_missing_fraction
    String x_source
    String container_scvelo
    String container_scvelo_digest
    Int cpu = 2
    String memory = "8 GiB"
    String timeout = "30m"
  }

  command <<<
    set -euo pipefail
    python -c 'import os; print("revision:", os.environ.get("RNAVELOCITY_REVISION"))'
    ls -l "~{annotation_csv}"
    # 配列の値（sample_filter・color_column）は1行に1つのファイルにしてから、引数の配列に組み立てる（空白を含む値も崩さない）
    args=()
    # STARsolo の h5ad：試料の名前があれば <試料>=<h5ad>。cell_id_map は 0 か 1 個
    h5ads=()
    while IFS= read -r x; do h5ads+=("$x"); done < "~{write_lines(starsolo_h5ads)}"
    names=()
    while IFS= read -r x; do [ -n "$x" ] && names+=("$x"); done < "~{write_lines(starsolo_samples)}"
    maps=()
    while IFS= read -r x; do [ -n "$x" ] && maps+=("$x"); done < "~{write_lines(cell_id_map)}"
    if [ "${#maps[@]}" -gt 1 ]; then echo "cell_id_map は 0 か 1 個にしてください" >&2; exit 1; fi
    if [ "${#names[@]}" -gt 0 ] && [ "${#names[@]}" -ne "${#h5ads[@]}" ]; then
      echo "starsolo_samples（${#names[@]}）と starsolo_h5ads（${#h5ads[@]}）の数が違います" >&2; exit 1
    fi
    for i in "${!h5ads[@]}"; do
      if [ "${#names[@]}" -gt 0 ]; then args+=(--starsolo "${names[$i]}=${h5ads[$i]}"); else args+=(--starsolo "${h5ads[$i]}"); fi
    done
    ls -l "${h5ads[@]}" "${maps[@]}"
    if [ "${#maps[@]}" -eq 1 ]; then
      args+=(--cell-id-map "${maps[0]}" --cell-id-map-column "~{cell_id_map_column}")
    fi
    while IFS= read -r x; do
      [ -n "$x" ] && args+=(--sample-filter "$x")
    done < "~{write_lines(sample_filter)}"
    while IFS= read -r x; do
      [ -n "$x" ] && args+=(--color-column "$x")
    done < "~{write_lines(color_column)}"
    python -m rnavelocity.starsolo annotated_input \
      --geo-id "~{geo_id}" \
      --sample-id "~{sample_id}" \
      --name "~{name}" \
      --annotation "~{annotation_csv}" \
      --cell-id-column "~{cell_id_column}" \
      --cell-id-regex '~{cell_id_regex}' \
      --label-column "~{label_column}" \
      --embedding-columns "~{sep(",", embedding_columns)}" \
      --embedding-key "~{embedding_key}" \
      --max-missing-fraction ~{max_missing_fraction} \
      --x-source "~{x_source}" \
      --container "~{container_scvelo}" \
      --container-digest "~{container_scvelo_digest}" \
      --out-prefix "~{name}" \
      "${args[@]}"
    ls -l
  >>>

  runtime {
    container: container_scvelo
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File h5ad = "~{name}.h5ad"
    File info = "~{name}.annotated_input.json"
    File fraction_by_label_tsv = "~{name}.unspliced_fraction_by_~{label_column}.tsv"
  }
}
