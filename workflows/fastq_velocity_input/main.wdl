version 1.1

# B（練習）：STARsolo の h5ad（fastq_compare の to_anndata の出力）から、公開 h5ad と同じ細胞・同じ遺伝子を取り出し、
# 公開 h5ad の clusters・X_umap・色を付けた velocity の入力を作る。X は既定で STARsolo の spliced（公開 h5ad の X が spliced と同じため。
# 版1は X = Gene だった。前処理〔遺伝子の選択・正規化〕は X を使うので、A と条件をそろえるために版2で変えた）。Gene は layers の gene に残す
# （練習 B の velocity。docs/architecture.md 2.3節）。
# 作った h5ad は S3 の inputs/<name>/ に写し、config/datasets.yaml の practice_b_input に記録してから
# velocity_batch で流す（scripts/make_run_inputs.py velocity_batch --practice-b）。
# あわせて、clusters ごとの unspliced の割合（公開と STARsolo）の表と図を書く（練習 B の突き合わせの散布図で下に外れる細胞の確認）。
# scvelo イメージ（解析コードは src/rnavelocity/starsolo.py の velocity_input）。コンテナの URI は入力で受け取る。

workflow fastq_velocity_input {
  input {
    String geo_id
    String sample_id
    String name
    File starsolo_h5ad
    File published_h5ad
    File gtf_gz
    Array[String] gene_biotypes
    String label_column
    Array[String] obsm_keys
    String x_source = "spliced"
    String container_scvelo
    String container_scvelo_digest
  }

  parameter_meta {
    geo_id: "GEO ID（記録用）"
    sample_id: "SRA の run（記録用。例：SRR9201794）"
    name: "入力の名前（出力のファイル名と、velocity_batch の DatasetSpec の geo_id に使う。例：GSE132188_B）"
    starsolo_h5ad: "fastq_compare の <sample_id>.starsolo.expected_<expected_cells>.h5ad"
    published_h5ad: "公開 h5ad（clusters・X_umap を持つ。細胞名は16文字のバーコード）"
    gtf_gz: "参照の GTF（gz）。公開 h5ad の遺伝子名に遺伝子 ID を付けるのに使う（compare と同じ方法）"
    gene_biotypes: "GTF を絞る gene_biotype（star_index と同じ）"
    label_column: "細胞型ラベルの列（公開 h5ad の obs。例：clusters）"
    obsm_keys: "公開 h5ad から写す obsm のキー（例：[\"X_umap\"]）"
    x_source: "X にする行列：spliced（既定。公開 h5ad の X が spliced と同じため）か gene（STARsolo の Gene）"
    container_scvelo: "scvelo イメージの URI（ECR、タグ付き）"
    container_scvelo_digest: "scvelo イメージのダイジェスト（記録用。scripts/start_run.sh が入れる）"
  }

  call velocity_input {
    input:
      geo_id = geo_id,
      sample_id = sample_id,
      name = name,
      starsolo_h5ad = starsolo_h5ad,
      published_h5ad = published_h5ad,
      gtf_gz = gtf_gz,
      gene_biotypes = gene_biotypes,
      label_column = label_column,
      obsm_keys = obsm_keys,
      x_source = x_source,
      container_scvelo = container_scvelo,
      container_scvelo_digest = container_scvelo_digest
  }

  output {
    File h5ad = velocity_input.h5ad
    File info = velocity_input.info
    File fraction_by_label_tsv = velocity_input.fraction_by_label_tsv
    File fraction_by_label_png = velocity_input.fraction_by_label_png
  }
}

# 出力：<name>.h5ad（velocity の入力）、<name>.velocity_input.json（細胞・遺伝子の数、sha256、大きさ、ラベルごとの割合など）、
#       <name>.unspliced_fraction_by_<label_column>.tsv・.png
task velocity_input {
  input {
    String geo_id
    String sample_id
    String name
    File starsolo_h5ad
    File published_h5ad
    File gtf_gz
    Array[String] gene_biotypes
    String label_column
    Array[String] obsm_keys
    String x_source
    String container_scvelo
    String container_scvelo_digest
    Int cpu = 2
    String memory = "16 GiB"
    String timeout = "30m"
  }

  command <<<
    set -euo pipefail
    python -c 'import os; print("revision:", os.environ.get("RNAVELOCITY_REVISION"))'
    ls -l "~{starsolo_h5ad}" "~{published_h5ad}" "~{gtf_gz}"
    python -m rnavelocity.starsolo velocity_input \
      --geo-id "~{geo_id}" \
      --sample-id "~{sample_id}" \
      --name "~{name}" \
      --published "~{published_h5ad}" \
      --starsolo "~{starsolo_h5ad}" \
      --gtf "~{gtf_gz}" \
      --gene-biotypes "~{sep(",", gene_biotypes)}" \
      --label-column "~{label_column}" \
      --obsm "~{sep(",", obsm_keys)}" \
      --x-source "~{x_source}" \
      --container "~{container_scvelo}" \
      --container-digest "~{container_scvelo_digest}" \
      --out-prefix "~{name}"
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
    File info = "~{name}.velocity_input.json"
    File fraction_by_label_tsv = "~{name}.unspliced_fraction_by_~{label_column}.tsv"
    File fraction_by_label_png = "~{name}.unspliced_fraction_by_~{label_column}.png"
  }
}
