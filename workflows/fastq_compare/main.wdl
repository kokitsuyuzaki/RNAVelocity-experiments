version 1.1

# B（練習）・本番：fastq_counts の STARsolo の出力を h5ad にし、品質を集計し、公開 h5ad と突き合わせる（docs/architecture.md 2.2節・2.3節）。
# to_anndata → qc → compare_published。scvelo イメージ（解析コードは src/rnavelocity/starsolo.py）。1試料につき1回。
# 版3（2026-11-21）：公開 h5ad（published_h5ad）・GTF（gtf_gz）を省けるようにした（本番のデータには公開 h5ad が無い）。
#   省いたときは、qc は公開の細胞に関わる値を書かず、compare_published は流さない（出力の compare_* は無い）。
#   本番では、to_anndata の h5ad（cell_filter の細胞セット）を workflows/fastq_annotated_input に渡す。
# 版4（2026-11-24）：2つ目の細胞セットの名前を入力（cell_set_label）で変えられるようにした。著者の細胞のラベルがあるデータでは、
#   refiltered_barcodes に著者の細胞のバーコード（16文字、1行に1つ）を渡し、cell_set_label を author_cells にする（docs/architecture.md 8節の13）。
#   省けば版3と同じ（expected_<expected_cells>）。タスクのコマンドは版3と同じ。
# 版5（2026-11-24）：to_anndata のメモリを 16 → 8 GiB、qc を 8 → 4 GiB にした（GSE146736 の run で最大 2.9 GiB・0.7 GiB。
#   Run Analyzer の推奨は 4 GiB。to_anndata は細胞数の多いデータに余裕を残す。docs/architecture.md 12節）。タスクのコマンドは版4と同じ。
# 入力
#   - fastq_counts の出力：Solo.out の tar.gz、cell_filter の判定のバーコード（想定細胞数 expected_cells）、Log.final.out、
#     Gene・Velocyto の Summary.csv（run の出力の S3 の場所を scripts/make_run_inputs.py fastq_compare --fastq-counts-run で渡す）。
#   - 公開 h5ad（inputs/<GEO_ID>/。GSE132188 は scVelo 版 endocrinogenesis_day15.h5ad）。
#   - GTF（参照の元のファイル）と gene_biotypes：公開 h5ad に遺伝子 ID が無いので、GTF の遺伝子の並びで遺伝子名を一意にして ID を付ける。
# 細胞セット（2通り）
#   - expected_<filtered_expected_cells>：STARsolo の filtered（--soloCellFilter CellRanger2.2 3000 0.99 10）の細胞
#   - expected_<expected_cells>：cell_filter の判定（CellRanger2.2 <expected_cells> 0.99 10）の細胞
#     （cell_set_label を渡したときは、その名前で refiltered_barcodes の細胞。例：author_cells = 著者の細胞）
#   どちらも raw の行列から同じ方法で切り出す。細胞名はバーコードの先頭16文字。
# コンテナ（scvelo イメージ）の URI は入力で受け取る。ECR の URI はコミットしない。

workflow fastq_compare {
  input {
    String geo_id
    String sample_id
    File solo_out_tar
    File refiltered_barcodes
    Int filtered_expected_cells = 3000
    Int expected_cells
    String? cell_set_label
    File log_final
    File gene_summary
    File velocyto_summary
    File? published_h5ad
    File? gtf_gz
    Array[String] gene_biotypes = []
    String container_scvelo
    String container_scvelo_digest
  }

  parameter_meta {
    geo_id: "GEO ID（run の名前と、compare の記録に使う）"
    sample_id: "出力のファイル名の先頭に付ける名前（SRA の run。例：SRR9201794）"
    solo_out_tar: "fastq_counts の <sample_id>.Solo.out.tar.gz"
    refiltered_barcodes: "fastq_counts の <sample_id>.Gene.refiltered_<expected_cells>.barcodes.tsv（または著者の細胞のバーコード。cell_set_label を参照）"
    filtered_expected_cells: "fastq_counts の starsolo の --soloCellFilter の想定細胞数（細胞セットの名前に使う）"
    expected_cells: "fastq_counts の cell_filter の想定細胞数（細胞セットの名前に使う。cell_set_label を渡したときは使わない）"
    cell_set_label: "2つ目の細胞セットの名前（英数字と _。例：author_cells）。省けば expected_<expected_cells>。refiltered_barcodes に著者の細胞を渡すときに使う"
    log_final: "fastq_counts の <sample_id>.Log.final.out"
    gene_summary: "fastq_counts の <sample_id>.Gene.Summary.csv"
    velocyto_summary: "fastq_counts の <sample_id>.Velocyto.Summary.csv"
    published_h5ad: "公開 h5ad（spliced・unspliced を layers に持つ。細胞名は16文字のバーコード）。本番のデータでは省く"
    gtf_gz: "参照の GTF（gz）。star_index で絞る前の元のファイル。compare_published だけで使う（公開 h5ad を省くなら省いてよい）"
    gene_biotypes: "GTF を絞る gene_biotype（star_index と同じ）。compare_published だけで使う"
    container_scvelo: "scvelo イメージの URI（ECR、タグ付き）"
    container_scvelo_digest: "scvelo イメージのダイジェスト（記録用。scripts/start_run.sh が入れる）"
  }

  String label_filtered = "expected_~{filtered_expected_cells}"
  String label_refiltered = select_first([cell_set_label, "expected_~{expected_cells}"])

  call to_anndata {
    input:
      sample_id = sample_id,
      solo_out_tar = solo_out_tar,
      refiltered_barcodes = refiltered_barcodes,
      label_filtered = label_filtered,
      label_refiltered = label_refiltered,
      container_scvelo = container_scvelo
  }

  call qc {
    input:
      sample_id = sample_id,
      raw_barcodes = to_anndata.raw_barcodes,
      to_anndata_info = to_anndata.info,
      published_h5ad = published_h5ad,
      log_final = log_final,
      gene_summary = gene_summary,
      velocyto_summary = velocyto_summary,
      container_scvelo = container_scvelo
  }

  if (defined(published_h5ad)) {
    call compare_published {
      input:
        geo_id = geo_id,
        sample_id = sample_id,
        published_h5ad = select_first([published_h5ad]),
        h5ad_filtered = to_anndata.h5ad_filtered,
        h5ad_refiltered = to_anndata.h5ad_refiltered,
        label_filtered = label_filtered,
        label_refiltered = label_refiltered,
        gtf_gz = select_first([gtf_gz]),
        gene_biotypes = gene_biotypes,
        container_scvelo = container_scvelo,
        container_scvelo_digest = container_scvelo_digest
    }
  }

  output {
    File h5ad_filtered = to_anndata.h5ad_filtered
    File h5ad_refiltered = to_anndata.h5ad_refiltered
    File raw_barcodes = to_anndata.raw_barcodes
    File to_anndata_info = to_anndata.info
    File qc_json = qc.qc_json
    File? compare_json = compare_published.compare_json
    File? compare_tsv = compare_published.compare_tsv
    File? compare_genes_only = compare_published.genes_only
    Array[File]? compare_figures = compare_published.figures
    Array[File]? compare_tables = compare_published.tables
  }
}

# Solo.out の tar.gz から Gene の raw と Velocyto の raw（と filtered のバーコード）だけを取り出し、
# 細胞セットごとに h5ad を作る（X = Gene、layers = spliced・unspliced・ambiguous）。
# 出力：<sample_id>.starsolo.<細胞セット>.h5ad（2つ）、<sample_id>.raw_barcodes.tsv.gz（raw で数のあるバーコードの合計）、
#       <sample_id>.to_anndata.json（行列ごとの要素の数・合計、細胞セットごとの細胞数など）
# 資源：2 vCPU・16 GiB・1 時間（版2。版1は 4 vCPU・32 GiB。練習 B の run で CPU 最大 1.0・メモリ最大 4.1 GiB だったので下げた。
#   docs/architecture.md 12節の11）
task to_anndata {
  input {
    String sample_id
    File solo_out_tar
    File refiltered_barcodes
    String label_filtered
    String label_refiltered
    String container_scvelo
    Int cpu = 2
    String memory = "8 GiB"
    String timeout = "1h"
  }

  command <<<
    set -euo pipefail
    python -c 'import os; print("revision:", os.environ.get("RNAVELOCITY_REVISION"))'
    ls -l "~{solo_out_tar}" "~{refiltered_barcodes}"
    tar -xzf "~{solo_out_tar}" Solo.out/Gene/raw Solo.out/Gene/filtered/barcodes.tsv \
      Solo.out/Velocyto/raw Solo.out/Velocyto/filtered/barcodes.tsv
    find Solo.out -type f | LC_ALL=C sort | xargs ls -l
    python -m rnavelocity.starsolo to_anndata \
      --solo-out Solo.out \
      --cells "~{label_filtered}=Solo.out/Gene/filtered/barcodes.tsv" \
      --cells "~{label_refiltered}=~{refiltered_barcodes}" \
      --velocyto-filtered-barcodes Solo.out/Velocyto/filtered/barcodes.tsv \
      --sample-id "~{sample_id}" \
      --out-prefix "~{sample_id}"
    ls -l
    # 後片付け（結果に関係しない）：取り出した Solo.out を消す。失敗しても止めない
    rm -rf Solo.out || echo "警告: Solo.out を消せませんでした" >&2
  >>>

  runtime {
    container: container_scvelo
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File h5ad_filtered = "~{sample_id}.starsolo.~{label_filtered}.h5ad"
    File h5ad_refiltered = "~{sample_id}.starsolo.~{label_refiltered}.h5ad"
    File raw_barcodes = "~{sample_id}.raw_barcodes.tsv.gz"
    File info = "~{sample_id}.to_anndata.json"
  }
}

# 集計の品質：公開 h5ad の細胞が各細胞セットの判定に入った数、raw で UMI が1以上の数、spliced・unspliced・ambiguous の合計と割合、
# STAR の Log.final.out・Summary.csv の値。出力：<sample_id>.qc.json。公開 h5ad が無ければ、公開の細胞に関わる値は書かない
task qc {
  input {
    String sample_id
    File raw_barcodes
    File to_anndata_info
    File? published_h5ad
    File log_final
    File gene_summary
    File velocyto_summary
    String container_scvelo
    Int cpu = 2
    String memory = "4 GiB"
    String timeout = "30m"
  }

  command <<<
    set -euo pipefail
    python -m rnavelocity.starsolo qc \
      --raw-barcodes "~{raw_barcodes}" \
      --to-anndata-info "~{to_anndata_info}" \
      ~{"--published " + published_h5ad} \
      --log-final "~{log_final}" \
      --summary "Gene=~{gene_summary}" \
      --summary "Velocyto=~{velocyto_summary}" \
      --out-prefix "~{sample_id}"
    ls -l
  >>>

  runtime {
    container: container_scvelo
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File qc_json = "~{sample_id}.qc.json"
  }
}

# 公開 h5ad との突き合わせ（共通の細胞・共通の遺伝子。docs/architecture.md 2.3節）。
# 出力：<sample_id>.compare.json（指標）、<sample_id>.compare.tsv（比較の表。1行 = 1つの値）、
#       <sample_id>.compare.genes_only.tsv（片方にだけある遺伝子）、細胞セットごとの散布図・unspliced の割合の図（PNG）、
#       細胞セットごとの細胞ごと・遺伝子ごとの合計の表（tsv.gz）
task compare_published {
  input {
    String geo_id
    String sample_id
    File published_h5ad
    File h5ad_filtered
    File h5ad_refiltered
    String label_filtered
    String label_refiltered
    File gtf_gz
    Array[String] gene_biotypes
    String container_scvelo
    String container_scvelo_digest
    Int cpu = 2
    String memory = "16 GiB"
    String timeout = "30m"
  }

  command <<<
    set -euo pipefail
    python -m rnavelocity.starsolo compare \
      --geo-id "~{geo_id}" \
      --sample-id "~{sample_id}" \
      --published "~{published_h5ad}" \
      --starsolo "~{label_filtered}=~{h5ad_filtered}" \
      --starsolo "~{label_refiltered}=~{h5ad_refiltered}" \
      --gtf "~{gtf_gz}" \
      --gene-biotypes "~{sep(",", gene_biotypes)}" \
      --container "~{container_scvelo}" \
      --container-digest "~{container_scvelo_digest}" \
      --out-prefix "~{sample_id}"
    ls -l
  >>>

  runtime {
    container: container_scvelo
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File compare_json = "~{sample_id}.compare.json"
    File compare_tsv = "~{sample_id}.compare.tsv"
    File genes_only = "~{sample_id}.compare.genes_only.tsv"
    Array[File] figures = [
      "~{sample_id}.compare.~{label_filtered}.scatter.png",
      "~{sample_id}.compare.~{label_filtered}.unspliced_fraction.png",
      "~{sample_id}.compare.~{label_refiltered}.scatter.png",
      "~{sample_id}.compare.~{label_refiltered}.unspliced_fraction.png"
    ]
    Array[File] tables = [
      "~{sample_id}.compare.~{label_filtered}.cells.tsv.gz",
      "~{sample_id}.compare.~{label_filtered}.genes.tsv.gz",
      "~{sample_id}.compare.~{label_refiltered}.cells.tsv.gz",
      "~{sample_id}.compare.~{label_refiltered}.genes.tsv.gz"
    ]
  }
}
