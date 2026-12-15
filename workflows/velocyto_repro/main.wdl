version 1.1

# プラナリア（GSE103633）の「論文結果の再現」（docs/architecture.md 8節の8、docs/methods.md 3節）
# 著者のノートブック（rajewsky-lab/planarian_lineages の PlanariaVelocytoAnalysis.ipynb、コミット f778d76）の関数と
# パラメータを、現行の velocyto.py（0.17.17、velocyto イメージ）でなぞる。scVelo での試行（velocity_batch）とは別の出力にする。
# velocyto_fit（velocyto.py の解析と図）→ evaluate（CBDir・ICVCoh・Markov 過程の始点と終点のクラスタごとの値、run_info.json）
# 解析コードは velocyto イメージに入っている src/rnavelocity/velocyto_repro.py。evaluate も同じイメージで動かす
# （numpy・scipy と rnavelocity.metrics だけを使う。scvelo イメージは使わない）。
# 入力 JSON は scripts/make_run_inputs.py velocyto_repro が config/datasets.yaml（GSE103633 の repro_velocyto）から作る。
# コンテナの URI とダイジェストは入力で受け取る。ECR の URI はコミットしない。
# 資源と打ち切り時間（2026-11-16 受託者判断）：velocyto_fit は 16 vCPU・64 GiB・3 時間。
#   全 19,141細胞で n_neighbors=5000 の遷移確率と、細胞 × 細胞の密な行列（calculate_embedding_shift）を作るため。
#   打ち切られると run は失敗になる。

workflow velocyto_repro {
  input {
    String geo_id
    File analysis_config
    File matrix
    File annotation
    String container_velocyto
    String container_velocyto_digest
  }

  parameter_meta {
    geo_id: "GEO ID（出力のファイル名の先頭に付ける）"
    analysis_config: "解析条件のファイル（1行の JSON。make_run_inputs.py が datasets.yaml の repro_velocyto から作る）"
    matrix: "velocyto の loom（.loom か .loom.gz）"
    annotation: "細胞型アノテーションの CSV（著者の Planaria_Seurat_annot.csv）"
    container_velocyto: "velocyto イメージの URI（ECR、タグ付き）"
    container_velocyto_digest: "velocyto イメージのダイジェスト（run_info.json に書く。start_run.sh が ECR から引いて入れる）"
  }

  call velocyto_fit {
    input:
      geo_id = geo_id,
      analysis_config = analysis_config,
      matrix = matrix,
      annotation = annotation,
      container_velocyto = container_velocyto
  }

  call evaluate {
    input:
      geo_id = geo_id,
      analysis_config = analysis_config,
      fit_npz = velocyto_fit.npz,
      fit_info = velocyto_fit.info,
      container_velocyto = container_velocyto,
      container_velocyto_digest = container_velocyto_digest
  }

  output {
    Array[File] figures = velocyto_fit.figures
    File fit_npz = velocyto_fit.npz
    File fit_info = velocyto_fit.info
    File metrics = evaluate.metrics
    File run_info = evaluate.run_info
  }
}

# velocyto.py の解析：ノートブックの cell 4〜28 を同じ順で行う（読み込み、アノテーションの対応づけ、遺伝子の選択、PCA、
# knn_imputation、fit_gammas、velocity、estimate_transition_prob、calculate_embedding_shift、格子の矢印、Markov 過程）。
# 図（<GEO_ID>.velocyto.*.png）、評価に使う配列（<GEO_ID>.velocyto.npz）、記録（<GEO_ID>.velocyto_fit.info.json）を出す。
# 並列の数（knn_imputation の n_jobs）は cpu に合わせる（著者は 16）。
task velocyto_fit {
  input {
    String geo_id
    File analysis_config
    File matrix
    File annotation
    String container_velocyto
    Int cpu = 16
    String memory = "64 GiB"
    String timeout = "3h"
  }

  command <<<
    set -euo pipefail
    # 一時ファイルは作業ディレクトリの下に置く（/tmp はマウントで上書きされる。docs/architecture.md 12節の4）
    mkdir -p tmp
    export TMPDIR="$PWD/tmp"
    python -m rnavelocity.velocyto_repro fit \
      --config "~{analysis_config}" \
      --matrix "~{matrix}" \
      --annotation "~{annotation}" \
      --n-jobs ~{cpu} \
      --out-prefix "~{geo_id}"
    # 展開した loom と一時ファイルは出力にしない
    rm -f ./*.loom
    rm -rf tmp
  >>>

  runtime {
    container: container_velocyto
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    Array[File] figures = glob("~{geo_id}.velocyto.*.png")
    File npz = "~{geo_id}.velocyto.npz"
    File info = "~{geo_id}.velocyto_fit.info.json"
  }
}

# 評価とまとめ：expected_transitions の遷移ペアごとの CBDir（著者の tSNE 上。velocyto の対照 delta_embedding_random でも出す）、
# 遷移ペアに出てくるクラスタの ICVCoh（高次元）、Markov 過程の始点・終点のクラスタごとの値を <GEO_ID>.velocyto.metrics.json に、
# 解析条件・各段階の記録・パッケージの版・イメージの URI とダイジェストと revision を <GEO_ID>.velocyto.run_info.json に書く。
task evaluate {
  input {
    String geo_id
    File analysis_config
    File fit_npz
    File fit_info
    String container_velocyto
    String container_velocyto_digest
    Int cpu = 2
    String memory = "8 GiB"
    String timeout = "30m"
  }

  command <<<
    set -euo pipefail
    python -m rnavelocity.velocyto_repro evaluate \
      --config "~{analysis_config}" \
      --fit "~{fit_npz}" \
      --fit-info "~{fit_info}" \
      --container "~{container_velocyto}" \
      --container-digest "~{container_velocyto_digest}" \
      --out-prefix "~{geo_id}"
  >>>

  runtime {
    container: container_velocyto
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File metrics = "~{geo_id}.velocyto.metrics.json"
    File run_info = "~{geo_id}.velocyto.run_info.json"
  }
}
