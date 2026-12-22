version 1.1

# A（下流の再現）の一括実行：datasets の各データに velocity_downstream を scatter で展開して1 run にまとめる
# （docs/architecture.md 4節、8節の3）。
# 入力 JSON は scripts/make_run_inputs.py が config/datasets.yaml から作る。
# コンテナの URI は入力（container_scvelo）で受け取る。ECR の URI はコミットしない。

import "../common/structs.wdl"
import "../velocity_downstream/main.wdl" as downstream

workflow velocity_batch {
  input {
    Array[DatasetSpec] datasets
    String container_scvelo
    # run_info.json に書くイメージのダイジェスト（scripts/start_run.sh が ECR から引いて入れる）
    String container_scvelo_digest
  }

  scatter (d in datasets) {
    call downstream.velocity_downstream as run_one {
      input:
        spec = d,
        container_scvelo = container_scvelo,
        container_scvelo_digest = container_scvelo_digest
    }
  }

  output {
    Array[File] summaries = run_one.summary
    Array[File] celltype_counts = flatten(run_one.celltype_counts)
    Array[File] container_checks = run_one.container_check
    Array[File] velocity_h5ad = flatten(run_one.velocity_h5ad)
    Array[File] figures = flatten(run_one.figures)
    Array[File] metrics = run_one.metrics
    Array[File] run_info = run_one.run_info
  }
}
