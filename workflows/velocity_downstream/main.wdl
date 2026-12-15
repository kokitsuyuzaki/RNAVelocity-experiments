version 1.1

# A（下流の再現）：1データ分の処理（docs/architecture.md 2.1節、docs/methods.md 2節）
# データ確認（inspect_input）→ 整形（prepare）→ 前処理（preprocess）→ velocity 推定（定常状態 stochastic・動的 dynamical）
# → 可視化・評価（summarize。モデルごと）→ まとめ（finalize：metrics.json、run_info.json）
# 解析コードは scvelo イメージに入っている src/rnavelocity（python -m rnavelocity.pipeline）。command に長い Python を書かない。
# コンテナの URI とダイジェストは入力で受け取る。ECR の URI はコミットしない
#   （URI は scripts/make_run_inputs.py が、ダイジェストは scripts/start_run.sh が ECR から引いて入れる）。
# 資源（cpu・memory）はタスクごとの入力の既定値。版5で、練習 A の run の実測（manifest）と Run Analyzer の推奨をもとに見直した
#   （docs/architecture.md 12節の5）。最大の使用量の2倍程度を目安にし、HealthOmics のインスタンスの大きさに合わせた。
#   実測の最大：データ確認 5.2 GiB（プラナリアの loom 全体。練習 A のデータ確認の run）、整形 4.1 GiB、前処理 0.8 GiB、
#   定常状態モデル 1.0 GiB・0.8 CPU、動的モデル 5.7 GiB・11.9 CPU、可視化・評価 1.0 GiB、まとめ 0.6 GiB。
#   計測は一定の間隔の抜き取りで、短いタスクは値が取れないこともあるので、余裕を残している。
#   版6：データ確認・整形を 16 GiB に戻した。版5（8 GiB）では、プラナリアのデータ確認がメモリ不足で止まった
#   （manifest の最大は 3.14 GiB。抜き取りの値は実際のピークより低い）。データを丸ごと読むタスクは、記録の値で減らさない。
#   本番の大きなデータでは使用量が増えるので、タスクの入力（cpu・memory）で上書きできる形を保つ。
# 打ち切り時間（omicsTimeout）は、タスクごとの入力 timeout で渡す。既定は 30 分、動的モデルの velocity だけ 2 時間（2026-11-12 受託者判断）。
#   HealthOmics は1分単位に丸める。打ち切られると、その run の他のタスク（scatter の他のデータを含む）も取り消され、run は失敗になる。
# TMPDIR は設定しない（/tmp のまま。版4までと同じ）。版5・6で作業ディレクトリの下にしたところ、パスが長く、
#   動的モデルの並列処理のソケットが作れなかった（AF_UNIX のパスの上限 107 文字。docs/architecture.md 12節の4）。

import "../common/structs.wdl"

workflow velocity_downstream {
  input {
    DatasetSpec spec
    String container_scvelo
    # run_info.json に書くイメージのダイジェスト（sha256:...）
    String container_scvelo_digest
  }

  call inspect_input {
    input:
      spec = spec,
      container_scvelo = container_scvelo
  }

  call prepare {
    input:
      spec = spec,
      inspect_summary = inspect_input.summary,
      container_scvelo = container_scvelo
  }

  call preprocess {
    input:
      geo_id = spec.geo_id,
      analysis_config = spec.analysis_config,
      prepared = prepare.prepared,
      container_scvelo = container_scvelo
  }

  call velocity as velocity_stochastic {
    input:
      geo_id = spec.geo_id,
      analysis_config = spec.analysis_config,
      preprocessed = preprocess.preprocessed,
      mode = "stochastic",
      container_scvelo = container_scvelo,
      # 版4までは 4 CPU・8 GiB。実測の最大 0.8 CPU・1.0 GiB（velocity_graph はほぼ1つの CPU で動いた）
      cpu = 2,
      memory = "4 GiB"
  }

  # 動的モデル（recover_dynamics）は遺伝子ごとの当てはめを並列にするので CPU を多くする。
  # 実測の最大 11.9 CPU・5.7 GiB、Run Analyzer の推奨も 16 CPU・32 GiB（omics.c.4xlarge）なので、版5でも変えない。
  # メモリを減らしても、16 CPU を満たす最小のインスタンス（omics.c.4xlarge、32 GiB）は変わらない
  call velocity as velocity_dynamical {
    input:
      geo_id = spec.geo_id,
      analysis_config = spec.analysis_config,
      preprocessed = preprocess.preprocessed,
      mode = "dynamical",
      container_scvelo = container_scvelo,
      cpu = 16,
      memory = "32 GiB",
      timeout = "2h"
  }

  call summarize as summarize_stochastic {
    input:
      geo_id = spec.geo_id,
      analysis_config = spec.analysis_config,
      velocity_h5ad = velocity_stochastic.h5ad,
      mode = "stochastic",
      container_scvelo = container_scvelo
  }

  call summarize as summarize_dynamical {
    input:
      geo_id = spec.geo_id,
      analysis_config = spec.analysis_config,
      velocity_h5ad = velocity_dynamical.h5ad,
      mode = "dynamical",
      container_scvelo = container_scvelo
  }

  call finalize {
    input:
      geo_id = spec.geo_id,
      analysis_config = spec.analysis_config,
      infos = [prepare.info, preprocess.info, velocity_stochastic.info, velocity_dynamical.info,
               summarize_stochastic.info, summarize_dynamical.info],
      model_metrics = [summarize_stochastic.metrics, summarize_dynamical.metrics],
      container_scvelo = container_scvelo,
      container_scvelo_digest = container_scvelo_digest
  }

  output {
    File summary = inspect_input.summary
    Array[File] celltype_counts = inspect_input.celltype_counts
    File container_check = inspect_input.container_check
    Array[File] velocity_h5ad = [velocity_stochastic.h5ad, velocity_dynamical.h5ad]
    Array[File] figures = flatten([summarize_stochastic.figures, summarize_dynamical.figures])
    File metrics = finalize.metrics
    File run_info = finalize.run_info
  }
}

# データ確認：細胞数、遺伝子数、layers（spliced/unspliced の有無）、obs の列、細胞名・遺伝子名の先頭などを JSON に出す。
# 細胞型ラベルらしき列があれば、その値ごとの細胞数を TSV に出す。
# 細胞型アノテーションの CSV があれば、cell_id_slice で切り出した細胞IDと annotation_cell_id の列を対応づけ、対応できた細胞数を出す。
# 出力のファイル名には GEO ID を付ける（scatter で同じ名前のファイルが並ばないように）。
# spliced/unspliced が無くてもここでは止めず、summary.json の has_spliced / has_unspliced に記録する
# （後の Step の整形で、これを見て止める）。
task inspect_input {
  input {
    DatasetSpec spec
    String container_scvelo
    Int cpu = 2
    # 版5の 8 GiB では、プラナリアの loom 全体でメモリ不足になった（manifest の最大 3.14 GiB は抜き取りの値）。版6で 16 GiB に戻した
    String memory = "16 GiB"
    String timeout = "30m"
  }

  String annotation_path = if length(spec.annotation) > 0 then spec.annotation[0] else ""
  String annotation_cell_id = if length(spec.annotation_cell_id) > 0 then spec.annotation_cell_id[0] else ""
  String label_column = if length(spec.label_column) > 0 then spec.label_column[0] else ""
  # cell_id_slice は [開始, 終了] の2つか空
  String cell_id_slice = if length(spec.cell_id_slice) == 2 then "~{spec.cell_id_slice[0]},~{spec.cell_id_slice[1]}" else ""

  command <<<
    set -euo pipefail

    # コンテナの確認（ENTRYPOINT の影響、実行ユーザー、作業ディレクトリへの書き込み）
    python3 - "~{spec.geo_id}" <<'PY'
    import json, os, pwd, sys
    geo_id = sys.argv[1]
    def read(path):
        try:
            with open(path, "rb") as f:
                return f.read().replace(b"\0", b" ").decode(errors="replace").strip()
        except OSError as e:
            return f"(読めない: {e})"
    probe = "write_probe.txt"
    try:
        with open(probe, "w") as f:
            f.write("ok\n")
        os.remove(probe)
        writable = True
    except OSError as e:
        writable = f"書き込めない: {e}"
    try:
        user = pwd.getpwuid(os.getuid()).pw_name
    except KeyError:
        user = None
    check = {
        "geo_id": geo_id,
        "uid": os.getuid(),
        "gid": os.getgid(),
        "user": user,
        "cwd": os.getcwd(),
        "cwd_writable": writable,
        "tmp_writable": os.access("/tmp", os.W_OK),
        "pid1_cmdline": read("/proc/1/cmdline"),
        "self_cmdline": read(f"/proc/{os.getppid()}/cmdline"),
        "python": sys.executable,
        # micromamba の _entrypoint.sh が環境を有効化すると CONDA_PREFIX / CONDA_SHLVL が入る
        "env": {k: os.environ.get(k) for k in ["CONDA_PREFIX", "CONDA_SHLVL", "CONDA_DEFAULT_ENV", "MAMBA_ROOT_PREFIX", "ENV_NAME", "HOME", "PATH"]},
    }
    with open(f"{geo_id}.container_check.json", "w") as f:
        json.dump(check, f, ensure_ascii=False, indent=2)
    print("container_check:", json.dumps(check, ensure_ascii=False), file=sys.stderr)
    PY

    python3 - \
      --geo-id "~{spec.geo_id}" \
      --matrix "~{spec.matrix}" \
      --matrix-format "~{spec.matrix_format}" \
      --annotation "~{annotation_path}" \
      --annotation-cell-id "~{annotation_cell_id}" \
      --cell-id-slice "~{cell_id_slice}" \
      --label-column "~{label_column}" <<'PY'
    import argparse, gzip, json, os, shutil, sys
    from collections import Counter

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    # 細胞型ラベルらしい列の名前（小文字で比べる）
    LABEL_LIKE = {"clusters", "cluster", "celltype", "cell_type", "cell_types", "celltypes", "final_id",
                  "clustername", "cluster_name", "annotation", "label", "labels", "leiden", "louvain"}
    HEAD = 10

    p = argparse.ArgumentParser()
    p.add_argument("--geo-id", required=True)
    p.add_argument("--matrix", required=True)
    p.add_argument("--matrix-format", required=True, choices=["h5ad", "loom"])
    p.add_argument("--annotation", default="")
    p.add_argument("--annotation-cell-id", default="")
    p.add_argument("--cell-id-slice", default="")
    p.add_argument("--label-column", default="")
    a = p.parse_args()

    def log(*x):
        print(*x, file=sys.stderr, flush=True)

    def column_summary(df):
        out = {}
        for c in df.columns:
            s = df[c]
            out[str(c)] = {"dtype": str(s.dtype), "n_unique": int(s.nunique(dropna=True)),
                           "n_missing": int(s.isna().sum()),
                           "head": [str(v) for v in s.head(5).tolist()]}
        return out

    def matrix_sum(m):
        return float(m.sum()) if m is not None else None

    # 1. 読み込み
    path = a.matrix
    log("matrix:", path, os.path.getsize(path), "bytes")
    if a.matrix_format == "loom":
        if path.endswith(".gz"):
            # 作業ディレクトリに展開する（/tmp を使わない）
            out = os.path.basename(path)[:-3]
            with gzip.open(path, "rb") as fi, open(out, "wb") as fo:
                shutil.copyfileobj(fi, fo, length=16 * 1024 * 1024)
            log("展開:", out, os.path.getsize(out), "bytes")
            path = out
        # loom の CellID が obs_names、Gene が var_names になる。spliced/unspliced は layers に入る
        from anndata.io import read_loom
        adata = read_loom(path, sparse=True, validate=False)
    else:
        adata = ad.read_h5ad(path)
    log(adata)

    layers = sorted(adata.layers.keys())
    S = adata.layers["spliced"] if "spliced" in adata.layers else None
    U = adata.layers["unspliced"] if "unspliced" in adata.layers else None
    s_sum, u_sum = matrix_sum(S), matrix_sum(U)

    obs = adata.obs
    summary = {
        "geo_id": a.geo_id,
        "matrix_file": os.path.basename(a.matrix),
        "matrix_format": a.matrix_format,
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "X_type": type(adata.X).__name__ if adata.X is not None else None,
        "X_dtype": str(adata.X.dtype) if adata.X is not None else None,
        "layers": layers,
        "has_spliced": S is not None,
        "has_unspliced": U is not None,
        "spliced_total": s_sum,
        "unspliced_total": u_sum,
        "unspliced_fraction": (u_sum / (s_sum + u_sum)) if (s_sum is not None and u_sum is not None and s_sum + u_sum > 0) else None,
        "obs_columns": column_summary(obs),
        "obs_names_head": [str(x) for x in adata.obs_names[:HEAD]],
        "obs_names_unique": bool(adata.obs_names.is_unique),
        "var_columns": column_summary(adata.var),
        "var_names_head": [str(x) for x in adata.var_names[:HEAD]],
        "var_names_unique": bool(adata.var_names.is_unique),
        "obsm_keys": sorted(adata.obsm.keys()),
        "uns_keys": sorted(adata.uns.keys()),
        "versions": {"anndata": ad.__version__, "pandas": pd.__version__, "numpy": np.__version__},
    }
    if S is not None and U is not None:
        # 細胞ごとの unspliced の割合の分布
        cs = np.asarray(S.sum(axis=1)).ravel()
        cu = np.asarray(U.sum(axis=1)).ravel()
        tot = cs + cu
        frac = np.divide(cu, tot, out=np.zeros_like(tot, dtype=float), where=tot > 0)
        summary["per_cell_unspliced_fraction"] = {q: float(np.quantile(frac, v)) for q, v in
                                                  [("min", 0), ("q25", .25), ("median", .5), ("q75", .75), ("max", 1)]}
        summary["cells_with_zero_counts"] = int((tot == 0).sum())

    # 2. 細胞型アノテーションの CSV との対応づけ
    label_frames = {}
    if a.annotation:
        ann = pd.read_csv(a.annotation, index_col=0)
        log("annotation:", ann.shape, list(ann.columns))
        info = {"annotation_file": os.path.basename(a.annotation), "n_rows": int(ann.shape[0]),
                "columns": column_summary(ann)}
        if a.annotation_cell_id not in ann.columns:
            info["error"] = f"列 {a.annotation_cell_id} がありません"
        else:
            # matrix の細胞ID：loom なら CellID（read_loom で obs_names になる）
            raw_ids = [str(x) for x in adata.obs_names]
            if a.cell_id_slice:
                lo, hi = [int(x) for x in a.cell_id_slice.split(",")]
                ids = [x[lo:hi] for x in raw_ids]
                method = f"matrix の細胞ID の x[{lo}:{hi}] を細胞型アノテーションの CSV の {a.annotation_cell_id} と照合"
            else:
                ids = raw_ids
                method = f"matrix の細胞ID をそのまま細胞型アノテーションの CSV の {a.annotation_cell_id} と照合"
            ann_ids = ann[a.annotation_cell_id].astype(str)
            ann_set = set(ann_ids)
            matched = np.array([x in ann_set for x in ids])
            dup_matrix = sum(v > 1 for v in Counter(ids).values())
            dup_ann = int(ann_ids.duplicated().sum())
            info.update({
                "method": method,
                "n_matrix_cells": len(ids),
                "n_matched": int(matched.sum()),
                "n_unmatched_matrix_cells": int((~matched).sum()),
                "n_annotation_rows_not_in_matrix": int(len(ann_set - set(ids))),
                "n_duplicated_sliced_ids_in_matrix": int(dup_matrix),
                "n_duplicated_ids_in_annotation": dup_ann,
                "matrix_cell_id_head": raw_ids[:5],
                "sliced_cell_id_head": ids[:5],
                "annotation_cell_id_head": ann_ids.head(5).tolist(),
                "unmatched_examples": [raw_ids[i] for i in np.where(~matched)[0][:5]],
            })
            if dup_ann == 0:
                joined = ann.set_index(a.annotation_cell_id).reindex(ids)
                joined.index = adata.obs_names
                label_frames["annotation"] = joined[matched]
        summary["annotation"] = info

    # 3. 細胞型ラベルらしい列の細胞数
    rows = []
    sources = [("obs", obs)] + [(k, v) for k, v in label_frames.items()]
    detected = []
    for src, df in sources:
        for c in df.columns:
            if str(c).lower() in LABEL_LIKE or str(c) == a.label_column:
                detected.append(f"{src}:{c}")
                for v, n in df[c].astype(str).value_counts(dropna=False).items():
                    rows.append((src, str(c), v, int(n)))
    summary["label_columns_detected"] = detected
    summary["label_column_requested"] = a.label_column
    summary["label_column_found"] = any(d.split(":", 1)[1] == a.label_column for d in detected) if a.label_column else None
    if rows:
        pd.DataFrame(rows, columns=["source", "column", "value", "n_cells"]).to_csv(
            f"{a.geo_id}.celltype_counts.tsv", sep="\t", index=False)

    with open(f"{a.geo_id}.summary.json", "w") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    log(json.dumps({k: summary[k] for k in ["n_cells", "n_genes", "layers", "unspliced_fraction"]}, ensure_ascii=False))
    PY

    # 展開した loom は出力にしない
    rm -f ./*.loom
  >>>

  runtime {
    container: container_scvelo
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File summary = "~{spec.geo_id}.summary.json"
    Array[File] celltype_counts = glob("~{spec.geo_id}.celltype_counts.tsv")
    File container_check = "~{spec.geo_id}.container_check.json"
  }
}


# 整形：細胞型アノテーションの CSV との対応づけ、scope の絞り込み（analysis_config の subset）、ラベル列のカテゴリ化、
# 埋め込み（h5ad の obsm または細胞型アノテーションの CSV の列）の用意。spliced/unspliced が無ければ止める（データ確認の summary.json を見る）。
# プラナリアの loom 全体（19,141 細胞）を読む。16 GiB（版5で 8 GiB にしたが、データ確認と同じく loom 全体を読むので、版6で戻した）。
task prepare {
  input {
    DatasetSpec spec
    File inspect_summary
    String container_scvelo
    Int cpu = 2
    String memory = "16 GiB"
    String timeout = "30m"
  }

  String annotation_arg = if length(spec.annotation) > 0 then "--annotation " + spec.annotation[0] else ""

  command <<<
    set -euo pipefail
    python -m rnavelocity.pipeline prepare \
      --config "~{spec.analysis_config}" \
      --matrix "~{spec.matrix}" \
      --matrix-format "~{spec.matrix_format}" \
      ~{annotation_arg} \
      --inspect-summary "~{inspect_summary}" \
      --out-prefix "~{spec.geo_id}"
    # 展開した loom は出力にしない
    rm -f ./*.loom
  >>>

  runtime {
    container: container_scvelo
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File prepared = "~{spec.geo_id}.prepared.h5ad"
    File info = "~{spec.geo_id}.prepare.info.json"
  }
}

# 前処理：filter_genes（min_shared_counts）→ normalize_per_cell → log1p → highly_variable_genes（n_top_genes）
# → pca（n_pcs）→ neighbors（n_neighbors）→ moments。必要なら UMAP を作り直す。版4までは 8 GiB。実測の最大 0.8 GiB なので 4 GiB にする。
task preprocess {
  input {
    String geo_id
    File analysis_config
    File prepared
    String container_scvelo
    Int cpu = 2
    String memory = "4 GiB"
    String timeout = "30m"
  }

  command <<<
    set -euo pipefail
    python -m rnavelocity.pipeline preprocess \
      --config "~{analysis_config}" \
      --input "~{prepared}" \
      --out-prefix "~{geo_id}"
  >>>

  runtime {
    container: container_scvelo
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File preprocessed = "~{geo_id}.preprocessed.h5ad"
    File info = "~{geo_id}.preprocess.info.json"
  }
}

# velocity 推定：mode が stochastic（定常状態モデル）か dynamical（動的モデル：recover_dynamics、latent_time）。
# どちらも velocity_graph と、使う埋め込みごとの velocity_embedding まで行う。並列の数は cpu に合わせる。
task velocity {
  input {
    String geo_id
    File analysis_config
    File preprocessed
    String mode
    String container_scvelo
    Int cpu = 2
    String memory = "4 GiB"
    String timeout = "30m"
  }

  command <<<
    set -euo pipefail
    python -m rnavelocity.pipeline velocity \
      --config "~{analysis_config}" \
      --input "~{preprocessed}" \
      --mode "~{mode}" \
      --n-jobs ~{cpu} \
      --out-prefix "~{geo_id}"
  >>>

  runtime {
    container: container_scvelo
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File h5ad = "~{geo_id}.~{mode}.h5ad"
    File info = "~{geo_id}.velocity_~{mode}.info.json"
  }
}

# 可視化・評価：埋め込みごとの流線（stream）と矢印（arrow）の図、動的モデルなら latent time の図。
# expected_transitions の遷移ペアごとの CBDir（埋め込みごと。境界の細胞の数と、注意が要る遷移ペアの印を付ける）と、
# クラスタごとの ICVCoh（高次元）を <GEO_ID>.<mode>.metrics.json に出す。
task summarize {
  input {
    String geo_id
    File analysis_config
    File velocity_h5ad
    String mode
    String container_scvelo
    Int cpu = 2
    # 版4までは 8 GiB。実測の最大 1.0 GiB
    String memory = "4 GiB"
    String timeout = "30m"
  }

  command <<<
    set -euo pipefail
    python -m rnavelocity.pipeline summarize \
      --config "~{analysis_config}" \
      --input "~{velocity_h5ad}" \
      --mode "~{mode}" \
      --out-prefix "~{geo_id}"
  >>>

  runtime {
    container: container_scvelo
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    Array[File] figures = glob("~{geo_id}.~{mode}.*.png")
    File metrics = "~{geo_id}.~{mode}.metrics.json"
    File info = "~{geo_id}.summarize_~{mode}.info.json"
  }
}

# まとめ：モデルごとの指標を <GEO_ID>.metrics.json に、解析条件・各段階の記録・パッケージの版・
# イメージの URI とダイジェストと revision（RNAVELOCITY_REVISION）を <GEO_ID>.run_info.json に書く。
task finalize {
  input {
    String geo_id
    File analysis_config
    Array[File] infos
    Array[File] model_metrics
    String container_scvelo
    String container_scvelo_digest
    Int cpu = 1
    String memory = "2 GiB"
    String timeout = "30m"
  }

  command <<<
    set -euo pipefail
    python -m rnavelocity.pipeline finalize \
      --config "~{analysis_config}" \
      --info ~{sep(" ", infos)} \
      --metrics ~{sep(" ", model_metrics)} \
      --container "~{container_scvelo}" \
      --container-digest "~{container_scvelo_digest}" \
      --out-prefix "~{geo_id}"
  >>>

  runtime {
    container: container_scvelo
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File metrics = "~{geo_id}.metrics.json"
    File run_info = "~{geo_id}.run_info.json"
  }
}
