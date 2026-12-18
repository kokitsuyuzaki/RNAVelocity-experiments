#!/usr/bin/env python3
"""config/datasets.yaml（star_index は config/references.yaml、fastq_counts は references.yaml・chemistries.yaml も）から HealthOmics の run の入力 JSON を作る（docs/architecture.md 4節）。

対象（A：下流の再現）
  selected_practice: true、practice_mode に downstream を含み、downstream_input があるデータ。
  --geo-id で絞り込める（複数可）。

組み立て方
  - S3 の URI：s3://$S3_BUCKET/inputs/<GEO_ID>/<files の name>
  - コンテナの URI：$ECR_REGISTRY/<containers.yaml の repository>:<tag>
  - コンテナのダイジェスト（container_scvelo_digest）：ここでは置き換え記号 <start_run.sh が入れる> を書く。
    scripts/start_run.sh が ECR から引いて入れる（run_info.json に記録するため）
  - 解析条件（DatasetSpec の analysis_config）：datasets.yaml の analysis・expected_transitions・downstream_input から
    1データ分の JSON を作り（docs/methods.md 2節。src/rnavelocity/pipeline.py の validate_config で確かめる）、ファイルで渡す。
    HealthOmics はパラメータの値を 1024 文字までしか受け付けないため（版3では文字列で渡して断られた）。
    - 中身：1行の JSON と改行（版3の write_lines([文字列]) と同じバイト列）
    - 手元：local/run_inputs/analysis_config/<ワークフロー>/<GEO_ID>/<sha256 の先頭12桁>.json
    - S3：s3://$S3_BUCKET/run-inputs/<ワークフロー>/<GEO_ID>/<sha256 の先頭12桁>.json
      中身のハッシュで名前を決めるので、同じ条件なら同じ URI になり、run キャッシュが当たる。
    - 置くのは scripts/start_run.sh（確認で y の後だけ）。置くファイルの一覧を <出力JSON の名前>.uploads.tsv に書く
      （列：手元のパス〔リポジトリ直下から〕、S3 のキー〔バケットから〕、sha256）
  - パラメータの値（文字列）はすべて 1024 文字以下（UTF-8 のバイト数でも）であることを確かめ、超えたら止める。
  - S3_BUCKET と ECR_REGISTRY は環境変数から読む（config/aws.env を docker run --env-file で渡す）。

ワークフロー
  velocity_batch      : {"datasets": [DatasetSpec, ...], "container_scvelo": ..., "container_scvelo_digest": ...}
  velocity_downstream : {"spec": DatasetSpec, "container_scvelo": ..., "container_scvelo_digest": ...}（対象は1件だけ）
  velocyto_repro      : {"geo_id", "analysis_config", "matrix", "annotation", "container_velocyto", "container_velocyto_digest"}
                        対象は repro_velocyto があるデータ（1件だけ。今はプラナリア GSE103633）。解析条件は repro_velocyto と
                        downstream_input・analysis.label_color_column・expected_transitions から作り、
                        src/rnavelocity/velocyto_repro.py の validate_config で確かめる（リポジトリの src を読む。イメージの中の版は使わない）
  star_index          : {"reference_id", "genome_fasta_gz", "gtf_gz", "gene_biotypes", "expected_genes", "sjdb_overhang",
                         "container_fastq"}
                        config/references.yaml の references.<--reference>（既定 ensembl84）から作る（B の参照の準備。datasets.yaml は読まない）。
                        FASTA と GTF は s3://$S3_BUCKET/<s3_key>（sha256 が記録済みのものだけ）。コンテナは containers.yaml の fastq イメージ。
                        WDL にダイジェストの入力が無いので、container_fastq_digest は入れない（start_run.sh はダイジェストを入れない）。
                        S3 に置く解析条件のファイルは無い（uploads.tsv は空）。
  sra_to_fastq        : {"run_accession", "sra", "expected_spots", "expected_r1_length", "expected_r2_length", "container_fastq"}
                        対象は selected_practice: true、practice_mode に fastq を含み、fastq_input があるデータ（1件だけ。--geo-id）。
                        SRA は s3://$S3_BUCKET/raw/sra/<sra_file>/<sra_file>（scripts/copy_sra.sh が写したもの）。
                        files（mode: fastq）の sra_file の size と s3_checksum_crc64nvme が記録済みのものだけ使う
                        （コピーの後に照合した印。sha256 は取らない）。s3_deleted（削除した日）があれば止める。read_lengths は [R1, R2] の2つ。
                        ダイジェストの入力は無く、S3 に置く解析条件のファイルも無い（uploads.tsv は空）。
  fastq_counts        : {"sample_id", "star_index_tar", "cb_whitelist", "r1_fastq_gz", "r2_fastq_gz",
                         "cb_start", "cb_len", "umi_start", "umi_len", "expected_cells", "container_fastq"}
                        対象は sra_to_fastq と同じ（1件だけ。--geo-id）。fastq_input の r1_file・r2_file・reference・chemistry・
                        expected_cells を使う。sample_id は sra_file。
                        - FASTQ：s3://$S3_BUCKET/raw/fastq/<sra_file>/<r1_file|r2_file>。files（mode: fastq）の sha256・size・
                          s3_checksum_crc64nvme が記録済みのもの（S3 に写して照合した印）だけ使う。
                        - インデックス：references.yaml の <reference>.star_index の s3_key（size と S3 のチェックサムが記録済みのもの。s3_deleted があれば止める）。
                        - バーコードの位置とホワイトリスト：chemistries.yaml の <chemistry>（whitelist は references.yaml のキー。sha256 が記録済みのもの）。
                          cb_len + umi_len が R1 の長さ（read_lengths の1つ目）と違えば止める（STAR の既定では R1 の長さと一致が要る）。
                        solo_cell_filter は WDL の既定（CellRanger2.2 3000 0.99 10）のまま渡さない。
                        ダイジェストの入力は無く、S3 に置く解析条件のファイルも無い（uploads.tsv は空）。
                        - whitelist: per_sample のケミストリ（MARS-seq）は、ホワイトリストを試料ごとの fastq_input.cb_whitelist
                          （files の mode: labels。s3://$S3_BUCKET/inputs/<GEO_ID>/<name>）から取る。
                        - ケミストリに cb_match_wl_type・umi_dedup があれば渡す（fastq_counts 版5。無ければ STAR の既定）。
                        - starsolo_memory：references.yaml の <reference>.star_index.starsolo_memory があれば渡す（版4）。
                        - fastq_input.input_format: cellranger_bam（本番 ② GSE122662。fastq_counts 版8）：r1_fastq_gz・r2_fastq_gz の代わりに
                          bam を渡す。run ごとの bam_file（SRA に投稿された Cell Ranger の BAM。scripts/copy_sra.sh --submitted で
                          s3://$S3_BUCKET/raw/submitted/<sra_file>/<bam_file> に写したもの。files の mode: fastq で size と
                          s3_checksum_crc64nvme が記録済み、sha256 は null でよい）。read_lengths の R1 は CR ＋ UR の長さ（10x v2 は 26）。
  sra_cells_to_fastq  : {"sample_id", "group_ids", "cell_groups", "cell_ids", "cell_barcodes", "run_accessions", "sras", "expected_spots",
                         "container_fastq"}
                        1細胞 = 1 run の Smart-seq 型（GSE98664。fastq_input.layout: cells_pseudo10x）。細胞は fastq_input.cell_table
                        （リポジトリの中の TSV。scripts/gse98664_cells.py が作る）の行の順。グループは fastq_input.groups の group_id の順。
                        SRA は s3://$S3_BUCKET/raw/sra/<run>/<run>（表の input_format が fastq_gz の run は、登録者の FASTQ
                        raw/fastq_src/<run>/<run>.fastq.gz）。表の sra_size・sra_crc64nvme（copy_sra.sh --record の照合の値）が
                        全細胞にあるときだけ作る。バーコードは ACGT の 16 塩基で重複が無いこと（ホワイトリスト fastq_input.cb_whitelist は
                        同じ表から scripts/gse98664_cells.py が作ったもの。files の mode: labels で sha256 が記録済みのこと）。
  cells_pseudo10x の fastq_counts・fastq_compare：fastq_input.groups のグループごとの R1・R2（sra_cells_to_fastq の出力を
                        s3://$S3_BUCKET/raw/fastq/<sample_id>/ に写したもの。files の mode: fastq）を、1試料の複数のレーンと同じ形で渡す。
                        ケミストリの solo_strand（fastq_counts 版6）・umi_filtering（版7）があれば渡す。
                        fastq_input.count_by_group: true のとき（GSE98664。2026-11-29 受託者判断）はグループごとに1回ずつ流す：
                        --sample <sample_id>_<group_id> でグループを1つ選び、グループの expected_cells・barcodes（ホワイトリストと細胞セット）を使う。
                        fastq_annotated_input は「<sample_id>_<group_id>=<run ID>」を全グループ分渡し、main_input.cell_id_map でまとめる。
  複数の試料（fastq_input.samples。GSE288441 の MARS-seq の pool）：sra_to_fastq・fastq_counts・fastq_compare は --sample で1つ選ぶ
                        （各試料の項目と共通の項目を合わせて、1試料のときと同じ形にする）。sra_to_fastq は --sample を省くと全試料の run。
                        run によりリードの長さが違うとき（run の read_lengths）は、sra_to_fastq に --read-lengths で長さを指定する。
  fastq_velocity_input: {"geo_id", "sample_id", "name", "starsolo_h5ad", "published_h5ad", "gtf_gz", "gene_biotypes",
                         "label_column", "obsm_keys", "container_scvelo", "container_scvelo_digest"}
                        対象は sra_to_fastq と同じ（1件だけ。--geo-id）で、practice_b_input があるデータ。練習 B の velocity の入力を作る。
                        - STARsolo の h5ad：--fastq-compare-run <run ID> の run の出力
                          s3://$S3_BUCKET/healthomics-runs/<run ID>/out/h5ad_refiltered/<sra_file>.starsolo.expected_<expected_cells>.h5ad
                        - 公開 h5ad・GTF・gene_biotypes は fastq_compare と同じ。label_column は downstream_input の値、
                          name・obsm_keys は practice_b_input の値。
  velocity_batch --practice-b : 対象を practice_b_input があるデータにし、DatasetSpec の geo_id を practice_b_input.name、
                        matrix を s3://$S3_BUCKET/inputs/<name>/<practice_b_input.matrix>（sha256 が記録済みのものだけ）にする。
                        解析条件は A と同じ analysis・expected_transitions（解析条件のファイルの geo_id も name）。
  fastq_compare       : {"geo_id", "sample_id", "solo_out_tar", "refiltered_barcodes", "expected_cells", "log_final",
                         "gene_summary", "velocyto_summary", "published_h5ad", "gtf_gz", "gene_biotypes",
                         "container_scvelo", "container_scvelo_digest"}
                        対象は sra_to_fastq と同じ（1件だけ。--geo-id）。B の練習で、fastq_counts の出力を公開 h5ad と突き合わせる。
                        - fastq_counts の出力：--fastq-counts-run <run ID> の run の出力
                          s3://$S3_BUCKET/healthomics-runs/<run ID>/out/<出力名>/<ファイル>（solo_out_tar、refiltered_barcodes、
                          log_final、gene_summary、velocyto_summary）。run ID は環境固有なので、コマンドの引数で渡す（コミットしない）。
                        - 公開 h5ad：s3://$S3_BUCKET/inputs/<GEO_ID>/<downstream_input.matrix>（files の sha256 が記録済みのもの）。
                        - GTF と gene_biotypes：references.yaml の <fastq_input.reference>（gtf は sha256 が記録済みのもの）。
                        filtered_expected_cells は WDL の既定（3000。fastq_counts の solo_cell_filter の既定と同じ）のまま渡さない。
                        - fastq_input.cell_set（著者の細胞セット。fastq_compare 版4）があれば、refiltered_barcodes を
                          s3://$S3_BUCKET/inputs/<GEO_ID>/<cell_set.barcodes>（files の mode: labels、sha256 が記録済みのもの）にし、
                          cell_set_label に cell_set.label を渡す。fastq_annotated_input の starsolo_h5ad もこの細胞セットの名前の h5ad にする。
                        S3 に置く解析条件のファイルは無い（uploads.tsv は空）。

使い方（リポジトリの最上位で。PyYAML を手元に入れないため scvelo イメージで動かす。8節の6）
  docker run --rm --platform linux/amd64 --env-file config/aws.env \\
    -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work \\
    rnavelocity/scvelo:scvelo0.3.4-11 \\
    python scripts/make_run_inputs.py velocity_batch --out local/run_inputs/velocity_batch.json
  star_index は `python scripts/make_run_inputs.py star_index --reference ensembl84 --out local/run_inputs/star_index-ensembl84.json`
  sra_to_fastq は `python scripts/make_run_inputs.py sra_to_fastq --geo-id GSE132188 --out local/run_inputs/sra_to_fastq-SRR9201794.json`
  fastq_counts は `python scripts/make_run_inputs.py fastq_counts --geo-id GSE132188 --out local/run_inputs/fastq_counts-SRR9201794.json`
  fastq_compare は `python scripts/make_run_inputs.py fastq_compare --geo-id GSE132188 --fastq-counts-run <run ID> --out local/run_inputs/fastq_compare-SRR9201794.json`
  fastq_velocity_input は `python scripts/make_run_inputs.py fastq_velocity_input --geo-id GSE132188 --fastq-compare-run <run ID> --out local/run_inputs/fastq_velocity_input-GSE132188_B.json`
  練習 B の velocity は `python scripts/make_run_inputs.py velocity_batch --practice-b --geo-id GSE132188 --out local/run_inputs/velocity_batch-GSE132188_B.json`
出力の JSON と uploads.tsv には環境固有の値（バケット名、ECR の URI）が入るので、Git 管理外の local/ に置く。
"""

import argparse
import csv
import hashlib
import json
import os
import re
import sys
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent
WORKFLOWS = ("velocity_batch", "velocity_downstream", "velocyto_repro", "star_index", "sra_to_fastq", "sra_cells_to_fastq", "fastq_counts",
             "fastq_compare", "fastq_velocity_input", "seurat_labels", "fastq_annotated_input")
# fastq_counts の入力に使う chemistries.yaml の項目（WDL の入力名と同じ）
CHEMISTRY_POSITIONS = ("cb_start", "cb_len", "umi_start", "umi_len")
# star_index の入力に使う references.yaml の項目（キー：WDL の入力名）
STAR_INDEX_KEYS = {"expected_genes": "expected_genes", "star_sjdb_overhang": "sjdb_overhang"}
SPEC_KEYS = ("matrix", "annotation", "annotation_cell_id", "cell_id_slice", "label_column")
# start_run.sh が置き換える記号（ECR のダイジェスト）
DIGEST_PLACEHOLDER = "<start_run.sh が入れる>"
# HealthOmics の start-run が受け付けるパラメータの値の長さの上限（2026-11-12 の ValidationException
# 「Parameter value must be at most 1024 characters」）。文字数かバイト数か分からないので、両方で確かめる
PARAM_MAX = 1024
CONFIG_LOCAL_DIR = Path("local") / "run_inputs" / "analysis_config"


def die(msg):
    print(f"エラー: {msg}", file=sys.stderr)
    sys.exit(1)


def env(name):
    v = os.environ.get(name, "")
    if not v or v.startswith("<"):
        die(f"環境変数 {name} が未設定です（config/aws.env を --env-file で渡してください）")
    return v


def matrix_format(name):
    if name.endswith(".h5ad"):
        return "h5ad"
    if name.endswith(".loom") or name.endswith(".loom.gz"):
        return "loom"
    die(f"matrix の形式が分かりません: {name}")


def dataset_spec(d, bucket, workflow, uploads):
    gid = d["geo_id"]
    di = d.get("downstream_input")
    if not isinstance(di, dict):
        die(f"{gid}: downstream_input がありません")
    missing = [k for k in SPEC_KEYS if k not in di]
    if missing:
        die(f"{gid}: downstream_input に {missing} がありません")
    files = {f["name"]: f for f in d.get("files") or [] if f.get("mode") == "downstream"}

    def s3(name):
        if name not in files:
            die(f"{gid}: {name} が files（mode: downstream）にありません")
        if files[name].get("sha256") is None:
            die(f"{gid}: {name} の sha256 が未記録です（scripts/fetch_inputs.sh で取得してください）")
        return f"s3://{bucket}/inputs/{gid}/{name}"

    sl = di["cell_id_slice"] or []
    if not (sl == [] or (len(sl) == 2 and all(isinstance(x, int) for x in sl))):
        die(f"{gid}: cell_id_slice は [] か [開始, 終了] にしてください: {sl}")
    if di["annotation"] and not di["annotation_cell_id"]:
        die(f"{gid}: annotation があるのに annotation_cell_id がありません")
    return {
        "geo_id": gid,
        "analysis_config": config_file(d, bucket, workflow, uploads),
        "matrix": s3(di["matrix"]),
        "matrix_format": matrix_format(di["matrix"]),
        "annotation": [s3(di["annotation"])] if di["annotation"] else [],
        # HealthOmics は空文字列のパラメータを受け付けないので、無い値は空の配列にする（workflows/common/structs.wdl）
        "annotation_cell_id": [di["annotation_cell_id"]] if di["annotation_cell_id"] else [],
        "cell_id_slice": sl,
        "label_column": [di["label_column"]] if di["label_column"] else [],
    }


def analysis_config(d):
    """1データ分の解析条件（1行の JSON の文字列）。config_file がファイルにする。"""
    gid = d["geo_id"]
    an = d.get("analysis")
    et = d.get("expected_transitions")
    if not isinstance(an, dict) or not isinstance(et, dict):
        die(f"{gid}: analysis と expected_transitions が必要です（scripts/validate_datasets.py で確認してください）")
    di = d["downstream_input"]
    cfg = {
        "geo_id": gid,
        "label_column": di["label_column"],
        "annotation_cell_id": di["annotation_cell_id"],
        "cell_id_slice": di["cell_id_slice"] or [],
        "label_color_column": an.get("label_color_column"),
        "label_palette": an["label_palette"],
        "latent_time_root": an["latent_time_root"],
        "subset": an.get("subset"),
        "preprocess": an["preprocess"],
        "embeddings": an["embeddings"],
        "expected_transitions": {
            "label_column": et["label_column"],
            "pairs": et["pairs"],
            "caution": et.get("caution") or [],
        },
        "sources": {
            "preprocess": an["preprocess_source"],
            "embeddings": an["embeddings_source"],
            "expected_transitions": et["source"],
        },
    }
    # 色と latent time の順位相関（analysis.color_check。省けば計算しない）。出典は sources に移す
    if an.get("color_check"):
        cc = dict(an["color_check"])
        cfg["sources"]["color_check"] = cc.pop("source", None)
        cfg["color_check"] = cc
    # 改行を入れない（1行のファイルにするため。版3の write_lines と同じ形）
    return json.dumps(cfg, ensure_ascii=False, separators=(",", ":"))


def repro_config(d):
    """velocyto_repro の1データ分の解析条件（1行の JSON の文字列）。validate_config で形を確かめる。"""
    gid = d["geo_id"]
    rv = d.get("repro_velocyto")
    et = d.get("expected_transitions")
    di = d.get("downstream_input")
    an = d.get("analysis") or {}
    if not isinstance(rv, dict) or not isinstance(et, dict) or not isinstance(di, dict):
        die(f"{gid}: repro_velocyto、expected_transitions、downstream_input が必要です")
    cfg = {
        "geo_id": gid,
        "label_column": di["label_column"],
        "annotation_cell_id": di["annotation_cell_id"],
        "cell_id_slice": di["cell_id_slice"] or [],
        "label_color_column": an.get("label_color_column"),
        "embedding_columns": rv["embedding_columns"],
        "seed": rv["seed"],
        "params": rv["params"],
        "evaluation": rv["evaluation"],
        "expected_transitions": {
            "label_column": et["label_column"],
            "pairs": et["pairs"],
            "caution": et.get("caution") or [],
        },
        "sources": {"repro_velocyto": rv["source"], "expected_transitions": et["source"]},
    }
    # リポジトリの src を先に読む（イメージに入っている古い版の rnavelocity ではなく）
    sys.path.insert(0, str(REPO_ROOT / "src"))
    from rnavelocity.velocyto_repro import validate_config

    try:
        validate_config(cfg)
    except ValueError as e:
        die(f"{gid}: {e}")
    return json.dumps(cfg, ensure_ascii=False, separators=(",", ":"))


def config_bytes(d, workflow="velocity_batch"):
    """解析条件のファイルの中身（版3の write_lines([analysis_config(d)]) と同じ：1行の JSON と改行）。"""
    text = repro_config(d) if workflow == "velocyto_repro" else analysis_config(d)
    return (text + "\n").encode("utf-8")


def config_file(d, bucket, workflow, uploads):
    """解析条件を local/ に書き、S3 の URI を返す。名前は中身の sha256 の先頭12桁。uploads に置く予定を足す。"""
    gid = d["geo_id"]
    body = config_bytes(d, workflow)
    sha = hashlib.sha256(body).hexdigest()
    name = f"{sha[:12]}.json"
    local = CONFIG_LOCAL_DIR / workflow / gid / name
    path = REPO_ROOT / local
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.read_bytes() != body:
        die(f"{gid}: {local} が既にあり、中身が違います（sha256 の先頭12桁が衝突しています）")
    path.write_bytes(body)
    key = f"run-inputs/{workflow}/{gid}/{name}"
    uploads.append((str(local), key, sha))
    return f"s3://{bucket}/{key}"


def star_index_inputs(references, ref_id, bucket, registry):
    """star_index の入力（references.yaml の references.<ref_id> から）。FASTA・GTF は sha256 が記録済みのものだけ使う。"""
    if ref_id not in references:
        die(f"config/references.yaml に {ref_id} がありません（あるもの: {', '.join(references)}）")
    r = references[ref_id]

    def s3(kind):
        f = r.get(kind)
        if not isinstance(f, dict) or not f.get("s3_key"):
            die(f"{ref_id}: {kind} の s3_key がありません")
        if not f.get("sha256"):
            die(f"{ref_id}: {kind} の sha256 が未記録です（取得して S3 に置いた後に記録してください）")
        key = f["s3_key"]
        if key.startswith("/") or key.startswith("s3://"):
            die(f"{ref_id}: {kind} の s3_key はバケットの中の相対パスにしてください: {key}")
        return f"s3://{bucket}/{key}"

    missing = [k for k in STAR_INDEX_KEYS if k not in r]
    if missing:
        die(f"{ref_id}: {missing} がありません")
    # gene_biotype で絞るか（filter_gene_biotypes。省略時は true = 版2と同じ）。絞らないなら gene_biotypes は書かない
    filt = r.get("filter_gene_biotypes", True)
    if not isinstance(filt, bool):
        die(f"{ref_id}: filter_gene_biotypes は true / false にしてください: {filt!r}")
    bt = r.get("gene_biotypes")
    if filt and not (isinstance(bt, list) and bt and all(isinstance(x, str) and x for x in bt)):
        die(f"{ref_id}: gene_biotypes は空でない文字列の配列にしてください: {bt}")
    if not filt and bt:
        die(f"{ref_id}: filter_gene_biotypes が false なのに gene_biotypes があります（使わない値は書かない）")
    for k in ("expected_genes", "star_sjdb_overhang"):
        if not pos_int(r[k]):
            die(f"{ref_id}: {k} は正の整数にしてください: {r[k]}")
    inputs = {
        "reference_id": ref_id,
        "genome_fasta_gz": s3("genome_fasta"),
        "gtf_gz": s3("gtf"),
        "gene_biotypes": list(bt) if filt else [],
        "filter_biotypes": filt,
    }
    for k, name in STAR_INDEX_KEYS.items():
        inputs[name] = r[k]
    # --genomeSAindexNbases（省略時は WDL の既定 14）。小さいゲノムは min(14, log2(ゲノム長)/2 − 1)
    if "star_genome_sa_index_nbases" in r:
        n = r["star_genome_sa_index_nbases"]
        if not (pos_int(n) and n <= 14):
            die(f"{ref_id}: star_genome_sa_index_nbases は 1〜14 の整数にしてください: {n!r}")
        inputs["genome_sa_index_nbases"] = n
    # 絞り方（gtf_filter_method。star_index 版4）。省略時は WDL の既定 gene_biotype。10x_2020 は GENCODE の GTF を 10x の 2020-A と同じく絞る
    if "gtf_filter_method" in r:
        m = r["gtf_filter_method"]
        if m not in ("gene_biotype", "10x_2020"):
            die(f"{ref_id}: gtf_filter_method は gene_biotype か 10x_2020 にしてください: {m!r}")
        if not filt:
            die(f"{ref_id}: filter_gene_biotypes が false なのに gtf_filter_method があります（使わない値は書かない）")
        inputs["filter_method"] = m
    inputs["container_fastq"] = container_uri("fastq", registry)
    return inputs


def group_sample_ids(d):
    """グループごとに数えるデータ（layout: cells_pseudo10x で count_by_group: true。GSE98664）の試料の名前 <sample_id>_<group_id> の並び。

    グループごとに数えないデータは None。グループごとの fastq_counts・fastq_compare は --sample でこの名前を1つ選ぶ（fastq_input.samples と同じ扱い）。
    """
    fi = d.get("fastq_input") or {}
    if fi.get("layout") != "cells_pseudo10x" or "count_by_group" not in fi:
        return None
    if fi["count_by_group"] is not True:
        die(f"{d['geo_id']}: fastq_input.count_by_group は true にするか、書かないでください: {fi['count_by_group']!r}")
    return [f"{fi.get('sample_id')}_{g.get('group_id')}" for g in fi.get("groups") or []]


def sample_ids(d):
    """試料が複数のデータの試料の名前の並び（fastq_input.samples か、グループごとに数える cells_pseudo10x）。1試料のデータは None。"""
    fi = d.get("fastq_input") or {}
    if "samples" in fi:
        return [x.get("sample_id") for x in fi["samples"]]
    return group_sample_ids(d)


def select_group(d, sample_id):
    """グループごとに数える cells_pseudo10x のデータから、グループ1つを1試料の fastq_input にする（fastq_counts・fastq_compare 用）。

    グループの expected_cells（著者の細胞のうちそのグループの数）と barcodes（そのグループの仮のバーコード。files の mode: labels）を、
    ホワイトリスト（cb_whitelist）と細胞セット（cell_set.barcodes）に使う。R1・R2 の場所は raw/fastq/<元の sample_id>/ のまま（fastq_dir）。
    """
    gid = d["geo_id"]
    fi = d["fastq_input"]
    ids = group_sample_ids(d)
    for k in ("cb_whitelist", "expected_cells"):
        if k in fi:
            die(f"{gid}: fastq_input.count_by_group があるときは、{k} をグループごとに書いてください（expected_cells・barcodes）")
    cs = fi.get("cell_set")
    if not (isinstance(cs, dict) and set(cs) == {"label"}):
        die(f"{gid}: fastq_input.count_by_group があるときは、cell_set に label だけを書いてください（barcodes はグループごと）: {cs!r}")
    if sample_id not in ids:
        die(f"{gid}: グループごとの試料に {sample_id} がありません（あるもの: {', '.join(ids)}）")
    g = fi["groups"][ids.index(sample_id)]
    for k in ("expected_cells", "barcodes"):
        if k not in g:
            die(f"{gid}: fastq_input.groups の {g.get('group_id')} に {k} がありません")
    common = {k: v for k, v in fi.items() if k not in ("groups", "count_by_group", "cell_set")}
    return {**d, "fastq_input": {
        **common, "sample_id": sample_id, "fastq_dir": fi["sample_id"],
        "groups": [{k: g[k] for k in ("group_id", "r1_file", "r2_file") if k in g}],
        "expected_cells": g["expected_cells"], "cb_whitelist": g["barcodes"],
        "cell_set": {"label": cs["label"], "barcodes": g["barcodes"]},
    }}


def select_sample(d, sample_id):
    """fastq_input.samples（1データが複数の試料。GSE288441 の MARS-seq の pool）から1つを選び、共通の項目と合わせた fastq_input にする。

    samples が無いデータ（1試料）は d をそのまま返す（sample_id を渡したときは fastq_input.sample_id か sra_file と同じであること）。
    samples があるデータで sample_id を省いたときは、全試料の run を1つの並びにまとめた fastq_input にする（sra_to_fastq だけで使う。
    run の外で SRA を FASTQ にするのは試料に関係しないため）。
    """
    gid = d["geo_id"]
    fi = d.get("fastq_input")
    if group_sample_ids(d) is not None:
        # グループごとに数える cells_pseudo10x（GSE98664）。--sample を省けば全体のまま（sra_cells_to_fastq と同じ形）
        return d if sample_id is None else select_group(d, sample_id)
    if not isinstance(fi, dict) or "samples" not in fi:
        if sample_id is not None and isinstance(fi, dict) and sample_id not in (fi.get("sample_id"), fi.get("sra_file")):
            die(f"{gid}: fastq_input に試料 {sample_id} がありません")
        return d
    samples = fi["samples"]
    if not (isinstance(samples, list) and samples and all(isinstance(x, dict) for x in samples)):
        die(f"{gid}: fastq_input.samples は1つ以上の試料（sample_id・runs など）の並びにしてください")
    ids = [x.get("sample_id") for x in samples]
    if len(set(ids)) != len(ids):
        die(f"{gid}: fastq_input.samples の sample_id に重複があります: {ids}")
    for k in ("sample_id", "runs", "sra_file"):
        if k in fi:
            die(f"{gid}: fastq_input.samples があるときは、{k} を各試料に書いてください（共通の項目に書かない）")
    common = {k: v for k, v in fi.items() if k != "samples"}
    if sample_id is None:
        runs = [r for x in samples for r in x.get("runs") or []]
        return {**d, "fastq_input": {**common, "sample_id": "all_samples", "runs": runs}}
    if sample_id not in ids:
        die(f"{gid}: fastq_input.samples に {sample_id} がありません（あるもの: {', '.join(map(str, ids))}）")
    x = next(x for x in samples if x["sample_id"] == sample_id)
    return {**d, "fastq_input": {**common, **x}}


def run_read_lengths(d, run, rl):
    """run のリードの長さ。run に read_lengths があればそれ（run により mRNA のリードの長さが違うデータ。GSE288441）、無ければ試料の read_lengths。"""
    x = run.get("read_lengths", rl)
    if not (isinstance(x, list) and len(x) == len(rl) and all(pos_int(v) for v in x)):
        die(f"{d['geo_id']}: {run.get('sra_file')} の read_lengths は {len(rl)} 個の正の整数にしてください: {x}")
    return x


def fastq_layout(d):
    """fastq_input から、試料の名前・run の一覧・リードの並びを取り出して確かめる。

    2つの書き方を受け付ける
      - 1 run（練習 B の GSE132188）：sra_file・expected_spots・r1_file・r2_file。試料の名前は sra_file、リードは [R1, R2]
      - 複数の run（本番。1試料が複数のレーン）：sample_id と runs（各要素に sra_file・expected_spots・r1_file・r2_file）
    read_lengths は spot の中のリードの長さ（SRA の並び）。r1_read・r2_read（1 始まり。省略時は 1・2）でどれが R1・R2 かを示す。
    返り値：(sample_id, runs, read_lengths, r1_read, r2_read)。runs の各要素は dict（r1_file・r2_file は無いこともある）。
    """
    gid = d["geo_id"]
    fi = d.get("fastq_input")
    if not isinstance(fi, dict):
        die(f"{gid}: fastq_input がありません")
    if fi.get("layout") == "cells_pseudo10x":
        # 1細胞 = 1 run をグループ（時点）ごとに 10x の形にまとめたもの（sra_cells_to_fastq）。グループを1試料のレーンと同じに扱う
        # グループごとに数えるとき（select_group の後）は、試料の名前が <sample_id>_<group_id>、R1・R2 の場所は fastq_dir（元の sample_id）
        sample = fi.get("sample_id")
        base = fi.get("fastq_dir", sample)
        groups = fi.get("groups")
        if not (isinstance(groups, list) and groups and all(isinstance(g, dict) and isinstance(g.get("group_id"), str) for g in groups)):
            die(f"{gid}: fastq_input.groups は group_id を持つグループの並びにしてください")
        runs = [{"sra_file": f"{base}_{g['group_id']}", "fastq_dir": base,
                 **{k: g[k] for k in ("r1_file", "r2_file") if k in g}} for g in groups]
    elif "layout" in fi:
        die(f"{gid}: fastq_input.layout は cells_pseudo10x だけに対応しています: {fi['layout']!r}")
    elif "runs" in fi:
        if "sra_file" in fi:
            die(f"{gid}: fastq_input に sra_file と runs の両方があります（どちらか一方にしてください）")
        sample = fi.get("sample_id")
        runs = fi["runs"]
        if not (isinstance(runs, list) and runs and all(isinstance(r, dict) for r in runs)):
            die(f"{gid}: fastq_input.runs は1つ以上の run（sra_file・expected_spots など）の並びにしてください")
    else:
        sample = fi.get("sra_file")
        runs = [{k: fi[k] for k in ("sra_file", "expected_spots", "r1_file", "r2_file") if k in fi}]
    if not (isinstance(sample, str) and sample and "/" not in sample):
        die(f"{gid}: fastq_input の試料の名前（sample_id か sra_file）は / を含まない名前にしてください: {sample!r}")
    names = []
    for i, r in enumerate(runs):
        name = r.get("sra_file")
        if not (isinstance(name, str) and name and "/" not in name):
            die(f"{gid}: fastq_input の run {i + 1} の sra_file は / を含まない名前にしてください: {name!r}")
        names.append(name)
    if len(set(names)) != len(names):
        die(f"{gid}: fastq_input の run に重複があります: {names}")
    rl = fi.get("read_lengths")
    if not (isinstance(rl, list) and len(rl) >= 2 and all(pos_int(x) for x in rl)):
        die(f"{gid}: fastq_input.read_lengths は2つ以上の正の整数（spot の中のリードの長さ）にしてください: {rl}")
    r1, r2 = fi.get("r1_read", 1), fi.get("r2_read", 2)
    if not (pos_int(r1) and pos_int(r2) and r1 != r2 and r1 <= len(rl) and r2 <= len(rl)):
        die(f"{gid}: fastq_input.r1_read・r2_read は 1〜{len(rl)} の違う番号にしてください: {r1!r}, {r2!r}")
    return sample, runs, rl, r1, r2


def sra_to_fastq_inputs(d, bucket, registry, read_lengths=None):
    """sra_to_fastq の入力（datasets.yaml の1データの fastq_input と files から）。1試料の全 run を並びで渡す。

    run によりリードの長さが違うとき（run の read_lengths）は、read_lengths で同じ長さの run だけを選ぶ
    （sra_to_fastq は1回の run の中でリードの長さが同じであることを確かめるため）。
    """
    gid = d["geo_id"]
    sample, runs, rl, r1, r2 = fastq_layout(d)
    groups = {}
    for r in runs:
        groups.setdefault(tuple(run_read_lengths(d, r, rl)), []).append(r)
    if read_lengths is not None:
        if tuple(read_lengths) not in groups:
            die(f"{gid}: リードの長さ {read_lengths} の run がありません（あるもの: {sorted(list(k) for k in groups)}）")
        rl = list(read_lengths)
        runs = groups[tuple(read_lengths)]
    elif len(groups) > 1:
        die(f"{gid}: run によりリードの長さが違います（{sorted(list(k) for k in groups)}）。--read-lengths で1つ選んでください")
    else:
        rl = list(next(iter(groups)))
    files = {f["name"]: f for f in d.get("files") or [] if f.get("mode") == "fastq"}
    accs, sras, spots = [], [], []
    for r in runs:
        name = r["sra_file"]
        if name not in files:
            die(f"{gid}: {name} が files（mode: fastq）にありません")
        f = files[name]
        crc = f.get("s3_checksum_crc64nvme")
        if not (isinstance(f.get("size"), int) and f["size"] > 0) or not (isinstance(crc, str) and crc and not crc.startswith("<")):
            die(f"{gid}: {name} の size と s3_checksum_crc64nvme が未記録です（scripts/copy_sra.sh で写して照合した後に記録してください）")
        if f.get("s3_deleted"):
            die(f"{gid}: {name} は東京の S3 から削除済みです（{f['s3_deleted']}）。scripts/copy_sra.sh {name} で写し直し、"
                "照合の後に datasets.yaml の s3_deleted を消してください")
        if not pos_int(r.get("expected_spots")):
            die(f"{gid}: {name} の expected_spots は正の整数にしてください: {r.get('expected_spots')}")
        accs.append(name)
        sras.append(f"s3://{bucket}/raw/sra/{name}/{name}")
        spots.append(r["expected_spots"])
    return {
        "run_accessions": accs,
        "sras": sras,
        "expected_spots": spots,
        "read_lengths": list(rl),
        "r1_read": r1,
        "r2_read": r2,
        "container_fastq": container_uri("fastq", registry),
    }


CELL_TABLE_COLUMNS = ("cell_id", "group", "run_accession", "expected_spots", "barcode", "sra_size", "sra_crc64nvme")


def read_cell_table(d):
    """fastq_input.cell_table（リポジトリの中の TSV）を読み、確かめた行の並びを返す（layout: cells_pseudo10x）。"""
    gid = d["geo_id"]
    fi = d["fastq_input"]
    rel = fi.get("cell_table")
    if not (isinstance(rel, str) and rel and not rel.startswith("/") and ".." not in rel):
        die(f"{gid}: fastq_input.cell_table はリポジトリの中の相対パスにしてください: {rel!r}")
    path = REPO_ROOT / rel
    if not path.is_file():
        die(f"{gid}: {rel} がありません（scripts/gse98664_cells.py で作ってください）")
    with open(path, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if not rows or any(c not in rows[0] for c in CELL_TABLE_COLUMNS):
        die(f"{gid}: {rel} に列 {list(CELL_TABLE_COLUMNS)} がありません")
    groups = [g["group_id"] for g in fi["groups"]]
    seen_bc, seen_run, seen_cell = set(), set(), set()
    for r in rows:
        where = f"{gid}: {rel} の {r['cell_id']}"
        if r["group"] not in groups:
            die(f"{where}: グループ {r['group']!r} が fastq_input.groups {groups} にありません")
        if not re.fullmatch(r"[ACGT]{16}", r["barcode"]):
            die(f"{where}: barcode が ACGT の 16 塩基ではありません: {r['barcode']!r}")
        if not re.fullmatch(r"[SED]RR[0-9]+", r["run_accession"]):
            die(f"{where}: run_accession が SRA の run ではありません: {r['run_accession']!r}")
        if not (r["expected_spots"].isdigit() and int(r["expected_spots"]) > 0):
            die(f"{where}: expected_spots は正の整数にしてください: {r['expected_spots']!r}")
        for k, seen in (("barcode", seen_bc), ("run_accession", seen_run), ("cell_id", seen_cell)):
            if r[k] in seen:
                die(f"{where}: {k} が重複しています: {r[k]}")
            seen.add(r[k])
    for g in groups:
        if not any(r["group"] == g for r in rows):
            die(f"{gid}: グループ {g} の細胞が {rel} にありません")
    return rows


def input_uri(bucket, r):
    """細胞の入力のファイル：SRA（raw/sra/<run>/<run>）か、登録者の FASTQ（raw/fastq_src/<run>/<run>.fastq.gz。input_format: fastq_gz）。"""
    run = r["run_accession"]
    fmt = r.get("input_format") or "sra"
    if fmt == "sra":
        return f"s3://{bucket}/raw/sra/{run}/{run}"
    if fmt == "fastq_gz":
        return f"s3://{bucket}/raw/fastq_src/{run}/{run}.fastq.gz"
    die(f"{run}: input_format は sra か fastq_gz にしてください: {fmt!r}")


def sra_cells_to_fastq_inputs(d, bucket, registry):
    """sra_cells_to_fastq の入力（layout: cells_pseudo10x のデータの細胞の表から）。"""
    gid = d["geo_id"]
    fi = d.get("fastq_input") or {}
    if fi.get("layout") != "cells_pseudo10x":
        die(f"{gid}: sra_cells_to_fastq は fastq_input.layout が cells_pseudo10x のデータだけに使います")
    sample, _, _, _, _ = fastq_layout(d)
    rows = read_cell_table(d)
    missing = [r["run_accession"] for r in rows if not (r["sra_size"].isdigit() and r["sra_crc64nvme"])]
    if missing:
        die(f"{gid}: {len(missing)} 個の run の sra_size・sra_crc64nvme が未記録です（scripts/copy_sra.sh --record で写して照合し、"
            f"scripts/gse98664_cells.py --sra-record で表に書いてください。例: {missing[:3]}）")
    if fi.get("sra_deleted"):
        die(f"{gid}: SRA は東京の S3 から削除済みです（{fi['sra_deleted']}）。scripts/copy_sra.sh で写し直し、fastq_input.sra_deleted を消してください")
    # ホワイトリストが記録済みか（fastq_counts で使う。グループごとに数えるデータはグループごとの barcodes）
    if group_sample_ids(d) is not None:
        for g in fi["groups"]:
            labels_file(d, g.get("barcodes"), f"fastq_input.groups の {g['group_id']} の barcodes")
    else:
        labels_file(d, fi.get("cb_whitelist"), "fastq_input.cb_whitelist")
    return {
        "sample_id": sample,
        "group_ids": [g["group_id"] for g in fi["groups"]],
        "cell_groups": [r["group"] for r in rows],
        "cell_ids": [r["cell_id"] for r in rows],
        "cell_barcodes": [r["barcode"] for r in rows],
        "run_accessions": [r["run_accession"] for r in rows],
        "sras": [input_uri(bucket, r) for r in rows],
        "expected_spots": [int(r["expected_spots"]) for r in rows],
        "container_fastq": container_uri("fastq", registry),
    }


def pos_int(x):
    return isinstance(x, int) and not isinstance(x, bool) and x > 0


def s3_key_of(where, key):
    if not (isinstance(key, str) and key) or key.startswith("/") or key.startswith("s3://"):
        die(f"{where}: s3_key はバケットの中の相対パスにしてください: {key!r}")
    return key


def fastq_counts_inputs(d, references, chemistries, bucket, registry):
    """fastq_counts の入力（datasets.yaml の1データの fastq_input と files、references.yaml、chemistries.yaml から）。"""
    gid = d["geo_id"]
    fi = d.get("fastq_input")
    sample, runs, rl, r1_read, _ = fastq_layout(d)
    missing = [k for k in ("reference", "chemistry", "expected_cells") if k not in fi]
    if missing:
        die(f"{gid}: fastq_input に {missing} がありません")
    if not pos_int(fi["expected_cells"]):
        die(f"{gid}: fastq_input.expected_cells は正の整数にしてください: {fi['expected_cells']}")

    files = {f["name"]: f for f in d.get("files") or [] if f.get("mode") == "fastq"}

    def fastq(run, kind):
        name = run.get(kind)
        if not (isinstance(name, str) and name and "/" not in name):
            die(f"{gid}: {run['sra_file']} の {kind} は / を含まない名前にしてください: {name!r}")
        if name not in files:
            die(f"{gid}: {name} が files（mode: fastq）にありません")
        f = files[name]
        sha, crc = f.get("sha256"), f.get("s3_checksum_crc64nvme")
        if not (isinstance(sha, str) and len(sha) == 64 and all(c in "0123456789abcdef" for c in sha)):
            die(f"{gid}: {name} の sha256 が未記録です（sra_to_fastq の集計の値を記録してください）")
        if not pos_int(f.get("size")) or not (isinstance(crc, str) and crc and not crc.startswith("<")):
            die(f"{gid}: {name} の size と s3_checksum_crc64nvme が未記録です（S3 に写して照合した後に記録してください）")
        if f.get("s3_deleted"):
            die(f"{gid}: {name} は S3 から削除済みです（{f['s3_deleted']}）")
        return f"s3://{bucket}/raw/fastq/{run.get('fastq_dir', run['sra_file'])}/{name}"

    def bam(run):
        # Cell Ranger の BAM（SRA に投稿された元のファイル。copy_sra.sh --submitted で写したもの）。sha256 は取らない（SRA と同じ）
        name = run.get("bam_file")
        if not (isinstance(name, str) and name and "/" not in name):
            die(f"{gid}: {run['sra_file']} の bam_file は / を含まない名前にしてください: {name!r}")
        for k in ("r1_file", "r2_file"):
            if k in run:
                die(f"{gid}: {run['sra_file']} は BAM の入力なので {k} を書かないでください")
        if name not in files:
            die(f"{gid}: {name} が files（mode: fastq）にありません")
        f = files[name]
        crc = f.get("s3_checksum_crc64nvme")
        if not pos_int(f.get("size")) or not (isinstance(crc, str) and crc and not crc.startswith("<")):
            die(f"{gid}: {name} の size と s3_checksum_crc64nvme が未記録です（scripts/copy_sra.sh --submitted で写して照合した後に記録してください）")
        if f.get("s3_deleted"):
            die(f"{gid}: {name} は S3 から削除済みです（{f['s3_deleted']}）")
        return f"s3://{bucket}/raw/submitted/{run['sra_file']}/{name}"

    input_format = fi.get("input_format", "fastq")
    if input_format not in ("fastq", "cellranger_bam"):
        die(f"{gid}: fastq_input.input_format は fastq か cellranger_bam にしてください: {input_format!r}")

    ref_id = fi["reference"]
    if ref_id not in references:
        die(f"{gid}: fastq_input.reference の {ref_id!r} が config/references.yaml にありません")
    si = references[ref_id].get("star_index")
    if not isinstance(si, dict):
        die(f"{ref_id}: star_index がありません（workflows/star_index で作り、S3 に写した後に記録してください）")
    if not pos_int(si.get("size")) or not (si.get("s3_checksum_crc64nvme") or si.get("s3_checksum_sha256")):
        die(f"{ref_id}: star_index の size と S3 のチェックサムが未記録です")
    if si.get("s3_deleted"):
        die(f"{ref_id}: star_index は S3 から削除済みです（{si['s3_deleted']}）。star_index で作り直し、照合の後に references.yaml の s3_deleted を消してください")
    index_key = s3_key_of(f"{ref_id}.star_index", si.get("s3_key"))

    chem_id = fi["chemistry"]
    if chem_id not in chemistries:
        die(f"{gid}: fastq_input.chemistry の {chem_id!r} が config/chemistries.yaml にありません")
    chem = chemistries[chem_id]
    if chem.get("solo_type") != "CB_UMI_Simple":
        die(f"{chem_id}: solo_type は CB_UMI_Simple だけに対応しています（fastq_counts の WDL）: {chem.get('solo_type')!r}")
    bad = [k for k in CHEMISTRY_POSITIONS if not pos_int(chem.get(k))]
    if bad:
        die(f"{chem_id}: {bad} は正の整数にしてください")
    for r in runs:
        n = run_read_lengths(d, r, rl)[r1_read - 1]
        if chem["cb_len"] + chem["umi_len"] != n:
            die(f"{gid}: {chem_id} の cb_len + umi_len（{chem['cb_len'] + chem['umi_len']}）が {r['sra_file']} の R1 の長さ（{n}）と違います")
    wl_id = chem.get("whitelist")
    if wl_id == "per_sample":
        # ホワイトリストは試料ごと（MARS-seq：著者の pool のバーコードの表から作ったもの）。fastq_input.cb_whitelist は files の名前
        # （mode: labels、sha256 記録済み）で、s3://$S3_BUCKET/inputs/<GEO_ID>/<name> に置く
        name = fi.get("cb_whitelist")
        f = next((x for x in d.get("files") or [] if x.get("name") == name and x.get("mode") == "labels"), None)
        if not (isinstance(name, str) and name and "/" not in name) or f is None:
            die(f"{gid}: {chem_id} は試料ごとのホワイトリストです。fastq_input.cb_whitelist に files（mode: labels）の名前を書いてください: {name!r}")
        if not f.get("sha256"):
            die(f"{gid}: {name} の sha256 が未記録です（S3 に置いた後に記録してください）")
        wl_key = f"inputs/{gid}/{name}"
    else:
        wl = references.get(wl_id) if isinstance(wl_id, str) else None
        if not isinstance(wl, dict):
            die(f"{chem_id}: whitelist の {wl_id!r} が config/references.yaml にありません")
        if not wl.get("sha256"):
            die(f"{wl_id}: sha256 が未記録です（S3 に置いた後に記録してください）")
        wl_key = s3_key_of(wl_id, wl.get("s3_key"))

    inputs = {
        "sample_id": sample,
        "star_index_tar": f"s3://{bucket}/{index_key}",
        "cb_whitelist": f"s3://{bucket}/{wl_key}",
    }
    if input_format == "cellranger_bam":
        inputs["bam"] = [bam(r) for r in runs]
    else:
        inputs["r1_fastq_gz"] = [fastq(r, "r1_file") for r in runs]
        inputs["r2_fastq_gz"] = [fastq(r, "r2_file") for r in runs]
    for k in CHEMISTRY_POSITIONS:
        inputs[k] = chem[k]
    # 細胞バーコードの照合と UMI の重複の除き方（fastq_counts 版5）。ケミストリに書いたときだけ渡す（省けば STAR の既定）
    for k, allowed in (("cb_match_wl_type", ("Exact", "1MM", "1MM_multi", "1MM_multi_pseudocounts", "1MM_multi_Nbase_pseudocounts")),
                       ("umi_dedup", ("1MM_All", "1MM_Directional_UMItools", "1MM_Directional", "Exact", "NoDedup"))):
        if k in chem:
            if chem[k] not in allowed:
                die(f"{chem_id}: {k} は {', '.join(allowed)} のどれかにしてください: {chem[k]!r}")
            inputs[k] = chem[k]
    # リードの鎖（fastq_counts 版6）。ケミストリに書いたときだけ渡す（省けば STAR の既定 Forward）
    if "solo_strand" in chem:
        if chem["solo_strand"] not in ("Forward", "Reverse", "Unstranded"):
            die(f"{chem_id}: solo_strand は Forward・Reverse・Unstranded のどれかにしてください: {chem['solo_strand']!r}")
        inputs["solo_strand"] = chem["solo_strand"]
    # UMI の絞り込み（fastq_counts 版7）。ケミストリに書いたときだけ渡す（省けば WDL の既定 - = STAR の既定）
    if "umi_filtering" in chem:
        if chem["umi_filtering"] not in ("-", "MultiGeneUMI", "MultiGeneUMI_All", "MultiGeneUMI_CR"):
            die(f"{chem_id}: umi_filtering は -・MultiGeneUMI・MultiGeneUMI_All・MultiGeneUMI_CR のどれかにしてください: {chem['umi_filtering']!r}")
        inputs["umi_filtering"] = chem["umi_filtering"]
    inputs["expected_cells"] = fi["expected_cells"]
    # starsolo のメモリ（fastq_counts 版4）。小さいゲノムの参照だけ star_index.starsolo_memory で指定する（省けば WDL の既定 64 GiB）
    mem = si.get("starsolo_memory")
    if mem is not None:
        if not (isinstance(mem, str) and re.fullmatch(r"[1-9][0-9]* GiB", mem)):
            die(f"{ref_id}: star_index.starsolo_memory は \"32 GiB\" の形にしてください: {mem!r}")
        inputs["starsolo_memory"] = mem
    inputs["container_fastq"] = container_uri("fastq", registry)
    return inputs


def fastq_compare_inputs(d, references, bucket, registry, counts_run):
    """fastq_compare の入力（datasets.yaml の1データ、references.yaml、fastq_counts の run の出力の場所から）。

    本番のデータ（selected_main: true）には公開 h5ad が無いので、published_h5ad・gtf_gz・gene_biotypes を渡さない
    （fastq_compare 版3は compare_published を流さない）。
    """
    gid = d["geo_id"]
    if not (isinstance(counts_run, str) and counts_run.isdigit()):
        die(f"--fastq-counts-run は fastq_counts の run ID（数字）にしてください: {counts_run!r}")
    sample, _, _, _, _ = fastq_layout(d)
    fi = d["fastq_input"]
    n = fi.get("expected_cells")
    if not pos_int(n):
        die(f"{gid}: fastq_input.expected_cells は正の整数にしてください: {n}")
    out = f"s3://{bucket}/healthomics-runs/{counts_run}/out"
    cs = cell_set(d)
    inputs = {
        "geo_id": gid,
        "sample_id": sample,
        "solo_out_tar": f"{out}/solo_out_tar/{sample}.Solo.out.tar.gz",
        "refiltered_barcodes": (f"s3://{bucket}/{cs[1]}" if cs else
                                f"{out}/refiltered_barcodes/{sample}.Gene.refiltered_{n}.barcodes.tsv"),
        "expected_cells": n,
        "log_final": f"{out}/log_final/{sample}.Log.final.out",
        "gene_summary": f"{out}/gene_summary/{sample}.Gene.Summary.csv",
        "velocyto_summary": f"{out}/velocyto_summary/{sample}.Velocyto.Summary.csv",
    }
    if cs:
        inputs["cell_set_label"] = cs[0]
    if d.get("selected_main") is True:
        inputs.update({"container_scvelo": container_uri("scvelo", registry), "container_scvelo_digest": DIGEST_PLACEHOLDER})
        return inputs

    di = d.get("downstream_input") or {}
    matrix = di.get("matrix")
    files = {f["name"]: f for f in d.get("files") or [] if f.get("mode") == "downstream"}
    if not (isinstance(matrix, str) and matrix.endswith(".h5ad")):
        die(f"{gid}: downstream_input.matrix（公開 h5ad）がありません: {matrix!r}")
    if matrix not in files or not files[matrix].get("sha256"):
        die(f"{gid}: {matrix} が files（mode: downstream）に無いか、sha256 が未記録です")

    ref_id = fi.get("reference")
    ref = references.get(ref_id) if isinstance(ref_id, str) else None
    if not isinstance(ref, dict):
        die(f"{gid}: fastq_input.reference の {ref_id!r} が config/references.yaml にありません")
    gtf = ref.get("gtf") or {}
    if not gtf.get("sha256"):
        die(f"{ref_id}: gtf の sha256 が未記録です")
    gtf_key = s3_key_of(f"{ref_id}.gtf", gtf.get("s3_key"))
    biotypes = ref.get("gene_biotypes")
    if not (isinstance(biotypes, list) and biotypes and all(isinstance(b, str) and b for b in biotypes)):
        die(f"{ref_id}: gene_biotypes がありません")
    inputs.update({
        "published_h5ad": f"s3://{bucket}/inputs/{gid}/{matrix}",
        "gtf_gz": f"s3://{bucket}/{gtf_key}",
        "gene_biotypes": list(biotypes),
        "container_scvelo": container_uri("scvelo", registry),
        "container_scvelo_digest": DIGEST_PLACEHOLDER,
    })
    return inputs


def cell_set(d):
    """fastq_input.cell_set（著者の細胞セット。fastq_compare 版4）を確かめ、(細胞セットの名前, S3 の URI の相対部分) を返す。無ければ None。

    著者の細胞のラベルがあるデータでは、細胞セットは著者のもの（16文字のバーコードを1行に1つ書いたファイル。files の mode: labels）を使う
    （docs/architecture.md 8節の13）。fastq_compare の2つ目の細胞セットと、fastq_annotated_input の starsolo_h5ad の名前になる。
    """
    gid = d["geo_id"]
    cs = (d.get("fastq_input") or {}).get("cell_set")
    if cs is None:
        return None
    if not isinstance(cs, dict):
        die(f"{gid}: fastq_input.cell_set は label と barcodes を持つ辞書にしてください: {cs!r}")
    label = cs.get("label")
    if not (isinstance(label, str) and re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", label)):
        die(f"{gid}: fastq_input.cell_set.label は英字で始まる英数字と _ の名前にしてください: {label!r}")
    if re.fullmatch(r"expected_[0-9]+", label):
        die(f"{gid}: fastq_input.cell_set.label に expected_<数> は使えません（STARsolo の判定の細胞セットと紛らわしい）: {label!r}")
    return label, labels_file(d, cs.get("barcodes"), "fastq_input.cell_set.barcodes")


def cell_set_label(d, n):
    """fastq_compare の2つ目の細胞セットの名前（cell_set があればその label、無ければ expected_<expected_cells>）。"""
    cs = cell_set(d)
    return cs[0] if cs else f"expected_{n}"


def labels_file(d, name, what):
    """files（mode: labels）の name を確かめ、S3 の URI の相対部分（inputs/<GEO_ID>/<name>）を返す。sha256 が記録済みのものだけ。"""
    gid = d["geo_id"]
    files = {f["name"]: f for f in d.get("files") or [] if f.get("mode") == "labels"}
    if not (isinstance(name, str) and name and "/" not in name):
        die(f"{gid}: {what} は / を含まない名前にしてください: {name!r}")
    if name not in files:
        die(f"{gid}: {what} の {name} が files（mode: labels）にありません")
    if not files[name].get("sha256"):
        die(f"{gid}: {name} の sha256 が未記録です（S3 の inputs/{gid}/ に置いて照合した後に記録してください）")
    return f"inputs/{gid}/{name}"


def seurat_labels_inputs(d, bucket, registry):
    """seurat_labels の入力（datasets.yaml の1データの labels_input と files から）。"""
    gid = d["geo_id"]
    li = d.get("labels_input")
    if not isinstance(li, dict):
        die(f"{gid}: labels_input がありません")
    prefix = li.get("prefix")
    if not (isinstance(prefix, str) and prefix.startswith(gid) and re.fullmatch(r"[A-Za-z0-9_.-]+", prefix)):
        die(f"{gid}: labels_input.prefix は {gid} で始まる英数字と _ . - の名前にしてください: {prefix!r}")
    inputs = {
        "prefix": prefix,
        "rds_gz": f"s3://{bucket}/{labels_file(d, li.get('rds'), 'labels_input.rds')}",
        "container_seuratobject": container_uri("seuratobject", registry),
    }
    if "sample_column" in li:
        if not (isinstance(li["sample_column"], str) and li["sample_column"]):
            die(f"{gid}: labels_input.sample_column は空でない文字列にしてください")
        inputs["sample_column"] = li["sample_column"]
    return inputs


def main_input(d):
    """datasets.yaml の1データの main_input（本番の velocity の入力）を確かめて返す。"""
    gid = d["geo_id"]
    mi = d.get("main_input")
    if not isinstance(mi, dict):
        die(f"{gid}: main_input がありません")
    name = mi.get("name")
    if not (isinstance(name, str) and name.startswith(gid + "_") and re.fullmatch(r"[A-Za-z0-9_.-]+", name)):
        die(f"{gid}: main_input.name は {gid}_<名前>（英数字と _ . -）の形にしてください: {name!r}")
    if mi.get("matrix") != f"{name}.h5ad":
        die(f"{gid}: main_input.matrix は {name}.h5ad にしてください（fastq_annotated_input の出力の名前）: {mi.get('matrix')!r}")
    for k in ("label_column", "cell_id_column"):
        if not (isinstance(mi.get(k), str) and mi[k]):
            die(f"{gid}: main_input.{k} がありません")
    return mi


def compare_h5ads(d, bucket, compare_runs):
    """fastq_annotated_input の STARsolo の h5ad（fastq_compare の run の出力）の並びと、試料の名前の並び。

    - 1試料のデータ：compare_runs は run ID 1つ（["<run>"]）。試料の名前は無し（[]）。
    - fastq_input.samples のあるデータ（GSE288441）：compare_runs は試料ごとに「<試料>=<run ID>」を全試料分。
      h5ad は samples の順に並べる。グループごとに数える cells_pseudo10x（GSE98664）も同じ形（試料は <sample_id>_<group_id>、グループの順）。
    """
    gid = d["geo_id"]

    def h5ad(dd, run):
        sample, _, _, _, _ = fastq_layout(dd)
        n = dd["fastq_input"].get("expected_cells")
        if not pos_int(n):
            die(f"{gid}: fastq_input.expected_cells は正の整数にしてください: {n}")
        return sample, (f"s3://{bucket}/healthomics-runs/{run}/out/h5ad_refiltered/"
                        f"{sample}.starsolo.{cell_set_label(dd, n)}.h5ad")

    ids = sample_ids(d)
    if ids is None:
        if len(compare_runs) != 1 or not compare_runs[0].isdigit():
            die(f"{gid}: --fastq-compare-run は fastq_compare の run ID（数字）を1つ渡してください: {compare_runs!r}")
        return [h5ad(d, compare_runs[0])[1]], []
    runs = {}
    for x in compare_runs:
        k, sep_, v = x.partition("=")
        if not sep_ or not v.isdigit():
            die(f"{gid}: 試料が複数あるので、--fastq-compare-run は <試料>=<run ID> の形で全試料分渡してください: {x!r}")
        if k in runs:
            die(f"{gid}: --fastq-compare-run の試料 {k} が重複しています")
        runs[k] = v
    if sorted(runs) != sorted(ids):
        die(f"{gid}: --fastq-compare-run の試料 {sorted(runs)} が試料の一覧 {sorted(ids)} と違います")
    out = [h5ad(select_sample(d, sid), runs[sid]) for sid in ids]
    return [p_ for _, p_ in out], [sid for sid, _ in out]


def fastq_annotated_input_inputs(d, bucket, registry, compare_runs):
    """fastq_annotated_input（版3）の入力（datasets.yaml の1データの main_input と files、fastq_compare の run の出力の場所から）。

    試料が複数のデータ（fastq_input.samples）は、main_input.cell_id_map（試料・バーコード → 細胞 ID の表。files の mode: labels）と
    cell_id_map_column を渡し、試料ごとの h5ad をまとめる。
    """
    gid = d["geo_id"]
    if isinstance(compare_runs, str):
        compare_runs = [compare_runs]
    mi = main_input(d)
    h5ads, samples = compare_h5ads(d, bucket, list(compare_runs))
    sample = "+".join(samples) if samples else fastq_layout(d)[0]
    emb = mi.get("embedding_columns")
    if emb is None:
        # 著者の埋め込みが公開されていない（GSE229578）。analysis.embeddings が全て作り直す（from: recompute）ときだけ省ける
        froms = [e.get("from") for e in (d.get("analysis") or {}).get("embeddings") or []]
        if not froms or any(f != "recompute" for f in froms):
            die(f"{gid}: main_input.embedding_columns が無いのに、analysis.embeddings に作り直さない埋め込み（{froms}）があります")
        emb = []
    elif not (isinstance(emb, list) and len(emb) == 2 and all(isinstance(c, str) and c for c in emb)):
        die(f"{gid}: main_input.embedding_columns は2つの列名にしてください: {emb!r}")
    sf = mi.get("sample_filter") or []
    if not (isinstance(sf, list) and all(isinstance(x, str) and "=" in x for x in sf)):
        die(f"{gid}: main_input.sample_filter は「列=値」の並びにしてください: {sf!r}")
    regex = mi.get("cell_id_regex")
    if regex is not None:
        if not (isinstance(regex, str) and "(?P<barcode>" in regex and "'" not in regex):
            die(f"{gid}: main_input.cell_id_regex は名前付きグループ (?P<barcode>...) を含み、' を含まない正規表現にしてください: {regex!r}")
        try:
            re.compile(regex)
        except re.error as e:
            die(f"{gid}: main_input.cell_id_regex が正規表現として読めません: {e}")
    inputs = {
        "geo_id": gid,
        "sample_id": sample,
        "name": mi["name"],
        "starsolo_h5ads": h5ads,
        "annotation_csv": f"s3://{bucket}/{labels_file(d, mi.get('annotation'), 'main_input.annotation')}",
        "cell_id_column": mi["cell_id_column"],
        "sample_filter": list(sf),
        "label_column": mi["label_column"],
        "embedding_columns": list(emb),
        "color_column": [mi["color_column"]] if mi.get("color_column") else [],
        "container_scvelo": container_uri("scvelo", registry),
        "container_scvelo_digest": DIGEST_PLACEHOLDER,
    }
    if regex is not None:
        inputs["cell_id_regex"] = regex
    if samples:
        if mi.get("cell_id_map") is None:
            die(f"{gid}: 試料が複数あるので main_input.cell_id_map（試料・バーコード → 細胞 ID の表）が必要です")
        col = mi.get("cell_id_map_column")
        if not (isinstance(col, str) and re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", col)):
            die(f"{gid}: main_input.cell_id_map_column は列名（英数字と _）にしてください: {col!r}")
        if regex is not None:
            die(f"{gid}: main_input.cell_id_map を使うときは cell_id_regex を書かないでください（細胞 ID をそのまま対応づける）")
        inputs["starsolo_samples"] = samples
        inputs["cell_id_map"] = [f"s3://{bucket}/{labels_file(d, mi['cell_id_map'], 'main_input.cell_id_map')}"]
        inputs["cell_id_map_column"] = col
    elif mi.get("cell_id_map") is not None:
        die(f"{gid}: main_input.cell_id_map は試料が複数あるデータ（fastq_input.samples）だけで使います")
    for k in ("embedding_key", "x_source"):
        if mi.get(k) is not None:
            inputs[k] = mi[k]
    if mi.get("max_missing_fraction") is not None:
        x = mi["max_missing_fraction"]
        if not (isinstance(x, (int, float)) and not isinstance(x, bool) and 0 <= x < 1):
            die(f"{gid}: main_input.max_missing_fraction は 0 以上 1 未満にしてください: {x!r}")
        inputs["max_missing_fraction"] = float(x)
    return inputs


def main_dataset(d):
    """velocity_batch --main の対象：本番のデータの設定から、matrix を main_input の h5ad にしたもの（practice_b_dataset と同じ形）。

    geo_id は main_input.name。matrix は s3://$S3_BUCKET/inputs/<name>/<matrix>。細胞型アノテーションの CSV は使わない（obs にラベル、obsm に埋め込み）。
    """
    gid = d["geo_id"]
    mi = main_input(d)
    if not mi.get("sha256"):
        die(f"{gid}: main_input の sha256 が未記録です（fastq_annotated_input の出力を S3 に写した後に記録してください）")
    di = {"matrix": mi["matrix"], "annotation": None, "annotation_cell_id": None, "cell_id_slice": [],
          "label_column": mi["label_column"]}
    return {**d, "geo_id": mi["name"], "downstream_input": di,
            "files": [{"name": mi["matrix"], "mode": "downstream", "sha256": mi["sha256"]}]}


def practice_b(d):
    """datasets.yaml の1データの practice_b_input（練習 B の velocity の入力）を確かめて返す。"""
    gid = d["geo_id"]
    pb = d.get("practice_b_input")
    if not isinstance(pb, dict):
        die(f"{gid}: practice_b_input がありません")
    name = pb.get("name")
    if not (isinstance(name, str) and name.startswith(gid + "_") and "/" not in name):
        die(f"{gid}: practice_b_input.name は {gid}_<名前> の形にしてください: {name!r}")
    if pb.get("matrix") != f"{name}.h5ad":
        die(f"{gid}: practice_b_input.matrix は {name}.h5ad にしてください（fastq_velocity_input の出力の名前）: {pb.get('matrix')!r}")
    keys = pb.get("obsm_keys")
    if not (isinstance(keys, list) and keys and all(isinstance(k, str) and k for k in keys)):
        die(f"{gid}: practice_b_input.obsm_keys がありません")
    return pb


def practice_b_dataset(d):
    """velocity_batch --practice-b の対象：A のデータの設定から、matrix を B の h5ad に替えたもの。

    geo_id は practice_b_input.name（例：GSE132188_B）。matrix は s3://$S3_BUCKET/inputs/<name>/<matrix>（dataset_spec の規則）。
    解析条件（analysis・expected_transitions）と label_column は A と同じ。細胞型アノテーションの CSV は使わない（obs に clusters がある）。
    """
    gid = d["geo_id"]
    pb = practice_b(d)
    if not pb.get("sha256"):
        die(f"{gid}: practice_b_input の sha256 が未記録です（fastq_velocity_input の出力を S3 に写した後に記録してください）")
    di = dict(d["downstream_input"])
    di.update({"matrix": pb["matrix"], "annotation": None, "annotation_cell_id": None, "cell_id_slice": []})
    return {**d, "geo_id": pb["name"], "downstream_input": di,
            "files": [{"name": pb["matrix"], "mode": "downstream", "sha256": pb["sha256"]}]}


def fastq_velocity_input_inputs(d, references, bucket, registry, compare_run):
    """fastq_velocity_input の入力（datasets.yaml の1データ、references.yaml、fastq_compare の run の出力の場所から）。"""
    gid = d["geo_id"]
    if not (isinstance(compare_run, str) and compare_run.isdigit()):
        die(f"--fastq-compare-run は fastq_compare の run ID（数字）にしてください: {compare_run!r}")
    pb = practice_b(d)
    # 公開 h5ad・GTF・gene_biotypes の確かめ方は fastq_compare と同じ（run ID は形だけ使う）
    base = fastq_compare_inputs(d, references, bucket, registry, compare_run)
    sample, n = base["sample_id"], base["expected_cells"]
    label = (d.get("downstream_input") or {}).get("label_column")
    if not (isinstance(label, str) and label):
        die(f"{gid}: downstream_input.label_column がありません")
    return {
        "geo_id": gid,
        "sample_id": sample,
        "name": pb["name"],
        "starsolo_h5ad": f"s3://{bucket}/healthomics-runs/{compare_run}/out/h5ad_refiltered/{sample}.starsolo.expected_{n}.h5ad",
        "published_h5ad": base["published_h5ad"],
        "gtf_gz": base["gtf_gz"],
        "gene_biotypes": base["gene_biotypes"],
        "label_column": label,
        "obsm_keys": list(pb["obsm_keys"]),
        "container_scvelo": base["container_scvelo"],
        "container_scvelo_digest": DIGEST_PLACEHOLDER,
    }


def check_param_lengths(x, where="入力"):
    """パラメータの値（文字列）がすべて PARAM_MAX 以下か確かめる。超えたものの場所を返す。"""
    bad = []
    if isinstance(x, dict):
        for k, v in x.items():
            bad += check_param_lengths(v, f"{where}.{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            bad += check_param_lengths(v, f"{where}[{i}]")
    elif isinstance(x, str):
        n_bytes = len(x.encode("utf-8"))
        if len(x) > PARAM_MAX or n_bytes > PARAM_MAX:
            bad.append(f"{where}（{len(x)} 文字、{n_bytes} バイト）")
    return bad


def uploads_path(out):
    """置くファイルの一覧の場所（<出力JSON の名前から .json を除いたもの>.uploads.tsv）。start_run.sh も同じ規則で探す。"""
    return out.with_name(out.name[:-5] + ".uploads.tsv" if out.name.endswith(".json") else out.name + ".uploads.tsv")


def container_uri(name, registry):
    with open(REPO_ROOT / "config" / "containers.yaml", encoding="utf-8") as f:
        img = yaml.safe_load(f)["images"][name]
    return f"{registry}/{img['repository']}:{img['tag']}"


def write_outputs(out, inputs, uploads):
    """パラメータの長さを確かめ、入力 JSON と uploads.tsv（空でも作る）を書く。uploads.tsv の場所を返す。"""
    # ダイジェストは start_run.sh が入れる（sha256:<64桁> で 71 文字）。置き換え記号のままで確かめる
    bad = check_param_lengths(inputs)
    if bad:
        die(f"パラメータの値が {PARAM_MAX} 文字（バイト）を超えています（HealthOmics が受け付けません）: " + "、".join(bad))
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="utf-8") as f:
        json.dump(inputs, f, ensure_ascii=False, indent=2)
        f.write("\n")
    uploads_tsv = uploads_path(out)
    with open(uploads_tsv, "w", encoding="utf-8") as f:
        for row in uploads:
            f.write("\t".join(row) + "\n")
    return uploads_tsv


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("workflow", choices=WORKFLOWS)
    p.add_argument("--geo-id", action="append", default=[], help="対象の GEO ID（複数可。省略時は対象の全件）")
    p.add_argument("--datasets", default=REPO_ROOT / "config" / "datasets.yaml", type=Path)
    p.add_argument("--references", default=REPO_ROOT / "config" / "references.yaml", type=Path,
                   help="star_index・fastq_counts・fastq_compare だけで使う")
    p.add_argument("--chemistries", default=REPO_ROOT / "config" / "chemistries.yaml", type=Path,
                   help="fastq_counts だけで使う")
    p.add_argument("--reference", default="ensembl84", help="star_index の参照（references.yaml のキー。既定 ensembl84）")
    p.add_argument("--fastq-counts-run", help="fastq_compare だけで使う：fastq_counts の run ID（出力の場所に使う）")
    p.add_argument("--fastq-compare-run", action="append", default=[],
                   help="fastq_velocity_input・fastq_annotated_input だけで使う：fastq_compare の run ID（出力の場所に使う）。"
                        "試料が複数あるデータ（fastq_input.samples）の fastq_annotated_input は <試料>=<run ID> を全試料分")
    p.add_argument("--practice-b", action="store_true",
                   help="velocity_batch だけで使う：practice_b_input（練習 B の h5ad）を対象にする")
    p.add_argument("--main", action="store_true",
                   help="velocity_batch だけで使う：main_input（本番の h5ad。selected_main: true のデータ）を対象にする")
    p.add_argument("--sample", help="sra_to_fastq・fastq_counts・fastq_compare で使う：fastq_input.samples のある"
                                    "データ（GSE288441）の試料か、グループごとに数えるデータ（GSE98664）の <sample_id>_<group_id>。"
                                    "sra_to_fastq では省くと全試料の run")
    p.add_argument("--read-lengths", help="sra_to_fastq だけで使う：run によりリードの長さが違うとき、その長さの run だけ"
                                          "（例：66,19）")
    p.add_argument("--out", required=True, type=Path, help="出力する JSON（local/ の下に置く）")
    a = p.parse_args()

    bucket = env("S3_BUCKET")
    registry = env("ECR_REGISTRY")

    if a.workflow == "star_index":
        if a.geo_id:
            die("star_index には --geo-id を使いません（--reference で参照を選んでください）")
        with open(a.references, encoding="utf-8") as f:
            references = yaml.safe_load(f)["references"]
        inputs = star_index_inputs(references, a.reference, bucket, registry)
        write_outputs(a.out, inputs, [])
        print(f"{a.out}: star_index、参照 {a.reference}")
        return 0

    with open(a.datasets, encoding="utf-8") as f:
        datasets = yaml.safe_load(f)["datasets"]

    if a.fastq_counts_run and a.workflow != "fastq_compare":
        die("--fastq-counts-run は fastq_compare だけで使います")
    if a.workflow == "fastq_compare" and not a.fastq_counts_run:
        die("fastq_compare には --fastq-counts-run <fastq_counts の run ID> が必要です")
    if a.fastq_compare_run and a.workflow not in ("fastq_velocity_input", "fastq_annotated_input"):
        die("--fastq-compare-run は fastq_velocity_input・fastq_annotated_input だけで使います")
    if a.workflow in ("fastq_velocity_input", "fastq_annotated_input") and not a.fastq_compare_run:
        die(f"{a.workflow} には --fastq-compare-run <fastq_compare の run ID> が必要です")
    if a.practice_b and a.workflow != "velocity_batch":
        die("--practice-b は velocity_batch だけで使います")
    if a.main and a.workflow != "velocity_batch":
        die("--main は velocity_batch だけで使います")
    if a.main and a.practice_b:
        die("--main と --practice-b は一緒に使えません")

    if a.workflow in ("sra_to_fastq", "sra_cells_to_fastq", "fastq_counts", "fastq_compare", "fastq_velocity_input", "seurat_labels",
                      "fastq_annotated_input"):
        # 対象：練習 B（selected_practice: true、practice_mode に fastq）か本番（selected_main: true）で、fastq_input があるデータ。
        # fastq_velocity_input は練習 B だけ、seurat_labels・fastq_annotated_input は本番だけ
        def is_practice_b(x):
            return x.get("selected_practice") is True and "fastq" in (x.get("practice_mode") or [])
        targets = [x for x in datasets if isinstance(x.get("fastq_input"), dict)
                   and (is_practice_b(x) or x.get("selected_main") is True)]
        if a.workflow == "fastq_velocity_input":
            targets = [x for x in targets if is_practice_b(x)]
        elif a.workflow in ("seurat_labels", "fastq_annotated_input", "sra_cells_to_fastq"):
            targets = [x for x in targets if x.get("selected_main") is True]
        known = {x["geo_id"] for x in targets}
        if len(a.geo_id) != 1:
            die(f"{a.workflow} は --geo-id で1件だけ指定してください（対象: {', '.join(sorted(known)) or 'なし'}）")
        if a.geo_id[0] not in known:
            die(f"{a.workflow} の対象（練習 B か本番〔selected_main: true〕で fastq_input あり）ではありません: {a.geo_id[0]}")
        d = next(x for x in targets if x["geo_id"] == a.geo_id[0])
        if a.sample is not None and a.workflow not in ("sra_to_fastq", "fastq_counts", "fastq_compare"):
            die("--sample は sra_to_fastq・fastq_counts・fastq_compare だけで使います")
        if a.read_lengths is not None and a.workflow != "sra_to_fastq":
            die("--read-lengths は sra_to_fastq だけで使います")
        if a.workflow in ("fastq_counts", "fastq_compare") and sample_ids(d) is not None and a.sample is None:
            die(f"{d['geo_id']} は試料が複数あります（{', '.join(sample_ids(d))}）。--sample で1つ選んでください")
        if a.workflow in ("sra_to_fastq", "fastq_counts", "fastq_compare"):
            d = select_sample(d, a.sample)
        if a.workflow == "sra_to_fastq":
            rls = None
            if a.read_lengths is not None:
                try:
                    rls = [int(x) for x in a.read_lengths.split(",")]
                except ValueError:
                    die(f"--read-lengths は「66,19」の形にしてください: {a.read_lengths!r}")
            inputs = sra_to_fastq_inputs(d, bucket, registry, rls)
            name = "・".join(inputs["run_accessions"])
        elif a.workflow == "sra_cells_to_fastq":
            inputs = sra_cells_to_fastq_inputs(d, bucket, registry)
            name = f"{inputs['sample_id']}（{len(inputs['cell_ids'])} 細胞・グループ {len(inputs['group_ids'])}）"
        elif a.workflow == "seurat_labels":
            inputs = seurat_labels_inputs(d, bucket, registry)
            name = inputs["prefix"]
        elif a.workflow == "fastq_annotated_input":
            inputs = fastq_annotated_input_inputs(d, bucket, registry, a.fastq_compare_run)
            name = inputs["name"]
        elif a.workflow == "fastq_compare":
            with open(a.references, encoding="utf-8") as f:
                references = yaml.safe_load(f)["references"]
            inputs = fastq_compare_inputs(d, references, bucket, registry, a.fastq_counts_run)
            name = inputs["sample_id"]
        elif a.workflow == "fastq_velocity_input":
            with open(a.references, encoding="utf-8") as f:
                references = yaml.safe_load(f)["references"]
            if len(a.fastq_compare_run) != 1:
                die("fastq_velocity_input の --fastq-compare-run は1つだけにしてください")
            inputs = fastq_velocity_input_inputs(d, references, bucket, registry, a.fastq_compare_run[0])
            name = inputs["name"]
        else:
            with open(a.references, encoding="utf-8") as f:
                references = yaml.safe_load(f)["references"]
            with open(a.chemistries, encoding="utf-8") as f:
                chemistries = yaml.safe_load(f)["chemistries"]
            inputs = fastq_counts_inputs(d, references, chemistries, bucket, registry)
            name = inputs["sample_id"]
        write_outputs(a.out, inputs, [])
        print(f"{a.out}: {a.workflow}、{d['geo_id']} の {name}")
        return 0

    targets = [d for d in datasets
               if d.get("selected_practice") is True and "downstream" in (d.get("practice_mode") or [])]
    if a.workflow == "velocyto_repro":
        targets = [d for d in targets if isinstance(d.get("repro_velocyto"), dict)]
    if a.practice_b:
        targets = [d for d in targets if "practice_b_input" in d]
    if a.main:
        targets = [d for d in datasets if d.get("selected_main") is True and isinstance(d.get("main_input"), dict)]
        if not a.geo_id:
            # --geo-id を省いたときは、velocity の入力の h5ad を記録済み（main_input.sha256）のものだけ（準備中の本番のデータは除く。
            # --geo-id で指定したときは、未記録なら main_dataset が止める）
            targets = [d for d in targets if d["main_input"].get("sha256")]
    if a.geo_id:
        known = {d["geo_id"] for d in targets}
        bad = [g for g in a.geo_id if g not in known]
        if bad:
            die(f"対象（{'selected_main: true、main_input あり' if a.main else 'selected_practice: true、practice_mode に downstream'}"
                f"{'、repro_velocyto あり' if a.workflow == 'velocyto_repro' else ''}）ではありません: {bad}")
        targets = [d for d in targets if d["geo_id"] in a.geo_id]
    if not targets:
        die("対象のデータがありません")
    if a.practice_b:
        targets = [practice_b_dataset(d) for d in targets]
    if a.main:
        targets = [main_dataset(d) for d in targets]

    uploads = []
    specs = [dataset_spec(d, bucket, a.workflow, uploads) for d in targets]
    if a.workflow == "velocyto_repro":
        if len(specs) != 1:
            die("velocyto_repro は1件だけ指定してください（--geo-id）")
        s = specs[0]
        if len(s["annotation"]) != 1:
            die(f"{s['geo_id']}: velocyto_repro には細胞型アノテーションの CSV が必要です")
        inputs = {
            "geo_id": s["geo_id"],
            "analysis_config": s["analysis_config"],
            "matrix": s["matrix"],
            "annotation": s["annotation"][0],
            "container_velocyto": container_uri("velocyto", registry),
            "container_velocyto_digest": DIGEST_PLACEHOLDER,
        }
    elif a.workflow == "velocity_batch":
        container = container_uri("scvelo", registry)
        inputs = {"datasets": specs, "container_scvelo": container, "container_scvelo_digest": DIGEST_PLACEHOLDER}
    else:
        container = container_uri("scvelo", registry)
        if len(specs) != 1:
            die("velocity_downstream は1件だけ指定してください（--geo-id）")
        inputs = {"spec": specs[0], "container_scvelo": container, "container_scvelo_digest": DIGEST_PLACEHOLDER}

    uploads_tsv = write_outputs(a.out, inputs, uploads)
    print(f"{a.out}: {a.workflow}、{len(specs)} 件（{', '.join(s['geo_id'] for s in specs)}）")
    print(f"{uploads_tsv}: start_run.sh が S3 に置くファイル {len(uploads)} 件（解析条件）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
