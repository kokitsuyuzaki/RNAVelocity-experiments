"""fastq_compare（workflows/fastq_compare/main.wdl）のタスクのコマンドを、fastq_counts の合成テストの出力で scvelo イメージの中で通すテスト。

- fastq_counts の合成データ（tests/test_fastq_counts_synthetic.py の run_fastq_counts。3 遺伝子、細胞 40 個、空の液滴 40 個）で、
  インデックス → starsolo → cell_filter（想定細胞数 10,000）を fastq イメージで流し、その出力を使う。
- 公開 h5ad の代わりに、合成の h5ad を scvelo イメージで作る（細胞名は16文字のバーコード）
  - 細胞：合成した細胞のうち 29 個 ＋ ホワイトリストの最後のバーコード（細胞。cell_filter の判定からは落ちる）＋ 空の液滴 2 個
    ＋ リードの無いバーコード 1 個（計 33）。
  - 遺伝子：GTF の3つ（GTF の順）＋ GTF に無い名前 1 つ（Gfake）。
  - spliced・unspliced：合成したリードの種類から（spliced = エキソンをまたぐリード＋エキソンの中のリード、unspliced = イントロンにかかるリード）。
- WDL の各タスクの command <<< >>> をそのまま取り出し、~{...} を値に置き換えて、scvelo イメージの bash で実行する
  （ネットワーク無し、200 文字を超える作業ディレクトリ）。
- 確かめること
  - to_anndata：2つの細胞セット（expected_3000 = STARsolo の filtered、expected_10000 = cell_filter の判定）の h5ad の細胞・遺伝子・
    X と layers の合計が、Solo.out の raw の行列をこのテストで読んだ値と一致すること。raw の表と記録。
  - qc：公開の細胞が細胞セットに入った数、raw で UMI が1以上の数、spliced・unspliced・ambiguous の合計。
  - compare_published：細胞・遺伝子の重なり、公開の unspliced の割合、共通の細胞の合計（このテストで計算した値と一致）、
    図と表ができること、コンテナの URI のレジストリが置き換え記号になること。
  - 著者の細胞セット（fastq_compare 版4、cell_set_label = author_cells）：cell_filter の判定に無いバーコード・リードの無いバーコードも
    raw の値のまま入ること、raw に無いバーコードで止まること。
  - 本番の経路（fastq_compare 版3・fastq_annotated_input）：qc が公開 h5ad 無しで通り、公開の細胞に関わる値を書かないこと。
    annotated_input が、Seurat から取り出した形の細胞型アノテーションの CSV（細胞 ID「<試料>_<バーコード>-1」、2試料）から、1試料の細胞を
    アノテーションの並びで取り出し、ラベル・色・UMAP を付け、X = spliced にすること。細胞セットに無い細胞の割合が上限を超えると止まること、
    試料で絞らずに重複が出ると止まること。作った h5ad が velocity_downstream の prepare を通ること。
  - 複数の試料をまとめる経路（fastq_annotated_input 版3。GSE288441 の pool ごとの STARsolo）：同じ h5ad を2つの試料 P1・P2 として渡し
    （pool の間でバーコードが重なる場合と同じ）、試料・バーコード → 細胞 ID の表で細胞名を細胞 ID（Well_ID の形）にしてまとめ、
    細胞型アノテーションの CSV の細胞 ID とそのまま対応づけること。表に無いバーコード、まとめた後の細胞 ID の重複で止まること。
- Mac の上で動かす（Docker が要る。python3 の標準ライブラリだけ）。Docker が無い環境では飛ばす。
    python3 -I tests/test_fastq_compare_synthetic.py -v
  イメージは config/containers.yaml の fastq と scvelo（環境変数 FASTQ_IMAGE・SCVELO_IMAGE で変えられる）。
  RNAVELOCITY_SRC=1 のときは、リポジトリの src/ をイメージの /opt/rnavelocity/src に重ねる（イメージを作り直す前の確認用）。
"""

import copy
import csv
import gzip
import importlib.util
import json
import os
import random
import re
import shutil
import subprocess
import tarfile
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
WDL = REPO_ROOT / "workflows" / "fastq_compare" / "main.wdl"
WDL_VI = REPO_ROOT / "workflows" / "fastq_velocity_input" / "main.wdl"
WDL_AI = REPO_ROOT / "workflows" / "fastq_annotated_input" / "main.wdl"
AI_NAME = "GSE0_S2"
WDL_DS = REPO_ROOT / "workflows" / "velocity_downstream" / "main.wdl"
VI_NAME = "GSE0_B"

_spec = importlib.util.spec_from_file_location("fc_test", REPO_ROOT / "tests" / "test_fastq_counts_synthetic.py")
fc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fc)

SAMPLE = fc.SAMPLE
LONG_WORK = "/data/" + "/".join(["call-fastq_compare-" + "y" * 50] * 3) + "/work"
EXPECTED = 10000
L3, L10 = "expected_3000", f"expected_{EXPECTED}"
LA = "author_cells"   # fastq_compare 版4の cell_set_label（著者の細胞セット）
FAKE_REGISTRY = "123456789012.dkr.ecr.ap-northeast-1.amazonaws.com"


def scvelo_image():
    if os.environ.get("SCVELO_IMAGE"):
        return os.environ["SCVELO_IMAGE"]
    text = (REPO_ROOT / "config" / "containers.yaml").read_text(encoding="utf-8")
    block = re.search(r"^  scvelo:\n((?:    .*\n)+)", text, re.M).group(1)
    repo = re.search(r"repository:\s*(\S+)", block).group(1)
    tag = re.search(r"tag:\s*(\S+)", block).group(1)
    return f"{repo}:{tag}"


def task_command(task, wdl=WDL):
    text = wdl.read_text(encoding="utf-8")
    m = re.search(r"^task " + task + r" \{.*?command <<<\n(.*?)\n\s*>>>", text, re.S | re.M)
    if not m:
        raise AssertionError(f"{task} の command が見つかりません")
    return m.group(1)


def scvelo_run(data_dir, workdir, args):
    cmd = ["docker", "run", "--rm", "--platform", "linux/amd64", "--network", "none", "-v", f"{data_dir}:/data"]
    if os.environ.get("RNAVELOCITY_SRC") == "1":
        cmd += ["-v", f"{REPO_ROOT / 'src'}:/opt/rnavelocity/src:ro"]
    cmd += ["-w", workdir, scvelo_image()] + args
    return subprocess.run(cmd, capture_output=True, text=True)


# 合成の公開 h5ad を作る（scvelo イメージの python で実行する）
MAKE_PUBLISHED = r"""
import json, sys
import anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp
spec = json.load(open(sys.argv[1]))
s = np.array(spec["spliced"], dtype=np.float32)
u = np.array(spec["unspliced"], dtype=np.float32)
a = ad.AnnData(X=sp.csr_matrix(s), obs=pd.DataFrame(index=spec["cells"]), var=pd.DataFrame(index=spec["genes"]),
               layers={"spliced": sp.csr_matrix(s), "unspliced": sp.csr_matrix(u)})
a.write_h5ad(sys.argv[2])
"""

# 練習 B の velocity の入力の元にする合成の公開 h5ad（cell_filter の細胞セットの細胞だけ、遺伝子は GTF と逆の並び、
# clusters・clusters_coarse〔カテゴリ〕と色、X_umap を持つ）
MAKE_PUBLISHED_B = r"""
import json, sys
import anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp
spec = json.load(open(sys.argv[1]))
s = np.array(spec["spliced"], dtype=np.float32)
u = np.array(spec["unspliced"], dtype=np.float32)
obs = pd.DataFrame({"clusters": pd.Categorical(spec["clusters"], categories=spec["categories"]),
                    "clusters_coarse": pd.Categorical(spec["coarse"]),
                    "S_score": np.arange(len(spec["cells"]), dtype=np.float32)}, index=spec["cells"])
a = ad.AnnData(X=sp.csr_matrix(s), obs=obs, var=pd.DataFrame(index=spec["genes"]),
               layers={"spliced": sp.csr_matrix(s), "unspliced": sp.csr_matrix(u)})
a.obsm["X_umap"] = np.array(spec["umap"], dtype=np.float32)
a.obsm["X_pca"] = np.zeros((len(spec["cells"]), 3), dtype=np.float32)
a.uns["clusters_colors"] = np.array(spec["colors"])
a.uns["clusters_coarse_colors"] = np.array(["#000000", "#111111"])
a.write_h5ad(sys.argv[2])
"""

# 練習 B の velocity の入力の中身の要約
DUMP_VI = r"""
import json, sys
import anndata as ad, numpy as np
a = ad.read_h5ad(sys.argv[1])
def rows(m):
    return np.asarray(m.sum(axis=1)).ravel().tolist()
out = {"shape": list(a.shape), "obs_names": [str(x) for x in a.obs_names], "var_names": [str(x) for x in a.var_names],
       "gene_ids": a.var["gene_ids"].astype(str).tolist(), "obs_columns": list(a.obs.columns),
       "clusters": a.obs["clusters"].astype(str).tolist(), "categories": [str(c) for c in a.obs["clusters"].cat.categories],
       "layers": sorted(a.layers.keys()), "X": rows(a.X), "X_dtype": str(a.X.dtype), "obsm": sorted(a.obsm.keys()),
       "umap": np.asarray(a.obsm["X_umap"]).tolist(), "uns": sorted(a.uns.keys()),
       "clusters_colors": [str(c) for c in a.uns["clusters_colors"]],
       "cell_gene": {f"{c}|{g}": float(a.layers["unspliced"][i, j]) for i, c in enumerate(a.obs_names)
                     for j, g in enumerate(a.var["gene_ids"]) if a.layers["unspliced"][i, j] != 0}}
for k in a.layers:
    out[k] = rows(a.layers[k])
print(json.dumps(out))
"""

# 本番の velocity の入力（annotated_input）の中身の要約
DUMP_AI = r"""
import json, sys
import anndata as ad, numpy as np
a = ad.read_h5ad(sys.argv[1])
def rows(m):
    return np.asarray(m.sum(axis=1)).ravel().tolist()
out = {"obs_names": [str(x) for x in a.obs_names], "var_names": [str(x) for x in a.var_names],
       "annotation_cell_id": a.obs["annotation_cell_id"].astype(str).tolist(), "cluster": a.obs["cluster"].astype(str).tolist(),
       "categories": [str(c) for c in a.obs["cluster"].cat.categories], "colors": [str(c) for c in a.uns["cluster_colors"]],
       "umap": np.asarray(a.obsm["X_umap"]).astype(float).round(6).tolist(), "obs_columns": list(a.obs.columns),
       "layers": sorted(a.layers.keys()), "X": rows(a.X)}
for k in a.layers:
    out[k] = rows(a.layers[k])
print(json.dumps(out))
"""

# h5ad の中身の要約を JSON で出す（scvelo イメージの python で実行する）
DUMP_H5AD = r"""
import json, sys
import anndata as ad, numpy as np
a = ad.read_h5ad(sys.argv[1])
def rows(m):
    return np.asarray(m.sum(axis=1)).ravel().tolist()
out = {"shape": list(a.shape), "obs_names": [str(x) for x in a.obs_names], "var_names": [str(x) for x in a.var_names],
       "var_columns": list(a.var.columns), "gene_symbols": a.var["gene_symbols"].astype(str).tolist(),
       "obs_columns": list(a.obs.columns), "barcode": a.obs["barcode"].astype(str).tolist(),
       "layers": sorted(a.layers.keys()), "X_dtype": str(a.X.dtype), "X": rows(a.X),
       "uns_cell_set": a.uns["starsolo"]["cell_set"]}
for k in a.layers:
    out[k] = rows(a.layers[k])
print(json.dumps(out))
"""


def read_raw(files, feature, matrix):
    """Solo.out の raw の行列を {バーコード: 合計} と {(バーコード, 遺伝子 ID): 値} にする。"""
    genes = fc.read_tsv_col(files[f"Solo.out/{feature}/raw/features.tsv"])
    bcs = fc.read_tsv_col(files[f"Solo.out/{feature}/raw/barcodes.tsv"])
    _, m = fc.read_mtx(files[f"Solo.out/{feature}/raw/{matrix}"])
    by_cell, by_pair = {}, {}
    for (r, c), v in m.items():
        by_cell[bcs[c - 1]] = by_cell.get(bcs[c - 1], 0) + v
        by_pair[(bcs[c - 1], genes[r - 1])] = v
    return by_cell, by_pair


@unittest.skipUnless(shutil.which("docker"), "Docker が無い（Mac で実行する）")
class TestFastqCompareSynthetic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        for img in (fc.fastq_image(), scvelo_image()):
            r = subprocess.run(["docker", "image", "inspect", img], capture_output=True)
            if r.returncode != 0:
                raise unittest.SkipTest(f"{img} が手元に無い（scripts/build_push.sh でビルドする）")
        cls.tmp = tempfile.TemporaryDirectory()
        cls.d = Path(cls.tmp.name)
        d = cls.d
        cls.data, solo, refilter = fc.run_fastq_counts(d, (EXPECTED,))
        if solo.returncode != 0 or refilter[EXPECTED].returncode != 0:
            raise AssertionError("fastq_counts の合成テストの段階で止まりました: "
                                 + (solo.stdout + solo.stderr + refilter.get(EXPECTED, solo).stderr)[-3000:])
        solo_dir = fc.LONG_WORK
        cf_dir = f"/data/work_cf{EXPECTED}"
        with tarfile.open(d / fc.LONG_WORK[len("/data/"):] / f"{SAMPLE}.Solo.out.tar.gz", "r:gz") as t:
            cls.files = {m.name: t.extractfile(m).read() for m in t.getmembers() if m.isfile()}

        # 合成の公開 h5ad
        rng = random.Random(20261121)
        wl, cells, empties = cls.data["whitelist"], cls.data["cells"], cls.data["empties"]
        last = wl[-1]
        others = [c for c in cells if c != last]
        used = set(cells) | set(empties)
        no_reads = next(b for b in wl if b not in used)
        cls.pub_cells = rng.sample(others, 29) + [last] + rng.sample(empties, 2) + [no_reads]
        cls.pub_genes = [g[1] for g in fc.GENES] + ["Gfake"]
        expect = cls.data["expect"]
        sp_, un_ = [], []
        for bc in cls.pub_cells:
            sp_.append([expect.get((bc, g[0], "junction"), 0) + expect.get((bc, g[0], "exon"), 0) for g in fc.GENES] + [2])
            un_.append([expect.get((bc, g[0], "intron"), 0) for g in fc.GENES] + [1])
        cls.pub_s, cls.pub_u = sp_, un_
        (d / "pub").mkdir()
        (d / "pub" / "spec.json").write_text(json.dumps(
            {"cells": cls.pub_cells, "genes": cls.pub_genes, "spliced": sp_, "unspliced": un_}))
        (d / "pub" / "make.py").write_text(MAKE_PUBLISHED)
        (d / "pub" / "dump.py").write_text(DUMP_H5AD)
        r = scvelo_run(d, "/data/pub", ["python", "-I", "/data/pub/make.py", "/data/pub/spec.json", "/data/pub/published.h5ad"])
        if r.returncode != 0:
            raise AssertionError("合成の公開 h5ad を作れません: " + (r.stdout + r.stderr)[-2000:])

        # fastq_compare の3つのタスク（作業ディレクトリは別々。前のタスクの出力は /data の下のパスで渡す）
        cls.work = {}
        cls.res = {}
        for task in ("to_anndata", "qc", "compare_published"):
            w = f"{LONG_WORK}/{task}"
            (d / w[len("/data/"):]).mkdir(parents=True)
            cls.work[task] = d / w[len("/data/"):]
        wa = f"{LONG_WORK}/to_anndata"
        values = {
            "to_anndata": {"sample_id": SAMPLE, "solo_out_tar": f"{solo_dir}/{SAMPLE}.Solo.out.tar.gz",
                           "refiltered_barcodes": f"{cf_dir}/{SAMPLE}.Gene.refiltered_{EXPECTED}.barcodes.tsv",
                           "label_filtered": L3, "label_refiltered": L10},
            "qc": {"sample_id": SAMPLE, "raw_barcodes": f"{wa}/{SAMPLE}.raw_barcodes.tsv.gz",
                   "to_anndata_info": f"{wa}/{SAMPLE}.to_anndata.json", "published_h5ad": "/data/pub/published.h5ad",
                   "log_final": f"{solo_dir}/{SAMPLE}.Log.final.out", "gene_summary": f"{solo_dir}/{SAMPLE}.Gene.Summary.csv",
                   "velocyto_summary": f"{solo_dir}/{SAMPLE}.Velocyto.Summary.csv"},
            "compare_published": {"geo_id": "GSE0", "sample_id": SAMPLE, "published_h5ad": "/data/pub/published.h5ad",
                                  "h5ad_filtered": f"{wa}/{SAMPLE}.starsolo.{L3}.h5ad",
                                  "h5ad_refiltered": f"{wa}/{SAMPLE}.starsolo.{L10}.h5ad",
                                  "label_filtered": L3, "label_refiltered": L10,
                                  "gtf_gz": "/data/genes.gtf.gz", "gene_biotypes": ["protein_coding"],
                                  "container_scvelo": f"{FAKE_REGISTRY}/rnavelocity/scvelo:test",
                                  "container_scvelo_digest": "sha256:" + "0" * 64},
        }
        for task, v in values.items():
            cls.res[task] = scvelo_run(d, f"{LONG_WORK}/{task}", ["bash", "-c", fc.render(task_command(task), v)])
            if cls.res[task].returncode != 0:
                break
        if cls.res["to_anndata"].returncode == 0:
            cls.setup_velocity_input(values)
            cls.setup_annotated_input(values)
            cls.setup_author_cells(values, others, last, empties, no_reads)

    @classmethod
    def setup_author_cells(cls, values, others, last, empties, no_reads):
        """fastq_compare 版4：2つ目の細胞セットに著者の細胞のバーコード（cell_set_label = author_cells）を渡す。
        著者の細胞は、合成した細胞 10 個 ＋ cell_filter の判定から落ちる最後のバーコード ＋ 空の液滴 2 個 ＋ リードの無いホワイトリストのバーコード。
        raw の barcodes.tsv に無いバーコードがあれば止まる。"""
        d = cls.d
        rng = random.Random(1124)
        cls.author_bcs = rng.sample(others, 10) + [last] + rng.sample(empties, 2) + [no_reads]
        (d / "author").mkdir()
        (d / "author" / "barcodes.tsv").write_text("".join(b + "\n" for b in cls.author_bcs))
        wl = set(cls.data["whitelist"])
        outside = next(b for b in ("ACGT" * 4, "TGCA" * 4, "GATC" * 4) if b not in wl)
        (d / "author" / "bad.tsv").write_text("".join(b + "\n" for b in cls.author_bcs[:3] + [outside]))
        for key, bc_file in (("to_anndata_author", "/data/author/barcodes.tsv"), ("to_anndata_author_bad", "/data/author/bad.tsv")):
            w = f"{LONG_WORK}/{key}"
            (d / w[len("/data/"):]).mkdir(parents=True)
            cls.work[key] = d / w[len("/data/"):]
            v = {**values["to_anndata"], "refiltered_barcodes": bc_file, "label_refiltered": LA}
            cls.res[key] = scvelo_run(d, w, ["bash", "-c", fc.render(task_command("to_anndata"), v)])

    @classmethod
    def run_annotated(cls, key, values):
        """fastq_annotated_input の annotated_input を通す（write_lines は手元のファイルに置き換える）。"""
        d = cls.d
        w = f"{LONG_WORK}/{key}"
        wd = d / w[len("/data/"):]
        wd.mkdir(parents=True)
        cls.work[key] = wd
        cmd = task_command("annotated_input", WDL_AI)
        for arr in ("sample_filter", "color_column", "starsolo_h5ads", "starsolo_samples", "cell_id_map"):
            (wd.parent / f"{key}.{arr}.txt").write_text("".join(x + "\n" for x in values[arr]))
            cmd = cmd.replace(f"~{{write_lines({arr})}}", f"{w.rsplit('/', 1)[0]}/{key}.{arr}.txt")
        cls.res[key] = scvelo_run(d, w, ["bash", "-c", fc.render(cmd, values)])

    @classmethod
    def setup_annotated_input(cls, values):
        """本番の経路：to_anndata の h5ad（cell_filter の細胞セット）と、Seurat から取り出した形の細胞型アノテーションの CSV から velocity の入力を作り、
        velocity_downstream の prepare に通す。qc を公開 h5ad 無しでも通す。"""
        d = cls.d
        # qc（公開 h5ad 無し。本番の fastq_compare 版3）
        w = f"{LONG_WORK}/qc_nopub"
        (d / w[len("/data/"):]).mkdir(parents=True)
        cls.work["qc_nopub"] = d / w[len("/data/"):]
        cls.res["qc_nopub"] = scvelo_run(d, w, ["bash", "-c", fc.render(task_command("qc"),
                                                                         {**values["qc"], "published_h5ad": None})])
        # 細胞型アノテーションの CSV：試料 S2 の細胞（cell_filter の細胞セットから 20 個 ＋ 細胞セットに無いバーコード 1 個）と、別の試料 S1 の行（sample_filter で除く）。
        # 細胞 ID は Seurat で試料を合わせた形（<試料>_<バーコード>-1）
        rng = random.Random(1122)
        f10 = fc.read_tsv_col((d / f"work_cf{EXPECTED}" / f"{SAMPLE}.Gene.refiltered_{EXPECTED}.barcodes.tsv").read_bytes())
        cls.a_cells = rng.sample([b[:16] for b in f10], 20)
        cls.a_missing = cls.data["whitelist"][-1][:16]   # cell_filter の判定から落ちるバーコード
        cats = ["neoblast", "gut", "tegument 1"]
        color = {"neoblast": "#aa0000", "gut": "#00aa00", "tegument 1": "#0000aa"}
        rows = []
        for i, bc in enumerate(cls.a_cells + [cls.a_missing]):
            lab = cats[i % 3]
            rows.append({"cell": f"S2_{bc}-1", "orig.ident": "S2", "cluster": lab, "seurat_clusters": str(i % 3),
                         "UMAP_1": f"{i * 0.5:.3f}", "UMAP_2": f"{-i * 0.25:.3f}", "color": color[lab]})
        for bc in rng.sample([b[:16] for b in f10], 5):
            rows.append({"cell": f"S1_{bc}-1", "orig.ident": "S1", "cluster": "gut", "seurat_clusters": "1",
                         "UMAP_1": "9", "UMAP_2": "9", "color": "#00aa00"})
        cls.a_rows = rows
        (d / "ann").mkdir()
        with open(d / "ann" / "labels.csv", "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
        v = {"geo_id": "GSE0", "sample_id": "GSM0", "name": AI_NAME,
             "starsolo_h5ads": [values["compare_published"]["h5ad_refiltered"]], "starsolo_samples": [], "cell_id_map": [],
             "cell_id_map_column": "cell_id", "annotation_csv": "/data/ann/labels.csv",
             "cell_id_column": "cell", "cell_id_regex": "^S2_(?P<barcode>[ACGTN]{16})-1$", "sample_filter": ["orig.ident=S2"],
             "label_column": "cluster", "embedding_columns": ["UMAP_1", "UMAP_2"], "embedding_key": "X_umap",
             "color_column": ["color"], "max_missing_fraction": 0.1, "x_source": "spliced",
             "container_scvelo": f"{FAKE_REGISTRY}/rnavelocity/scvelo:test", "container_scvelo_digest": "sha256:" + "0" * 64}
        cls.a_values = v
        cls.run_annotated("annotated_input", v)
        # 止まる場合：細胞セットに無い細胞の割合（1/21）が上限を超える、試料で絞らずに重複が出る（正規表現も S1 に合わない）
        cls.run_annotated("annotated_input_missing", {**v, "max_missing_fraction": 0.01})
        cls.run_annotated("annotated_input_nofilter", {**v, "sample_filter": [],
                                                       "cell_id_regex": "^S[12]_(?P<barcode>[ACGTN]{16})-1$"})
        cls.setup_merged(v, f10)
        if cls.res["annotated_input"].returncode != 0:
            return
        w = f"{LONG_WORK}/prepare_ai"
        wd = d / w[len("/data/"):]
        wd.mkdir(parents=True)
        cls.work["prepare_ai"] = wd
        cfg = {"geo_id": AI_NAME, "label_column": "cluster", "annotation_cell_id": None, "cell_id_slice": [],
               "label_color_column": None, "label_palette": "data", "latent_time_root": "neoblast", "subset": None,
               "preprocess": {"min_shared_counts": 1, "n_top_genes": 3, "n_pcs": 2, "n_neighbors": 3},
               "embeddings": [{"basis": "umap", "from": "obsm", "key": "X_umap", "role": "primary"}],
               "expected_transitions": {"label_column": "cluster", "pairs": [["neoblast", "gut"]], "caution": []},
               "sources": {"preprocess": "test", "embeddings": "test", "expected_transitions": "test"}}
        (wd.parent / "config_ai.json").write_text(json.dumps(cfg) + "\n")
        (wd.parent / "inspect_ai.json").write_text(json.dumps({"has_spliced": True, "has_unspliced": True}))
        cmd = task_command("prepare", WDL_DS)
        cmd = (cmd.replace("~{spec.analysis_config}", f"{LONG_WORK}/config_ai.json")
                  .replace("~{spec.matrix}", f"{LONG_WORK}/annotated_input/{AI_NAME}.h5ad")
                  .replace("~{spec.matrix_format}", "h5ad").replace("~{annotation_arg}", "")
                  .replace("~{inspect_summary}", f"{LONG_WORK}/inspect_ai.json").replace("~{spec.geo_id}", AI_NAME))
        cls.res["prepare_ai"] = scvelo_run(d, w, ["bash", "-c", cmd])

    @classmethod
    def setup_merged(cls, v, f10):
        """版3：同じ h5ad を試料 P1・P2 として渡し、細胞 ID の表（sample_id・cell_barcode・well_id）でまとめる。
        P1 のバーコード i 番目 → P1_W<i>、P2 → P2_W<i>（同じバーコードが別の細胞になる）。細胞型アノテーションの CSV は P1 の 6 個・P2 の 6 個
        （うち 3 個は P1 と同じバーコード）＋ 表に無い細胞 ID 1 個。"""
        d = cls.d
        bcs = [b[:16] for b in f10]
        rows = ["sample_id\tcell_barcode\twell_id\tlibrary"]
        for pool in ("P1", "P2"):
            rows += [f"{pool}\t{b}\t{pool}_W{i:03d}\t{pool}_L" for i, b in enumerate(bcs)]
        (d / "ann" / "map.tsv").write_text("\n".join(rows) + "\n")
        # 表に無いバーコードがある（P2 の最後のバーコードを落とす）
        (d / "ann" / "map_short.tsv").write_text("\n".join(rows[:-1]) + "\n")
        # まとめると細胞 ID が重なる（P2 の細胞 ID を P1 と同じにする）
        dup = rows[:1] + [r.replace("P2_W", "P1_W") if r.startswith("P2\t") else r for r in rows[1:]]
        (d / "ann" / "map_dup.tsv").write_text("\n".join(dup) + "\n")
        rng = random.Random(1125)
        i1 = rng.sample(range(len(bcs)), 6)
        i2 = i1[:3] + rng.sample([i for i in range(len(bcs)) if i not in i1], 3)
        cats = ["Progenitor", "Neural 1"]
        arows = []
        for pool, idx in (("P1", i1), ("P2", i2)):
            for k, i in enumerate(idx):
                arows.append({"Well_ID": f"{pool}_W{i:03d}", "Library_identifier": f"{pool}_L", "broad_cluster": cats[k % 2],
                              "reporter_color_status": ("green cell", "red cell")[k % 2], "umap_1": f"{k}", "umap_2": f"{-k}"})
        arows.append({"Well_ID": "P2_W999", "Library_identifier": "P2_L", "broad_cluster": "Neural 1",
                      "reporter_color_status": "NA", "umap_1": "0", "umap_2": "0"})
        cls.m_rows, cls.m_idx = arows, {"P1": i1, "P2": i2}
        with open(d / "ann" / "merged.csv", "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(arows[0]))
            wr.writeheader()
            wr.writerows(arows)
        h = v["starsolo_h5ads"][0]
        mv = {**v, "name": "GSE0_M", "starsolo_h5ads": [h, h], "starsolo_samples": ["P1", "P2"],
              "cell_id_map": ["/data/ann/map.tsv"], "cell_id_map_column": "well_id", "annotation_csv": "/data/ann/merged.csv",
              "cell_id_column": "Well_ID", "sample_filter": [], "label_column": "broad_cluster",
              "embedding_columns": ["umap_1", "umap_2"], "color_column": []}
        cls.m_values = mv
        cls.run_annotated("annotated_merged", mv)
        cls.run_annotated("annotated_merged_short", {**mv, "cell_id_map": ["/data/ann/map_short.tsv"]})
        cls.run_annotated("annotated_merged_dup", {**mv, "cell_id_map": ["/data/ann/map_dup.tsv"]})
        cls.run_annotated("annotated_merged_nomap", {**mv, "cell_id_map": []})
        # GSE229578 の形：10x の3時点（Day4・Day6・Day8）を、細胞 ID = バーコード ＋ -1/-2/-3（cellranger aggr の順）でまとめる。
        # 著者の埋め込みが無いので embedding_columns は空（obsm に入れない。velocity_batch で作り直す）
        rows = ["sample_id\tcell_barcode\tcell_id"]
        for k, day in enumerate(("Day4", "Day6", "Day8"), 1):
            rows += [f"{day}\t{b}\t{b}-{k}" for b in bcs]
        (d / "ann" / "map_10x.tsv").write_text("\n".join(rows) + "\n")
        trows = []
        for k, day in enumerate(("Day4", "Day6", "Day8"), 1):
            for j, i in enumerate(rng.sample(range(len(bcs)), 4)):
                trows.append({"cell": f"{bcs[i]}-{k}", "sample": f"W3_SEM_{day}", "cell curated annotation": cats[j % 2]})
        cls.t_rows = trows
        with open(d / "ann" / "days.csv", "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(trows[0]))
            wr.writeheader()
            wr.writerows(trows)
        cls.run_annotated("annotated_days", {**mv, "name": "GSE0_D", "starsolo_h5ads": [h, h, h],
                                             "starsolo_samples": ["Day4", "Day6", "Day8"],
                                             "cell_id_map": ["/data/ann/map_10x.tsv"], "cell_id_map_column": "cell_id",
                                             "annotation_csv": "/data/ann/days.csv", "cell_id_column": "cell",
                                             "label_column": "cell curated annotation", "embedding_columns": []})

    @classmethod
    def setup_velocity_input(cls, values):
        """fastq_velocity_input の velocity_input を、cell_filter の細胞セットの h5ad と合成の公開 h5ad（B 用）で通し、
        その出力を velocity_downstream の prepare に通す。あわせて、公開 h5ad に STARsolo に無い細胞・遺伝子があると止まることを確かめる。"""
        d = cls.d
        rng = random.Random(1121)
        f10 = fc.read_tsv_col((d / f"work_cf{EXPECTED}" / f"{SAMPLE}.Gene.refiltered_{EXPECTED}.barcodes.tsv").read_bytes())
        cls.b_cells = rng.sample([b[:16] for b in f10], 24)
        cls.b_genes = [g[1] for g in reversed(fc.GENES)]
        cats = ["Ductal", "Beta", "Alpha"]
        clusters = [cats[i % 3] for i in range(len(cls.b_cells))]
        n = len(cls.b_cells)
        spec = {"cells": cls.b_cells, "genes": cls.b_genes, "categories": cats, "clusters": clusters,
                "coarse": ["A" if c == "Ductal" else "B" for c in clusters],
                "spliced": [[1 + (i + j) % 3 for j in range(3)] for i in range(n)],
                "unspliced": [[(i * j) % 2 for j in range(3)] for i in range(n)],
                "umap": [[float(i), float(-i)] for i in range(n)], "colors": ["#aa0000", "#00aa00", "#0000aa"]}
        cls.b_spec = spec
        (d / "pub" / "spec_b.json").write_text(json.dumps(spec))
        (d / "pub" / "make_b.py").write_text(MAKE_PUBLISHED_B)
        (d / "pub" / "dump_vi.py").write_text(DUMP_VI)
        # 止まることを確かめる用：STARsolo の細胞セットに無いバーコード（ホワイトリストの最後。cell_filter の判定から落ちる）を1つ足したもの
        bad = copy.deepcopy(spec)
        bad["cells"].append(cls.data["whitelist"][-1][:16])
        for k, v in (("clusters", "Beta"), ("coarse", "B")):
            bad[k].append(v)
        for k in ("spliced", "unspliced"):
            bad[k].append([1, 1, 1])
        bad["umap"].append([0.0, 0.0])
        (d / "pub" / "spec_b_bad.json").write_text(json.dumps(bad))
        for sp_name, h5 in (("spec_b", "published_b"), ("spec_b_bad", "published_b_bad")):
            r = scvelo_run(d, "/data/pub", ["python", "-I", "/data/pub/make_b.py", f"/data/pub/{sp_name}.json",
                                            f"/data/pub/{h5}.h5ad"])
            if r.returncode != 0:
                raise AssertionError("合成の公開 h5ad（B 用）を作れません: " + (r.stdout + r.stderr)[-2000:])
        v = {"geo_id": "GSE0", "sample_id": SAMPLE, "name": VI_NAME,
             "starsolo_h5ad": values["compare_published"]["h5ad_refiltered"], "published_h5ad": "/data/pub/published_b.h5ad",
             "gtf_gz": "/data/genes.gtf.gz", "gene_biotypes": ["protein_coding"], "label_column": "clusters",
             "obsm_keys": ["X_umap"], "x_source": "spliced", "container_scvelo": f"{FAKE_REGISTRY}/rnavelocity/scvelo:test",
             "container_scvelo_digest": "sha256:" + "0" * 64}
        for key, pub in (("velocity_input", "/data/pub/published_b.h5ad"), ("velocity_input_bad", "/data/pub/published_b_bad.h5ad")):
            w = f"{LONG_WORK}/{key}"
            (d / w[len("/data/"):]).mkdir(parents=True)
            cls.work[key] = d / w[len("/data/"):]
            cls.res[key] = scvelo_run(d, w, ["bash", "-c", fc.render(task_command("velocity_input", WDL_VI),
                                                                       {**v, "published_h5ad": pub})])
        if cls.res["velocity_input"].returncode != 0:
            return
        # velocity_downstream の prepare（解析条件は A の形。データ確認の summary.json は必要な2項目だけ）
        w = f"{LONG_WORK}/prepare"
        wd = d / w[len("/data/"):]
        wd.mkdir(parents=True)
        cls.work["prepare"] = wd
        cfg = {"geo_id": VI_NAME, "label_column": "clusters", "annotation_cell_id": None, "cell_id_slice": [],
               "label_color_column": None, "label_palette": "data", "latent_time_root": None, "subset": None,
               "preprocess": {"min_shared_counts": 1, "n_top_genes": 3, "n_pcs": 2, "n_neighbors": 3},
               "embeddings": [{"basis": "umap", "from": "obsm", "key": "X_umap", "role": "primary"}],
               "expected_transitions": {"label_column": "clusters", "pairs": [["Ductal", "Alpha"]], "caution": []},
               "sources": {"preprocess": "test", "embeddings": "test", "expected_transitions": "test"}}
        (wd.parent / "config.json").write_text(json.dumps(cfg) + "\n")
        (wd.parent / "inspect.json").write_text(json.dumps({"has_spliced": True, "has_unspliced": True}))
        cmd = task_command("prepare", WDL_DS)
        cmd = (cmd.replace("~{spec.analysis_config}", f"{LONG_WORK}/config.json")
                  .replace("~{spec.matrix}", f"{w.rsplit('/', 1)[0]}/velocity_input/{VI_NAME}.h5ad")
                  .replace("~{spec.matrix_format}", "h5ad").replace("~{annotation_arg}", "")
                  .replace("~{inspect_summary}", f"{LONG_WORK}/inspect.json").replace("~{spec.geo_id}", VI_NAME))
        cls.res["prepare"] = scvelo_run(d, w, ["bash", "-c", cmd])

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def ok(self, task):
        r = self.res.get(task)
        self.assertIsNotNone(r, f"{task} は前のタスクが止まったので実行していません")
        self.assertEqual(r.returncode, 0, (r.stdout + r.stderr)[-4000:])
        self.assertNotIn("警告", r.stderr)
        self.assertNotIn("Traceback", r.stderr)

    def json_of(self, task, name):
        return json.loads((self.work[task] / name).read_text(encoding="utf-8"))

    def dump(self, label):
        r = scvelo_run(self.d, "/data/pub", ["python", "-I", "/data/pub/dump.py",
                                             f"{LONG_WORK}/to_anndata/{SAMPLE}.starsolo.{label}.h5ad"])
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        return json.loads(r.stdout.strip().splitlines()[-1])

    def cell_sets(self):
        f3 = sorted(fc.read_tsv_col(self.files["Solo.out/Gene/filtered/barcodes.tsv"]))
        f10 = sorted(fc.read_tsv_col((self.d / f"work_cf{EXPECTED}" / f"{SAMPLE}.Gene.refiltered_{EXPECTED}.barcodes.tsv").read_bytes()))
        return {L3: f3, L10: f10}

    # ------------------------------------------------------------ to_anndata

    def test_to_anndata_outputs(self):
        self.ok("to_anndata")
        names = sorted(p.name for p in self.work["to_anndata"].iterdir())
        self.assertEqual(names, sorted([f"{SAMPLE}.starsolo.{L3}.h5ad", f"{SAMPLE}.starsolo.{L10}.h5ad",
                                        f"{SAMPLE}.raw_barcodes.tsv.gz", f"{SAMPLE}.to_anndata.json"]))

    def test_to_anndata_h5ad(self):
        self.ok("to_anndata")
        gene_cell, _ = read_raw(self.files, "Gene", "matrix.mtx")
        velo = {k: read_raw(self.files, "Velocyto", f"{k}.mtx")[0] for k in ("spliced", "unspliced", "ambiguous")}
        sets = self.cell_sets()
        # 細胞セットの細胞：filtered は合成した細胞 40 個、cell_filter は UMI のあるバーコード（最後の列を除く）
        self.assertEqual(sets[L3], sorted(self.data["cells"]))
        self.assertNotIn(self.data["whitelist"][-1], sets[L10])
        for label, bcs in sets.items():
            with self.subTest(label=label):
                h = self.dump(label)
                self.assertEqual(h["shape"], [len(bcs), len(fc.GENES)])
                self.assertEqual(h["uns_cell_set"], label)
                self.assertEqual(sorted(h["obs_names"]), bcs)
                self.assertTrue(all(len(x) == 16 for x in h["obs_names"]))
                self.assertEqual(h["barcode"], h["obs_names"])
                self.assertEqual(h["var_names"], sorted(g[0] for g in fc.GENES))
                self.assertEqual(dict(zip(h["var_names"], h["gene_symbols"])), {g[0]: g[1] for g in fc.GENES})
                self.assertIn("feature_types", h["var_columns"])
                self.assertEqual(h["layers"], ["ambiguous", "spliced", "unspliced"])
                self.assertEqual(h["X_dtype"], "float32")
                for i, bc in enumerate(h["obs_names"]):
                    self.assertEqual(h["X"][i], gene_cell.get(bc, 0))
                    for k in ("spliced", "unspliced", "ambiguous"):
                        self.assertEqual(h[k][i], velo[k].get(bc, 0), (k, bc))
                for c in ("n_umi_gene", "n_spliced", "n_unspliced", "n_ambiguous"):
                    self.assertIn(c, h["obs_columns"])

    def test_to_anndata_info(self):
        self.ok("to_anndata")
        info = self.json_of("to_anndata", f"{SAMPLE}.to_anndata.json")
        self.assertEqual(info["n_genes"], len(fc.GENES))
        self.assertEqual(info["n_raw_barcodes"], fc.N_WHITELIST)
        self.assertEqual(info["last_raw_barcode"], self.data["whitelist"][-1])
        gene_cell, _ = read_raw(self.files, "Gene", "matrix.mtx")
        self.assertEqual(info["matrices"]["X"]["total"], sum(gene_cell.values()))
        self.assertTrue(all(m["all_integer"] for m in info["matrices"].values()))
        self.assertEqual({s["label"]: s["n_cells"] for s in info["cell_sets"]},
                         {k: len(v) for k, v in self.cell_sets().items()})
        self.assertTrue(info["velocyto_filtered"][L3]["same_barcodes"])
        self.assertFalse(info["velocyto_filtered"][L10]["same_barcodes"])
        # raw の表：数のあるバーコードと細胞セットの印
        with gzip.open(self.work["to_anndata"] / f"{SAMPLE}.raw_barcodes.tsv.gz", "rt") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(list(rows[0].keys()), ["barcode", "gene_umis", "spliced", "unspliced", "ambiguous",
                                                f"in_{L3}", f"in_{L10}"])
        tab = {r["barcode"]: r for r in rows}
        self.assertEqual(len(tab), info["n_raw_barcodes_any_count"])
        sets = self.cell_sets()
        for label, bcs in sets.items():
            self.assertEqual(sorted(b for b, r in tab.items() if r[f"in_{label}"] == "1"), bcs)
        for bc, v in gene_cell.items():
            self.assertEqual(float(tab[bc]["gene_umis"]), v)

    # ------------------------------------------------------------ qc

    def test_qc(self):
        self.ok("qc")
        q = self.json_of("qc", f"{SAMPLE}.qc.json")
        pc = q["published_cells"]
        self.assertEqual(pc["n_cells"], 33)
        # リードの無いバーコードだけが raw で 0
        self.assertEqual(pc["n_raw_gene_umi_ge1"], 32)
        self.assertEqual(pc["n_raw_zero_or_absent"], 1)
        self.assertTrue(pc["last_raw_barcode_is_published_cell"])
        # expected_3000：合成した細胞 30 個（最後のバーコードを含む）。expected_10000：最後のバーコードが落ち、空の液滴 2 個が入る
        self.assertEqual(q["cell_sets"][L3]["n_published_cells_in_set"], 30)
        self.assertEqual(q["cell_sets"][L10]["n_published_cells_in_set"], 31)
        self.assertEqual(q["cell_sets"][L3]["n_cells"], fc.N_CELLS)
        velo = {k: read_raw(self.files, "Velocyto", f"{k}.mtx")[0] for k in ("spliced", "unspliced", "ambiguous")}
        raw = q["counts"]["raw_all_barcodes"]
        for k in velo:
            self.assertEqual(raw[k], sum(velo[k].values()))
        self.assertTrue(raw["matches_matrix_totals"])
        s, u, a = raw["spliced"], raw["unspliced"], raw["ambiguous"]
        self.assertAlmostEqual(raw["unspliced_fraction"], u / (s + u))
        self.assertAlmostEqual(raw["fraction_of_total"]["ambiguous"], a / (s + u + a))
        cells = set(self.data["cells"])
        self.assertEqual(q["counts"][L3]["spliced"], sum(v for b, v in velo["spliced"].items() if b in cells))
        self.assertIn("Uniquely mapped reads %", q["star"]["log_final"])
        self.assertEqual(q["star"]["Gene_summary"]["Estimated Number of Cells"], fc.N_CELLS)
        self.assertIn("Velocyto_summary", q["star"])

    # ------------------------------------------------------------ compare_published

    def test_compare_outputs(self):
        self.ok("compare_published")
        names = sorted(p.name for p in self.work["compare_published"].iterdir())
        want = [f"{SAMPLE}.compare.json", f"{SAMPLE}.compare.tsv", f"{SAMPLE}.compare.genes_only.tsv"]
        for label in (L3, L10):
            want += [f"{SAMPLE}.compare.{label}.{x}" for x in
                     ("scatter.png", "unspliced_fraction.png", "cells.tsv.gz", "genes.tsv.gz")]
        self.assertEqual(names, sorted(want))
        for n in names:
            if n.endswith(".png"):
                self.assertEqual((self.work["compare_published"] / n).read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

    def test_compare_metrics(self):
        self.ok("compare_published")
        c = self.json_of("compare_published", f"{SAMPLE}.compare.json")
        self.assertEqual((c["geo_id"], c["sample_id"]), ("GSE0", SAMPLE))
        gm = c["gene_mapping"]
        self.assertEqual(gm["n_gtf_genes"], len(fc.GENES))
        self.assertEqual(gm["n_mapped"], len(fc.GENES))
        self.assertFalse(gm["published_names_equal_gtf_order"])   # Gfake があるので一致しない
        # 公開の unspliced の割合（Gfake を含む全体）
        s = sum(map(sum, self.pub_s))
        u = sum(map(sum, self.pub_u))
        self.assertAlmostEqual(c["published"]["counts"]["unspliced_fraction"], u / (s + u))
        self.assertEqual(c["container"]["uri"], "<ECR_REGISTRY>/rnavelocity/scvelo:test")
        self.assertNotIn(FAKE_REGISTRY, (self.work["compare_published"] / f"{SAMPLE}.compare.json").read_text())
        velo = {k: read_raw(self.files, "Velocyto", f"{k}.mtx")[0] for k in ("spliced", "unspliced")}
        n_common = {L3: 30, L10: 31}
        for label, bcs in self.cell_sets().items():
            with self.subTest(label=label):
                b = c["cell_sets"][label]
                self.assertEqual(b["cells"]["n_common"], n_common[label])
                self.assertEqual(b["cells"]["n_published"], 33)
                self.assertEqual(b["cells"]["n_starsolo"], len(bcs))
                self.assertEqual(b["genes"]["n_common"], len(fc.GENES))
                self.assertEqual(b["genes"]["n_published_only"], 1)
                self.assertEqual(b["genes"]["n_starsolo_only"], 0)
                self.assertTrue(b["genes"]["starsolo_ids_equal_gtf_ids"])
                common = [x for x in self.pub_cells if x in set(bcs)]
                # 共通の細胞 × 共通の遺伝子（Gfake を除く）の合計
                ps = sum(sum(self.pub_s[self.pub_cells.index(x)][:3]) for x in common)
                pu = sum(sum(self.pub_u[self.pub_cells.index(x)][:3]) for x in common)
                self.assertEqual(b["common"]["published"]["counts"]["spliced"], ps)
                self.assertEqual(b["common"]["published"]["counts"]["unspliced"], pu)
                self.assertEqual(b["common"]["starsolo"]["counts"]["spliced"], sum(velo["spliced"].get(x, 0) for x in common))
                self.assertEqual(b["common"]["starsolo"]["counts"]["unspliced"], sum(velo["unspliced"].get(x, 0) for x in common))
                # unspliced はイントロンにかかるリードと一致するので、細胞ごと・遺伝子ごとの unspliced の相関は 1
                for scope in ("per_cell_total_correlation", "per_gene_total_correlation"):
                    self.assertAlmostEqual(b["common"][scope]["unspliced"]["pearson"], 1.0, places=6)
                    self.assertIsNotNone(b["common"][scope]["spliced"]["spearman"])
        with open(self.work["compare_published"] / f"{SAMPLE}.compare.tsv") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(list(rows[0].keys()), ["cell_set", "measure", "value"])
        got = {(r["cell_set"], r["measure"]): r["value"] for r in rows}
        self.assertEqual(got[(L10, "n_cells_common")], "31")
        self.assertIn((L3, "per_gene_total_correlation.spliced.spearman"), got)
        with open(self.work["compare_published"] / f"{SAMPLE}.compare.genes_only.tsv") as f:
            only = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual([(r["kind"], r["gene_name"]) for r in only], [("published_only_unmapped_name", "Gfake")])
        with gzip.open(self.work["compare_published"] / f"{SAMPLE}.compare.{L10}.cells.tsv.gz", "rt") as f:
            self.assertEqual(len(list(csv.DictReader(f, delimiter="\t"))), 31)


    # ------------------------------------------------------------ fastq_velocity_input

    def test_velocity_input_outputs(self):
        self.ok("velocity_input")
        names = sorted(p.name for p in self.work["velocity_input"].iterdir())
        self.assertEqual(names, sorted([f"{VI_NAME}.h5ad", f"{VI_NAME}.velocity_input.json",
                                        f"{VI_NAME}.unspliced_fraction_by_clusters.tsv",
                                        f"{VI_NAME}.unspliced_fraction_by_clusters.png"]))
        png = (self.work["velocity_input"] / f"{VI_NAME}.unspliced_fraction_by_clusters.png").read_bytes()
        self.assertEqual(png[:8], b"\x89PNG\r\n\x1a\n")

    def test_velocity_input_h5ad(self):
        self.ok("velocity_input")
        r = scvelo_run(self.d, "/data/pub", ["python", "-I", "/data/pub/dump_vi.py",
                                             f"{LONG_WORK}/velocity_input/{VI_NAME}.h5ad"])
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        h = json.loads(r.stdout.strip().splitlines()[-1])
        spec = self.b_spec
        # 細胞・遺伝子は公開 h5ad の並び。遺伝子名は公開の名前、ID は GTF から
        self.assertEqual(h["shape"], [len(self.b_cells), 3])
        self.assertEqual(h["obs_names"], self.b_cells)
        self.assertEqual(h["var_names"], self.b_genes)
        sym2id = {g[1]: g[0] for g in fc.GENES}
        self.assertEqual(h["gene_ids"], [sym2id[n] for n in self.b_genes])
        # obs・obsm・uns は公開 h5ad から
        self.assertEqual(h["clusters"], spec["clusters"])
        self.assertEqual(h["categories"], spec["categories"])
        self.assertEqual(h["clusters_colors"], spec["colors"])
        self.assertIn("clusters_coarse_colors", h["uns"])
        self.assertEqual(h["obsm"], ["X_umap"])
        self.assertEqual(h["umap"], spec["umap"])
        for c in ("clusters", "clusters_coarse", "S_score", "starsolo_n_umi_gene", "starsolo_n_unspliced"):
            self.assertIn(c, h["obs_columns"])
        self.assertEqual(h["layers"], ["ambiguous", "gene", "spliced", "unspliced"])
        self.assertEqual(h["X_dtype"], "float32")
        # 数の値は STARsolo のまま（Solo.out の raw の行列と一致）。X は spliced（既定）、Gene は layers の gene
        gene_cell, _ = read_raw(self.files, "Gene", "matrix.mtx")
        velo = {k: read_raw(self.files, "Velocyto", f"{k}.mtx") for k in ("spliced", "unspliced", "ambiguous")}
        full = {b[:16]: b for b in velo["spliced"][0]} | {b[:16]: b for b in gene_cell}
        for i, c in enumerate(self.b_cells):
            bc = full.get(c, c)
            self.assertEqual(h["X"][i], velo["spliced"][0].get(bc, 0))
            self.assertEqual(h["gene"][i], gene_cell.get(bc, 0))
            for k in velo:
                self.assertEqual(h[k][i], velo[k][0].get(bc, 0), (k, c))
        want = {f"{c}|{g}": float(v) for (b, g), v in velo["unspliced"][1].items()
                for c in [b[:16]] if c in set(self.b_cells) and v != 0}
        self.assertEqual(h["cell_gene"], want)

    def test_velocity_input_info(self):
        self.ok("velocity_input")
        import hashlib
        w = self.work["velocity_input"]
        info = json.loads((w / f"{VI_NAME}.velocity_input.json").read_text(encoding="utf-8"))
        body = (w / f"{VI_NAME}.h5ad").read_bytes()
        self.assertEqual(info["h5ad_sha256"], hashlib.sha256(body).hexdigest())
        self.assertEqual(info["h5ad_size"], len(body))
        self.assertEqual((info["name"], info["geo_id"], info["sample_id"]), (VI_NAME, "GSE0", SAMPLE))
        self.assertEqual((info["n_cells"], info["n_genes"]), (len(self.b_cells), 3))
        self.assertTrue(info["published"]["x_equals_spliced"])
        self.assertEqual(info["x_source"], "spliced")
        self.assertTrue(info["output_totals"]["x_equals_spliced"])
        self.assertEqual(info["container"]["uri"], "<ECR_REGISTRY>/rnavelocity/scvelo:test")
        self.assertNotIn(FAKE_REGISTRY, (w / f"{VI_NAME}.velocity_input.json").read_text())
        self.assertEqual(info["uns_copied"], ["clusters_colors", "clusters_coarse_colors"])
        rows = info["fraction_by_label"]
        self.assertEqual(sorted(r["label"] for r in rows), sorted(self.b_spec["categories"]))
        self.assertEqual(sum(r["n_cells"] for r in rows), len(self.b_cells))
        self.assertEqual(sum(r["n_cells_below_fence"] for r in rows), info["below_fence"]["n_cells_below_fence"])
        # 公開の割合（ラベルごとの合計）
        spec = self.b_spec
        for r in rows:
            idx = [i for i, c in enumerate(spec["clusters"]) if c == r["label"]]
            ps = sum(sum(spec["spliced"][i]) for i in idx)
            pu = sum(sum(spec["unspliced"][i]) for i in idx)
            self.assertAlmostEqual(r["published_unspliced_fraction"], pu / (ps + pu))
        with open(w / f"{VI_NAME}.unspliced_fraction_by_clusters.tsv") as f:
            tab = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(len(tab), 3)
        self.assertIn("n_cells_below_fence", tab[0])

    def test_velocity_input_stops_on_missing(self):
        # 公開 h5ad に STARsolo の細胞セットに無い細胞があると止まる
        r = self.res.get("velocity_input_bad")
        self.assertIsNotNone(r)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("STARsolo の h5ad にありません", r.stderr)
        self.assertFalse((self.work["velocity_input_bad"] / f"{VI_NAME}.h5ad").exists())

    def test_velocity_input_prepare(self):
        # 作った入力が velocity_downstream の prepare を通り、色は h5ad の uns から、埋め込みは obsm から取られる
        self.ok("prepare")
        info = json.loads((self.work["prepare"] / f"{VI_NAME}.prepare.info.json").read_text(encoding="utf-8"))
        self.assertEqual(info["n_cells"], len(self.b_cells))
        self.assertEqual(info["n_genes"], 3)
        self.assertEqual(info["label_colors"]["source"], "matrix の uns の色（クラスタ名で対応づけ）")
        self.assertEqual(info["label_colors"]["colors"], dict(zip(self.b_spec["categories"], self.b_spec["colors"])))
        self.assertEqual(info["embeddings"][0]["status"], "obsm[X_umap] をそのまま使う")


    # ---------------------------------------------------------------- 著者の細胞セット（fastq_compare 版4）

    def test_workflow_cell_set_label(self):
        # 細胞セットの名前：cell_set_label を渡せばその名前、省けば版3と同じ expected_<expected_cells>
        wdl = WDL.read_text(encoding="utf-8")
        self.assertIn('String label_refiltered = select_first([cell_set_label, "expected_~{expected_cells}"])', wdl)
        self.assertRegex(re.search(r"workflow fastq_compare \{\s*input \{(.*?)\}", wdl, re.S).group(1),
                         r"\n\s*String\? cell_set_label\n")

    def test_author_cells_h5ad(self):
        self.ok("to_anndata_author")
        self.assertEqual(sorted(p.name for p in self.work["to_anndata_author"].iterdir()), sorted(
            [f"{SAMPLE}.starsolo.{L3}.h5ad", f"{SAMPLE}.starsolo.{LA}.h5ad", f"{SAMPLE}.raw_barcodes.tsv.gz",
             f"{SAMPLE}.to_anndata.json"]))
        gene_cell, _ = read_raw(self.files, "Gene", "matrix.mtx")
        velo = {k: read_raw(self.files, "Velocyto", f"{k}.mtx")[0] for k in ("spliced", "unspliced", "ambiguous")}
        r = scvelo_run(self.d, "/data/pub", ["python", "-I", "/data/pub/dump.py",
                                             f"{LONG_WORK}/to_anndata_author/{SAMPLE}.starsolo.{LA}.h5ad"])
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        h = json.loads(r.stdout.strip().splitlines()[-1])
        # 著者の細胞が全て入る（cell_filter の判定から落ちるもの・リードの無いものも）。値は raw の行列のまま
        self.assertEqual(sorted(h["obs_names"]), sorted(self.author_bcs))
        self.assertEqual(h["uns_cell_set"], LA)
        self.assertEqual(h["shape"], [len(self.author_bcs), len(fc.GENES)])
        for i, bc in enumerate(h["obs_names"]):
            self.assertEqual(h["X"][i], gene_cell.get(bc, 0))
            for k in velo:
                self.assertEqual(h[k][i], velo[k].get(bc, 0), (k, bc))
        no_reads = self.author_bcs[-1]
        self.assertEqual(h["X"][h["obs_names"].index(no_reads)], 0)
        # 1つ目の細胞セット（STARsolo の filtered）は版3と同じ
        st = self.dump(L3)
        r = scvelo_run(self.d, "/data/pub", ["python", "-I", "/data/pub/dump.py",
                                             f"{LONG_WORK}/to_anndata_author/{SAMPLE}.starsolo.{L3}.h5ad"])
        self.assertEqual(json.loads(r.stdout.strip().splitlines()[-1]), st)

    def test_author_cells_info(self):
        self.ok("to_anndata_author")
        info = self.json_of("to_anndata_author", f"{SAMPLE}.to_anndata.json")
        self.assertEqual({s["label"]: s["n_cells"] for s in info["cell_sets"]}, {L3: fc.N_CELLS, LA: len(self.author_bcs)})
        with gzip.open(self.work["to_anndata_author"] / f"{SAMPLE}.raw_barcodes.tsv.gz", "rt") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(list(rows[0].keys())[-2:], [f"in_{L3}", f"in_{LA}"])
        # raw の表には細胞セットの細胞が全て載る（リードの無いバーコードも、数 0 で）
        self.assertEqual(sorted(r["barcode"] for r in rows if r[f"in_{LA}"] == "1"), sorted(self.author_bcs))
        nr = next(r for r in rows if r["barcode"] == self.author_bcs[-1])
        self.assertEqual(float(nr["gene_umis"]), 0)

    def test_author_cells_stops_outside_raw(self):
        r = self.res.get("to_anndata_author_bad")
        self.assertIsNotNone(r)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn(f"{LA}: raw の barcodes.tsv に無いバーコードがあります（1 件", r.stderr)
        self.assertFalse((self.work["to_anndata_author_bad"] / f"{SAMPLE}.starsolo.{LA}.h5ad").exists())

    # ---------------------------------------------------------------- 本番の経路（fastq_compare 版3・fastq_annotated_input）

    def test_qc_without_published(self):
        self.ok("qc_nopub")
        q = self.json_of("qc_nopub", f"{SAMPLE}.qc.json")
        full = self.json_of("qc", f"{SAMPLE}.qc.json")
        self.assertIsNone(q["published"])
        self.assertIsNone(q["published_cells"])
        self.assertNotIn("published_cells", q["counts"])
        # 公開 h5ad に関わらない値は、公開 h5ad があるときと同じ
        self.assertEqual(q["counts"]["raw_all_barcodes"], full["counts"]["raw_all_barcodes"])
        for lab in (L3, L10):
            self.assertEqual(q["cell_sets"][lab]["n_cells"], full["cell_sets"][lab]["n_cells"])
            self.assertNotIn("n_published_cells_in_set", q["cell_sets"][lab])
            self.assertEqual(q["counts"][lab], full["counts"][lab])

    def test_annotated_input_outputs(self):
        self.ok("annotated_input")
        self.assertEqual(sorted(p.name for p in self.work["annotated_input"].iterdir()), sorted(
            [f"{AI_NAME}.h5ad", f"{AI_NAME}.annotated_input.json", f"{AI_NAME}.unspliced_fraction_by_cluster.tsv"]))

    def test_annotated_input_h5ad(self):
        self.ok("annotated_input")
        r = scvelo_run(self.d, "/data/pub", ["python", "-I", "-c", DUMP_AI, f"{LONG_WORK}/annotated_input/{AI_NAME}.h5ad"])
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        got = json.loads(r.stdout.strip().splitlines()[-1])
        rows = [x for x in self.a_rows if x["orig.ident"] == "S2" and not x["cell"].startswith(f"S2_{self.a_missing}")]
        # 細胞：細胞型アノテーションの CSV の S2 の行の並び（細胞セットに無い1個は除く）。名前はバーコード、元の ID は annotation_cell_id
        self.assertEqual(got["obs_names"], self.a_cells)
        self.assertEqual(got["annotation_cell_id"], [x["cell"] for x in rows])
        self.assertEqual(got["cluster"], [x["cluster"] for x in rows])
        self.assertEqual(got["categories"], sorted({"neoblast", "gut", "tegument 1"}))
        self.assertEqual(got["colors"], ["#00aa00", "#aa0000", "#0000aa"])   # gut, neoblast, tegument 1 の順
        self.assertEqual(got["umap"], [[float(x["UMAP_1"]), float(x["UMAP_2"])] for x in rows])
        # 遺伝子は STARsolo の全遺伝子（遺伝子 ID）。X は spliced、layers は STARsolo の値のまま
        st = self.dump(L10)
        self.assertEqual(got["var_names"], st["var_names"])
        self.assertEqual(sorted(got["layers"]), ["ambiguous", "gene", "spliced", "unspliced"])
        self.assertEqual(got["X"], got["spliced"])
        pos = {c: i for i, c in enumerate(st["obs_names"])}
        for k, sk in (("spliced", "spliced"), ("unspliced", "unspliced"), ("gene", "X")):
            self.assertEqual(got[k], [st[sk][pos[c]] for c in self.a_cells], k)
        for c in ("orig.ident", "seurat_clusters", "color", "starsolo_barcode"):
            self.assertIn(c, got["obs_columns"])
        self.assertNotIn("UMAP_1", got["obs_columns"])

    def test_annotated_input_info(self):
        self.ok("annotated_input")
        info = self.json_of("annotated_input", f"{AI_NAME}.annotated_input.json")
        self.assertEqual((info["n_cells"], info["n_labels"], info["x_source"]), (20, 3, "spliced"))
        a = info["annotation"]
        self.assertEqual((a["n_rows"], a["n_rows_after_filter"], a["n_missing_in_starsolo"]), (26, 21, 1))
        self.assertEqual(a["sample_filter"], ["orig.ident=S2"])
        self.assertEqual(a["missing_examples"], [f"S2_{self.a_missing}-1"])
        self.assertEqual(sum(info["label_counts"].values()), 20)
        self.assertEqual(info["container"]["uri"], "<ECR_REGISTRY>/rnavelocity/scvelo:test")
        tsv = (self.work["annotated_input"] / f"{AI_NAME}.unspliced_fraction_by_cluster.tsv").read_text().splitlines()
        self.assertEqual(tsv[0].split("\t")[:3], ["label", "n_cells", "spliced"])
        self.assertEqual(len(tsv), 4)

    def test_annotated_input_stops(self):
        r = self.res.get("annotated_input_missing")
        self.assertIsNotNone(r)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("STARsolo の h5ad にありません（上限 1.0%", r.stderr)
        r = self.res.get("annotated_input_nofilter")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("重複があります", r.stderr)
        for k in ("annotated_input_missing", "annotated_input_nofilter"):
            self.assertFalse((self.work[k] / f"{AI_NAME}.h5ad").exists())

    def test_merged_h5ad(self):
        self.ok("annotated_merged")
        r = scvelo_run(self.d, "/data/pub", ["python", "-I", "-c", DUMP_AI.replace('"cluster"', '"broad_cluster"')
                                             .replace('a.uns["cluster_colors"]', '[]'),
                                             f"{LONG_WORK}/annotated_merged/GSE0_M.h5ad"])
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        got = json.loads(r.stdout.strip().splitlines()[-1])
        rows = self.m_rows[:-1]
        # 細胞名は細胞 ID（Well_ID）。細胞型アノテーションの CSV の並び。同じバーコードでも試料が違えば別の細胞
        self.assertEqual(got["obs_names"], [x["Well_ID"] for x in rows])
        self.assertEqual(got["annotation_cell_id"], [x["Well_ID"] for x in rows])
        self.assertEqual(got["broad_cluster"], [x["broad_cluster"] for x in rows])
        st = self.dump(L10)
        bcs = [b[:16] for b in fc.read_tsv_col((self.d / f"work_cf{EXPECTED}" /
                                                 f"{SAMPLE}.Gene.refiltered_{EXPECTED}.barcodes.tsv").read_bytes())]
        pos = {c: i for i, c in enumerate(st["obs_names"])}
        src = [bcs[i] for pool in ("P1", "P2") for i in self.m_idx[pool]]
        self.assertEqual(len(set(src)), 9)   # 3 個は P1 と P2 で同じバーコード
        for k, sk in (("spliced", "spliced"), ("unspliced", "unspliced"), ("gene", "X")):
            self.assertEqual(got[k], [st[sk][pos[b]] for b in src], k)
        self.assertEqual(got["umap"], [[float(x["umap_1"]), float(x["umap_2"])] for x in rows])
        for c in ("starsolo_sample", "starsolo_barcode", "reporter_color_status", "Library_identifier"):
            self.assertIn(c, got["obs_columns"])

    def test_merged_info(self):
        self.ok("annotated_merged")
        info = self.json_of("annotated_merged", "GSE0_M.annotated_input.json")
        n = len(self.dump(L10)["obs_names"])
        self.assertEqual(info["n_cells"], 12)
        a = info["annotation"]
        self.assertEqual((a["n_rows"], a["n_missing_in_starsolo"], a["missing_examples"]), (13, 1, ["P2_W999"]))
        self.assertIsNone(a["cell_id_regex"])
        self.assertEqual(a["cell_id_map"]["cell_id_column"], "well_id")
        self.assertEqual(info["starsolo"]["n_cells"], 2 * n)
        self.assertEqual([(x["sample"], x["n_cells"], x["n_cells_used"]) for x in info["starsolo"]["per_sample"]],
                         [("P1", n, 6), ("P2", n, 6)])

    def test_merged_days_without_embedding(self):
        # 3時点をまとめ、埋め込みの列が無い（obsm に入れない）。細胞名は バーコード-1/-2/-3、時点は obs の starsolo_sample
        self.ok("annotated_days")
        script = ("import json, sys, anndata as ad\n"
                  "a = ad.read_h5ad(sys.argv[1])\n"
                  "print(json.dumps({'obs_names': list(a.obs_names), 'obsm': list(a.obsm.keys()),"
                  " 'sample': list(a.obs['starsolo_sample'].astype(str)), 'label': list(a.obs['cell curated annotation'].astype(str))}))\n")
        r = scvelo_run(self.d, "/data/pub", ["python", "-I", "-c", script, f"{LONG_WORK}/annotated_days/GSE0_D.h5ad"])
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        got = json.loads(r.stdout.strip().splitlines()[-1])
        self.assertEqual(got["obs_names"], [x["cell"] for x in self.t_rows])
        self.assertEqual(got["obsm"], [])
        self.assertEqual(got["sample"], [x["sample"].replace("W3_SEM_", "") for x in self.t_rows])
        self.assertEqual(got["label"], [x["cell curated annotation"] for x in self.t_rows])
        info = self.json_of("annotated_days", "GSE0_D.annotated_input.json")
        self.assertIsNone(info["embedding"])
        self.assertEqual((info["n_cells"], info["annotation"]["n_missing_in_starsolo"]), (12, 0))

    def test_merged_stops(self):
        for key, msg in (("annotated_merged_short", "--cell-id-map に無いバーコードが 1 個あります"),
                         ("annotated_merged_dup", "試料をまとめると細胞 ID が重複します"),
                         ("annotated_merged_nomap", "試料が複数のときは --cell-id-map")):
            r = self.res.get(key)
            self.assertIsNotNone(r, key)
            self.assertNotEqual(r.returncode, 0, key)
            self.assertIn(msg, r.stderr, key)
            self.assertFalse((self.work[key] / "GSE0_M.h5ad").exists(), key)

    def test_annotated_input_prepare(self):
        # 作った入力が velocity_downstream の prepare を通る（ラベルは obs、色は uns、埋め込みは obsm から）
        self.ok("prepare_ai")
        info = json.loads((self.work["prepare_ai"] / f"{AI_NAME}.prepare.info.json").read_text(encoding="utf-8"))
        self.assertEqual(info["n_cells"], 20)
        self.assertEqual(info["label_colors"]["source"], "matrix の uns の色（クラスタ名で対応づけ）")
        self.assertEqual(info["label_colors"]["colors"], {"gut": "#00aa00", "neoblast": "#aa0000", "tegument 1": "#0000aa"})
        self.assertEqual(info["embeddings"][0]["status"], "obsm[X_umap] をそのまま使う")


if __name__ == "__main__":
    unittest.main()
