"""GSE229578（ヒト胚モデル SEM、10x 3' v3.1）の細胞型アノテーションの CSV・細胞 ID の表・時点ごとの著者の細胞の一覧を、GEO の細胞型アノテーションから作る。

入力
  - GSE229578_norm_meta_annotations.csv.gz（GEO の細胞型アノテーション。12,190 細胞）：cell（<バーコード16文字>-<1|2|3>。cellranger aggr の順で
    1 = W3_SEM_Day4、2 = W3_SEM_Day6、3 = W3_SEM_Day8。GEO の data_processing の記載と、アノテーションの sample 列で確かめる）、
    nCount_RNA・nFeature_RNA・sample・percent.mt・seurat_cluster（13）・seurat cluster annotation（13）・cell curated annotation（16）。
    埋め込み（UMAP）の列は無い。
出力（<出力のディレクトリ>/ に）
  - GSE229578_SEM.annotation.csv：1行 = 1細胞（fastq_annotated_input の細胞型アノテーションの CSV）。列名の空白・記号を除いた形にする
    （cell、sample、day、cell_type〔cell curated annotation。ラベルに使う〕、seurat_cluster、seurat_cluster_annotation、
    nCount_RNA、nFeature_RNA、percent_mt）。行の並びは GEO の細胞型アノテーションのまま。
  - GSE229578_SEM.cell_id_map.tsv：試料・バーコード → 細胞 ID（sample_id、cell_barcode、cell_id）。試料は SEM_Day4・SEM_Day6・SEM_Day8
    （datasets.yaml の fastq_input.samples の sample_id）。fastq_annotated_input 版3で3時点の STARsolo の h5ad をまとめるときに使う。
  - GSE229578_SEM_Day4.author_cells.barcodes.tsv など：時点ごとの著者の細胞のバーコード（16文字。fastq_input.samples[].cell_set）。
  バーコードが ACGT の16文字でない・接尾辞と sample が合わない・重複があれば止める。

使い方（リポジトリの最上位で。pandas を使うので scvelo イメージで動かす。解析の計算ではなく表の整形）
  docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rnavelocity/scvelo:scvelo0.3.4-10 \\
    python -I scripts/gse229578_annotation.py local/inputs/GSE229578/GSE229578_norm_meta_annotations.csv.gz local/inputs/GSE229578
"""

import re
import sys
from pathlib import Path

import pandas as pd

SUFFIX_TO_DAY = {"1": "Day4", "2": "Day6", "3": "Day8"}
COLS = {"cell": "cell", "sample": "sample", "cell curated annotation": "cell_type", "seurat_cluster": "seurat_cluster",
        "seurat cluster annotation": "seurat_cluster_annotation", "nCount_RNA": "nCount_RNA", "nFeature_RNA": "nFeature_RNA",
        "percent.mt": "percent_mt"}
PREFIX = "GSE229578_SEM"


def main(geo_csv, out_dir):
    out = Path(out_dir)
    g = pd.read_csv(geo_csv, dtype=str, keep_default_na=False)
    miss = [c for c in COLS if c not in g.columns]
    if miss:
        sys.exit(f"GEO の細胞型アノテーションに列 {miss} がありません（列: {list(g.columns)}）")
    m = g["cell"].str.extract(r"^([ACGT]{16})-([123])$")
    if m.isna().any(axis=None):
        bad = g.loc[m.isna().any(axis=1), "cell"].tolist()
        sys.exit(f"細胞 ID が <バーコード16文字>-<1|2|3> の形でない行が {len(bad)} 個あります（例: {bad[:3]}）")
    if g["cell"].duplicated().any():
        sys.exit("細胞 ID に重複があります")
    day = m[1].map(SUFFIX_TO_DAY)
    if not (g["sample"] == "W3_SEM_" + day).all():
        sys.exit("細胞 ID の接尾辞（-1/-2/-3）と sample 列（W3_SEM_Day4/6/8）が合わない行があります")
    a = g[list(COLS)].rename(columns=COLS)
    a.insert(2, "day", day)
    a.to_csv(out / f"{PREFIX}.annotation.csv", index=False)
    sample_id = "SEM_" + day
    mp = pd.DataFrame({"sample_id": sample_id, "cell_barcode": m[0], "cell_id": g["cell"]})
    if mp.duplicated(["sample_id", "cell_barcode"]).any():
        sys.exit("試料の中でバーコードが重複しています")
    mp.to_csv(out / f"{PREFIX}.cell_id_map.tsv", sep="\t", index=False)
    for s in sorted(set(sample_id)):
        bc = mp.loc[mp["sample_id"] == s, "cell_barcode"]
        (out / f"GSE229578_{s}.author_cells.barcodes.tsv").write_text("".join(b + "\n" for b in bc))
        print(f"{s}: {len(bc)} 細胞")
    print(f"{out / (PREFIX + '.annotation.csv')}: {len(a)} 細胞、列 {list(a.columns)}")
    print(pd.crosstab(a["cell_type"], a["day"]).to_string())


if __name__ == "__main__":
    if len(sys.argv) != 3 or not re.match(r".+", sys.argv[2]):
        sys.exit("使い方: python scripts/gse229578_annotation.py <GEO の細胞型アノテーション csv.gz> <出力のディレクトリ>")
    main(*sys.argv[1:])
