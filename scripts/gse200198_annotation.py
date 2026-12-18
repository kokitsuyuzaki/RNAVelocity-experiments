"""GSE200198（イソギンチャクの発生、10x）の細胞型アノテーションの CSV と著者の細胞のバーコードを、UCSC Cell Browser の公開ファイルから作る。

対象は1つのライブラリ（既定は planula2d〔2日目のプラヌラ、GSM6021902〕）の、神経分泌の部分集合の細胞（著者の細胞セット）。

入力（https://cells.ucsc.edu/sea-anemone-atlas/ から取得したもの。docs/reports/GSE200198/summary.md 4節）
  - 部分集合の meta.tsv（neurosec-subsets/dev。プラヌラ〜初期ポリプの神経分泌細胞 10,819）：Cell（<ライブラリ>_<バーコード16文字>-1）、
    orig.ident、nCount_RNA、nFeature_RNA、seurat_clusters、IDs.new（クラスタ名 16）、Cluster（IDs.new と同じ）など。
  - 部分集合の UMAP.coords.tsv.gz（見出し無し。Cell・x・y）。
  - 全体の meta.tsv（all。55,042 細胞）：Cell、IDs（大分類。部分集合の細胞の、全体での分類として残す）。
出力（<出力のディレクトリ>/ に）
  - GSE200198_<ライブラリ>.annotation.csv：1行 = 1細胞（fastq_annotated_input の細胞型アノテーションの CSV）。列は cell、sample、cluster（IDs.new。ラベルに使う）、
    seurat_cluster、nCount_RNA、nFeature_RNA、global_cluster（全体の IDs）、umap_1、umap_2。行の並びは部分集合の meta.tsv のまま。
  - GSE200198_<ライブラリ>.author_cells.barcodes.tsv：著者の細胞のバーコード（16文字。fastq_input.cell_set）。
  細胞 ID の形が合わない・重複・UMAP の座標の欠け・IDs.new と Cluster の不一致・全体に無い細胞があれば止める。

使い方（リポジトリの最上位で。pandas を使うので scvelo イメージで動かす。解析の計算ではなく表の整形）
  docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rnavelocity/scvelo:scvelo0.3.4-11 \\
    python -I scripts/gse200198_annotation.py local/inputs/GSE200198/cb/neurosec-subsets_dev.meta.tsv \\
      local/inputs/GSE200198/cb/neurosec-subsets_dev.UMAP.coords.tsv.gz local/inputs/GSE200198/cb/all.meta.tsv \\
      planula2d local/inputs/GSE200198
"""

import re
import sys
from pathlib import Path

import pandas as pd


def make_annotation(sub_meta, sub_umap, all_meta, library):
    """アノテーションの表（DataFrame）とバーコードの並びを返す。合わないところがあれば SystemExit。"""
    m = pd.read_csv(sub_meta, sep="\t", dtype=str, keep_default_na=False)
    need = ["Cell", "orig.ident", "nCount_RNA", "nFeature_RNA", "seurat_clusters", "IDs.new", "Cluster"]
    miss = [c for c in need if c not in m.columns]
    if miss:
        sys.exit(f"部分集合の meta に列 {miss} がありません（列: {list(m.columns)}）")
    m = m[m["orig.ident"] == library].copy()
    if m.empty:
        sys.exit(f"部分集合の meta に orig.ident = {library} の細胞がありません")
    pat = re.compile(rf"^{re.escape(library)}_([ACGT]{{16}})-1$")
    bc = m["Cell"].map(lambda s: (pat.match(s) or [None, None])[1])
    if bc.isna().any():
        sys.exit(f"細胞 ID が {library}_<バーコード16文字>-1 の形でない行があります（例: {m.loc[bc.isna(), 'Cell'].tolist()[:3]}）")
    if m["Cell"].duplicated().any() or bc.duplicated().any():
        sys.exit("細胞 ID かバーコードに重複があります")
    if not (m["IDs.new"] == m["Cluster"]).all():
        sys.exit("IDs.new と Cluster が合わない行があります")
    u = pd.read_csv(sub_umap, sep="\t", header=None, names=["Cell", "umap_1", "umap_2"], dtype={"Cell": str})
    if u["Cell"].duplicated().any():
        sys.exit("UMAP の座標の細胞 ID に重複があります")
    u = u.set_index("Cell")
    lack = ~m["Cell"].isin(u.index)
    if lack.any():
        sys.exit(f"UMAP の座標が無い細胞が {int(lack.sum())} 個あります（例: {m.loc[lack, 'Cell'].tolist()[:3]}）")
    g = pd.read_csv(all_meta, sep="\t", dtype=str, keep_default_na=False, usecols=["Cell", "IDs"]).set_index("Cell")["IDs"]
    lack = ~m["Cell"].isin(g.index)
    if lack.any():
        sys.exit(f"全体の meta に無い細胞が {int(lack.sum())} 個あります（例: {m.loc[lack, 'Cell'].tolist()[:3]}）")
    a = pd.DataFrame({
        "cell": m["Cell"].to_numpy(),
        "sample": library,
        "cluster": m["IDs.new"].to_numpy(),
        "seurat_cluster": m["seurat_clusters"].to_numpy(),
        "nCount_RNA": m["nCount_RNA"].str.strip().to_numpy(),
        "nFeature_RNA": m["nFeature_RNA"].str.strip().to_numpy(),
        "global_cluster": g.loc[m["Cell"]].to_numpy(),
        "umap_1": u.loc[m["Cell"], "umap_1"].to_numpy(),
        "umap_2": u.loc[m["Cell"], "umap_2"].to_numpy(),
    })
    return a, bc.tolist()


def main(sub_meta, sub_umap, all_meta, library, out_dir):
    out = Path(out_dir)
    a, bc = make_annotation(sub_meta, sub_umap, all_meta, library)
    prefix = f"GSE200198_{library}"
    a.to_csv(out / f"{prefix}.annotation.csv", index=False)
    (out / f"{prefix}.author_cells.barcodes.tsv").write_text("".join(b + "\n" for b in bc))
    print(f"{out / (prefix + '.annotation.csv')}: {len(a)} 細胞、列 {list(a.columns)}")
    print(a["cluster"].value_counts().to_string())
    print(pd.crosstab(a["cluster"], a["global_cluster"]).to_string())


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit("使い方: python scripts/gse200198_annotation.py <部分集合の meta.tsv> <部分集合の UMAP.coords.tsv.gz> "
                 "<全体の meta.tsv> <ライブラリ名> <出力のディレクトリ>")
    main(*sys.argv[1:])
