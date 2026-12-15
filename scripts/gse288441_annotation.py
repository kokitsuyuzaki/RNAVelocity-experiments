"""GSE288441（SoxC>KikGR）の細胞型アノテーションの CSV を作る：著者の SoxC の Seurat オブジェクトのラベル・UMAP と、GEO の細胞型アノテーションの光変換の色を Well_ID で合わせる。

入力
  - <Seurat の labels.csv>：workflows/seurat_labels の出力（Zenodo の 02_SeuratObj_Subclustering_SoxCKikGRcellsonly_annot_Frozen.RDS から）。
    SoxC の細胞だけで作り直したクラスタ（current_clusters_annot・broad_cluster）と UMAP（umap_1・umap_2）。細胞名は Well_ID。
  - GSE288441_cell_metadata_GlobalKikGRclustering.txt.gz：GEO の細胞型アノテーション（空白区切り・引用符付き）。全 KikGR 細胞のクラスタ
    （cluster_annotation・broad_cluster）、reporter_color_status（green・orange・red・NA）、Library_identifier など。
出力：GSE288441_SoxC.annotation.csv（1行 = 1細胞。fastq_annotated_input の細胞型アノテーションの CSV）
  - Well_ID、broad_cluster・cluster_annotation（Seurat の SoxC の細胞のクラスタ。ラベルに使う。UMAP と同じ解析）、umap_1・umap_2、
    reporter_color_status・Library_identifier・Day_post_photoconversion・Reporter_line（GEO）、
    global_broad_cluster・global_cluster_annotation（GEO の全 KikGR 細胞のクラスタ。参考）
  - 行の並びは Seurat の細胞の並び。Seurat と GEO の SoxC の細胞が1対1に対応しなければ止める。

使い方（リポジトリの最上位で。pandas を使うので scvelo イメージで動かす。解析の計算ではなく表の整形）
  docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rnavelocity/scvelo:scvelo0.3.4-9 \\
    python scripts/gse288441_annotation.py <labels.csv> local/inputs/GSE288441/GSE288441_cell_metadata_GlobalKikGRclustering.txt.gz \\
    local/inputs/GSE288441/GSE288441_SoxC.annotation.csv
"""

import sys

import pandas as pd

REPORTER = "SoxC>KikGR"
SEURAT_COLS = {"Well_ID": "Well_ID", "broad_cluster": "broad_cluster", "current_clusters_annot": "cluster_annotation",
               "umap_1": "umap_1", "umap_2": "umap_2", "DpostPC": "seurat_DpostPC"}
GEO_COLS = {"Well_ID": "Well_ID", "reporter_color_status": "reporter_color_status", "Library_identifier": "Library_identifier",
            "Day_post_photoconversion": "Day_post_photoconversion", "Reporter_line": "Reporter_line",
            "broad_cluster": "global_broad_cluster", "cluster_annotation": "global_cluster_annotation"}


def main(labels_csv, geo_txt, out_csv):
    s = pd.read_csv(labels_csv, dtype=str, keep_default_na=False)
    g = pd.read_csv(geo_txt, sep=" ", dtype=str, keep_default_na=False)
    for name, df, cols in (("Seurat", s, SEURAT_COLS), ("GEO", g, GEO_COLS)):
        miss = [c for c in cols if c not in df.columns]
        if miss:
            sys.exit(f"{name} の表に列 {miss} がありません")
    if not (s["cell"] == s["Well_ID"]).all():
        sys.exit("Seurat の細胞名（cell）と Well_ID が一致しません")
    g = g[g["Reporter_line"] == REPORTER]
    for name, df in (("Seurat", s), ("GEO", g)):
        if df["Well_ID"].duplicated().any():
            sys.exit(f"{name} の Well_ID に重複があります")
    if set(s["Well_ID"]) != set(g["Well_ID"]):
        sys.exit(f"Seurat（{len(s)}）と GEO の {REPORTER}（{len(g)}）の細胞が一致しません"
                 f"（Seurat だけ {len(set(s['Well_ID']) - set(g['Well_ID']))}、GEO だけ {len(set(g['Well_ID']) - set(s['Well_ID']))}）")
    a = s[list(SEURAT_COLS)].rename(columns=SEURAT_COLS)
    b = g[list(GEO_COLS)].rename(columns=GEO_COLS)
    out = a.merge(b, on="Well_ID", how="left", validate="one_to_one")
    if not (out["seurat_DpostPC"] == out["Day_post_photoconversion"]).all():
        sys.exit("Seurat と GEO の光変換の後の日数が一致しない細胞があります")
    out = out.drop(columns=["seurat_DpostPC"])
    for c in ("umap_1", "umap_2"):
        if pd.to_numeric(out[c], errors="coerce").isna().any():
            sys.exit(f"{c} に数でない値があります")
    out.to_csv(out_csv, index=False)
    print(f"{out_csv}: {len(out)} 細胞、列 {list(out.columns)}")
    print(out["broad_cluster"].value_counts().to_string())
    print(pd.crosstab(out["broad_cluster"], out["reporter_color_status"]).to_string())


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit("使い方: python scripts/gse288441_annotation.py <labels.csv> <GEO の細胞型アノテーション txt.gz> <出力 CSV>")
    main(*sys.argv[1:])
