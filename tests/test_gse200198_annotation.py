"""scripts/gse200198_annotation.py の単体テスト（合成の Cell Browser の表で。unittest）。

部分集合の meta・UMAP・全体の meta から、1つのライブラリの細胞型アノテーションの CSV とバーコードの一覧ができること、
形の合わない表で止まることを確かめる。pandas を使うので scvelo イメージで実行する。
"""

import importlib.util
import os
import tempfile
import unittest
from pathlib import Path

import pandas as pd

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "gse200198_annotation.py"
spec = importlib.util.spec_from_file_location("gse200198_annotation", SCRIPT)
G = importlib.util.module_from_spec(spec)
spec.loader.exec_module(G)

BC = ["AAACCCACAATGGCCC", "AAACCCAGTATTCTCT", "TTTGTTGGTCCATAGA"]


def write_inputs(d, sub_rows=None, umap_rows=None, all_rows=None):
    if sub_rows is None:
        sub_rows = [
            [f"planula2d_{BC[0]}-1", "planula2d", " 7452", "2422", "6", "6", "NPCs", "NPCs"],
            [f"planula2d_{BC[1]}-1", "planula2d", " 4374", "1207", "16", "16", "Ni+", "Ni+"],
            [f"polyp8d_{BC[0]}-1", "polyp8d", " 100", "90", "1", "1", "progenitor", "progenitor"],
            [f"planula2d_{BC[2]}-1", "planula2d", " 500", "400", "3", "3", "S1/FoxQ2d", "S1/FoxQ2d"],
        ]
    cols = ["Cell", "orig.ident", "nCount_RNA", "nFeature_RNA", "seurat_clusters", "RNA_snn_res.0.2", "IDs.new", "Cluster"]
    pd.DataFrame(sub_rows, columns=cols).to_csv(os.path.join(d, "sub.tsv"), sep="\t", index=False)
    if umap_rows is None:
        umap_rows = [[r[0], 0.1 * i, -0.2 * i] for i, r in enumerate(sub_rows)]
    pd.DataFrame(umap_rows).to_csv(os.path.join(d, "umap.tsv.gz"), sep="\t", header=False, index=False)
    if all_rows is None:
        all_rows = [[r[0], "D|x", r[6] + "_global"] for r in sub_rows] + [["planula2d_GGGGGGGGGGGGGGGG-1", "D|x", "other"]]
    pd.DataFrame(all_rows, columns=["Cell", "orig.ident", "IDs"]).to_csv(os.path.join(d, "all.tsv"), sep="\t", index=False)
    return [os.path.join(d, x) for x in ("sub.tsv", "umap.tsv.gz", "all.tsv")]


class TestGse200198Annotation(unittest.TestCase):
    def test_outputs(self):
        with tempfile.TemporaryDirectory() as d:
            paths = write_inputs(d)
            G.main(*paths, "planula2d", d)
            a = pd.read_csv(os.path.join(d, "GSE200198_planula2d.annotation.csv"), dtype=str, keep_default_na=False)
            self.assertEqual(list(a.columns), ["cell", "sample", "cluster", "seurat_cluster", "nCount_RNA", "nFeature_RNA",
                                               "global_cluster", "umap_1", "umap_2"])
            # 別のライブラリ（polyp8d）の行は入らない。並びは部分集合の meta のまま
            self.assertEqual(a["cell"].tolist(), [f"planula2d_{BC[0]}-1", f"planula2d_{BC[1]}-1", f"planula2d_{BC[2]}-1"])
            self.assertEqual(a["cluster"].tolist(), ["NPCs", "Ni+", "S1/FoxQ2d"])
            self.assertEqual(a["global_cluster"].tolist(), ["NPCs_global", "Ni+_global", "S1/FoxQ2d_global"])
            self.assertEqual(a["nCount_RNA"].tolist(), ["7452", "4374", "500"])  # 先頭の空白を除く
            self.assertEqual(set(a["sample"]), {"planula2d"})
            # UMAP は細胞 ID で対応づく（3行目の細胞は UMAP の表の4行目）
            self.assertAlmostEqual(float(a["umap_1"][2]), 0.3)
            self.assertAlmostEqual(float(a["umap_2"][2]), -0.6)
            bc = Path(d, "GSE200198_planula2d.author_cells.barcodes.tsv").read_text().split("\n")
            self.assertEqual(bc, [BC[0], BC[1], BC[2], ""])

    def test_stops(self):
        with tempfile.TemporaryDirectory() as d:
            base = write_inputs(d)
            sub = pd.read_csv(base[0], sep="\t", dtype=str)
            umap = pd.read_csv(base[1], sep="\t", header=None)
            cases = {
                "細胞 ID の形": dict(sub_rows=[["planula2d_ACGT-1"] + sub.iloc[0, 1:].tolist()]),
                "重複": dict(sub_rows=[sub.iloc[0].tolist(), sub.iloc[0].tolist()]),
                "IDs.new と Cluster": dict(sub_rows=[sub.iloc[0, :7].tolist() + ["other"]]),
                "UMAP の欠け": dict(umap_rows=umap.iloc[1:].values.tolist()),
                "全体に無い": dict(all_rows=[[sub.iloc[1, 0], "D|x", "x"]]),
                "ライブラリが無い": dict(sub_rows=[sub.iloc[2].tolist()]),
            }
            for name, kw in cases.items():
                with self.subTest(name), tempfile.TemporaryDirectory() as e:
                    paths = write_inputs(e, **kw)
                    with self.assertRaises(SystemExit):
                        G.make_annotation(*paths, "planula2d")


if __name__ == "__main__":
    unittest.main()
