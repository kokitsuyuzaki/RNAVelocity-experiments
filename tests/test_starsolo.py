"""src/rnavelocity/starsolo.py の単体テスト（unittest）。scvelo イメージで実行する（docs/methods.md 1.7）。

タスクのコマンドを通すテストは tests/test_fastq_compare_synthetic.py（Mac で Docker を使う）。ここでは関数ごとに確かめる。
- read_mtx：分けて読んでも同じ結果になること、列の絞り込み、列ごとの合計、整数でない値の検出、要素の数の照合、空の行列。
- 遺伝子名の一意化（anndata の var_names_make_unique と同じになること）と、GTF の順での遺伝子 ID の対応づけ（重複する名前を含む）。
- gtf_gene_order：gene_biotype で絞ること、GTF に現れる順、遺伝子の重複を数えないこと。
- correlations・fractions・per_cell_fraction・redact_registry・parse_named。
- fraction_by_label（ラベルごとの unspliced の割合と、下に外れる細胞の数）・frac_su。
"""

import gzip
import os
import tempfile
import unittest

import numpy as np

from rnavelocity import starsolo as S


def write_mtx(path, n_rows, n_cols, entries, header="%%MatrixMarket matrix coordinate integer general\n%\n"):
    with open(path, "w") as f:
        f.write(header)
        f.write(f"{n_rows} {n_cols} {len(entries)}\n")
        for r, c, v in entries:
            f.write(f"{r} {c} {v}\n")


class TestReadMtx(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.path = os.path.join(self.tmp.name, "m.mtx")
        rng = np.random.default_rng(0)
        self.entries = sorted({(int(r), int(c)): int(v) for r, c, v in
                               zip(rng.integers(1, 6, 200), rng.integers(1, 51, 200), rng.integers(1, 9, 200))}.items())
        self.entries = [(r, c, v) for (r, c), v in self.entries]
        write_mtx(self.path, 5, 50, self.entries)

    def tearDown(self):
        self.tmp.cleanup()

    def test_chunks_and_keep(self):
        keep = np.zeros(50, dtype=bool)
        keep[[0, 7, 49]] = True
        a = S.read_mtx(self.path, keep_cols=keep, chunksize=7)
        b = S.read_mtx(self.path, keep_cols=keep)
        self.assertEqual(a["shape"], (5, 50))
        self.assertEqual(a["nnz"], len(self.entries))
        np.testing.assert_array_equal(a["col_sums"], b["col_sums"])
        want = np.zeros(50)
        for r, c, v in self.entries:
            want[c - 1] += v
        np.testing.assert_array_equal(a["col_sums"], want)
        got = sorted(zip(a["rows"].tolist(), a["cols"].tolist(), a["vals"].tolist()))
        self.assertEqual(got, sorted((r - 1, c - 1, float(v)) for r, c, v in self.entries if c - 1 in (0, 7, 49)))
        self.assertTrue(a["all_integer"])

    def test_cells_by_genes(self):
        keep = np.zeros(50, dtype=bool)
        keep[[7, 0]] = True
        m = S.read_mtx(self.path, keep_cols=keep)
        col_index = np.full(50, -1)
        col_index[[0, 7]] = [1, 0]   # 列 8 を細胞 0、列 1 を細胞 1 に
        x = S.cells_by_genes(m, col_index, 2)
        self.assertEqual(x.shape, (2, 5))
        self.assertEqual(x.dtype, np.float32)
        self.assertEqual(float(x[0].sum()), m["col_sums"][7])
        self.assertEqual(float(x[1].sum()), m["col_sums"][0])

    def test_non_integer_and_count(self):
        write_mtx(self.path, 2, 2, [(1, 1, 1.5), (2, 2, 3)])
        self.assertFalse(S.read_mtx(self.path)["all_integer"])
        with open(self.path, "w") as f:
            f.write("%%MatrixMarket matrix coordinate integer general\n2 2 3\n1 1 1\n2 2 2\n")
        with self.assertRaises(ValueError):
            S.read_mtx(self.path)
        with open(self.path, "w") as f:
            f.write("%%MatrixMarket matrix coordinate integer general\n2 2 1\n3 1 1\n")
        with self.assertRaises(ValueError):
            S.read_mtx(self.path)

    def test_empty(self):
        write_mtx(self.path, 3, 4, [])
        m = S.read_mtx(self.path, keep_cols=np.ones(4, dtype=bool))
        self.assertEqual(m["nnz"], 0)
        np.testing.assert_array_equal(m["col_sums"], np.zeros(4))
        self.assertEqual(len(m["rows"]), 0)


GTF_LINES = [
    ("1", "gene", "G1", "Aaa", "protein_coding"),
    ("1", "transcript", "G1", "Aaa", "protein_coding"),
    ("1", "gene", "G2", "Mir1", "miRNA"),
    ("1", "gene", "G3", "Bbb", "lincRNA"),
    ("1", "gene", "G4", "Aaa", "antisense"),      # Aaa の2つ目 → Aaa-1
    ("2", "gene", "G5", "Aaa-1", "protein_coding"),  # 元から Aaa-1 という名前（anndata は衝突を避けて番号を進める）
    ("2", "gene", "G6", "Aaa", "protein_coding"),
    ("2", "exon", "G6", "Aaa", "protein_coding"),
]


def write_gtf(path):
    with gzip.open(path, "wt") as f:
        f.write("#!genome-build TEST\n")
        for chrom, feat, gid, name, bt in GTF_LINES:
            f.write("\t".join([chrom, "test", feat, "1", "100", ".", "+", ".",
                               f'gene_id "{gid}"; gene_name "{name}"; gene_biotype "{bt}";']) + "\n")


class TestGenes(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.gtf = os.path.join(self.tmp.name, "g.gtf.gz")
        write_gtf(self.gtf)

    def tearDown(self):
        self.tmp.cleanup()

    def test_gtf_gene_order(self):
        genes = S.gtf_gene_order(self.gtf, ["protein_coding", "lincRNA", "antisense"])
        self.assertEqual(genes, [("G1", "Aaa"), ("G3", "Bbb"), ("G4", "Aaa"), ("G5", "Aaa-1"), ("G6", "Aaa")])

    def test_unique_names_same_as_anndata(self):
        import anndata as ad
        import pandas as pd

        names = ["Aaa", "Bbb", "Aaa", "Aaa-1", "Aaa"]
        a = ad.AnnData(X=np.zeros((1, len(names))), var=pd.DataFrame(index=names))
        a.var_names_make_unique()
        self.assertEqual(S.unique_names(names), list(a.var_names))

    def test_map_published_genes(self):
        genes = S.gtf_gene_order(self.gtf, ["protein_coding", "lincRNA", "antisense"])
        uniq = S.unique_names([n for _, n in genes])
        ids, info = S.map_published_genes(uniq, genes)
        self.assertEqual(ids, ["G1", "G3", "G4", "G5", "G6"])
        self.assertTrue(info["published_names_equal_gtf_order"])
        self.assertEqual(info["n_mapped"], 5)
        self.assertEqual(info["n_duplicated_names_in_gtf"], 2)
        # 並びが違っても、名前が合えば ID は付く（並びの一致は False）。GTF に無い名前は None
        ids, info = S.map_published_genes(list(reversed(uniq)) + ["Zzz"], genes)
        self.assertEqual(ids, ["G6", "G5", "G4", "G3", "G1", None])
        self.assertFalse(info["published_names_equal_gtf_order"])
        self.assertEqual(info["n_mapped"], 5)


class TestHelpers(unittest.TestCase):
    def test_correlations(self):
        x = np.array([1, 2, 3, 4, 10.0])
        c = S.correlations(x, 2 * x)
        self.assertAlmostEqual(c["pearson"], 1.0)
        self.assertAlmostEqual(c["spearman"], 1.0)
        self.assertAlmostEqual(c["ratio_y_over_x"]["median"], 2.0)
        c = S.correlations(x, x[::-1] ** 2)
        self.assertAlmostEqual(c["spearman"], -1.0)
        c = S.correlations(x, np.ones(5))
        self.assertIsNone(c["pearson"])
        self.assertIsNone(S.correlations(x[:2], x[:2])["spearman"])

    def test_fractions(self):
        f = S.fractions(80, 20, 100)
        self.assertAlmostEqual(f["unspliced_fraction"], 0.2)
        self.assertAlmostEqual(f["unspliced_fraction_with_ambiguous"], 0.1)
        self.assertAlmostEqual(f["fraction_of_total"]["ambiguous"], 0.5)
        self.assertIsNone(S.fractions(0, 0)["unspliced_fraction"])
        p = S.per_cell_fraction([1, 3, 0], [1, 1, 0])
        self.assertEqual(p["n_cells"], 2)
        self.assertEqual(p["n_cells_zero"], 1)
        self.assertAlmostEqual(p["median"], (0.5 + 0.25) / 2)
        p = S.per_cell_fraction([1], [1], [2])
        self.assertAlmostEqual(p["median"], 0.25)

    def test_redact_registry(self):
        self.assertEqual(S.redact_registry("123.dkr.ecr.ap-northeast-1.amazonaws.com/rnavelocity/scvelo:x"),
                         "<ECR_REGISTRY>/rnavelocity/scvelo:x")
        self.assertEqual(S.redact_registry("rnavelocity/scvelo:x"), "rnavelocity/scvelo:x")
        self.assertEqual(S.redact_registry(""), "")

    def test_parse_named(self):
        self.assertEqual(S.parse_named(["a=x=y", "b_1=z"], "t"), [("a", "x=y"), ("b_1", "z")])
        for bad in (["a"], ["a=x", "a=y"], ["a b=x"]):
            with self.assertRaises(SystemExit):
                S.parse_named(bad, "t")


class TestFractionByLabel(unittest.TestCase):
    def test_frac_su(self):
        f = S.frac_su([3, 0], [1, 0])
        self.assertAlmostEqual(f[0], 0.25)
        self.assertTrue(np.isnan(f[1]))

    def test_fraction_by_label(self):
        # 20 細胞：公開は u/(s+u) = 0.2。STARsolo は A の 9 細胞が 0.15、B の 1 細胞だけ 0.0（下に外れる）、C の 10 細胞が 0.15
        labels = ["A"] * 9 + ["B"] + ["C"] * 10
        pub_s, pub_u = [80] * 20, [20] * 20
        st_s = [85] * 9 + [100] + [85] * 10
        st_u = [15] * 9 + [0] + [15] * 10
        rows, info, diff = S.fraction_by_label(labels, pub_s, pub_u, st_s, st_u)
        by = {r["label"]: r for r in rows}
        self.assertEqual([r["label"] for r in rows], ["A", "B", "C"])
        self.assertEqual(by["A"]["n_cells"], 9)
        self.assertAlmostEqual(by["A"]["published_unspliced_fraction"], 0.2)
        self.assertAlmostEqual(by["A"]["starsolo_unspliced_fraction"], 0.15)
        self.assertAlmostEqual(by["B"]["difference_per_cell_median"], -0.2)
        self.assertEqual(info["n_cells_below_fence"], 1)
        self.assertEqual(by["B"]["n_cells_below_fence"], 1)
        self.assertAlmostEqual(by["B"]["fraction_of_below_fence"], 1.0)
        self.assertEqual(by["A"]["n_cells_below_fence"], 0)
        self.assertAlmostEqual(info["fence"], -0.05)
        self.assertEqual(len(diff), 20)


if __name__ == "__main__":
    unittest.main()
