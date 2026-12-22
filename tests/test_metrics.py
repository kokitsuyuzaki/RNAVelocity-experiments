"""src/rnavelocity/metrics.py の単体テスト（標準ライブラリの unittest）。

scvelo イメージで実行する（Mac には入れない）。docs/workflows.md の「テスト」を参照。
  docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work -e PYTHONPATH=/work/src \
    rnavelocity/scvelo:<tag> python -m unittest discover -s tests -v
"""

import importlib.util
import unittest

import numpy as np
import scipy.sparse as sp
from sklearn.metrics.pairwise import cosine_similarity

from rnavelocity import metrics as M


def knn_lists(x, k):
    """総当たりの kNN（自分自身を除く k 個）。テスト用。"""
    d = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=2)
    np.fill_diagonal(d, np.inf)
    return [np.argsort(row)[:k] for row in d]


def lists_to_csr(lists, n):
    rows = np.repeat(np.arange(n), [len(x) for x in lists])
    cols = np.concatenate(lists)
    return sp.csr_matrix((np.ones(len(cols)), (rows, cols)), shape=(n, n))


def line_data(n_a=50, n_b=50):
    """x 軸上に A（負の側）と B（正の側）を並べた1次元の系列（2次元の座標で y = 0）。"""
    xa = np.linspace(-1.0, -0.02, n_a)
    xb = np.linspace(0.02, 1.0, n_b)
    x = np.zeros((n_a + n_b, 2))
    x[:, 0] = np.concatenate([xa, xb])
    labels = np.array(["A"] * n_a + ["B"] * n_b)
    return x, labels


class TestCBDir(unittest.TestCase):
    def setUp(self):
        self.x, self.labels = line_data()
        self.nb = knn_lists(self.x, 10)

    def test_aligned_is_one(self):
        v = np.tile([1.0, 0.0], (len(self.x), 1))  # すべて +x（A -> B の向き）
        r = M.cross_boundary_correctness(self.x, v, self.labels, self.nb, [["A", "B"]])
        rec = r["per_pair"]["A -> B"]
        self.assertAlmostEqual(rec["score"], 1.0, places=12)
        self.assertAlmostEqual(r["mean"], 1.0, places=12)
        # 境界の細胞は、B を近傍に持つ A の細胞だけ（k=10 なら、B に近い側の数個）
        self.assertGreater(rec["n_boundary_cells"], 0)
        self.assertLess(rec["n_boundary_cells"], rec["n_source_cells"])
        self.assertEqual(rec["n_source_cells"], 50)
        self.assertEqual(rec["n_target_cells"], 50)

    def test_reversed_is_minus_one(self):
        v = np.tile([-1.0, 0.0], (len(self.x), 1))
        r = M.cross_boundary_correctness(self.x, v, self.labels, self.nb, [["A", "B"]])
        self.assertAlmostEqual(r["per_pair"]["A -> B"]["score"], -1.0, places=12)
        # 遷移ペアの向きを逆にすると +1（B -> A は -x の向き）
        r2 = M.cross_boundary_correctness(self.x, v, self.labels, self.nb, [["B", "A"]])
        self.assertAlmostEqual(r2["per_pair"]["B -> A"]["score"], 1.0, places=12)

    def test_orthogonal_is_zero(self):
        v = np.tile([0.0, 1.0], (len(self.x), 1))
        r = M.cross_boundary_correctness(self.x, v, self.labels, self.nb, [["A", "B"]])
        self.assertAlmostEqual(r["per_pair"]["A -> B"]["score"], 0.0, places=12)

    def test_random_is_near_zero(self):
        rng = np.random.default_rng(0)
        n = 4000
        x = rng.normal(size=(n, 2))
        labels = np.where(x[:, 0] < 0, "A", "B")
        nb = knn_lists(x, 15)
        v = rng.normal(size=(n, 2))  # 向きが位置と無関係
        r = M.cross_boundary_correctness(x, v, labels, nb, [["A", "B"], ["B", "A"]])
        for rec in r["per_pair"].values():
            self.assertGreater(rec["n_boundary_cells"], 100)
            self.assertLess(abs(rec["score"]), 0.1)

    def test_matches_reference_formula(self):
        """原典のコード（sklearn の cosine_similarity を使う）と同じ計算を、別に書いて突き合わせる。"""
        rng = np.random.default_rng(1)
        n = 300
        x = rng.normal(size=(n, 2))
        v = rng.normal(size=(n, 2))
        labels = rng.choice(["A", "B", "C"], size=n)
        nb = knn_lists(x, 12)
        r = M.cross_boundary_correctness(x, v, labels, nb, [["A", "B"], ["C", "A"]], return_per_cell=True)
        for a, b in [("A", "B"), ("C", "A")]:
            ref = []
            for c in np.flatnonzero(labels == a):
                nodes = nb[c][labels[nb[c]] == b]
                if len(nodes) == 0:
                    continue
                ref.append(cosine_similarity(x[nodes] - x[c], v[c].reshape(1, -1)).flatten().mean())
            rec = r["per_pair"][f"{a} -> {b}"]
            np.testing.assert_allclose(rec["per_cell"], ref, rtol=1e-10, atol=1e-12)
            self.assertAlmostEqual(rec["score"], float(np.mean(ref)), places=10)

    def test_no_boundary_gives_none(self):
        v = np.tile([1.0, 0.0], (len(self.x), 1))
        labels = self.labels.copy()
        labels[:5] = "C"  # C は A の端（B から遠い側）にだけある
        r = M.cross_boundary_correctness(self.x, v, labels, self.nb, [["A", "B"], ["B", "C"]])
        self.assertIsNone(r["per_pair"]["B -> C"]["score"])
        self.assertEqual(r["per_pair"]["B -> C"]["n_boundary_cells"], 0)
        # 全体の平均は、値のある遷移ペアだけで求める
        self.assertAlmostEqual(r["mean"], 1.0, places=12)

    def test_zero_velocity_is_zero(self):
        v = np.zeros_like(self.x)
        r = M.cross_boundary_correctness(self.x, v, self.labels, self.nb, [["A", "B"]])
        self.assertEqual(r["per_pair"]["A -> B"]["score"], 0.0)

    def test_csr_neighbors_same_as_lists(self):
        v = np.random.default_rng(2).normal(size=self.x.shape)
        r1 = M.cross_boundary_correctness(self.x, v, self.labels, self.nb, [["A", "B"]])
        r2 = M.cross_boundary_correctness(self.x, v, self.labels, lists_to_csr(self.nb, len(self.x)), [["A", "B"]])
        self.assertEqual(r1, r2)

    def test_bad_inputs(self):
        v = np.zeros((len(self.x), 3))
        with self.assertRaises(ValueError):
            M.cross_boundary_correctness(self.x, v, self.labels, self.nb, [["A", "B"]])
        with self.assertRaises(ValueError):
            M.cross_boundary_correctness(self.x, np.zeros_like(self.x), self.labels, self.nb, [["A", "B", "C"]])


class TestICVCoh(unittest.TestCase):
    def test_same_velocity_is_one(self):
        rng = np.random.default_rng(3)
        n = 200
        x = rng.normal(size=(n, 2))
        labels = np.where(x[:, 0] < 0, "A", "B")
        nb = knn_lists(x, 10)
        vel = np.tile(rng.normal(size=50), (n, 1)) * rng.uniform(0.5, 2.0, size=(n, 1))  # 向きは同じ、大きさは違う
        r = M.in_cluster_coherence(vel, labels, nb)
        for cat in ("A", "B"):
            self.assertAlmostEqual(r["per_cluster"][cat]["score"], 1.0, places=12)
        self.assertAlmostEqual(r["mean"], 1.0, places=12)

    def test_opposite_neighbors_is_minus_one(self):
        """近傍が隣の細胞（i-1, i+1）だけで、velocity の符号が交互なら -1。"""
        n = 20
        base = np.arange(1, 11, dtype=float)
        vel = np.array([base * (1 if i % 2 == 0 else -1) for i in range(n)])
        nb = [np.array([j for j in (i - 1, i + 1) if 0 <= j < n]) for i in range(n)]
        labels = np.array(["A"] * n)
        r = M.in_cluster_coherence(vel, labels, nb)
        self.assertAlmostEqual(r["per_cluster"]["A"]["score"], -1.0, places=12)

    def test_random_is_near_zero(self):
        rng = np.random.default_rng(4)
        n = 1000
        x = rng.normal(size=(n, 2))
        labels = np.where(x[:, 0] < 0, "A", "B")
        nb = knn_lists(x, 15)
        vel = rng.normal(size=(n, 200))  # 高次元で向きがばらばら
        r = M.in_cluster_coherence(vel, labels, nb)
        for rec in r["per_cluster"].values():
            self.assertLess(abs(rec["score"]), 0.02)

    def test_self_is_excluded(self):
        """近傍に自分自身が入っていても除く（原典の式どおり。自分自身との類似度 1 を入れない）。"""
        n = 20
        vel = np.array([np.arange(1, 6) * (1 if i % 2 == 0 else -1) for i in range(n)], dtype=float)
        nb_with_self = [np.array([j for j in (i - 1, i, i + 1) if 0 <= j < n]) for i in range(n)]
        r = M.in_cluster_coherence(vel, np.array(["A"] * n), nb_with_self)
        self.assertAlmostEqual(r["per_cluster"]["A"]["score"], -1.0, places=12)

    def test_only_same_cluster_neighbors(self):
        """別のクラスタの近傍は使わない。同じクラスタの近傍が無い細胞は数えない。"""
        vel = np.array([[1.0, 0.0], [1.0, 0.0], [-1.0, 0.0], [0.0, 1.0]])
        labels = np.array(["A", "A", "B", "C"])
        nb = [np.array([1, 2]), np.array([0, 2]), np.array([0, 1]), np.array([0])]
        r = M.in_cluster_coherence(vel, labels, nb)
        self.assertAlmostEqual(r["per_cluster"]["A"]["score"], 1.0)
        self.assertEqual(r["per_cluster"]["A"]["n_scored_cells"], 2)
        self.assertIsNone(r["per_cluster"]["B"]["score"])
        self.assertIsNone(r["per_cluster"]["C"]["score"])
        self.assertAlmostEqual(r["mean"], 1.0)

    def test_matches_reference_formula(self):
        rng = np.random.default_rng(5)
        n = 300
        x = rng.normal(size=(n, 2))
        vel = rng.normal(size=(n, 30)) + np.where(x[:, :1] < 0, 1.0, -1.0)
        labels = np.where(x[:, 0] < 0, "A", "B")
        nb = knn_lists(x, 12)
        r = M.in_cluster_coherence(vel, labels, nb, return_per_cell=True)
        for cat in ("A", "B"):
            ref = []
            for c in np.flatnonzero(labels == cat):
                nodes = nb[c][labels[nb[c]] == cat]
                if len(nodes):
                    ref.append(cosine_similarity(vel[[c]], vel[nodes]).mean())
            np.testing.assert_allclose(r["per_cluster"][cat]["per_cell"], ref, rtol=1e-10, atol=1e-12)

    def test_nan_is_rejected(self):
        vel = np.ones((3, 2))
        vel[0, 0] = np.nan
        with self.assertRaises(ValueError):
            M.in_cluster_coherence(vel, ["A", "A", "A"], [[1], [0], [0]])


# AnnData・scanpy が要る（scvelo イメージで実行する）。velocyto イメージには無いので飛ばす
@unittest.skipUnless(importlib.util.find_spec("anndata") and importlib.util.find_spec("scanpy"),
                     "anndata・scanpy が無い（scvelo イメージで実行する）")
class TestColorFractionVsTime(unittest.TestCase):
    def test_values(self):
        # P：green 3/4（NA 1 は分母から除く）、t 中央値 0.1。N：green 1/4、t 0.5。M：green 0/4、t 0.9。少ない X は除く
        labels = ["P"] * 5 + ["N"] * 4 + ["M"] * 4 + ["X"] * 2
        colors = ["green", "green", "green", "red", "NA"] + ["green", "red", "red", "orange"] + ["red"] * 4 + ["green"] * 2
        t = [0.1, 0.0, 0.2, 0.1, 0.3] + [0.5] * 4 + [0.9, 0.8, 1.0, 0.9] + [0.0, 0.0]
        r = M.color_fraction_vs_time(labels, colors, t, "green", exclude_values=["NA"], min_cells=3)
        self.assertEqual([x["cluster"] for x in r["per_cluster"]], ["M", "N", "P"])
        f = {x["cluster"]: x for x in r["per_cluster"]}
        self.assertEqual((f["P"]["n_cells"], f["P"]["n_color_known"], f["P"]["n_value"]), (5, 4, 3))
        self.assertAlmostEqual(f["P"]["fraction"], 0.75)
        self.assertAlmostEqual(f["P"]["latent_time_median"], 0.1)
        self.assertAlmostEqual(f["N"]["fraction"], 0.25)
        self.assertEqual(r["skipped"], [{"cluster": "X", "n_cells": 2, "n_color_known": 2}])
        self.assertAlmostEqual(r["spearman_rho"], -1.0)
        # 系列のクラスタだけ（並びは渡した順）。2 クラスタでは相関を出さない
        r = M.color_fraction_vs_time(labels, colors, t, "green", exclude_values=["NA"], clusters=["P", "N"], min_cells=3)
        self.assertEqual([x["cluster"] for x in r["per_cluster"]], ["P", "N"])
        self.assertIsNone(r["spearman_rho"])


class TestEvaluateAdata(unittest.TestCase):
    """AnnData と scanpy の近傍（scVelo 0.3.x と同じ obsp["distances"]）で計算できること。"""

    def make_adata(self, reverse=False):
        import anndata as ad
        import pandas as pd
        import scanpy as sc

        rng = np.random.default_rng(6)
        x, labels = line_data(60, 60)
        n = len(labels)
        a = ad.AnnData(X=rng.normal(size=(n, 20)).astype(np.float32),
                       obs=pd.DataFrame({"clusters": labels}, index=[f"c{i}" for i in range(n)]))
        a.obsm["X_umap"] = x
        sign = -1.0 if reverse else 1.0
        a.obsm["velocity_umap"] = np.tile([sign, 0.0], (n, 1))
        vel = np.tile(rng.normal(size=20), (n, 1))
        vel[:, 3] = np.nan  # 当てはめられなかった遺伝子
        a.layers["velocity"] = vel
        a.var["velocity_genes"] = [i != 5 for i in range(20)]
        sc.pp.neighbors(a, n_neighbors=10, use_rep="X_umap")
        return a

    def test_evaluate(self):
        a = self.make_adata()
        r = M.evaluate_adata(a, [["A", "B"]], "clusters")
        self.assertAlmostEqual(r["cbdir"]["per_pair"]["A -> B"]["score"], 1.0, places=6)
        self.assertAlmostEqual(r["icvcoh"]["mean"], 1.0, places=6)
        self.assertEqual(r["n_velocity_genes"], 18)  # nan の列と velocity_genes が False の列を除く
        # scanpy の distances は自分自身を含まず、n_neighbors - 1 個
        self.assertEqual(r["n_neighbors_per_cell"], {"min": 9, "max": 9})
        r2 = M.evaluate_adata(self.make_adata(reverse=True), [["A", "B"]], "clusters")
        self.assertAlmostEqual(r2["cbdir"]["per_pair"]["A -> B"]["score"], -1.0, places=6)

    def test_missing_cluster_name(self):
        with self.assertRaises(ValueError):
            M.evaluate_adata(self.make_adata(), [["A", "Z"]], "clusters")

    def test_missing_embedding(self):
        a = self.make_adata()
        del a.obsm["velocity_umap"]
        with self.assertRaises(ValueError):
            M.evaluate_adata(a, [["A", "B"]], "clusters")

    def test_jsonable(self):
        import json
        r = M.to_jsonable(M.evaluate_adata(self.make_adata(), [["A", "B"]], "clusters"))
        json.dumps(r, allow_nan=False)


if __name__ == "__main__":
    unittest.main()
