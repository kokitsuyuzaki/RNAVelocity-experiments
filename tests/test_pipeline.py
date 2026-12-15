"""src/rnavelocity/pipeline.py の単体テスト（合成データで全段階を通す。unittest）。

scVelo のシミュレーション（scv.datasets.simulation。ネットワークは使わない）で数百細胞・数十遺伝子のデータを作り、
prepare → preprocess → velocity（stochastic・dynamical）→ summarize → finalize を通して、出力の形を確かめる。
scvelo イメージで実行する（Mac には入れない）。実行方法は docs/methods.md 1.7。
"""

import json
import os
import tempfile
import unittest

import numpy as np
import pandas as pd

from rnavelocity import pipeline as P

N_OBS = 240
N_VARS = 40


def simulated(seed=0):
    import scvelo as scv

    a = scv.datasets.simulation(n_obs=N_OBS, n_vars=N_VARS, random_seed=seed)
    for k in ("spliced", "unspliced"):
        a.layers[k] = np.clip(np.round(a.layers[k]), 0, None).astype(np.float32)
    a.X = a.layers["spliced"].copy()
    t = a.obs["true_t"].to_numpy()
    lab = np.where(t < np.quantile(t, 1 / 3), "A", np.where(t < np.quantile(t, 2 / 3), "B", "C"))
    a.obs["clusters"] = lab
    # 時間に沿った2次元の座標（A → B → C が +x の向き）
    rng = np.random.default_rng(seed)
    a.obsm["X_umap"] = np.c_[t, rng.normal(scale=0.05, size=len(t))]
    return a


def base_config(**kw):
    cfg = {
        "geo_id": "GSE0",
        "label_column": "clusters",
        "annotation_cell_id": None,
        "cell_id_slice": [],
        "label_color_column": None,
        "label_palette": "data",
        "latent_time_root": None,
        "subset": None,
        "preprocess": {"min_shared_counts": 5, "n_top_genes": 2000, "n_pcs": 10, "n_neighbors": 15},
        "embeddings": [{"basis": "umap", "from": "obsm", "key": "X_umap", "role": "primary"}],
        "expected_transitions": {"label_column": "clusters", "pairs": [["A", "B"], ["B", "C"]],
                                 "caution": [{"pair": ["B", "C"], "reason": "テスト用の注意"}]},
        "sources": {"preprocess": "テスト", "embeddings": "テスト", "expected_transitions": "テスト"},
    }
    cfg.update(kw)
    return cfg


class TestConfig(unittest.TestCase):
    def test_valid(self):
        P.validate_config(base_config())
        P.validate_config(base_config(label_palette="scanpy", latent_time_root="A"))
        # 版4までの解析条件（label_palette・latent_time_root が無い）も読める
        old = base_config()
        del old["label_palette"], old["latent_time_root"]
        P.validate_config(old)

    def test_titles_ascii(self):
        cfg = base_config(embeddings=[{"basis": "tsne", "from": "annotation", "columns": ["x", "y"], "role": "primary"},
                                      {"basis": "umap", "from": "recompute", "role": "reference"}])
        for m in P.MODES:
            t = P.figure_titles(cfg, m)
            self.assertEqual(sorted(t), ["latent_time", "tsne", "umap"])
            for v in t.values():
                self.assertTrue(v.isascii(), v)
        self.assertEqual(P.figure_titles(cfg, "dynamical")["tsne"], "GSE0 dynamical / tsne (primary)")
        self.assertTrue(P.figure_titles(cfg, "dynamical")["latent_time"].endswith("(root: auto)"))
        self.assertTrue(P.figure_titles(base_config(latent_time_root="A"), "dynamical")["latent_time"].endswith("(root: A)"))


class TestColorCheckConfig(unittest.TestCase):
    def test_valid_and_invalid(self):
        P.validate_config(base_config(color_check={"column": "c", "value": "green cell"}))
        P.validate_config(base_config(color_check=None))
        for bad in ({"column": "c"}, {"column": "c", "value": "g", "extra": 1}, {"column": "c", "value": "g", "min_cells": 0},
                    {"column": "c", "value": "g", "expected_sign": "up"}, {"column": "", "value": "g"}):
            with self.assertRaises(ValueError, msg=bad):
                P.validate_config(base_config(color_check=bad))


class TestColors(unittest.TestCase):
    """クラスタの色：並べ替えの後もクラスタ名で対応づける（12節の2）、scanpy の既定を選べる（12節の3）。"""

    def adata(self):
        import anndata as ad
        a = ad.AnnData(np.zeros((6, 2), dtype=np.float32))
        a.obs["clusters"] = pd.Categorical(list("CCBBAA"), categories=["C", "B", "A"])
        a.uns["clusters_colors"] = np.array(["#0000ff", "#00ff00", "#ff0000"])  # C 青、B 緑、A 赤
        return a

    def test_data_colors_by_name(self):
        m = P.data_colors(self.adata(), "clusters")
        self.assertEqual(m, {"C": "#0000ff", "B": "#00ff00", "A": "#ff0000"})
        colors, src = P.choose_colors(["A", "B", "C"], "data", None, m)
        self.assertEqual(colors, ["#ff0000", "#00ff00", "#0000ff"])
        self.assertIn("uns", src)

    def test_data_colors_mismatch(self):
        a = self.adata()
        a.uns["clusters_colors"] = a.uns["clusters_colors"][:2]
        self.assertIsNone(P.data_colors(a, "clusters"))
        self.assertIsNone(P.data_colors(a, "no_such_column"))
        # 色の無いクラスタがあるときは、データの色を使わない（scanpy に任せる）
        colors, _ = P.choose_colors(["A", "B", "D"], "data", None, {"A": "#ff0000", "B": "#00ff00"})
        self.assertIsNone(colors)

    def test_priority(self):
        m = {"A": "#ff0000", "B": "#00ff00"}
        col = {"A": "#111111"}
        self.assertEqual(P.choose_colors(["A", "B"], "data", col, m)[0], ["#111111", "#808080"])
        sc = P.choose_colors(["A", "B"], "scanpy", col, m)[0]
        self.assertEqual(sc, P.scanpy_palette(2))
        self.assertNotIn("#111111", sc)
        self.assertEqual(len(P.scanpy_palette(25)), 25)
        self.assertEqual(len(set(P.scanpy_palette(5))), 5)

    def test_invalid(self):
        bad = [
            base_config(preprocess={"min_shared_counts": 0, "n_top_genes": 2000, "n_pcs": 10, "n_neighbors": 15}),
            base_config(embeddings=[]),
            base_config(embeddings=[{"basis": "umap", "from": "obsm", "key": "X_umap", "role": "reference"}]),
            base_config(embeddings=[{"basis": "tsne", "from": "recompute", "role": "primary"},
                                    {"basis": "tsne", "from": "obsm", "key": "X", "role": "reference"}]),
            base_config(embeddings=[{"basis": "tsne", "from": "annotation", "columns": ["x"], "role": "primary"}]),
            base_config(expected_transitions={"label_column": "other", "pairs": [["A", "B"]]}),
            base_config(expected_transitions={"label_column": "clusters", "pairs": [["A", "B"]],
                                              "caution": [{"pair": ["B", "C"], "reason": "x"}]}),
            base_config(subset={"column": "clusters"}),
            base_config(label_palette="tab10"),
            base_config(latent_time_root=""),
            base_config(latent_time_root=1),
        ]
        for cfg in bad:
            with self.assertRaises(ValueError, msg=json.dumps(cfg, ensure_ascii=False)[:200]):
                P.validate_config(cfg)


class TestPipeline(unittest.TestCase):
    """全段階を通す。1つ目は h5ad の obsm の UMAP、2つ目は細胞型アノテーションの CSV（細胞IDの切り出し、絞り込み、tSNE、色）と UMAP の作り直し。"""

    def run_all(self, d, cfg, matrix, annotation=""):
        prefix = os.path.join(d, cfg["geo_id"])
        cfg_path = os.path.join(d, "config.json")
        with open(cfg_path, "w", encoding="utf-8") as f:
            f.write(json.dumps(cfg, ensure_ascii=False) + "\n")
        insp = os.path.join(d, "summary.json")
        with open(insp, "w") as f:
            json.dump({"has_spliced": True, "has_unspliced": True}, f)
        argv = ["prepare", "--config", cfg_path, "--matrix", matrix, "--matrix-format", "h5ad",
                "--inspect-summary", insp, "--out-prefix", prefix]
        if annotation:
            argv += ["--annotation", annotation]
        cwd = os.getcwd()
        os.chdir(d)  # 図の保存先などを一時ディレクトリにする
        try:
            P.main(argv)
            P.main(["preprocess", "--config", cfg_path, "--input", f"{prefix}.prepared.h5ad", "--out-prefix", prefix])
            for m in P.MODES:
                P.main(["velocity", "--config", cfg_path, "--input", f"{prefix}.preprocessed.h5ad", "--mode", m,
                        "--n-jobs", "1", "--out-prefix", prefix])
                P.main(["summarize", "--config", cfg_path, "--input", f"{prefix}.{m}.h5ad", "--mode", m,
                        "--out-prefix", prefix])
            infos = [f"{prefix}.{s}.info.json" for s in
                     ("prepare", "preprocess", "velocity_stochastic", "velocity_dynamical",
                      "summarize_stochastic", "summarize_dynamical")]
            P.main(["finalize", "--config", cfg_path, "--info", *infos,
                    "--metrics", f"{prefix}.stochastic.metrics.json", f"{prefix}.dynamical.metrics.json",
                    "--container", "registry/rnavelocity/scvelo:test", "--container-digest", "sha256:" + "0" * 64,
                    "--out-prefix", prefix])
        finally:
            os.chdir(cwd)
        with open(f"{prefix}.metrics.json", encoding="utf-8") as f:
            metrics = json.load(f)
        with open(f"{prefix}.run_info.json", encoding="utf-8") as f:
            run_info = json.load(f)
        return prefix, metrics, run_info

    def check_common(self, prefix, metrics, run_info, bases):
        self.assertEqual(sorted(metrics["models"]), ["dynamical", "stochastic"])
        for m, r in metrics["models"].items():
            self.assertEqual(sorted(r["cbdir"]), sorted(bases))
            for b in bases:
                pp = r["cbdir"][b]["per_pair"]
                self.assertEqual(sorted(pp), ["A -> B", "B -> C"])
                self.assertFalse(pp["A -> B"]["caution"])
                self.assertTrue(pp["B -> C"]["caution"])
                self.assertEqual(pp["B -> C"]["caution_reason"], "テスト用の注意")
                for rec in pp.values():
                    self.assertGreater(rec["n_boundary_cells"], 0)
                    self.assertTrue(-1.0 <= rec["score"] <= 1.0)
            self.assertIn("A", r["icvcoh"]["per_cluster"])
            self.assertEqual(r["n_neighbors_per_cell"]["max"], 14)  # n_neighbors=15 から自分自身を除く
            for b in bases:
                for kind in ("stream", "arrow"):
                    self.assertTrue(os.path.getsize(f"{prefix}.{m}.{b}.{kind}.png") > 0)
        self.assertEqual(run_info["container"]["digest"], "sha256:" + "0" * 64)
        self.assertIn("revision", run_info["container"])
        self.assertEqual(run_info["packages"]["scvelo"], "0.3.4")
        self.assertEqual([s["step"] for s in run_info["steps"]],
                         ["prepare", "preprocess", "velocity", "velocity", "summarize", "summarize"])
        self.assertEqual([e["basis"] for e in metrics["embeddings"]], bases)

    def test_obsm_umap(self):
        with tempfile.TemporaryDirectory() as d:
            a = simulated(0)
            # h5ad の uns の色（カテゴリの並びは C, B, A）。整形で A, B, C に並べ替えても、名前で対応づくこと
            a.obs["clusters"] = pd.Categorical(a.obs["clusters"], categories=["C", "B", "A"])
            a.uns["clusters_colors"] = np.array(["#0000ff", "#00ff00", "#ff0000"])
            # 光変換の色の代わり：真の時間が早い細胞ほど green（NA も混ぜる）
            t = a.obs["true_t"].to_numpy()
            a.obs["color"] = np.where(np.arange(a.n_obs) % 17 == 0, "NA", np.where(t < np.median(t), "green cell", "red cell"))
            path = os.path.join(d, "in.h5ad")
            a.write_h5ad(path)
            cc = {"column": "color", "value": "green cell", "exclude_values": ["NA"], "min_cells": 5}
            prefix, metrics, run_info = self.run_all(d, base_config(latent_time_root="A", color_check=cc), path)
            self.check_common(prefix, metrics, run_info, ["umap"])
            import anndata as ad
            p = ad.read_h5ad(f"{prefix}.prepared.h5ad")
            self.assertEqual(list(p.obs["clusters"].cat.categories), ["A", "B", "C"])
            self.assertEqual(list(p.uns["clusters_colors"]), ["#ff0000", "#00ff00", "#0000ff"])
            self.assertEqual(run_info["steps"][0]["label_colors"]["colors"], {"A": "#ff0000", "B": "#00ff00", "C": "#0000ff"})
            # latent time の始点の指定が記録される（動的モデルの velocity の段階）
            dyn = run_info["steps"][3]
            self.assertEqual(dyn["mode"], "dynamical")
            self.assertEqual(dyn["latent_time"], "ok")
            self.assertEqual(dyn["latent_time_root"]["cluster"], "A")
            self.assertTrue(dyn["latent_time_root"]["specified"])
            self.assertEqual(dyn["latent_time_root"]["n_cells"], int((a.obs["clusters"] == "A").sum()))
            # 始点の印（A の細胞だけ 1）が root_key の列として渡り、latent time が出ること。
            # 値の大小は確かめない：scVelo は始点を事前の情報として使うだけで、latent time は遺伝子ごとの当てはめの時間（fit_t）で
            # ほぼ決まる。この合成データでは fit_t が真の時間と逆向きで、始点を A にしても A の latent time は小さくならなかった（2026-11-17）
            v = ad.read_h5ad(f"{prefix}.dynamical.h5ad")
            np.testing.assert_array_equal(v.obs[P.ROOT_KEY].to_numpy(), (v.obs["clusters"] == "A").to_numpy().astype(float))
            self.assertFalse(v.obs["latent_time"].isna().any())
            # 時間に沿った座標と、シミュレーションの velocity なので、A -> B は正の向きになるはず（動的モデル）
            self.assertGreater(metrics["models"]["dynamical"]["cbdir"]["umap"]["per_pair"]["A -> B"]["score"], 0)
            self.assertTrue(os.path.exists(f"{prefix}.dynamical.umap.latent_time.png"))
            # 色と latent time の順位相関（color_check）：dynamical だけ計算し、stochastic は飛ばした理由を書く
            self.assertIn("skipped", metrics["models"]["stochastic"]["color_check"])
            c = metrics["models"]["dynamical"]["color_check"]
            self.assertEqual(c["expected_sign"], "negative")
            lin = c["lineage"]
            self.assertEqual([x["cluster"] for x in lin["per_cluster"]], ["A", "B", "C"])
            obs = v.obs
            for x in lin["per_cluster"]:
                m = (obs["clusters"].astype(str) == x["cluster"]).to_numpy()
                known = m & (obs["color"] != "NA").to_numpy()
                self.assertEqual(x["n_color_known"], int(known.sum()))
                self.assertAlmostEqual(x["fraction"], float((obs["color"][known] == "green cell").mean()))
                self.assertAlmostEqual(x["latent_time_median"], float(np.median(obs["latent_time"][m])))
            from scipy.stats import spearmanr
            rho = spearmanr([x["fraction"] for x in lin["per_cluster"]], [x["latent_time_median"] for x in lin["per_cluster"]])[0]
            self.assertAlmostEqual(lin["spearman_rho"], float(rho))
            self.assertEqual(lin["agrees"], lin["spearman_rho"] < 0)
            self.assertEqual(c["all_clusters"]["n_clusters"], 3)

    def test_annotation_tsne_subset_recompute(self):
        with tempfile.TemporaryDirectory() as d:
            a = simulated(1)
            n = a.n_obs
            barcodes = [f"{i:013d}" for i in range(n)]
            a.obs_names = [f"sample_00000000:{b}x" for b in barcodes]  # x[16:29] がバーコード
            labels = a.obs["clusters"].to_numpy().copy()
            labels[:20] = "D"  # 絞り込みで除くクラスタ
            del a.obsm["X_umap"]
            a.obs = a.obs.drop(columns=["clusters"])
            path = os.path.join(d, "in.h5ad")
            a.write_h5ad(path)
            t = a.obs["true_t"].to_numpy()
            ann = pd.DataFrame({
                "New_CBC": barcodes,
                "final_Id": labels,
                "tSNE1": t,
                "tSNE2": np.random.default_rng(1).normal(scale=0.05, size=n),
                "col_hex": pd.Series(labels).map({"A": "#ff0000", "B": "#00ff00", "C": "#0000ff", "D": "#000000"}).to_numpy(),
            }, index=[f"r{i}" for i in range(n)]).iloc[5:]  # アノテーションの無い細胞を5つ作る
            ann_path = os.path.join(d, "annot.csv")
            ann.to_csv(ann_path)
            cfg = base_config(
                label_column="final_Id",
                annotation_cell_id="New_CBC",
                cell_id_slice=[16, 29],
                label_color_column="col_hex",
                subset={"column": "final_Id", "values": ["A", "B", "C"]},
                embeddings=[{"basis": "tsne", "from": "annotation", "columns": ["tSNE1", "tSNE2"], "role": "primary"},
                            {"basis": "umap", "from": "recompute", "role": "reference"}],
                expected_transitions={"label_column": "final_Id", "pairs": [["A", "B"], ["B", "C"]],
                                      "caution": [{"pair": ["B", "C"], "reason": "テスト用の注意"}]},
            )
            prefix, metrics, run_info = self.run_all(d, cfg, path, ann_path)
            self.check_common(prefix, metrics, run_info, ["tsne", "umap"])
            prep = run_info["steps"][0]
            self.assertEqual(prep["annotation"]["n_matched"], n - 5)
            self.assertEqual(prep["n_cells"], int(((labels != "D")[5:]).sum()))
            self.assertNotIn("D", prep["cells_per_label"])
            self.assertEqual(run_info["steps"][1]["recomputed_embeddings"], ["umap"])
            self.assertEqual(metrics["models"]["stochastic"]["cbdir"]["tsne"]["role"], "primary")
            self.assertEqual(metrics["models"]["stochastic"]["cbdir"]["umap"]["role"], "reference")
            import anndata as ad
            p = ad.read_h5ad(f"{prefix}.prepared.h5ad")
            self.assertEqual(list(p.uns["final_Id_colors"]), ["#ff0000", "#00ff00", "#0000ff"])
            # 始点を指定しないときは自動推定と記録される
            self.assertFalse(run_info["steps"][3]["latent_time_root"]["specified"])

    def test_scanpy_palette_overrides_column(self):
        # label_palette: scanpy なら、細胞型アノテーションの CSV の色の列があっても scanpy の既定の色にする（プラナリア）
        with tempfile.TemporaryDirectory() as d:
            a = simulated(2)
            a.obs["col_hex"] = "#000000"
            path = os.path.join(d, "in.h5ad")
            a.write_h5ad(path)
            prefix, metrics, run_info = self.run_all(d, base_config(label_color_column="col_hex", label_palette="scanpy"), path)
            import anndata as ad
            p = ad.read_h5ad(f"{prefix}.prepared.h5ad")
            self.assertEqual(list(p.uns["clusters_colors"]), P.scanpy_palette(3))
            self.assertEqual(run_info["steps"][0]["label_colors"]["palette"], "scanpy")

    def test_label_names_with_symbols(self):
        # クラスタ名に「+」「/」「.」を含むデータ（GSE200198 の Ni+、S1/FoxQ2d、cnidocytes.mature。2026-12-04）。
        # 始点の指定・遷移ペアの評価・図の保存が、名前の記号で止まらないこと
        names = {"A": "progenitor", "B": "Ni+", "C": "S1/FoxQ2d.mature"}
        with tempfile.TemporaryDirectory() as d:
            a = simulated(3)
            a.obs["clusters"] = a.obs["clusters"].map(names)
            path = os.path.join(d, "in.h5ad")
            a.write_h5ad(path)
            pairs = [[names["A"], names["B"]], [names["B"], names["C"]]]
            cfg = base_config(label_palette="scanpy", latent_time_root=names["A"],
                              expected_transitions={"label_column": "clusters", "pairs": pairs,
                                                    "caution": [{"pair": pairs[1], "reason": "テスト用の注意"}]})
            prefix, metrics, run_info = self.run_all(d, cfg, path)
            for m, r in metrics["models"].items():
                pp = r["cbdir"]["umap"]["per_pair"]
                self.assertEqual(sorted(pp), sorted(f"{s} -> {t}" for s, t in pairs))
                self.assertTrue(pp["Ni+ -> S1/FoxQ2d.mature"]["caution"])
                self.assertIn("S1/FoxQ2d.mature", r["icvcoh"]["per_cluster"])
                for kind in ("stream", "arrow"):
                    self.assertTrue(os.path.getsize(f"{prefix}.{m}.umap.{kind}.png") > 0)
            dyn = run_info["steps"][3]
            self.assertEqual(dyn["latent_time_root"]["cluster"], "progenitor")
            self.assertEqual(dyn["latent_time_root"]["n_cells"], int((a.obs["clusters"] == "progenitor").sum()))
            self.assertTrue(os.path.exists(f"{prefix}.dynamical.umap.latent_time.png"))


class TestNeighborsTransformer(unittest.TestCase):
    """preprocess の近傍を sklearn の総当たりに固定したこと（docs/architecture.md 12節。2026-11-28）。

    scanpy 1.11.5 は transformer を指定しないと、細胞が 8,192 以上で pynndescent に切り替わり、
    pynndescent 0.7.0 と scipy 1.16.3 の組み合わせでは止まる（GSE229578）。
    - 8,192 を超える細胞でも preprocess が通り、近傍が総当たりの kNN と一致すること
    - 8,192 未満では、指定が無いとき（これまでの run）と距離行列が同じになること（前の結果が変わらない）
    """

    def preprocess(self, a, d, n_neighbors=15):
        path = os.path.join(d, "in.h5ad")
        a.write_h5ad(path)
        cfg = base_config(preprocess={"min_shared_counts": 5, "n_top_genes": 2000, "n_pcs": 10, "n_neighbors": n_neighbors})
        cfg_path = os.path.join(d, "config.json")
        with open(cfg_path, "w", encoding="utf-8") as f:
            f.write(json.dumps(cfg, ensure_ascii=False) + "\n")
        prefix = os.path.join(d, "GSE0")
        cwd = os.getcwd()
        os.chdir(d)
        try:
            P.main(["preprocess", "--config", cfg_path, "--input", path, "--out-prefix", prefix])
        finally:
            os.chdir(cwd)
        import anndata as ad
        with open(f"{prefix}.preprocess.info.json", encoding="utf-8") as f:
            info = json.load(f)
        return ad.read_h5ad(f"{prefix}.preprocessed.h5ad"), info

    def test_many_cells(self):
        import scvelo as scv
        from sklearn.neighbors import NearestNeighbors

        n = 8300  # scanpy が pynndescent に切り替わる 8,192 を超える
        # 遺伝子が 50 未満だと scanpy は PCA ではなく X で近傍を求めるので、実際のデータと同じく PCA を使う数にする
        a = scv.datasets.simulation(n_obs=n, n_vars=80, random_seed=1)
        for k in ("spliced", "unspliced"):
            a.layers[k] = np.clip(np.round(a.layers[k]), 0, None).astype(np.float32)
        a.X = a.layers["spliced"].copy()
        a.obs["clusters"] = "A"
        with tempfile.TemporaryDirectory() as d:
            v, info = self.preprocess(a, d)
        self.assertEqual(v.n_obs, n)
        self.assertGreaterEqual(info["n_genes_after_hvg"], 50)
        self.assertEqual(info["params"]["neighbors_transformer"], "sklearn")
        dist = v.obsp["distances"].tocsr()
        k = np.diff(dist.indptr)
        self.assertEqual((int(k.min()), int(k.max())), (14, 14))  # n_neighbors=15 から自分自身を除く
        # 総当たりの kNN（PCA の空間、ユークリッド距離）と、近傍までの距離が一致すること。
        # 合成データは数えた値を丸めているので同じ距離の細胞があり、近傍の番号は入れ替わりうる。距離を小さい順に並べて比べる
        nn = NearestNeighbors(n_neighbors=15, algorithm="brute").fit(v.obsm["X_pca"])
        want, _ = nn.kneighbors(v.obsm["X_pca"])
        rows = np.random.default_rng(0).choice(n, 300, replace=False)
        for i in rows:
            got = np.sort(dist.data[dist.indptr[i]:dist.indptr[i + 1]])
            np.testing.assert_allclose(got, want[i, 1:], rtol=1e-4, atol=1e-5, err_msg=str(i))

    def test_same_as_default_below_8192(self):
        import scanpy as sc

        a = simulated(0)
        with tempfile.TemporaryDirectory() as d:
            v, _ = self.preprocess(a, d)
        # 同じ PCA から、transformer を指定しない（これまでの run と同じ）近傍を作り直して比べる
        b = v.copy()
        sc.pp.neighbors(b, n_neighbors=15, n_pcs=v.obsm["X_pca"].shape[1], random_state=0)
        for key in ("distances", "connectivities"):
            x = v.obsp[key].tocsr()
            y = b.obsp[key].tocsr()
            self.assertEqual((x != y).nnz, 0, key)


class TestConfigFile(unittest.TestCase):
    """版4（解析条件をファイルで渡す）で、pipeline.py が読む条件が版3（文字列を write_lines でファイルにしたもの）と同じか。

    config/datasets.yaml の練習の対象（selected_practice: true、practice_mode に downstream）すべてで確かめる。
    scripts/make_run_inputs.py を読み込むので、リポジトリ全体を作業ディレクトリにして実行する（docs/methods.md 1.7）。
    """

    @classmethod
    def setUpClass(cls):
        import importlib.util
        import yaml
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        spec = importlib.util.spec_from_file_location("make_run_inputs", os.path.join(root, "scripts", "make_run_inputs.py"))
        cls.M = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.M)
        with open(os.path.join(root, "config", "datasets.yaml"), encoding="utf-8") as f:
            ds = yaml.safe_load(f)["datasets"]
        cls.targets = [d for d in ds
                       if d.get("selected_practice") is True and "downstream" in (d.get("practice_mode") or [])]

    def test_same_as_v3(self):
        self.assertGreater(len(self.targets), 0)
        with tempfile.TemporaryDirectory() as d:
            # 書き出し先を一時ディレクトリにする（リポジトリの local/ に書かない）
            orig_root = self.M.REPO_ROOT
            self.M.REPO_ROOT = __import__("pathlib").Path(d)
            try:
                for t in self.targets:
                    gid = t["geo_id"]
                    with self.subTest(geo_id=gid):
                        # 版3：文字列を write_lines([文字列]) でファイルにしたもの（1行と改行）
                        v3_str = self.M.analysis_config(t)
                        v3_path = os.path.join(d, f"{gid}.v3.txt")
                        with open(v3_path, "w", encoding="utf-8") as f:
                            f.write(v3_str + "\n")
                        # 版4：make_run_inputs.py が書くファイル
                        uploads = []
                        uri = self.M.config_file(t, "bucket", "velocity_batch", uploads)
                        (lpath, key, sha), = uploads
                        v4_path = os.path.join(d, lpath)
                        with open(v3_path, "rb") as f1, open(v4_path, "rb") as f2:
                            self.assertEqual(f1.read(), f2.read())
                        self.assertEqual(P.load_config(v4_path), P.load_config(v3_path))
                        self.assertEqual(P.load_config(v4_path), json.loads(v3_str))
                        self.assertEqual(uri, f"s3://bucket/{key}")
                        self.assertEqual(key, f"run-inputs/velocity_batch/{gid}/{sha[:12]}.json")
                        # 同じ条件なら同じ名前（2回目も同じ URI、ファイルの中身も変わらない）
                        self.assertEqual(self.M.config_file(t, "bucket", "velocity_batch", []), uri)
            finally:
                self.M.REPO_ROOT = orig_root

    def test_param_lengths(self):
        # 版3の入力（文字列）は上限を超えるものがあり、版4（S3 の URI）はすべて上限以下
        v3 = {"datasets": [{"analysis_config": self.M.analysis_config(t)} for t in self.targets]}
        self.assertTrue(self.M.check_param_lengths(v3))
        uri = "s3://" + "b" * 63 + "/run-inputs/velocity_batch/GSE000000/" + "0" * 12 + ".json"
        self.assertEqual(self.M.check_param_lengths({"datasets": [{"analysis_config": uri}]}), [])
        self.assertTrue(self.M.check_param_lengths({"x": "あ" * 400}))  # 400 文字でも 1200 バイト


if __name__ == "__main__":
    unittest.main()
