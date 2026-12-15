"""src/rnavelocity/velocyto_repro.py の単体テスト（unittest）。

- TestNpStackCompat・TestFitEvaluate：velocyto イメージで実行する（velocyto が無ければ飛ばす）。
  合成データ（600細胞 × 400遺伝子の loom と細胞型アノテーションの CSV）で fit → evaluate を通し、出力の形を確かめる。
  パラメータは合成データに合わせて小さくする（著者の値は TestConfigFromDatasets で確かめる）。数値の妥当性は見ない。
- TestConfig：解析条件の確認（numpy だけで動く。どちらのイメージでもよい）。
- TestConfigFromDatasets：config/datasets.yaml から make_run_inputs.py が作る条件が、著者のノートブックの値と同じこと
  （PyYAML が要るので scvelo イメージで実行する。無ければ飛ばす）。
実行方法は docs/methods.md 3.6。
"""

import copy
import importlib.util
import json
import os
import tempfile
import types
import unittest
from pathlib import Path

import numpy as np

from rnavelocity import velocyto_repro as R

REPO_ROOT = Path(__file__).resolve().parent.parent
HAVE_VELOCYTO = importlib.util.find_spec("velocyto") is not None
HAVE_YAML = importlib.util.find_spec("yaml") is not None

N_CELLS, N_GENES = 600, 400
PREFIX = "all_sgete_4GU75:"  # 16文字（著者と同じく x[16:29] を切り出す）


def small_config(**over):
    cfg = {
        "geo_id": "GSE0",
        "label_column": "final_Id",
        "annotation_cell_id": "New_CBC",
        "cell_id_slice": [16, 29],
        "label_color_column": "col_hex",
        "embedding_columns": ["tSNE1", "tSNE2"],
        "seed": 0,
        "params": {
            "score_cv_vs_mean": {"N": 200, "max_expr_avg": 35},
            "score_detection_levels": {"min_expr_counts": 3, "min_cells_express": 3,
                                       "min_expr_counts_U": 3, "min_cells_express_U": 3},
            "pca_n_comps_threshold": 0.01,
            "knn_imputation": {"k": 20, "balanced": True, "b_sight": 160, "b_maxl": 80},
            "fit_gammas": {"limit_gamma": True},
            "calculate_shift": {"assumption": "constant_velocity"},
            "extrapolate_cell_at_t": {"delta_t": 1},
            "estimate_transition_prob": {"hidim": "Sx_sz", "embed": "ts", "transform": "sqrt",
                                         "n_neighbors": 100, "knn_random": True, "sampled_fraction": 1},
            "calculate_embedding_shift": {"sigma_corr": 0.02},
            "calculate_grid_arrows": {"smooth": 0.5, "steps": [20, 20], "n_neighbors": 50},
            "plot_grid_arrows_min_mass": 1,
            "markov": {"grid_steps": [40, 40], "forward_n_steps": 50, "backward_n_steps": 60,
                       "forward_percentiles": [3, 97], "backward_percentiles": [3, 98]},
        },
        "evaluation": {"n_neighbors": 10},
        "expected_transitions": {
            "label_column": "final_Id",
            "pairs": [["early", "mid"], ["mid", "late"]],
            "caution": [{"pair": ["mid", "late"], "reason": "テスト"}],
        },
        "sources": {"repro_velocyto": "テスト", "expected_transitions": "テスト"},
    }
    cfg.update(over)
    return cfg


def write_synthetic(d, drop_annotation_cell=False):
    """擬時間に沿って発現が変わる合成データ（loom と細胞型アノテーションの CSV）。tSNE の x が擬時間。"""
    import loompy
    import pandas as pd

    rng = np.random.default_rng(0)
    t = np.sort(rng.uniform(0, 1, N_CELLS))
    phase = rng.uniform(0, 1, N_GENES)
    rate = rng.uniform(0.5, 5, N_GENES)
    mu_s = rate * (1 + np.sin(2 * np.pi * (t[:, None] - phase[None, :])))
    mu_u = 0.3 * rate * (1 + np.sin(2 * np.pi * (t[:, None] + 0.1 - phase[None, :])))
    S = rng.poisson(mu_s).T.astype(np.uint32)  # loom は 遺伝子 × 細胞
    U = rng.poisson(mu_u).T.astype(np.uint32)
    A = rng.poisson(0.05 * mu_s).T.astype(np.uint32)
    barcodes = [f"{'ACGT'[i % 4]}{i:012d}" for i in range(N_CELLS)]  # 13文字
    cell_ids = np.array([f"{PREFIX}{b}x" for b in barcodes])
    genes = np.array([f"g{i}" for i in range(N_GENES)])
    loom = os.path.join(d, "synthetic.loom")
    loompy.create(loom, {"": S, "spliced": S, "unspliced": U, "ambiguous": A},
                  {"Gene": genes, "Accession": genes}, {"CellID": cell_ids})
    labels = np.array(["early", "mid", "late"])[np.minimum((t * 3).astype(int), 2)]
    colors = {"early": "#1f77b4", "mid": "#ff7f0e", "late": "#2ca02c"}
    ann = pd.DataFrame({
        "New_CBC": barcodes,
        "final_Id": labels,
        "col_hex": [colors[x] for x in labels],
        "tSNE1": t * 10,
        "tSNE2": rng.normal(0, 0.5, N_CELLS),
        "time": "0h",
    }, index=[f"cell{i}" for i in range(N_CELLS)])
    # loom に無い行（実データでも細胞型アノテーションの CSV の方が多い）
    extra = ann.iloc[:5].copy()
    extra["New_CBC"] = [f"N{i:012d}" for i in range(5)]  # loom のバーコード（A・C・G・T で始まる）と重ならない
    extra.index = [f"extra{i}" for i in range(5)]
    ann = pd.concat([ann, extra])
    if drop_annotation_cell:
        ann = ann.iloc[1:]
    csv = os.path.join(d, "annot.csv")
    ann.to_csv(csv)
    return loom, csv, labels


class TestConfig(unittest.TestCase):
    def test_small_config_ok(self):
        R.validate_config(small_config())

    def test_missing_key(self):
        cfg = small_config()
        del cfg["seed"]
        with self.assertRaisesRegex(ValueError, "seed"):
            R.validate_config(cfg)

    def test_knn_random_required(self):
        cfg = small_config()
        cfg["params"]["estimate_transition_prob"]["knn_random"] = False
        with self.assertRaisesRegex(ValueError, "knn_random"):
            R.validate_config(cfg)

    def test_n_jobs_not_in_config(self):
        cfg = small_config()
        cfg["params"]["knn_imputation"]["n_jobs"] = 16
        with self.assertRaisesRegex(ValueError, "n_jobs"):
            R.validate_config(cfg)

    def test_caution_must_be_in_pairs(self):
        cfg = small_config()
        cfg["expected_transitions"]["caution"] = [{"pair": ["early", "late"], "reason": "x"}]
        with self.assertRaisesRegex(ValueError, "caution"):
            R.validate_config(cfg)

    def test_pair_clusters_order(self):
        self.assertEqual(R.pair_clusters(small_config()), ["early", "mid", "late"])

    def test_markov_by_cluster(self):
        labels = np.array(["a", "a", "b", "b", "c"])
        cells = np.array([0, 1, 2, 3])
        r = R.markov_by_cluster(np.array([0.0, 1.0, 2.0, 3.0]), cells, labels, [0, 100])
        self.assertEqual(r["per_cluster"]["b"]["n_cells"], 2)
        self.assertAlmostEqual(r["per_cluster"]["b"]["mean"], (2 / 3 + 1) / 2)
        self.assertEqual(r["ranked_by_mean"], ["b", "a"])
        self.assertNotIn("c", r["per_cluster"])  # Markov 過程に使っていない細胞は数えない


@unittest.skipUnless(HAVE_VELOCYTO, "velocyto が無い（velocyto イメージで実行する）")
class TestNpStackCompat(unittest.TestCase):
    def test_numpy_rejects_generator(self):
        # 互換の修正が要る理由：numpy 1.24 以降は np.stack に generator を渡すと TypeError
        with self.assertRaises(TypeError):
            np.stack((np.arange(3) for _ in range(2)), 0)

    def test_compat_only_in_velocyto_analysis(self):
        import velocyto.analysis as va

        R.install_np_stack_compat(va)
        self.assertIsInstance(va.np, R._NumpyStackCompat)
        got = va.np.stack((np.arange(3) * i for i in range(4)), 0)
        np.testing.assert_array_equal(got, np.stack([np.arange(3) * i for i in range(4)], 0))
        # numpy 本体は変えていない
        with self.assertRaises(TypeError):
            np.stack((np.arange(3) for _ in range(2)), 0)
        # ほかの名前は numpy 本体のもの
        self.assertIs(va.np.random, np.random)
        self.assertIs(va.np.linalg, np.linalg)
        # 2回目は何もしない（代理を重ねない）
        self.assertEqual(R.install_np_stack_compat(va), {"np_stack_generator": "適用済み"})
        self.assertIs(va.np._base, np)

    def test_same_random_draws(self):
        # generator を list にしても、np.random.choice を呼ぶ順序は同じ（同じ seed で同じ結果）
        p = np.linspace(0.5, 0.1, 10)
        p /= p.sum()
        np.random.seed(15071990)
        a = R._NumpyStackCompat(np).stack((np.random.choice(10, size=(5,), replace=False, p=p) for _ in range(7)), 0)
        np.random.seed(15071990)
        b = np.stack([np.random.choice(10, size=(5,), replace=False, p=p) for _ in range(7)], 0)
        np.testing.assert_array_equal(a, b)


@unittest.skipUnless(HAVE_VELOCYTO, "velocyto が無い（velocyto イメージで実行する）")
class TestFitEvaluate(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.tmp.name
        cls.cwd = os.getcwd()
        os.chdir(d)  # fit は loom を作業ディレクトリに展開する
        loom, csv, cls.labels = write_synthetic(d)
        # 入力は loom.gz（実データと同じ形）
        import gzip
        import shutil

        with open(loom, "rb") as fi, gzip.open(loom + ".gz", "wb") as fo:
            shutil.copyfileobj(fi, fo)
        os.remove(loom)
        cls.cfg_path = os.path.join(d, "config.json")
        with open(cls.cfg_path, "w", encoding="utf-8") as f:
            f.write(json.dumps(small_config(), ensure_ascii=False) + "\n")
        cls.out = os.path.join(d, "GSE0")
        R.main(["fit", "--config", cls.cfg_path, "--matrix", loom + ".gz", "--annotation", csv,
                "--n-jobs", "2", "--out-prefix", cls.out])
        R.main(["evaluate", "--config", cls.cfg_path, "--fit", f"{cls.out}.velocyto.npz",
                "--fit-info", f"{cls.out}.velocyto_fit.info.json", "--container", "rnavelocity/velocyto:test",
                "--container-digest", "sha256:" + "0" * 64, "--out-prefix", cls.out])
        cls.loom_gz, cls.csv = loom + ".gz", csv

    @classmethod
    def tearDownClass(cls):
        os.chdir(cls.cwd)
        cls.tmp.cleanup()

    def load(self, name):
        with open(f"{self.out}.{name}", encoding="utf-8") as f:
            return json.load(f)

    def test_figures(self):
        info = self.load("velocyto_fit.info.json")
        names = ["tsne.clusters", "tsne.arrows", "tsne.grid", "tsne.markov_end", "tsne.markov_start"]
        self.assertEqual(info["figures"], [f"GSE0.velocyto.{n}.png" for n in names])
        for f in info["figures"]:
            self.assertGreater(os.path.getsize(os.path.join(self.tmp.name, f)), 1000)

    def test_fit_info(self):
        info = self.load("velocyto_fit.info.json")
        self.assertEqual(info["n_cells_loom"], N_CELLS)
        self.assertEqual(info["annotation"]["n_matched"], N_CELLS)
        self.assertEqual(info["annotation"]["n_annotation_rows"], N_CELLS + 5)
        self.assertGreater(info["n_genes_used"], 0)
        self.assertGreater(info["n_comps"], 0)
        self.assertIn("np_stack_generator", info["compat"])
        self.assertEqual(info["packages"]["velocyto"], "0.17.17")
        self.assertFalse(os.path.exists(os.path.join(self.tmp.name, "synthetic.loom")))  # 展開した loom は消す

    def test_npz(self):
        z = np.load(f"{self.out}.velocyto.npz", allow_pickle=False)
        self.assertEqual(z["embedding"].shape, (N_CELLS, 2))
        self.assertEqual(z["delta_embedding"].shape, (N_CELLS, 2))
        self.assertTrue(np.all(np.isfinite(z["delta_embedding"])))
        self.assertEqual(z["knn_pca"].shape, (N_CELLS, 10))
        self.assertFalse(np.any(z["knn_pca"] == np.arange(N_CELLS)[:, None]))  # 自分自身を含まない
        np.testing.assert_array_equal(z["labels"], self.labels)
        self.assertEqual(z["velocity_subset"].shape[0], N_CELLS)  # 全細胞が遷移ペアのクラスタ
        self.assertEqual(z["markov_forward"].shape, z["markov_cells"].shape)
        # 埋め込みは細胞型アノテーションの CSV の tSNE そのもの（x は擬時間 × 10 なので 0〜10）
        self.assertTrue(0 <= z["embedding"][:, 0].min() and z["embedding"][:, 0].max() <= 10)

    def test_metrics(self):
        m = self.load("velocyto.metrics.json")
        self.assertEqual(set(m["cbdir"]), {"tsne", "tsne_random_control"})
        per = m["cbdir"]["tsne"]["per_pair"]
        self.assertEqual(list(per), ["early -> mid", "mid -> late"])
        self.assertTrue(per["mid -> late"]["caution"])
        self.assertFalse(per["early -> mid"]["caution"])
        for rec in per.values():
            self.assertGreater(rec["n_boundary_cells"], 0)
            self.assertLessEqual(abs(rec["score"]), 1)
        self.assertEqual(list(m["icvcoh"]["per_cluster"]), ["early", "mid", "late"])
        self.assertEqual(m["neighbors"]["n_neighbors_per_cell"], {"min": 10, "max": 10})
        for k in ("end_forward", "start_backward"):
            self.assertLessEqual(set(m["markov"][k]["per_cluster"]), {"early", "mid", "late"})
            self.assertEqual(len(m["markov"][k]["ranked_by_mean"]), len(m["markov"][k]["per_cluster"]))

    def test_run_info(self):
        r = self.load("velocyto.run_info.json")
        self.assertEqual(r["container"]["digest"], "sha256:" + "0" * 64)
        self.assertEqual([s["step"] for s in r["steps"]], ["velocyto_fit", "evaluate"])
        self.assertEqual(r["config"]["geo_id"], "GSE0")

    def test_missing_annotation_cell_stops(self):
        with tempfile.TemporaryDirectory() as d:
            loom, csv, _ = write_synthetic(d, drop_annotation_cell=True)
            cfg = os.path.join(d, "c.json")
            with open(cfg, "w", encoding="utf-8") as f:
                f.write(json.dumps(small_config()) + "\n")
            with self.assertRaises(SystemExit) as cm:
                R.main(["fit", "--config", cfg, "--matrix", loom, "--annotation", csv,
                        "--out-prefix", os.path.join(d, "x")])
            self.assertIn("細胞型アノテーションの CSV にありません", str(cm.exception))


@unittest.skipUnless(HAVE_YAML, "PyYAML が無い（scvelo イメージで実行する）")
class TestConfigFromDatasets(unittest.TestCase):
    """datasets.yaml の repro_velocyto から作る条件が、著者のノートブック（f778d76）の値と同じこと。"""

    @classmethod
    def setUpClass(cls):
        import yaml

        spec = importlib.util.spec_from_file_location("make_run_inputs", REPO_ROOT / "scripts" / "make_run_inputs.py")
        cls.mri = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.mri)
        with open(REPO_ROOT / "config" / "datasets.yaml", encoding="utf-8") as f:
            ds = yaml.safe_load(f)["datasets"]
        cls.d = next(d for d in ds if d["geo_id"] == "GSE103633")
        cls.cfg = json.loads(cls.mri.repro_config(cls.d))

    def test_notebook_values(self):
        p = self.cfg["params"]
        self.assertEqual(p["score_cv_vs_mean"], {"N": 4000, "max_expr_avg": 35})
        self.assertEqual(p["score_detection_levels"], {"min_expr_counts": 3, "min_cells_express": 3,
                                                       "min_expr_counts_U": 3, "min_cells_express_U": 3})
        self.assertEqual(p["pca_n_comps_threshold"], 0.002)
        self.assertEqual(p["knn_imputation"], {"k": 200, "balanced": True, "b_sight": 200 * 8, "b_maxl": 200 * 4})
        self.assertEqual(p["fit_gammas"], {"limit_gamma": True})
        self.assertEqual(p["calculate_shift"], {"assumption": "constant_velocity"})
        self.assertEqual(p["extrapolate_cell_at_t"], {"delta_t": 1})
        # psc はノートブックには無く、0.13.8 の既定（1.0）を明示したもの（datasets.yaml のコメント）
        self.assertEqual(p["estimate_transition_prob"], {"hidim": "Sx_sz", "embed": "ts", "transform": "sqrt",
                                                         "n_neighbors": 5000, "knn_random": True, "sampled_fraction": 1,
                                                         "psc": 1.0})
        self.assertEqual(p["calculate_embedding_shift"], {"sigma_corr": 0.02})
        self.assertEqual(p["calculate_grid_arrows"], {"smooth": 0.5, "steps": [50, 50], "n_neighbors": 300})
        self.assertEqual(p["plot_grid_arrows_min_mass"], 15)
        self.assertEqual(p["markov"], {"grid_steps": [200, 200], "forward_n_steps": 2500, "backward_n_steps": 3000,
                                       "forward_percentiles": [3, 97], "backward_percentiles": [3, 98]})

    def test_inputs(self):
        c = self.cfg
        self.assertEqual(c["cell_id_slice"], [16, 29])
        self.assertEqual(c["annotation_cell_id"], "New_CBC")
        self.assertEqual(c["label_column"], "final_Id")
        self.assertEqual(c["label_color_column"], "col_hex")
        self.assertEqual(c["embedding_columns"], ["tSNE1", "tSNE2"])
        self.assertEqual(c["expected_transitions"]["pairs"], self.d["expected_transitions"]["pairs"])
        self.assertIn("f778d76887f557764cd16aae441550caa4a0f23b", c["sources"]["repro_velocyto"])
        R.validate_config(c)

    def test_config_file_differs_from_scvelo(self):
        # 同じデータでも、scVelo の試行（velocity_batch）とは別の解析条件のファイルになる
        a = self.mri.config_bytes(self.d, "velocyto_repro")
        b = self.mri.config_bytes(self.d, "velocity_batch")
        self.assertNotEqual(a, b)
        self.assertTrue(a.endswith(b"\n") and a.count(b"\n") == 1)

    def test_repro_config_is_deterministic(self):
        self.assertEqual(self.mri.repro_config(copy.deepcopy(self.d)), self.mri.repro_config(self.d))


if __name__ == "__main__":
    unittest.main()
