"""seurat_labels（workflows/seurat_labels/main.wdl）のタスクのコマンドを、小さな合成の Seurat の rds で seuratobject イメージの中で通すテスト。

- WDL の extract_labels の command <<< >>> をそのまま取り出し、WDL と同じく共通の字下げを除き（heredoc の終わりの行のため）、
  ~{...} を値に置き換えて、seuratobject イメージの bash で実行する（tests/test_star_index_synthetic.py と同じやり方）。
- 合成データ：SeuratObject の CreateSeuratObject で作った 30 細胞 × 20 遺伝子の Seurat オブジェクト（乱数の種を固定）。
  細胞名は Seurat で試料を合わせた形（<バーコード>-1_<番号>）。meta.data に orig.ident（2試料）と cluster_name、
  active.ident にクラスタ名（水準の順は gut・neoblast・tegument 1）、reductions に umap（2次元）と pca（5次元）。
  saveRDS（rds の中も gzip）した後に、さらに gzip（GEO の rds.gz と同じ形）。
- 確かめること
  - labels.csv：細胞名・active_ident・meta.data の列・umap_1・umap_2・pca_1・pca_2 が、作った値と同じであること
  - idents.tsv：水準の順と細胞数。ident_by_sample.tsv：クラスタ × orig.ident の数
  - seurat_summary.txt：クラス・細胞数・reductions・CSV の sha256。展開した rds が残らないこと
- 実行の条件：HealthOmics の run に合わせて、ネットワークを切る（--network none）。
- Mac の上で動かす（Docker が要る。python3 の標準ライブラリだけ）。Docker やイメージが無ければ飛ばす。
    python3 -I tests/test_seurat_labels_synthetic.py -v
  イメージは config/containers.yaml の seuratobject（環境変数 SEURATOBJECT_IMAGE で変えられる）。
"""

import csv
import hashlib
import importlib.util
import os
import re
import shutil
import subprocess
import tempfile
import textwrap
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
WDL = REPO_ROOT / "workflows" / "seurat_labels" / "main.wdl"

_spec = importlib.util.spec_from_file_location("star_test", REPO_ROOT / "tests" / "test_star_index_synthetic.py")
_star = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_star)
render = _star.render

PREFIX = "SYN_adult"

# 合成の Seurat オブジェクトを作る R のコード（seuratobject イメージの Rscript で実行する）
MAKE_RDS = r"""
suppressPackageStartupMessages(library(SeuratObject))
set.seed(20261121)
n <- 30; g <- 20
bases <- c("A", "C", "G", "T")
bc <- vapply(seq_len(n), function(i) paste(sample(bases, 16, replace = TRUE), collapse = ""), "")
cells <- paste0(bc, "-1_", ifelse(seq_len(n) <= 18, 1, 2))
m <- matrix(rpois(n * g, 3), nrow = g, dimnames = list(paste0("Smp-", seq_len(g)), cells))
obj <- CreateSeuratObject(counts = as(m, "dgCMatrix"), project = "syn")
obj$orig.ident <- factor(ifelse(seq_len(n) <= 18, "Female3", "Male1"))
labs <- c("neoblast", "gut", "tegument 1")[(seq_len(n) %% 3) + 1]
obj$cluster_name <- labs
Idents(obj) <- factor(labs, levels = c("gut", "neoblast", "tegument 1"))
umap <- cbind(UMAP_1 = seq_len(n) * 0.5, UMAP_2 = -seq_len(n) * 0.25); rownames(umap) <- cells
pca <- matrix(seq_len(n * 5) / 10, nrow = n, dimnames = list(cells, paste0("PC_", 1:5)))
obj[["umap"]] <- CreateDimReducObject(embeddings = umap, key = "UMAP_", assay = "RNA")
obj[["pca"]] <- CreateDimReducObject(embeddings = pca, key = "PC_", assay = "RNA")
saveRDS(obj, "/data/in/obj.rds")
write.csv(data.frame(cell = cells, orig = as.character(obj$orig.ident), label = labs,
                     u1 = umap[, 1], u2 = umap[, 2], p1 = pca[, 1], p2 = pca[, 2]), "/data/in/expected.csv", row.names = FALSE)
"""


def image():
    if os.environ.get("SEURATOBJECT_IMAGE"):
        return os.environ["SEURATOBJECT_IMAGE"]
    text = (REPO_ROOT / "config" / "containers.yaml").read_text(encoding="utf-8")
    block = re.search(r"^  seuratobject:\n((?:    .*\n)+)", text, re.M).group(1)
    repo = re.search(r"repository:\s*(\S+)", block).group(1)
    tag = re.search(r"tag:\s*(\S+)", block).group(1)
    return f"{repo}:{tag}"


def task_command(task="extract_labels"):
    text = WDL.read_text(encoding="utf-8")
    m = re.search(r"^task " + task + r" \{.*?command <<<\n(.*?)\n\s*>>>", text, re.S | re.M)
    if not m:
        raise AssertionError(f"{task} の command が見つかりません")
    # WDL の command <<< >>> は共通の字下げを除く（heredoc の終わりの行 REOF が行頭になる）
    return textwrap.dedent(m.group(1))


def docker_bash(data_dir, workdir, script):
    cmd = ["docker", "run", "--rm", "--platform", "linux/amd64", "--network", "none",
           "-v", f"{data_dir}:/data", "-w", workdir, image(), "bash", "-c", script]
    return subprocess.run(cmd, capture_output=True, text=True)


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


@unittest.skipUnless(shutil.which("docker"), "Docker が無い（Mac で実行する）")
class TestSeuratLabelsSynthetic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        r = subprocess.run(["docker", "image", "inspect", image()], capture_output=True)
        if r.returncode != 0:
            raise unittest.SkipTest(f"{image()} が手元に無い（scripts/build_push.sh でビルドする）")
        cls.tmp = tempfile.TemporaryDirectory()
        cls.d = Path(cls.tmp.name)
        (cls.d / "in").mkdir()
        (cls.d / "in" / "make.R").write_text(MAKE_RDS)
        mk = docker_bash(cls.d, "/data/in", "set -euo pipefail\nRscript make.R\npigz -c obj.rds > obj.rds.gz\nrm obj.rds\n")
        if mk.returncode != 0:
            raise AssertionError("合成の rds を作れません: " + (mk.stdout + mk.stderr)[-2000:])
        cls.expected = read_csv(cls.d / "in" / "expected.csv")
        cls.work = cls.d / "work"
        cls.work.mkdir()
        cls.task = docker_bash(cls.d, "/data/work", render(task_command(), {
            "prefix": PREFIX, "rds_gz": "/data/in/obj.rds.gz", "sample_column": "orig.ident", "cpu": 2}))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def setUp(self):
        self.assertEqual(self.task.returncode, 0, (self.task.stdout + self.task.stderr)[-4000:])

    def test_outputs(self):
        self.assertEqual(sorted(p.name for p in self.work.iterdir()), sorted(
            ["extract.R", f"{PREFIX}.labels.csv", f"{PREFIX}.idents.tsv", f"{PREFIX}.ident_by_sample.tsv",
             f"{PREFIX}.seurat_summary.txt"]))
        self.assertNotIn("警告", self.task.stderr)

    def test_labels_csv(self):
        rows = read_csv(self.work / f"{PREFIX}.labels.csv")
        self.assertEqual(len(rows), 30)
        self.assertEqual(list(rows[0])[:2], ["cell", "active_ident"])
        for c in ("orig.ident", "nCount_RNA", "nFeature_RNA", "cluster_name", "umap_1", "umap_2", "pca_1", "pca_2"):
            self.assertIn(c, rows[0])
        self.assertNotIn("pca_3", rows[0])
        for got, exp in zip(rows, self.expected):
            self.assertEqual(got["cell"], exp["cell"])
            self.assertRegex(got["cell"], r"^[ACGT]{16}-1_[12]$")
            self.assertEqual((got["active_ident"], got["cluster_name"], got["orig.ident"]), (exp["label"], exp["label"], exp["orig"]))
            for k, e in (("umap_1", "u1"), ("umap_2", "u2"), ("pca_1", "p1"), ("pca_2", "p2")):
                self.assertAlmostEqual(float(got[k]), float(exp[e]), places=6)

    def test_idents(self):
        lines = (self.work / f"{PREFIX}.idents.tsv").read_text().splitlines()
        self.assertEqual(lines, ["ident\tn_cells", "gut\t10", "neoblast\t10", "tegument 1\t10"])
        by = [x.split("\t") for x in (self.work / f"{PREFIX}.ident_by_sample.tsv").read_text().splitlines()]
        self.assertEqual(by[0], ["ident", "Female3", "Male1"])
        counts = {r[0]: (int(r[1]), int(r[2])) for r in by[1:]}
        self.assertEqual(sum(a for a, _ in counts.values()), 18)
        self.assertEqual(sum(b for _, b in counts.values()), 12)

    def test_summary(self):
        s = dict(x.split("\t", 1) for x in (self.work / f"{PREFIX}.seurat_summary.txt").read_text().splitlines())
        self.assertTrue(s["class"].startswith("Seurat（package: SeuratObject"), s["class"])
        self.assertEqual((s["n_cells"], s["n_idents"], s["ident_slot"], s["reductions_slot"]), ("30", "3", "active.ident", "reductions"))
        self.assertIn("2 次元", s["reduction:umap"])
        self.assertIn("5 次元", s["reduction:pca"])
        self.assertEqual(s["seuratobject_version"], "5.4.0")
        self.assertEqual(s["labels_csv_sha256"], hashlib.sha256((self.work / f"{PREFIX}.labels.csv").read_bytes()).hexdigest())
        self.assertGreater(int(s["rds_bytes_uncompressed"]), 0)


if __name__ == "__main__":
    unittest.main()
