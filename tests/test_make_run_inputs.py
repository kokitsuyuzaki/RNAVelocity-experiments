"""scripts/make_run_inputs.py の star_index の入力（config/references.yaml から作るもの）と、
sra_to_fastq の入力（config/datasets.yaml の fastq_input から作るもの）、
fastq_counts の入力（datasets.yaml の fastq_input と files、references.yaml、chemistries.yaml から作るもの）、
fastq_compare の入力（datasets.yaml、references.yaml、fastq_counts の run の出力の場所から作るもの）、
fastq_velocity_input の入力（datasets.yaml の practice_b_input、fastq_compare の run の出力の場所から作るもの）と
velocity_batch --practice-b の DatasetSpec のテスト。
本番（selected_main: true の GSE146736）の star_index（wbps19_smansoni、絞らない）・sra_to_fastq（4 run、3本のリード）・
fastq_counts（4レーン）・fastq_compare（公開 h5ad 無し）・seurat_labels・fastq_annotated_input・velocity_batch --main のテスト。

- 実際の references.yaml の ensembl84 から、WDL（workflows/star_index/main.wdl）の入力と同じ名前・値の JSON ができること
- 足りない値（sha256、s3_key など）や不正な値で止まること
- コマンドとして実行すると、入力 JSON と空の uploads.tsv が書かれること
PyYAML が要るので scvelo イメージで実行する（docs/methods.md 1.7）。
"""

import copy
import importlib.util
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent

try:
    import yaml  # noqa: F401

    HAVE_YAML = True
except ImportError:
    HAVE_YAML = False


@unittest.skipUnless(HAVE_YAML, "PyYAML が無い（scvelo イメージで実行する）")
class TestStarIndexInputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import yaml

        spec = importlib.util.spec_from_file_location("make_run_inputs", REPO_ROOT / "scripts" / "make_run_inputs.py")
        cls.M = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.M)
        with open(REPO_ROOT / "config" / "references.yaml", encoding="utf-8") as f:
            cls.refs = yaml.safe_load(f)["references"]
        with open(REPO_ROOT / "config" / "containers.yaml", encoding="utf-8") as f:
            cls.fastq = yaml.safe_load(f)["images"]["fastq"]

    def inputs(self, refs=None, ref_id="ensembl84"):
        return self.M.star_index_inputs(refs or self.refs, ref_id, "bucket", "registry.example")

    def test_ensembl84(self):
        r = self.refs["ensembl84"]
        x = self.inputs()
        self.assertEqual(x["reference_id"], "ensembl84")
        self.assertEqual(x["genome_fasta_gz"], f"s3://bucket/{r['genome_fasta']['s3_key']}")
        self.assertEqual(x["gtf_gz"], f"s3://bucket/{r['gtf']['s3_key']}")
        self.assertEqual(x["gene_biotypes"], ["protein_coding", "lincRNA", "antisense"])
        self.assertIs(x["filter_biotypes"], True)
        self.assertNotIn("genome_sa_index_nbases", x)   # WDL の既定（14）のまま
        self.assertEqual(x["expected_genes"], 27998)
        self.assertEqual(x["sjdb_overhang"], 150)
        self.assertEqual(x["container_fastq"],
                         f"registry.example/{self.fastq['repository']}:{self.fastq['tag']}")
        # WDL にダイジェストの入力は無い（入れると HealthOmics が知らないパラメータとして断る）
        self.assertNotIn("container_fastq_digest", x)
        self.assertEqual(self.M.check_param_lengths(x), [])

    def test_wbps19(self):
        # 本番の GSE146736 の参照：gene_biotype で絞らない（版3）。--genomeSAindexNbases 13、--sjdbOverhang 57
        r = self.refs["wbps19_smansoni"]
        x = self.inputs(ref_id="wbps19_smansoni")
        self.assertEqual(x["genome_fasta_gz"], f"s3://bucket/{r['genome_fasta']['s3_key']}")
        self.assertEqual((x["gene_biotypes"], x["filter_biotypes"]), ([], False))
        self.assertEqual((x["expected_genes"], x["sjdb_overhang"], x["genome_sa_index_nbases"]), (9920, 57, 13))
        self.assertEqual(self.M.check_param_lengths(x), [])
        for name, f in {
            "絞らないのに biotype がある": lambda r: r["wbps19_smansoni"].update(gene_biotypes=["protein_coding"]),
            "絞る設定が文字列": lambda r: r["wbps19_smansoni"].update(filter_gene_biotypes="no"),
            "SAindexNbases が大きい": lambda r: r["wbps19_smansoni"].update(star_genome_sa_index_nbases=15),
        }.items():
            with self.subTest(name):
                refs = copy.deepcopy(self.refs)
                f(refs)
                with self.assertRaises(SystemExit):
                    self.inputs(refs, "wbps19_smansoni")

    def test_gencode_v32(self):
        # 本番の GSE229578 の参照：GENCODE v32 を 10x の 2020-A と同じく絞る（版4の filter_method = 10x_2020）。--sjdbOverhang 89
        r = self.refs["gencode_v32_grch38_10x2020a"]
        x = self.inputs(ref_id="gencode_v32_grch38_10x2020a")
        self.assertEqual(x["gtf_gz"], f"s3://bucket/{r['gtf']['s3_key']}")
        self.assertEqual((x["filter_biotypes"], x["filter_method"], len(x["gene_biotypes"])), (True, "10x_2020", 16))
        self.assertEqual((x["expected_genes"], x["sjdb_overhang"]), (36601, 89))
        self.assertNotIn("genome_sa_index_nbases", x)
        self.assertEqual(self.M.check_param_lengths(x), [])
        self.assertNotIn("filter_method", self.inputs())   # 既定（gene_biotype）は渡さない
        for name, f in {
            "知らない絞り方": lambda r: r["gencode_v32_grch38_10x2020a"].update(gtf_filter_method="cellranger"),
            "絞らないのに絞り方": lambda r: r["wbps19_smansoni"].update(gtf_filter_method="10x_2020"),
        }.items():
            with self.subTest(name):
                refs = copy.deepcopy(self.refs)
                f(refs)
                ref_id = "wbps19_smansoni" if "絞らない" in name else "gencode_v32_grch38_10x2020a"
                with self.assertRaises(SystemExit):
                    self.inputs(refs, ref_id)

    def test_names_match_wdl_inputs(self):
        # 入力 JSON のキーが、すべて star_index の workflow の input にあること
        wdl = (REPO_ROOT / "workflows" / "star_index" / "main.wdl").read_text(encoding="utf-8")
        block = re.search(r"workflow star_index \{\s*input \{(.*?)\}", wdl, re.S).group(1)
        names = set(re.findall(r"^\s*\S+(?:\[[^\]]*\])?\s+(\w+)", block, re.M))
        self.assertLessEqual(set(self.inputs()), names)
        self.assertLessEqual(set(self.inputs(ref_id="wbps19_smansoni")), names)
        self.assertLessEqual(set(self.inputs(ref_id="gencode_v32_grch38_10x2020a")), names)
        # 既定値の無い入力は、すべて入っていること
        required = set(re.findall(r"^\s*\S+\s+(\w+)\s*$", block, re.M))
        self.assertLessEqual(required, set(self.inputs()))

    def test_errors(self):
        cases = {
            "参照が無い": lambda r: r.pop("ensembl84"),
            "sha256 が無い": lambda r: r["ensembl84"]["gtf"].update(sha256=None),
            "s3_key が無い": lambda r: r["ensembl84"]["genome_fasta"].pop("s3_key"),
            "s3_key が URI": lambda r: r["ensembl84"]["gtf"].update(s3_key="s3://x/y.gtf.gz"),
            "biotype が空": lambda r: r["ensembl84"].update(gene_biotypes=[]),
            "遺伝子数が文字列": lambda r: r["ensembl84"].update(expected_genes="27998"),
            "overhang が無い": lambda r: r["ensembl84"].pop("star_sjdb_overhang"),
        }
        for name, f in cases.items():
            with self.subTest(name):
                refs = copy.deepcopy(self.refs)
                f(refs)
                with self.assertRaises(SystemExit):
                    self.inputs(refs)

    def test_command(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "star_index-ensembl84.json"
            env = dict(os.environ, S3_BUCKET="bucket", ECR_REGISTRY="registry.example")
            subprocess.run([sys.executable, str(REPO_ROOT / "scripts" / "make_run_inputs.py"), "star_index",
                            "--out", str(out)], check=True, env=env, capture_output=True)
            self.assertEqual(json.loads(out.read_text(encoding="utf-8")), self.inputs())
            self.assertEqual((Path(d) / "star_index-ensembl84.uploads.tsv").read_text(), "")
            # --geo-id は使わない
            r = subprocess.run([sys.executable, str(REPO_ROOT / "scripts" / "make_run_inputs.py"), "star_index",
                                "--geo-id", "GSE132188", "--out", str(out)], env=env, capture_output=True)
            self.assertNotEqual(r.returncode, 0)


@unittest.skipUnless(HAVE_YAML, "PyYAML が無い（scvelo イメージで実行する）")
class TestSraToFastqInputs(unittest.TestCase):
    """sra_to_fastq の入力（config/datasets.yaml の fastq_input と files から作るもの）。"""

    @classmethod
    def setUpClass(cls):
        import yaml

        spec = importlib.util.spec_from_file_location("make_run_inputs", REPO_ROOT / "scripts" / "make_run_inputs.py")
        cls.M = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.M)
        with open(REPO_ROOT / "config" / "datasets.yaml", encoding="utf-8") as f:
            cls.real = next(d for d in yaml.safe_load(f)["datasets"] if d["geo_id"] == "GSE132188")
        # 実際の datasets.yaml では、東京の SRA は削除済み（s3_deleted。2026-11-20）。正常の場合は、写し直した後の形
        # （s3_deleted を消したもの）で確かめる
        cls.d = copy.deepcopy(cls.real)
        next(f for f in cls.d["files"] if f["name"] == "SRR9201794").pop("s3_deleted", None)
        with open(REPO_ROOT / "config" / "containers.yaml", encoding="utf-8") as f:
            cls.fastq = yaml.safe_load(f)["images"]["fastq"]

    def inputs(self, d=None):
        return self.M.sra_to_fastq_inputs(d or self.d, "bucket", "registry.example")

    def test_deleted_sra(self):
        # 実際の datasets.yaml（削除済み）では止まる
        self.assertTrue(next(f for f in self.real["files"] if f["name"] == "SRR9201794").get("s3_deleted"))
        with self.assertRaises(SystemExit):
            self.inputs(copy.deepcopy(self.real))

    def test_gse132188(self):
        x = self.inputs()
        self.assertEqual(x, {
            "run_accessions": ["SRR9201794"],
            "sras": ["s3://bucket/raw/sra/SRR9201794/SRR9201794"],
            "expected_spots": [556154708],
            "read_lengths": [26, 151],
            "r1_read": 1,
            "r2_read": 2,
            "container_fastq": f"registry.example/{self.fastq['repository']}:{self.fastq['tag']}",
        })
        self.assertEqual(self.M.check_param_lengths(x), [])

    def test_names_match_wdl_inputs(self):
        wdl = (REPO_ROOT / "workflows" / "sra_to_fastq" / "main.wdl").read_text(encoding="utf-8")
        block = re.search(r"workflow sra_to_fastq \{\s*input \{(.*?)\}", wdl, re.S).group(1)
        names = set(re.findall(r"^\s*\S+\s+(\w+)", block, re.M))
        # 版3の vCPU の入力（既定値あり。make_run_inputs.py は渡さない）を除いて一致すること
        optional = {"small_max_spots", "medium_max_spots", "cpu_small", "cpu_medium", "cpu_large"}
        self.assertLessEqual(optional, names)
        self.assertEqual(set(self.inputs()), names - optional)

    def test_errors(self):
        def sra(d):
            return next(f for f in d["files"] if f["name"] == "SRR9201794")

        cases = {
            "fastq_input が無い": lambda d: d.pop("fastq_input"),
            "sra_file が files に無い": lambda d: d["fastq_input"].update(sra_file="SRR0000000"),
            "sra_file に /": lambda d: d["fastq_input"].update(sra_file="sra/SRR9201794"),
            "コピー前（置き換え記号）": lambda d: sra(d).update(s3_checksum_crc64nvme="<COPY_PENDING>"),
            "CRC64NVME が無い": lambda d: sra(d).pop("s3_checksum_crc64nvme"),
            "size が無い": lambda d: sra(d).pop("size"),
            "spot 数が 0": lambda d: d["fastq_input"].update(expected_spots=0),
            "リードの長さが1つ": lambda d: d["fastq_input"].update(read_lengths=[26]),
            "リードの長さが文字列": lambda d: d["fastq_input"].update(read_lengths=["26", 151]),
            "R1 の番号が範囲外": lambda d: d["fastq_input"].update(r1_read=3),
            "R1 と R2 が同じ": lambda d: d["fastq_input"].update(r1_read=2),
            "sra_file と runs の両方": lambda d: d["fastq_input"].update(runs=[{"sra_file": "SRR9201794"}]),
        }
        for name, f in cases.items():
            with self.subTest(name):
                d = copy.deepcopy(self.d)
                f(d)
                with self.assertRaises(SystemExit):
                    self.inputs(d)

    def test_command(self):
        import yaml

        script = str(REPO_ROOT / "scripts" / "make_run_inputs.py")
        env = dict(os.environ, S3_BUCKET="bucket", ECR_REGISTRY="registry.example")
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "sra_to_fastq-SRR9201794.json"
            # 実際の datasets.yaml（SRA は削除済み）では止まる
            r = subprocess.run([sys.executable, script, "sra_to_fastq", "--geo-id", "GSE132188", "--out", str(out)],
                               env=env, capture_output=True, text=True)
            self.assertNotEqual(r.returncode, 0)
            self.assertIn("削除済み", r.stderr)
            # 写し直した後の形（s3_deleted を消したもの）では作れる
            with open(REPO_ROOT / "config" / "datasets.yaml", encoding="utf-8") as f:
                all_d = yaml.safe_load(f)
            for d in all_d["datasets"]:
                if d["geo_id"] == "GSE132188":
                    next(x for x in d["files"] if x["name"] == "SRR9201794").pop("s3_deleted", None)
            ds = Path(tmp) / "datasets.yaml"
            ds.write_text(yaml.safe_dump(all_d, allow_unicode=True), encoding="utf-8")
            subprocess.run([sys.executable, script, "sra_to_fastq", "--geo-id", "GSE132188", "--datasets", str(ds),
                            "--out", str(out)], check=True, env=env, capture_output=True)
            self.assertEqual(json.loads(out.read_text(encoding="utf-8")), self.inputs())
            self.assertEqual((Path(tmp) / "sra_to_fastq-SRR9201794.uploads.tsv").read_text(), "")
            # --geo-id は1件だけ。fastq_input の無いデータは対象外
            for args in ([], ["--geo-id", "GSE132188", "--geo-id", "GSE95315"], ["--geo-id", "GSE95315"]):
                with self.subTest(args=args):
                    r = subprocess.run([sys.executable, script, "sra_to_fastq", *args, "--out", str(out)],
                                       env=env, capture_output=True)
                    self.assertNotEqual(r.returncode, 0)



@unittest.skipUnless(HAVE_YAML, "PyYAML が無い（scvelo イメージで実行する）")
class TestFastqCountsInputs(unittest.TestCase):
    """fastq_counts の入力（datasets.yaml の fastq_input と files、references.yaml、chemistries.yaml から作るもの）。"""

    @classmethod
    def setUpClass(cls):
        import yaml

        spec = importlib.util.spec_from_file_location("make_run_inputs", REPO_ROOT / "scripts" / "make_run_inputs.py")
        cls.M = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.M)
        with open(REPO_ROOT / "config" / "datasets.yaml", encoding="utf-8") as f:
            cls.real = next(d for d in yaml.safe_load(f)["datasets"] if d["geo_id"] == "GSE132188")
        # 実際の datasets.yaml では、東京の FASTQ は削除済み（s3_deleted。2026-11-21）。正常の場合は、作り直した後の形
        # （s3_deleted を消したもの）で確かめる
        cls.d = copy.deepcopy(cls.real)
        for f in cls.d["files"]:
            if f["name"] in (cls.d["fastq_input"]["r1_file"], cls.d["fastq_input"]["r2_file"]):
                f.pop("s3_deleted", None)
        with open(REPO_ROOT / "config" / "references.yaml", encoding="utf-8") as f:
            cls.refs = yaml.safe_load(f)["references"]
        with open(REPO_ROOT / "config" / "chemistries.yaml", encoding="utf-8") as f:
            cls.chems = yaml.safe_load(f)["chemistries"]
        with open(REPO_ROOT / "config" / "containers.yaml", encoding="utf-8") as f:
            cls.fastq = yaml.safe_load(f)["images"]["fastq"]

    def inputs(self, d=None, refs=None, chems=None):
        return self.M.fastq_counts_inputs(d or self.d, refs or self.refs, chems or self.chems, "bucket", "registry.example")

    def test_deleted_fastq(self):
        # 実際の datasets.yaml（削除済み）では止まる
        for k in ("r1_file", "r2_file"):
            self.assertTrue(next(f for f in self.real["files"] if f["name"] == self.real["fastq_input"][k]).get("s3_deleted"))
        with self.assertRaises(SystemExit):
            self.inputs(copy.deepcopy(self.real))

    def test_gse132188(self):
        x = self.inputs()
        self.assertEqual(x, {
            "sample_id": "SRR9201794",
            "star_index_tar": "s3://bucket/references/star/ensembl84_sjdb150/ensembl84.star_index.tar",
            "cb_whitelist": "s3://bucket/references/10x/737K-august-2016.txt",
            "r1_fastq_gz": ["s3://bucket/raw/fastq/SRR9201794/SRR9201794_1.fastq.gz"],
            "r2_fastq_gz": ["s3://bucket/raw/fastq/SRR9201794/SRR9201794_2.fastq.gz"],
            "cb_start": 1, "cb_len": 16, "umi_start": 17, "umi_len": 10,
            "expected_cells": 10000,
            "container_fastq": f"registry.example/{self.fastq['repository']}:{self.fastq['tag']}",
        })
        self.assertEqual(self.M.check_param_lengths(x), [])

    def test_names_match_wdl_inputs(self):
        wdl = (REPO_ROOT / "workflows" / "fastq_counts" / "main.wdl").read_text(encoding="utf-8")
        block = re.search(r"workflow fastq_counts \{\s*input \{(.*?)\}", wdl, re.S).group(1)
        names = set(re.findall(r"^\s*\S+\s+(\w+)", block, re.M))
        self.assertLessEqual(set(self.inputs()), names)
        required = set(re.findall(r"^\s*\S+\s+(\w+)\s*$", block, re.M))
        self.assertLessEqual(required, set(self.inputs()))
        # 既定値のまま渡さないのは solo_cell_filter と starsolo_memory（GRCm38 の参照は star_index.starsolo_memory を書かず、既定の 64 GiB）
        # 10x v2 のケミストリは cb_match_wl_type・umi_dedup を書かない（STAR の既定。fastq_counts 版5）
        # umi_filtering・read_map_number（版7）も WDL の既定（STAR の既定）のまま渡さない
        # bam（版8）は BAM の入力のときだけ渡す（FASTQ のときは渡さない）
        self.assertEqual(names - set(self.inputs()), {"solo_cell_filter", "starsolo_memory", "cb_match_wl_type", "umi_dedup", "solo_strand",
                                                      "umi_filtering", "read_map_number", "bam"})
        self.assertLessEqual(set(self.inputs(self.bam_dataset())), names)

    def bam_dataset(self):
        """GSE132188 を、Cell Ranger の BAM 2つ（2 run）の入力（input_format: cellranger_bam）に書き換えたもの（合成の値）。"""
        d = copy.deepcopy(self.d)
        fi = d["fastq_input"]
        for k in ("sra_file", "expected_spots", "r1_file", "r2_file"):
            fi.pop(k, None)
        fi.update(input_format="cellranger_bam", sample_id="D14_serum_C1",
                  runs=[{"sra_file": "SRR0000001", "expected_spots": 10, "bam_file": "D14_serum_C1.bam.1"},
                        {"sra_file": "SRR0000002", "expected_spots": 10, "bam_file": "D14_serum_C1b.bam.1"}])
        d["files"] += [{"name": n, "url": None, "mode": "fastq", "sha256": None, "size": 100, "s3_checksum_crc64nvme": "AAAAAAAAAAA="}
                       for n in ("D14_serum_C1.bam.1", "D14_serum_C1b.bam.1")]
        return d

    def test_cellranger_bam(self):
        x = self.inputs(self.bam_dataset())
        self.assertNotIn("r1_fastq_gz", x)
        self.assertNotIn("r2_fastq_gz", x)
        self.assertEqual(x["bam"], ["s3://bucket/raw/submitted/SRR0000001/D14_serum_C1.bam.1",
                                    "s3://bucket/raw/submitted/SRR0000002/D14_serum_C1b.bam.1"])
        self.assertEqual((x["sample_id"], x["cb_len"], x["umi_len"]), ("D14_serum_C1", 16, 10))
        self.assertEqual(self.M.check_param_lengths(x), [])

        def bf(d, name="D14_serum_C1.bam.1"):
            return next(f for f in d["files"] if f["name"] == name)

        cases = {
            "input_format が違う": lambda d: d["fastq_input"].update(input_format="bam"),
            "bam_file が無い": lambda d: d["fastq_input"]["runs"][0].pop("bam_file"),
            "bam_file に /": lambda d: d["fastq_input"]["runs"][0].update(bam_file="x/y.bam"),
            "bam_file が files に無い": lambda d: d["fastq_input"]["runs"][0].update(bam_file="other.bam"),
            "BAM と r1_file": lambda d: d["fastq_input"]["runs"][0].update(r1_file="SRR9201794_1.fastq.gz"),
            "CRC64NVME が無い": lambda d: bf(d).pop("s3_checksum_crc64nvme"),
            "size が無い": lambda d: bf(d).pop("size"),
            "削除済み": lambda d: bf(d).update(s3_deleted="2026-12-31"),
            "R1 の長さが違う": lambda d: d["fastq_input"].update(read_lengths=[28, 98]),
        }
        for name, f in cases.items():
            with self.subTest(name):
                d = self.bam_dataset()
                f(d)
                with self.assertRaises(SystemExit):
                    self.inputs(d)

    def test_errors(self):
        def fq(d, name="SRR9201794_2.fastq.gz"):
            return next(f for f in d["files"] if f["name"] == name)

        dcases = {
            "fastq_input が無い": lambda d: d.pop("fastq_input"),
            "r1_file が無い": lambda d: d["fastq_input"].pop("r1_file"),
            "r2_file が files に無い": lambda d: d["fastq_input"].update(r2_file="SRR0000000_2.fastq.gz"),
            "r1_file に /": lambda d: d["fastq_input"].update(r1_file="x/SRR9201794_1.fastq.gz"),
            "sha256 が未記録": lambda d: fq(d).update(sha256=None),
            "sha256 が短い": lambda d: fq(d).update(sha256="abc"),
            "CRC64NVME が無い": lambda d: fq(d).pop("s3_checksum_crc64nvme"),
            "size が無い": lambda d: fq(d).pop("size"),
            "削除済み": lambda d: fq(d).update(s3_deleted="2026-12-01"),
            "想定細胞数が 0": lambda d: d["fastq_input"].update(expected_cells=0),
            "参照が無い": lambda d: d["fastq_input"].update(reference="ensembl99"),
            "ケミストリが無い": lambda d: d["fastq_input"].update(chemistry="10x_v9"),
            "R1 の長さが違う": lambda d: d["fastq_input"].update(read_lengths=[28, 151]),
        }
        rcases = {
            "インデックスが無い": lambda r: r["ensembl84"].pop("star_index"),
            "インデックスのチェックサムが無い": lambda r: [r["ensembl84"]["star_index"].pop(k)
                                                for k in ("s3_checksum_sha256", "s3_checksum_crc64nvme")],
            "インデックスの s3_key が URI": lambda r: r["ensembl84"]["star_index"].update(s3_key="s3://x/y.tar"),
            "ホワイトリストの sha256 が無い": lambda r: r["10x_v2_whitelist"].update(sha256=None),
            "ホワイトリストが無い": lambda r: r.pop("10x_v2_whitelist"),
        }
        ccases = {
            "solo_type が違う": lambda c: c["10x_v2"].update(solo_type="CB_UMI_Complex"),
            "UMI の長さが文字列": lambda c: c["10x_v2"].update(umi_len="10"),
        }
        for cases, arg in ((dcases, "d"), (rcases, "refs"), (ccases, "chems")):
            for name, f in cases.items():
                with self.subTest(name):
                    kw = {"d": copy.deepcopy(self.d), "refs": copy.deepcopy(self.refs), "chems": copy.deepcopy(self.chems)}
                    f(kw[arg])
                    with self.assertRaises(SystemExit):
                        self.inputs(**kw)

    def test_command(self):
        import yaml

        script = str(REPO_ROOT / "scripts" / "make_run_inputs.py")
        env = dict(os.environ, S3_BUCKET="bucket", ECR_REGISTRY="registry.example")
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "fastq_counts-SRR9201794.json"
            # 実際の datasets.yaml（FASTQ は削除済み）では止まる
            r = subprocess.run([sys.executable, script, "fastq_counts", "--geo-id", "GSE132188", "--out", str(out)],
                               env=env, capture_output=True, text=True)
            self.assertNotEqual(r.returncode, 0)
            self.assertIn("削除済み", r.stderr)
            # 作り直した後の形（s3_deleted を消したもの）では作れる
            with open(REPO_ROOT / "config" / "datasets.yaml", encoding="utf-8") as f:
                all_d = yaml.safe_load(f)
            for d in all_d["datasets"]:
                if d["geo_id"] == "GSE132188":
                    for x in d["files"]:
                        if x["name"] in (d["fastq_input"]["r1_file"], d["fastq_input"]["r2_file"]):
                            x.pop("s3_deleted", None)
            ds = Path(tmp) / "datasets.yaml"
            ds.write_text(yaml.safe_dump(all_d, allow_unicode=True), encoding="utf-8")
            subprocess.run([sys.executable, script, "fastq_counts", "--geo-id", "GSE132188", "--datasets", str(ds),
                            "--out", str(out)], check=True, env=env, capture_output=True)
            self.assertEqual(json.loads(out.read_text(encoding="utf-8")), self.inputs())
            self.assertEqual((Path(tmp) / "fastq_counts-SRR9201794.uploads.tsv").read_text(), "")
            for args in ([], ["--geo-id", "GSE95315"]):
                with self.subTest(args=args):
                    r = subprocess.run([sys.executable, script, "fastq_counts", *args, "--out", str(out)],
                                       env=env, capture_output=True)
                    self.assertNotEqual(r.returncode, 0)


@unittest.skipUnless(HAVE_YAML, "PyYAML が無い（scvelo イメージで実行する）")
class TestFastqCompareInputs(unittest.TestCase):
    """fastq_compare の入力（datasets.yaml、references.yaml、fastq_counts の run の出力の場所から作るもの）。"""

    RUN = "1234567"

    @classmethod
    def setUpClass(cls):
        import yaml

        spec = importlib.util.spec_from_file_location("make_run_inputs", REPO_ROOT / "scripts" / "make_run_inputs.py")
        cls.M = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.M)
        with open(REPO_ROOT / "config" / "datasets.yaml", encoding="utf-8") as f:
            cls.d = next(d for d in yaml.safe_load(f)["datasets"] if d["geo_id"] == "GSE132188")
        with open(REPO_ROOT / "config" / "references.yaml", encoding="utf-8") as f:
            cls.refs = yaml.safe_load(f)["references"]
        with open(REPO_ROOT / "config" / "containers.yaml", encoding="utf-8") as f:
            cls.scvelo = yaml.safe_load(f)["images"]["scvelo"]

    def inputs(self, d=None, refs=None, run=None):
        return self.M.fastq_compare_inputs(d or self.d, refs or self.refs, "bucket", "registry.example", run or self.RUN)

    def test_gse132188(self):
        out = f"s3://bucket/healthomics-runs/{self.RUN}/out"
        x = self.inputs()
        self.assertEqual(x, {
            "geo_id": "GSE132188",
            "sample_id": "SRR9201794",
            "solo_out_tar": f"{out}/solo_out_tar/SRR9201794.Solo.out.tar.gz",
            "refiltered_barcodes": f"{out}/refiltered_barcodes/SRR9201794.Gene.refiltered_10000.barcodes.tsv",
            "expected_cells": 10000,
            "log_final": f"{out}/log_final/SRR9201794.Log.final.out",
            "gene_summary": f"{out}/gene_summary/SRR9201794.Gene.Summary.csv",
            "velocyto_summary": f"{out}/velocyto_summary/SRR9201794.Velocyto.Summary.csv",
            "published_h5ad": "s3://bucket/inputs/GSE132188/endocrinogenesis_day15.h5ad",
            "gtf_gz": "s3://bucket/references/ensembl84/Mus_musculus.GRCm38.84.gtf.gz",
            "gene_biotypes": ["protein_coding", "lincRNA", "antisense"],
            "container_scvelo": f"registry.example/{self.scvelo['repository']}:{self.scvelo['tag']}",
            "container_scvelo_digest": self.M.DIGEST_PLACEHOLDER,
        })
        self.assertEqual(self.M.check_param_lengths(x), [])

    def test_names_match_wdl_inputs(self):
        wdl = (REPO_ROOT / "workflows" / "fastq_compare" / "main.wdl").read_text(encoding="utf-8")
        block = re.search(r"workflow fastq_compare \{\s*input \{(.*?)\}", wdl, re.S).group(1)
        names = set(re.findall(r"^\s*\S+\s+(\w+)", block, re.M))
        self.assertLessEqual(set(self.inputs()), names)
        # 既定値が無く、省けない（? の付かない）入力
        required = set(re.findall(r"^\s*[^\s?]+\s+(\w+)\s*$", block, re.M))
        self.assertLessEqual(required, set(self.inputs()))
        # 既定値のまま渡さないのは filtered_expected_cells と、練習 B で使わない cell_set_label（著者の細胞セット。fastq_compare 版4）だけ
        self.assertEqual(names - set(self.inputs()), {"filtered_expected_cells", "cell_set_label"})

    def test_errors(self):
        dcases = {
            "fastq_input が無い": lambda d: d.pop("fastq_input"),
            "想定細胞数が無い": lambda d: d["fastq_input"].pop("expected_cells"),
            "h5ad が無い": lambda d: d["downstream_input"].update(matrix=None),
            "h5ad の sha256 が無い": lambda d: next(f for f in d["files"] if f["mode"] == "downstream").update(sha256=None),
            "参照が無い": lambda d: d["fastq_input"].update(reference="ensembl99"),
        }
        rcases = {
            "GTF の sha256 が無い": lambda r: r["ensembl84"]["gtf"].update(sha256=None),
            "gene_biotypes が無い": lambda r: r["ensembl84"].pop("gene_biotypes"),
        }
        for cases, arg in ((dcases, "d"), (rcases, "refs")):
            for name, f in cases.items():
                with self.subTest(name):
                    kw = {"d": copy.deepcopy(self.d), "refs": copy.deepcopy(self.refs)}
                    f(kw[arg])
                    with self.assertRaises(SystemExit):
                        self.inputs(**kw)
        for run in ("", "abc", "12/3"):
            with self.subTest(run=run), self.assertRaises(SystemExit):
                self.M.fastq_compare_inputs(self.d, self.refs, "bucket", "registry.example", run)

    def test_command(self):
        script = str(REPO_ROOT / "scripts" / "make_run_inputs.py")
        env = dict(os.environ, S3_BUCKET="bucket", ECR_REGISTRY="registry.example")
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "fastq_compare-SRR9201794.json"
            subprocess.run([sys.executable, script, "fastq_compare", "--geo-id", "GSE132188",
                            "--fastq-counts-run", self.RUN, "--out", str(out)], check=True, env=env, capture_output=True)
            self.assertEqual(json.loads(out.read_text(encoding="utf-8")), self.inputs())
            self.assertEqual((Path(tmp) / "fastq_compare-SRR9201794.uploads.tsv").read_text(), "")
            for wf, args in (("fastq_compare", ["--geo-id", "GSE132188"]),
                             ("fastq_counts", ["--geo-id", "GSE132188", "--fastq-counts-run", self.RUN])):
                with self.subTest(wf=wf):
                    r = subprocess.run([sys.executable, script, wf, *args, "--out", str(out)], env=env, capture_output=True)
                    self.assertNotEqual(r.returncode, 0)


@unittest.skipUnless(HAVE_YAML, "PyYAML が無い（scvelo イメージで実行する）")
class TestPracticeB(unittest.TestCase):
    """練習 B の velocity の入力：fastq_velocity_input の入力と、velocity_batch --practice-b の DatasetSpec。"""

    RUN = "7654321"
    SHA = "ab" * 32

    @classmethod
    def setUpClass(cls):
        import yaml

        spec = importlib.util.spec_from_file_location("make_run_inputs", REPO_ROOT / "scripts" / "make_run_inputs.py")
        cls.M = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.M)
        with open(REPO_ROOT / "config" / "datasets.yaml", encoding="utf-8") as f:
            cls.d = next(d for d in yaml.safe_load(f)["datasets"] if d["geo_id"] == "GSE132188")
        with open(REPO_ROOT / "config" / "references.yaml", encoding="utf-8") as f:
            cls.refs = yaml.safe_load(f)["references"]
        with open(REPO_ROOT / "config" / "containers.yaml", encoding="utf-8") as f:
            cls.scvelo = yaml.safe_load(f)["images"]["scvelo"]

    def inputs(self, d=None, run=None):
        return self.M.fastq_velocity_input_inputs(d or self.d, self.refs, "bucket", "registry.example", run or self.RUN)

    def with_sha(self):
        d = copy.deepcopy(self.d)
        d["practice_b_input"]["sha256"] = self.SHA
        return d

    def test_fastq_velocity_input(self):
        x = self.inputs()
        self.assertEqual(x, {
            "geo_id": "GSE132188",
            "sample_id": "SRR9201794",
            "name": "GSE132188_B",
            "starsolo_h5ad": f"s3://bucket/healthomics-runs/{self.RUN}/out/h5ad_refiltered/SRR9201794.starsolo.expected_10000.h5ad",
            "published_h5ad": "s3://bucket/inputs/GSE132188/endocrinogenesis_day15.h5ad",
            "gtf_gz": "s3://bucket/references/ensembl84/Mus_musculus.GRCm38.84.gtf.gz",
            "gene_biotypes": ["protein_coding", "lincRNA", "antisense"],
            "label_column": "clusters",
            "obsm_keys": ["X_umap"],
            "container_scvelo": f"registry.example/{self.scvelo['repository']}:{self.scvelo['tag']}",
            "container_scvelo_digest": self.M.DIGEST_PLACEHOLDER,
        })
        self.assertEqual(self.M.check_param_lengths(x), [])

    def test_names_match_wdl_inputs(self):
        wdl = (REPO_ROOT / "workflows" / "fastq_velocity_input" / "main.wdl").read_text(encoding="utf-8")
        block = re.search(r"workflow fastq_velocity_input \{\s*input \{(.*?)\}", wdl, re.S).group(1)
        names = set(re.findall(r"^\s*\S+\s+(\w+)", block, re.M))
        # 既定値のまま渡さないのは x_source（spliced）だけ
        self.assertEqual(names - set(self.inputs()), {"x_source"})
        self.assertLessEqual(set(self.inputs()), names)

    def test_embeddings_match_analysis(self):
        # 写す埋め込みは、解析条件の obsm の key を含む
        keys = {e["key"] for e in self.d["analysis"]["embeddings"] if e["from"] == "obsm"}
        self.assertLessEqual(keys, set(self.d["practice_b_input"]["obsm_keys"]))

    def test_errors(self):
        cases = {
            "practice_b_input が無い": lambda d: d.pop("practice_b_input"),
            "name の形": lambda d: d["practice_b_input"].update(name="B"),
            "matrix の名前": lambda d: d["practice_b_input"].update(matrix="x.h5ad"),
            "obsm_keys が無い": lambda d: d["practice_b_input"].update(obsm_keys=[]),
            "label_column が無い": lambda d: d["downstream_input"].update(label_column=None),
        }
        for name, f in cases.items():
            with self.subTest(name):
                d = copy.deepcopy(self.d)
                f(d)
                with self.assertRaises(SystemExit):
                    self.inputs(d)
        for run in ("", "abc"):
            with self.subTest(run=run), self.assertRaises(SystemExit):
                self.M.fastq_velocity_input_inputs(self.d, self.refs, "bucket", "registry.example", run)

    def test_practice_b_dataset(self):
        b = self.M.practice_b_dataset(self.with_sha())
        self.assertEqual(b["geo_id"], "GSE132188_B")
        self.assertEqual(b["downstream_input"]["matrix"], "GSE132188_B.h5ad")
        self.assertEqual(b["downstream_input"]["label_column"], "clusters")
        self.assertIsNone(b["downstream_input"]["annotation"])
        # 解析条件は A と同じ（geo_id だけ違う）
        a_cfg = json.loads(self.M.analysis_config(self.d))
        b_cfg = json.loads(self.M.analysis_config(b))
        self.assertEqual(b_cfg.pop("geo_id"), "GSE132188_B")
        a_cfg.pop("geo_id")
        self.assertEqual(a_cfg, b_cfg)
        # 元の設定は変えない
        self.assertEqual(self.d["geo_id"], "GSE132188")
        # sha256 が未記録なら止める
        with self.assertRaises(SystemExit):
            self.M.practice_b_dataset(self.d if not self.d["practice_b_input"].get("sha256") else
                                      {**self.d, "practice_b_input": {**self.d["practice_b_input"], "sha256": None}})

    def test_command(self):
        import yaml

        script = str(REPO_ROOT / "scripts" / "make_run_inputs.py")
        env = dict(os.environ, S3_BUCKET="bucket", ECR_REGISTRY="registry.example")
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "fastq_velocity_input-GSE132188_B.json"
            subprocess.run([sys.executable, script, "fastq_velocity_input", "--geo-id", "GSE132188",
                            "--fastq-compare-run", self.RUN, "--out", str(out)], check=True, env=env, capture_output=True)
            self.assertEqual(json.loads(out.read_text(encoding="utf-8")), self.inputs())
            # velocity_batch --practice-b（sha256 を入れた datasets.yaml の写しで）
            with open(REPO_ROOT / "config" / "datasets.yaml", encoding="utf-8") as f:
                full = yaml.safe_load(f)
            for d in full["datasets"]:
                if d["geo_id"] == "GSE132188":
                    d["practice_b_input"]["sha256"] = self.SHA
            ds = Path(tmp) / "datasets.yaml"
            ds.write_text(yaml.safe_dump(full, allow_unicode=True), encoding="utf-8")
            out = Path(tmp) / "velocity_batch-GSE132188_B.json"
            subprocess.run([sys.executable, script, "velocity_batch", "--practice-b", "--geo-id", "GSE132188",
                            "--datasets", str(ds), "--out", str(out)], check=True, env=env, capture_output=True)
            x = json.loads(out.read_text(encoding="utf-8"))
            self.assertEqual(len(x["datasets"]), 1)
            spec = x["datasets"][0]
            self.assertEqual(spec["geo_id"], "GSE132188_B")
            self.assertEqual(spec["matrix"], "s3://bucket/inputs/GSE132188_B/GSE132188_B.h5ad")
            self.assertEqual(spec["matrix_format"], "h5ad")
            self.assertEqual((spec["annotation"], spec["annotation_cell_id"], spec["cell_id_slice"], spec["label_column"]),
                             ([], [], [], ["clusters"]))
            self.assertTrue(spec["analysis_config"].startswith("s3://bucket/run-inputs/velocity_batch/GSE132188_B/"))
            uploads = (Path(tmp) / "velocity_batch-GSE132188_B.uploads.tsv").read_text().splitlines()
            self.assertEqual(len(uploads), 1)
            self.assertIn("run-inputs/velocity_batch/GSE132188_B/", uploads[0])
            for wf, args in (("fastq_velocity_input", ["--geo-id", "GSE132188"]),
                             ("fastq_compare", ["--geo-id", "GSE132188", "--fastq-counts-run", "1",
                                                "--fastq-compare-run", self.RUN]),
                             ("velocity_downstream", ["--geo-id", "GSE132188", "--practice-b"])):
                with self.subTest(wf=wf):
                    r = subprocess.run([sys.executable, script, wf, *args, "--out", str(out)], env=env, capture_output=True)
                    self.assertNotEqual(r.returncode, 0)



@unittest.skipUnless(HAVE_YAML, "PyYAML が無い（scvelo イメージで実行する）")
class TestMainGse146736(unittest.TestCase):
    """本番（GSE146736、④）の各ワークフローの入力。

    実際の datasets.yaml はまだ SRA を写していない・FASTQ を作っていない・ラベルを取り出していない段階なので、
    正常の場合は、記録が入った後の形（size・CRC64NVME・sha256・expected_cells を仮の値で入れた写し）で確かめる。
    """

    COUNTS_RUN = "2345678"
    COMPARE_RUN = "3456789"
    SHA = "cd" * 32

    @classmethod
    def setUpClass(cls):
        import yaml

        spec = importlib.util.spec_from_file_location("make_run_inputs", REPO_ROOT / "scripts" / "make_run_inputs.py")
        cls.M = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.M)
        with open(REPO_ROOT / "config" / "datasets.yaml", encoding="utf-8") as f:
            cls.full = yaml.safe_load(f)
        cls.real = next(d for d in cls.full["datasets"] if d["geo_id"] == "GSE146736")
        cls.d = cls.filled(cls.real)
        with open(REPO_ROOT / "config" / "references.yaml", encoding="utf-8") as f:
            cls.refs = yaml.safe_load(f)["references"]   # WBPS19 の STAR インデックスは記録済み（2026-11-23）
        with open(REPO_ROOT / "config" / "chemistries.yaml", encoding="utf-8") as f:
            cls.chems = yaml.safe_load(f)["chemistries"]
        with open(REPO_ROOT / "config" / "containers.yaml", encoding="utf-8") as f:
            cls.images = yaml.safe_load(f)["images"]

    @classmethod
    def filled(cls, real):
        d = copy.deepcopy(real)
        for f in d["files"]:
            if f["mode"] == "fastq":
                f.update(size=f.get("size") or 100, s3_checksum_crc64nvme="AAAAAAAAAAA=", sha256=cls.SHA)
                f.pop("s3_deleted", None)   # 東京の SRA は削除済み（2026-11-23）。写し直した後の形で確かめる
            if f["mode"] == "labels" and f.get("sha256") is None:
                f["sha256"] = cls.SHA
        d["fastq_input"]["expected_cells"] = 8000
        d["main_input"].update(sample_filter=["orig.ident=Female3"], cell_id_regex=r"^(?P<barcode>[ACGTN]{16})-1_6$")
        return d

    def uri(self, name):
        img = self.images[name]
        return f"registry.example/{img['repository']}:{img['tag']}"

    def test_real_entry_stops_before_records(self):
        # 実際の datasets.yaml の記録の段階（2026-11-24：rds・ラベルの CSV・expected_cells・著者の細胞セット・velocity の入力の h5ad
        # 〔main_input の3つの値〕まで記録済み。判定の後に FASTQ の写しを削除した〔s3_deleted〕）
        real = copy.deepcopy(self.real)
        self.assertEqual(self.M.main_dataset(real)["geo_id"], "GSE146736_Female3")
        # 東京の FASTQ の写しは判定の後に削除した（s3_deleted。2026-11-24）ので、fastq_counts は止まる
        with self.assertRaises(SystemExit):
            self.M.fastq_counts_inputs(real, self.refs, self.chems, "bucket", "registry.example")
        self.assertTrue(all(f.get("s3_deleted") for f in real["files"] if f["name"].endswith(".fastq.gz")))
        # 東京の SRA の写しは FASTQ にした後に削除した（s3_deleted。2026-11-23）ので、sra_to_fastq は止まる
        with self.assertRaises(SystemExit):
            self.M.sra_to_fastq_inputs(real, "bucket", "registry.example")
        self.assertTrue(all(f.get("s3_deleted") for f in real["files"] if f["name"].startswith("SRR") and "." not in f["name"]))
        x = self.M.seurat_labels_inputs(real, "bucket", "registry.example")
        self.assertEqual(x["rds_gz"], "s3://bucket/inputs/GSE146736/GSE146736_adult_scseq_seurat.rds.gz")
        x = self.M.fastq_compare_inputs(real, self.refs, "bucket", "registry.example", self.COUNTS_RUN)
        # 細胞セットは著者の Female 3 の細胞（fastq_input.cell_set。2026-11-24）
        self.assertEqual((x["refiltered_barcodes"], x["cell_set_label"]),
                         ("s3://bucket/inputs/GSE146736/GSE146736_Female3.author_cells.barcodes.tsv", "author_cells"))
        x = self.M.fastq_annotated_input_inputs(real, "bucket", "registry.example", self.COMPARE_RUN)
        self.assertEqual((x["cell_id_regex"], x["sample_filter"]), ("^(?P<barcode>[ACGT]{16})_3$", ["orig.ident=Female_3"]))
        self.assertEqual(len(x["starsolo_h5ads"]), 1)
        self.assertTrue(x["starsolo_h5ads"][0].endswith("/h5ad_refiltered/GSM4405006.starsolo.author_cells.h5ad"))

    def test_sra_to_fastq(self):
        x = self.M.sra_to_fastq_inputs(self.d, "bucket", "registry.example")
        runs = ["SRR11281996", "SRR11281997", "SRR11281998", "SRR11281999"]
        self.assertEqual(x, {
            "run_accessions": runs,
            "sras": [f"s3://bucket/raw/sra/{r}/{r}" for r in runs],
            "expected_spots": [109205165, 109198232, 108452481, 106641613],
            "read_lengths": [8, 26, 58], "r1_read": 2, "r2_read": 3,
            "container_fastq": self.uri("fastq"),
        })
        self.assertEqual(sum(x["expected_spots"]), 433497491)

    def test_fastq_counts(self):
        x = self.M.fastq_counts_inputs(self.d, self.refs, self.chems, "bucket", "registry.example")
        runs = ["SRR11281996", "SRR11281997", "SRR11281998", "SRR11281999"]
        self.assertEqual(x["sample_id"], "GSM4405006")
        self.assertEqual(x["r1_fastq_gz"], [f"s3://bucket/raw/fastq/{r}/{r}_2.fastq.gz" for r in runs])
        self.assertEqual(x["r2_fastq_gz"], [f"s3://bucket/raw/fastq/{r}/{r}_3.fastq.gz" for r in runs])
        self.assertEqual(x["star_index_tar"], "s3://bucket/references/star/wbps19_smansoni_sjdb57/wbps19_smansoni.star_index.tar")
        self.assertEqual((x["cb_len"], x["umi_len"], x["expected_cells"]), (16, 10, 8000))
        # 10x v3 の R1 を 26 bp に切ったもの（chemistries.yaml の 10x_v3_r1_26）。ホワイトリストは v3 のもの
        self.assertEqual(x["cb_whitelist"], "s3://bucket/references/10x/3M-february-2018_TRU.txt")
        # R1 の長さは read_lengths の r1_read 番目（26）で照合する
        d = copy.deepcopy(self.d)
        d["fastq_input"]["r1_read"] = 1
        d["fastq_input"]["r2_read"] = 3
        with self.assertRaises(SystemExit):
            self.M.fastq_counts_inputs(d, self.refs, self.chems, "bucket", "registry.example")
        # 小さいゲノム（WBPS19）は starsolo を 32 GiB にする（references.yaml の star_index.starsolo_memory。fastq_counts 版4）
        self.assertEqual(x["starsolo_memory"], "32 GiB")
        for bad in ("32GiB", "32 GB", 32, "0 GiB", ""):
            with self.subTest(starsolo_memory=bad):
                refs = copy.deepcopy(self.refs)
                refs["wbps19_smansoni"]["star_index"]["starsolo_memory"] = bad
                with self.assertRaises(SystemExit):
                    self.M.fastq_counts_inputs(self.d, refs, self.chems, "bucket", "registry.example")

    def test_fastq_compare_without_published(self):
        x = self.M.fastq_compare_inputs(self.d, self.refs, "bucket", "registry.example", self.COUNTS_RUN)
        out = f"s3://bucket/healthomics-runs/{self.COUNTS_RUN}/out"
        self.assertEqual(x["sample_id"], "GSM4405006")
        self.assertEqual(x["solo_out_tar"], f"{out}/solo_out_tar/GSM4405006.Solo.out.tar.gz")
        # 著者の細胞セット（fastq_input.cell_set。fastq_compare 版4）
        self.assertEqual(x["refiltered_barcodes"], "s3://bucket/inputs/GSE146736/GSE146736_Female3.author_cells.barcodes.tsv")
        self.assertEqual((x["cell_set_label"], x["expected_cells"]), ("author_cells", 8000))
        for k in ("published_h5ad", "gtf_gz", "gene_biotypes"):
            self.assertNotIn(k, x)
        # cell_set が無ければ版3と同じ（cell_filter の判定の細胞セット）
        d = copy.deepcopy(self.d)
        del d["fastq_input"]["cell_set"]
        y = self.M.fastq_compare_inputs(d, self.refs, "bucket", "registry.example", self.COUNTS_RUN)
        self.assertEqual(y["refiltered_barcodes"], f"{out}/refiltered_barcodes/GSM4405006.Gene.refiltered_8000.barcodes.tsv")
        self.assertNotIn("cell_set_label", y)
        self.assertEqual({k: v for k, v in x.items() if k not in ("refiltered_barcodes", "cell_set_label")},
                         {k: v for k, v in y.items() if k != "refiltered_barcodes"})
        z = self.M.fastq_annotated_input_inputs(d, "bucket", "registry.example", self.COMPARE_RUN)
        self.assertTrue(z["starsolo_h5ads"][0].endswith("/GSM4405006.starsolo.expected_8000.h5ad"))
        for name, f in {
            "label が expected_<数>": lambda d: d["fastq_input"]["cell_set"].update(label="expected_7037"),
            "label の形": lambda d: d["fastq_input"]["cell_set"].update(label="author cells"),
            "barcodes が files に無い": lambda d: d["fastq_input"]["cell_set"].update(barcodes="nothing.tsv"),
            "barcodes の sha256 が無い": lambda d: next(
                f for f in d["files"] if f["name"] == "GSE146736_Female3.author_cells.barcodes.tsv").update(sha256=None),
            "辞書でない": lambda d: d["fastq_input"].update(cell_set="author_cells"),
        }.items():
            with self.subTest(name):
                d = copy.deepcopy(self.d)
                f(d)
                with self.assertRaises(SystemExit):
                    self.M.fastq_compare_inputs(d, self.refs, "bucket", "registry.example", self.COUNTS_RUN)
        wdl = (REPO_ROOT / "workflows" / "fastq_compare" / "main.wdl").read_text(encoding="utf-8")
        block = re.search(r"workflow fastq_compare \{\s*input \{(.*?)\}", wdl, re.S).group(1)
        required = set(re.findall(r"^\s*[^\s?]+\s+(\w+)\s*$", block, re.M))
        self.assertLessEqual(required, set(x))
        self.assertLessEqual(set(x), set(re.findall(r"^\s*\S+\s+(\w+)", block, re.M)))

    def test_seurat_labels(self):
        x = self.M.seurat_labels_inputs(self.d, "bucket", "registry.example")
        self.assertEqual(x, {
            "prefix": "GSE146736_adult",
            "rds_gz": "s3://bucket/inputs/GSE146736/GSE146736_adult_scseq_seurat.rds.gz",
            "sample_column": "orig.ident",
            "container_seuratobject": self.uri("seuratobject"),
        })
        wdl = (REPO_ROOT / "workflows" / "seurat_labels" / "main.wdl").read_text(encoding="utf-8")
        block = re.search(r"workflow seurat_labels \{\s*input \{(.*?)\}", wdl, re.S).group(1)
        self.assertEqual(set(x), set(re.findall(r"^\s*\S+\s+(\w+)", block, re.M)))

    def test_fastq_annotated_input(self):
        x = self.M.fastq_annotated_input_inputs(self.d, "bucket", "registry.example", self.COMPARE_RUN)
        self.assertEqual(x, {
            "geo_id": "GSE146736", "sample_id": "GSM4405006", "name": "GSE146736_Female3",
            "starsolo_h5ads": [f"s3://bucket/healthomics-runs/{self.COMPARE_RUN}/out/h5ad_refiltered/GSM4405006.starsolo.author_cells.h5ad"],
            "annotation_csv": "s3://bucket/inputs/GSE146736/GSE146736_adult.labels.csv",
            "cell_id_column": "cell", "cell_id_regex": r"^(?P<barcode>[ACGTN]{16})-1_6$",
            "sample_filter": ["orig.ident=Female3"], "label_column": "active_ident",
            "embedding_columns": ["umap_1", "umap_2"], "embedding_key": "X_umap", "color_column": [],
            "container_scvelo": self.uri("scvelo"), "container_scvelo_digest": self.M.DIGEST_PLACEHOLDER,
        })
        self.assertEqual(self.M.check_param_lengths(x), [])
        wdl = (REPO_ROOT / "workflows" / "fastq_annotated_input" / "main.wdl").read_text(encoding="utf-8")
        # 既定値の正規表現に { } があるので、input の閉じ（行頭の字下げ2つの }）まで取る
        block = re.search(r"workflow fastq_annotated_input \{\s*input \{(.*?)\n  \}", wdl, re.S).group(1)
        names = set(re.findall(r"^\s*\S+\s+(\w+)", block, re.M))
        self.assertLessEqual(set(x), names)
        self.assertEqual(names - set(x), {"max_missing_fraction", "x_source", "starsolo_samples", "cell_id_map",
                                          "cell_id_map_column"})
        for name, f in {
            "正規表現に barcode の名前付きグループが無い": lambda d: d["main_input"].update(cell_id_regex="^([ACGT]{16})"),
            "正規表現に '": lambda d: d["main_input"].update(cell_id_regex="^(?P<barcode>[ACGT]{16})'"),
            "sample_filter の形": lambda d: d["main_input"].update(sample_filter=["Female3"]),
            "埋め込みが1列": lambda d: d["main_input"].update(embedding_columns=["umap_1"]),
            "細胞型アノテーションの CSV の sha256 が無い": lambda d: next(f for f in d["files"] if f["name"] == "GSE146736_adult.labels.csv").update(sha256=None),
            "name の形": lambda d: d["main_input"].update(name="Female3"),
        }.items():
            with self.subTest(name):
                d = copy.deepcopy(self.d)
                f(d)
                with self.assertRaises(SystemExit):
                    self.M.fastq_annotated_input_inputs(d, "bucket", "registry.example", self.COMPARE_RUN)

    def test_main_dataset(self):
        d = copy.deepcopy(self.d)
        d["main_input"]["sha256"] = self.SHA
        m = self.M.main_dataset(d)
        self.assertEqual(m["geo_id"], "GSE146736_Female3")
        self.assertEqual(m["downstream_input"], {"matrix": "GSE146736_Female3.h5ad", "annotation": None,
                                                 "annotation_cell_id": None, "cell_id_slice": [], "label_column": "active_ident"})
        cfg = json.loads(self.M.analysis_config(m))
        self.assertEqual(cfg["label_column"], "active_ident")
        self.assertEqual(cfg["expected_transitions"]["pairs"][3], ["eled+ neoblasts", "gut"])
        self.assertEqual(cfg["latent_time_root"], "neoblast")
        # 元の設定は変えない
        self.assertEqual(d["geo_id"], "GSE146736")

    def test_command(self):
        import yaml

        script = str(REPO_ROOT / "scripts" / "make_run_inputs.py")
        env = dict(os.environ, S3_BUCKET="bucket", ECR_REGISTRY="registry.example")
        with tempfile.TemporaryDirectory() as tmp:
            full = copy.deepcopy(self.full)
            full["datasets"] = [self.filled(x) if x["geo_id"] == "GSE146736" else x for x in full["datasets"]]
            for x in full["datasets"]:
                if x["geo_id"] == "GSE146736":
                    x["main_input"]["sha256"] = self.SHA
            ds = Path(tmp) / "datasets.yaml"
            ds.write_text(yaml.safe_dump(full, allow_unicode=True), encoding="utf-8")
            for wf, extra in (("sra_to_fastq", []), ("seurat_labels", []),
                              ("fastq_annotated_input", ["--fastq-compare-run", self.COMPARE_RUN])):
                with self.subTest(wf=wf):
                    out = Path(tmp) / f"{wf}.json"
                    subprocess.run([sys.executable, script, wf, "--geo-id", "GSE146736", "--datasets", str(ds), *extra,
                                    "--out", str(out)], check=True, env=env, capture_output=True)
                    self.assertTrue(json.loads(out.read_text(encoding="utf-8")))
            out = Path(tmp) / "velocity_batch-main.json"
            subprocess.run([sys.executable, script, "velocity_batch", "--main", "--datasets", str(ds), "--out", str(out)],
                           check=True, env=env, capture_output=True)
            spec = json.loads(out.read_text(encoding="utf-8"))["datasets"]
            # --geo-id を省くと、main_input の sha256 が記録済みの本番のデータ全て
            # （GSE288441 は 2026-11-25、GSE229578 は 2026-11-26、GSE98664 は 2026-11-30、GSE200198 は 2026-12-04、GSE122662 は 2026-12-08 に記録した）
            self.assertEqual(sorted(s["geo_id"] for s in spec),
                             ["GSE122662_serum_late", "GSE146736_Female3", "GSE200198_planula2d", "GSE229578_SEM",
                              "GSE288441_SoxC", "GSE98664_TC"])
            spec = [x for x in spec if x["geo_id"] == "GSE146736_Female3"]
            self.assertEqual(spec[0]["matrix"], "s3://bucket/inputs/GSE146736_Female3/GSE146736_Female3.h5ad")
            self.assertEqual((spec[0]["annotation"], spec[0]["label_column"]), ([], ["active_ident"]))
            # 練習のデータは --main の対象ではない。seurat_labels・fastq_annotated_input は本番だけ。fastq_velocity_input は練習 B だけ
            for wf, args in (("velocity_batch", ["--main", "--geo-id", "GSE132188"]),
                             ("seurat_labels", ["--geo-id", "GSE132188"]),
                             ("fastq_velocity_input", ["--geo-id", "GSE146736", "--fastq-compare-run", "1"]),
                             ("velocity_batch", ["--main", "--practice-b"])):
                with self.subTest(wf=wf, args=args):
                    r = subprocess.run([sys.executable, script, wf, *args, "--datasets", str(ds), "--out", str(out)],
                                       env=env, capture_output=True)
                    self.assertNotEqual(r.returncode, 0)


@unittest.skipUnless(HAVE_YAML, "PyYAML が無い（scvelo イメージで実行する）")
class TestMainGse288441(unittest.TestCase):
    """本番（GSE288441、③。MARS-seq）：複数の試料（pool）・run ごとのリードの長さ・試料ごとのホワイトリスト。

    実際の datasets.yaml は SRA をまだ写していない（size だけ記録）。写して FASTQ を作った後の形（仮の値）を足して確かめる。
    """

    @classmethod
    def setUpClass(cls):
        import yaml
        spec = importlib.util.spec_from_file_location("make_run_inputs", REPO_ROOT / "scripts" / "make_run_inputs.py")
        cls.M = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.M)
        with open(REPO_ROOT / "config" / "datasets.yaml", encoding="utf-8") as f:
            cls.real = next(d for d in yaml.safe_load(f)["datasets"] if d["geo_id"] == "GSE288441")
        with open(REPO_ROOT / "config" / "references.yaml", encoding="utf-8") as f:
            cls.refs = yaml.safe_load(f)["references"]
        with open(REPO_ROOT / "config" / "chemistries.yaml", encoding="utf-8") as f:
            cls.chems = yaml.safe_load(f)["chemistries"]
        d = copy.deepcopy(cls.real)
        for f in d["files"]:
            if f["mode"] == "fastq":
                f["s3_checksum_crc64nvme"] = "AAAAAAAAAAA="
                f.pop("s3_deleted", None)   # SRA・FASTQ は判定の後に削除した（2026-11-25）。入力の形の確かめでは、まだあるものとする
        # FASTQ は 2026-11-25 に記録済み（無い場合だけ仮の値を足す）
        names = {f["name"] for f in d["files"]}
        for smp in d["fastq_input"]["samples"]:
            for r in smp["runs"]:
                for k in ("r1_file", "r2_file"):
                    if r[k] not in names:
                        d["files"].append({"name": r[k], "mode": "fastq", "sha256": "0" * 64, "size": 1,
                                           "s3_checksum_crc64nvme": "AAAAAAAAAAA="})
        cls.d = d

    def test_fastq_annotated_input_samples(self):
        # 版3：試料ごとの fastq_compare の run（<試料>=<run ID>）から、samples の順に h5ad を並べ、細胞 ID の表を渡す
        runs = ["SoxC_SB41=333", "SoxC_SB34=111", "SoxC_SB40=222"]
        base = copy.deepcopy(self.d)
        base["main_input"].setdefault("embedding_columns", ["umap_1", "umap_2"])   # 埋め込みの列は Seurat の取り出しの後に決める
        x = self.M.fastq_annotated_input_inputs(base, "bucket", "registry.example", runs)
        self.assertEqual(x["starsolo_samples"], ["SoxC_SB34", "SoxC_SB40", "SoxC_SB41"])
        self.assertEqual(x["starsolo_h5ads"], [
            f"s3://bucket/healthomics-runs/{r}/out/h5ad_refiltered/{s}.starsolo.author_cells.h5ad"
            for s, r in (("SoxC_SB34", 111), ("SoxC_SB40", 222), ("SoxC_SB41", 333))])
        self.assertEqual(x["cell_id_map"], ["s3://bucket/inputs/GSE288441/GSE288441_SoxC.barcode_to_well.tsv"])
        self.assertEqual((x["cell_id_map_column"], x["cell_id_column"], x["sample_id"], x["name"]),
                         ("well_id", "Well_ID", "SoxC_SB34+SoxC_SB40+SoxC_SB41", "GSE288441_SoxC"))
        self.assertTrue(x["annotation_csv"].startswith("s3://bucket/inputs/GSE288441/"))
        self.assertNotIn("cell_id_regex", x)
        self.assertEqual(self.M.check_param_lengths(x), [])
        wdl = (REPO_ROOT / "workflows" / "fastq_annotated_input" / "main.wdl").read_text(encoding="utf-8")
        block = re.search(r"workflow fastq_annotated_input \{\s*input \{(.*?)\n  \}", wdl, re.S).group(1)
        self.assertLessEqual(set(x), set(re.findall(r"^\s*\S+\s+(\w+)", block, re.M)))
        for name, rr, f in (
            ("試料が足りない", runs[:2], None),
            ("試料の名前が違う", runs[:2] + ["SoxC_SB99=333"], None),
            ("<試料>= が無い", ["111", "222", "333"], None),
            ("試料の重複", runs + ["SoxC_SB34=444"], None),
            ("cell_id_map が無い", runs, lambda d: d["main_input"].pop("cell_id_map")),
            ("cell_id_map_column の形", runs, lambda d: d["main_input"].update(cell_id_map_column="well id")),
            ("cell_id_regex と一緒", runs, lambda d: d["main_input"].update(cell_id_regex="^(?P<barcode>.+)$")),
        ):
            with self.subTest(name):
                d = copy.deepcopy(base)
                if f:
                    f(d)
                with self.assertRaises(SystemExit):
                    self.M.fastq_annotated_input_inputs(d, "bucket", "registry.example", rr)

    def test_real_entry(self):
        fi = self.real["fastq_input"]
        self.assertEqual([x["sample_id"] for x in fi["samples"]], ["SoxC_SB34", "SoxC_SB40", "SoxC_SB41"])
        runs = [r for x in fi["samples"] for r in x["runs"]]
        self.assertEqual((len(runs), sum(r["expected_spots"] for r in runs)), (28, 340977558))
        self.assertEqual(sum(1 for r in runs if r.get("read_lengths") == [42, 19]), 8)
        # SRA の東京の写しは、判定の後に削除した（s3_deleted。2026-11-25）ので、sra_to_fastq は止まる
        allr = self.M.select_sample(self.real, None)
        for rl in ([66, 19], [42, 19]):
            with self.assertRaises(SystemExit):
                self.M.sra_to_fastq_inputs(allr, "bucket", "registry.example", rl)
        self.assertEqual(sum(1 for f in self.real["files"] if f.get("s3_deleted") == "2026-11-25"), 84)
        # 埋め込みは著者の SoxC の細胞の UMAP（obsm の X_umap）。アノテーションは Seurat と GEO を合わせた CSV
        self.assertEqual(self.real["analysis"]["embeddings"], [{"basis": "umap", "from": "obsm", "key": "X_umap", "role": "primary"}])
        self.assertEqual(self.real["main_input"]["annotation"], "GSE288441_SoxC.annotation.csv")
        # 試料が複数なので、試料を選ばないと fastq_counts の形にならない。FASTQ も判定の後に削除した（s3_deleted）ので、試料を選んでも止まる
        with self.assertRaises(SystemExit):
            self.M.fastq_counts_inputs(self.real, self.refs, self.chems, "bucket", "registry.example")
        self.assertEqual(sum(1 for f in self.real["files"] if f["name"].endswith(".fastq.gz")), 56)
        with self.assertRaises(SystemExit):
            self.M.fastq_counts_inputs(self.M.select_sample(self.real, "SoxC_SB41"), self.refs, self.chems, "bucket", "registry.example")

    def test_sra_to_fastq_by_read_lengths(self):
        all_runs = self.M.select_sample(self.d, None)
        with self.assertRaises(SystemExit):   # 長さの違う run が混ざる
            self.M.sra_to_fastq_inputs(all_runs, "bucket", "registry.example")
        x66 = self.M.sra_to_fastq_inputs(all_runs, "bucket", "registry.example", [66, 19])
        x42 = self.M.sra_to_fastq_inputs(all_runs, "bucket", "registry.example", [42, 19])
        self.assertEqual((len(x66["run_accessions"]), len(x42["run_accessions"])), (20, 8))
        self.assertEqual((x66["read_lengths"], x42["read_lengths"], x66["r1_read"], x66["r2_read"]), ([66, 19], [42, 19], 2, 1))
        self.assertEqual(sorted(x66["run_accessions"] + x42["run_accessions"]),
                         sorted(f["name"] for f in self.real["files"] if f["mode"] == "fastq"
                                and not f["name"].endswith(".fastq.gz")))
        with self.assertRaises(SystemExit):
            self.M.sra_to_fastq_inputs(all_runs, "bucket", "registry.example", [75, 19])
        # 1試料だけ（SB40 は全て 66 bp）
        x = self.M.sra_to_fastq_inputs(self.M.select_sample(self.d, "SoxC_SB40"), "bucket", "registry.example")
        self.assertEqual(len(x["run_accessions"]), 10)

    def test_fastq_counts(self):
        for smp, n_runs, wells in (("SoxC_SB34", 12, 1536), ("SoxC_SB40", 10, 1920), ("SoxC_SB41", 6, 1152)):
            with self.subTest(sample=smp):
                x = self.M.fastq_counts_inputs(self.M.select_sample(self.d, smp), self.refs, self.chems, "bucket",
                                               "registry.example")
                self.assertEqual(x["sample_id"], smp)
                self.assertEqual(x["cb_whitelist"], f"s3://bucket/inputs/GSE288441/GSE288441_{smp}.whitelist.txt")
                self.assertEqual(len(x["r1_fastq_gz"]), n_runs)
                # R1（fastq_counts の）はバーコードのリード = SRA の2本目
                self.assertTrue(all(u.endswith("_2.fastq.gz") for u in x["r1_fastq_gz"]))
                self.assertTrue(all(u.endswith("_1.fastq.gz") for u in x["r2_fastq_gz"]))
                self.assertEqual((x["cb_start"], x["cb_len"], x["umi_start"], x["umi_len"]), (1, 11, 12, 8))
                self.assertEqual((x["cb_match_wl_type"], x["umi_dedup"], x["expected_cells"]), ("1MM", "Exact", wells))
                self.assertEqual(x["starsolo_memory"], "32 GiB")   # references.yaml の star_index.starsolo_memory
                self.assertEqual(x["star_index_tar"], "s3://bucket/references/star/janemvect1_1_kikgr_ercc_sjdb65/"
                                                      "janemvect1_1_kikgr_ercc.star_index.tar")

    def test_fastq_compare_cell_set(self):
        x = self.M.fastq_compare_inputs(self.M.select_sample(self.d, "SoxC_SB41"), self.refs, "bucket", "registry.example", "123")
        self.assertEqual((x["sample_id"], x["cell_set_label"]), ("SoxC_SB41", "author_cells"))
        self.assertEqual(x["refiltered_barcodes"], "s3://bucket/inputs/GSE288441/GSE288441_SoxC_SB41.author_cells.barcodes.tsv")

    def test_select_sample_errors(self):
        with self.assertRaises(SystemExit):
            self.M.select_sample(self.d, "SoxC_SB99")
        d = copy.deepcopy(self.d)
        d["fastq_input"]["sample_id"] = "x"
        with self.assertRaises(SystemExit):
            self.M.select_sample(d, "SoxC_SB40")
        d = copy.deepcopy(self.d)
        d["fastq_input"]["samples"][0]["runs"][0]["read_lengths"] = [66]
        with self.assertRaises(SystemExit):
            self.M.sra_to_fastq_inputs(self.M.select_sample(d, None), "bucket", "registry.example", [66, 19])

    def test_per_sample_whitelist_errors(self):
        for name, f in (("cb_whitelist が無い", lambda d: d["fastq_input"]["samples"][1].pop("cb_whitelist")),
                        ("files に無い", lambda d: d["fastq_input"]["samples"][1].update(cb_whitelist="none.txt")),
                        ("sha256 が無い", lambda d: next(x for x in d["files"] if x["name"] == "GSE288441_SoxC_SB40.whitelist.txt")
                         .pop("sha256"))):
            with self.subTest(name):
                d = copy.deepcopy(self.d)
                f(d)
                with self.assertRaises(SystemExit):
                    self.M.fastq_counts_inputs(self.M.select_sample(d, "SoxC_SB40"), self.refs, self.chems, "bucket",
                                               "registry.example")
        chems = copy.deepcopy(self.chems)
        chems["mars_seq_reformatted"]["umi_dedup"] = "exact"
        with self.assertRaises(SystemExit):
            self.M.fastq_counts_inputs(self.M.select_sample(self.d, "SoxC_SB40"), self.refs, chems, "bucket", "registry.example")

    def test_command_sample(self):
        import yaml
        script = str(REPO_ROOT / "scripts" / "make_run_inputs.py")
        env = dict(os.environ, S3_BUCKET="bucket", ECR_REGISTRY="registry.example")
        with tempfile.TemporaryDirectory() as tmp:
            with open(REPO_ROOT / "config" / "datasets.yaml", encoding="utf-8") as f:
                full = yaml.safe_load(f)
            full["datasets"] = [self.d if x["geo_id"] == "GSE288441" else x for x in full["datasets"]]
            ds = Path(tmp) / "datasets.yaml"
            ds.write_text(yaml.safe_dump(full, allow_unicode=True), encoding="utf-8")
            out = Path(tmp) / "x.json"
            r = subprocess.run([sys.executable, script, "sra_to_fastq", "--geo-id", "GSE288441", "--datasets", str(ds),
                                "--read-lengths", "42,19", "--out", str(out)], env=env, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(len(json.loads(out.read_text(encoding="utf-8"))["run_accessions"]), 8)
            for args in (["fastq_counts"], ["fastq_counts", "--sample", "SoxC_SB99"], ["seurat_labels", "--sample", "SoxC_SB40"],
                         ["fastq_counts", "--sample", "SoxC_SB40", "--read-lengths", "66,19"]):
                with self.subTest(args=args):
                    r = subprocess.run([sys.executable, script, args[0], "--geo-id", "GSE288441", "--datasets", str(ds),
                                        *args[1:], "--out", str(out)], env=env, capture_output=True, text=True)
                    self.assertNotEqual(r.returncode, 0)



class TestMainGse229578(unittest.TestCase):
    """本番 GSE229578（ヒト胚モデル SEM、10x 3' v3.1）：3時点 × 2 レーン、著者の細胞、埋め込み無し（作り直す）。"""

    @classmethod
    def setUpClass(cls):
        import yaml
        spec = importlib.util.spec_from_file_location("make_run_inputs", REPO_ROOT / "scripts" / "make_run_inputs.py")
        cls.M = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.M)
        with open(REPO_ROOT / "config" / "datasets.yaml", encoding="utf-8") as f:
            cls.real = next(d for d in yaml.safe_load(f)["datasets"] if d["geo_id"] == "GSE229578")
        with open(REPO_ROOT / "config" / "references.yaml", encoding="utf-8") as f:
            cls.refs = yaml.safe_load(f)["references"]
        with open(REPO_ROOT / "config" / "chemistries.yaml", encoding="utf-8") as f:
            cls.chems = yaml.safe_load(f)["chemistries"]
        # 写した後・FASTQ にした後の形（仮の値。削除の印 s3_deleted は外す）
        d = copy.deepcopy(cls.real)
        d["files"] = [f for f in d["files"] if f.get("source") != "sra_to_fastq"]
        for f in d["files"]:
            if f["mode"] == "fastq":
                f["s3_checksum_crc64nvme"] = "AAAAAAAAAAA="
                f.pop("s3_deleted", None)
        for smp in d["fastq_input"]["samples"]:
            for r in smp["runs"]:
                for k in ("r1_file", "r2_file"):
                    d["files"].append({"name": r[k], "mode": "fastq", "sha256": "0" * 64, "size": 1,
                                       "s3_checksum_crc64nvme": "AAAAAAAAAAA="})
        cls.d = d

    def test_real_entry(self):
        fi = self.real["fastq_input"]
        self.assertEqual([x["sample_id"] for x in fi["samples"]], ["SEM_Day4", "SEM_Day6", "SEM_Day8"])
        runs = [r for x in fi["samples"] for r in x["runs"]]
        self.assertEqual((len(runs), sum(r["expected_spots"] for r in runs)), (6, 323850110))
        self.assertEqual(sum(x["expected_cells"] for x in fi["samples"]), 12190)
        self.assertEqual((fi["read_lengths"], fi["chemistry"], fi["reference"]), ([28, 90], "10x_v3", "gencode_v32_grch38_10x2020a"))
        # SRA は東京に写し（2026-11-26）、判定の後に SRA・FASTQ とも削除した（2026-11-28、s3_deleted）。sra_to_fastq・fastq_counts は止まる
        sra = [f for f in self.real["files"] if f["name"].startswith("SRR") and "source" not in f]
        fq = [f for f in self.real["files"] if f.get("source") == "sra_to_fastq"]
        self.assertEqual((len(sra), len(fq)), (6, 12))
        self.assertTrue(all(f["s3_checksum_crc64nvme"] != "<COPY_PENDING>" for f in sra))
        self.assertTrue(all(f.get("s3_deleted") == "2026-11-28" for f in sra + fq))
        with self.assertRaises(SystemExit):
            self.M.sra_to_fastq_inputs(self.M.select_sample(self.real, None), "bucket", "registry.example")
        # ヒトの STAR のインデックスも削除した（references.yaml の s3_deleted）。fastq_counts は止まる
        self.assertEqual(self.refs["gencode_v32_grch38_10x2020a"]["star_index"]["s3_deleted"], "2026-11-28")
        with self.assertRaises(SystemExit):
            self.M.fastq_counts_inputs(self.M.select_sample(self.d, "SEM_Day4"), self.refs, self.chems, "bucket", "registry.example")
        # まとめた h5ad の sha256 も記録した（velocity_batch --main の対象）
        self.assertRegex(self.real["main_input"]["sha256"], r"^[0-9a-f]{64}$")
        self.assertNotIn("embedding_columns", self.real["main_input"])
        self.assertEqual(self.real["analysis"]["embeddings"], [{"basis": "umap", "from": "recompute", "role": "primary"}])

    def test_sra_to_fastq(self):
        x = self.M.sra_to_fastq_inputs(self.M.select_sample(self.d, None), "bucket", "registry.example")
        self.assertEqual(len(x["run_accessions"]), 6)
        self.assertEqual((x["read_lengths"], x["r1_read"], x["r2_read"]), ([28, 90], 1, 2))
        # 版3：6 run とも 5 千万 spot 以上 2 億未満なので 8 vCPU（WDL の式。ここでは spot 数だけ確かめる）
        self.assertTrue(all(50000000 <= n < 200000000 for n in x["expected_spots"]))

    def test_fastq_counts(self):
        refs = copy.deepcopy(self.refs)
        refs["gencode_v32_grch38_10x2020a"]["star_index"] = {"s3_key": "references/star/x/x.star_index.tar", "size": 1,
                                                          "s3_checksum_crc64nvme": "AAAAAAAAAAA="}   # star_index の run の後の形（仮）
        for smp, n in (("SEM_Day4", 2957), ("SEM_Day6", 5991), ("SEM_Day8", 3242)):
            with self.subTest(sample=smp):
                x = self.M.fastq_counts_inputs(self.M.select_sample(self.d, smp), refs, self.chems, "bucket", "registry.example")
                self.assertEqual((x["sample_id"], x["expected_cells"], len(x["r1_fastq_gz"])), (smp, n, 2))
                self.assertEqual((x["cb_start"], x["cb_len"], x["umi_start"], x["umi_len"]), (1, 16, 17, 12))
                self.assertTrue(x["cb_whitelist"].endswith("references/10x/3M-february-2018_TRU.txt"))
                self.assertTrue(all(u.endswith("_1.fastq.gz") for u in x["r1_fastq_gz"]))

    def test_annotated_input_without_embedding(self):
        x = self.M.fastq_annotated_input_inputs(self.d, "bucket", "registry.example",
                                                ["SEM_Day8=3", "SEM_Day4=1", "SEM_Day6=2"])
        self.assertEqual(x["starsolo_samples"], ["SEM_Day4", "SEM_Day6", "SEM_Day8"])
        self.assertEqual(x["embedding_columns"], [])
        self.assertEqual((x["cell_id_map_column"], x["cell_id_column"], x["label_column"]), ("cell_id", "cell", "cell_type"))
        self.assertEqual(x["cell_id_map"], ["s3://bucket/inputs/GSE229578/GSE229578_SEM.cell_id_map.tsv"])
        self.assertEqual(self.M.check_param_lengths(x), [])
        # 埋め込みの列が無いのに、作り直さない埋め込み（obsm）を使う設定なら止まる
        d = copy.deepcopy(self.d)
        d["analysis"]["embeddings"] = [{"basis": "umap", "from": "obsm", "key": "X_umap", "role": "primary"}]
        with self.assertRaises(SystemExit):
            self.M.fastq_annotated_input_inputs(d, "bucket", "registry.example", ["SEM_Day8=3", "SEM_Day4=1", "SEM_Day6=2"])


@unittest.skipUnless(HAVE_YAML, "PyYAML が無い（scvelo イメージで実行する）")
class TestMainGse98664(unittest.TestCase):
    """本番 GSE98664（RamDA-seq、1細胞 = 1 run、421 細胞を時点ごとの 5 つのグループに。fastq_input.layout: cells_pseudo10x）。"""
    COUNTS_RUN = "4567890"
    COMPARE_RUN = "5678901"
    SHA = "ef" * 32
    GROUPS = {"00h": 90, "12h": 68, "24h": 90, "48h": 82, "72h": 91}

    @classmethod
    def setUpClass(cls):
        import yaml

        spec = importlib.util.spec_from_file_location("make_run_inputs", REPO_ROOT / "scripts" / "make_run_inputs.py")
        cls.M = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.M)
        with open(REPO_ROOT / "config" / "datasets.yaml", encoding="utf-8") as f:
            cls.real = next(d for d in yaml.safe_load(f)["datasets"] if d["geo_id"] == "GSE98664")
        with open(REPO_ROOT / "config" / "references.yaml", encoding="utf-8") as f:
            cls.refs = yaml.safe_load(f)["references"]
        with open(REPO_ROOT / "config" / "chemistries.yaml", encoding="utf-8") as f:
            cls.chems = yaml.safe_load(f)["chemistries"]
        with open(REPO_ROOT / "config" / "containers.yaml", encoding="utf-8") as f:
            cls.images = yaml.safe_load(f)["images"]
        # SRA の写しの記録（sra_size・sra_crc64nvme）を埋めた細胞の表を、Git 管理外の local/ の下に作る（cell_table はリポジトリの中の相対パス）
        cls.tmp = tempfile.TemporaryDirectory(dir=REPO_ROOT / "local")
        with open(REPO_ROOT / cls.real["fastq_input"]["cell_table"], encoding="utf-8") as f:
            cls.rows = [ln.rstrip("\n").split("\t") for ln in f]
        cls.table = Path(cls.tmp.name) / "cells.tsv"
        cls.write_table(cls.table, cls.rows, fill=True)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    @classmethod
    def write_table(cls, path, rows, fill):
        head = rows[0]
        i_size, i_crc = head.index("sra_size"), head.index("sra_crc64nvme")
        with open(path, "w", encoding="utf-8") as f:
            f.write("\t".join(head) + "\n")
            for r in rows[1:]:
                r = list(r)
                # fill = True：写しの記録を埋める。False：記録を空にする（写す前の形）
                r[i_size], r[i_crc] = ("100", "AAAAAAAAAAA=") if fill else ("", "")
                f.write("\t".join(r) + "\n")

    def filled(self, table=None):
        # 東京の SRA・FASTQ は判定の後に削除した（sra_deleted・s3_deleted。2026-11-30）。作り直した後の形（その印を消したもの）にする
        d = copy.deepcopy(self.real)
        d["fastq_input"].pop("sra_deleted", None)
        d["files"] = [f for f in d["files"] if f["mode"] != "fastq"]
        d["fastq_input"]["cell_table"] = str((table or self.table).relative_to(REPO_ROOT))
        for g in d["fastq_input"]["groups"]:
            for k in ("r1_file", "r2_file"):
                d["files"].append({"name": g[k], "url": None, "mode": "fastq", "source": "sra_cells_to_fastq",
                                   "sha256": self.SHA, "size": 100, "s3_checksum_crc64nvme": "AAAAAAAAAAA="})
        return d

    def uri(self, name):
        img = self.images[name]
        return f"registry.example/{img['repository']}:{img['tag']}"

    def test_cell_table(self):
        head = self.rows[0]
        rows = [dict(zip(head, r)) for r in self.rows[1:]]
        self.assertEqual(len(rows), 421)
        self.assertEqual({g: sum(1 for r in rows if r["group"] == g) for g in self.GROUPS}, self.GROUPS)
        # 仮のバーコード：表の i 番目に i + 1 を 4 進の 16 桁
        def bc(i):
            return "".join("ACGT"[(i >> (2 * k)) & 3] for k in reversed(range(16)))
        self.assertEqual([r["barcode"] for r in rows], [bc(i + 1) for i in range(421)])
        self.assertEqual(sum(int(r["expected_spots"]) for r in rows), sum(int(r["expected_spots"]) for r in rows if r["group"] in self.GROUPS))

    def test_sra_cells_to_fastq(self):
        x = self.M.sra_cells_to_fastq_inputs(self.filled(), "bucket", "registry.example")
        self.assertEqual(x["sample_id"], "GSE98664_TC")
        self.assertEqual(x["group_ids"], list(self.GROUPS))
        self.assertEqual(len(x["cell_ids"]), 421)
        for k in ("cell_groups", "cell_barcodes", "run_accessions", "sras", "expected_spots"):
            self.assertEqual(len(x[k]), 421, k)
        self.assertEqual(x["cell_ids"][0], "RamDA_mESC_00h_A04")
        self.assertEqual(x["sras"][0], "s3://bucket/raw/sra/SRR5516688/SRR5516688")
        self.assertEqual(x["expected_spots"][0], 4536809)
        self.assertEqual(x["container_fastq"], self.uri("fastq"))
        # 公開の S3 に SRA が無い2細胞は、登録者の FASTQ（gz）を写したもの（input_format: fastq_gz）
        head = self.rows[0]
        fq = [dict(zip(head, r))["run_accession"] for r in self.rows[1:] if dict(zip(head, r)).get("input_format") == "fastq_gz"]
        self.assertEqual(sorted(fq), ["SRR5516740", "SRR5517136"])
        for run in fq:
            self.assertIn(f"s3://bucket/raw/fastq_src/{run}/{run}.fastq.gz", x["sras"])
        self.assertEqual(sum(1 for u in x["sras"] if u.startswith("s3://bucket/raw/sra/")), 419)
        # WDL の入力の名前と合うこと
        wdl = (REPO_ROOT / "workflows" / "sra_cells_to_fastq" / "main.wdl").read_text(encoding="utf-8")
        block = re.search(r"workflow sra_cells_to_fastq \{\s*input \{(.*?)\}", wdl, re.S).group(1)
        names = set(re.findall(r"^\s*\S+\s+(\w+)", block, re.M))
        self.assertLessEqual(set(x), names)

    def test_deleted_stops(self):
        # 実際の datasets.yaml では SRA・FASTQ とも削除済みなので、どちらの入力も作れない
        self.assertTrue(self.real["fastq_input"].get("sra_deleted"))
        fq = [f for f in self.real["files"] if f["mode"] == "fastq"]
        self.assertEqual((len(fq), all(f.get("s3_deleted") for f in fq)), (10, True))
        d = self.filled()
        d["fastq_input"]["sra_deleted"] = self.real["fastq_input"]["sra_deleted"]
        with self.assertRaises(SystemExit):
            self.M.sra_cells_to_fastq_inputs(d, "bucket", "registry.example")
        with self.assertRaises(SystemExit):
            self.M.fastq_counts_inputs(self.sample(self.real, "00h"), self.refs, self.chems, "bucket", "registry.example")

    def test_sra_cells_to_fastq_stops(self):
        # SRA の写しの記録が無い（写す前の形）
        t = Path(self.tmp.name) / "empty.tsv"
        self.write_table(t, self.rows, fill=False)
        with self.assertRaises(SystemExit):
            self.M.sra_cells_to_fastq_inputs(self.filled(t), "bucket", "registry.example")
        # バーコードの重複
        rows = [list(r) for r in self.rows]
        i_bc = rows[0].index("barcode")
        rows[2][i_bc] = rows[1][i_bc]
        t = Path(self.tmp.name) / "dup.tsv"
        self.write_table(t, rows, fill=True)
        with self.assertRaises(SystemExit):
            self.M.sra_cells_to_fastq_inputs(self.filled(t), "bucket", "registry.example")
        # グループに無い時点
        rows = [list(r) for r in self.rows]
        rows[1][rows[0].index("group")] = "96h"
        t = Path(self.tmp.name) / "group.tsv"
        self.write_table(t, rows, fill=True)
        with self.assertRaises(SystemExit):
            self.M.sra_cells_to_fastq_inputs(self.filled(t), "bucket", "registry.example")
        # リポジトリの外のパス
        d = self.filled()
        d["fastq_input"]["cell_table"] = "../cells.tsv"
        with self.assertRaises(SystemExit):
            self.M.sra_cells_to_fastq_inputs(d, "bucket", "registry.example")

    def sample(self, d, g):
        return self.M.select_sample(d, f"GSE98664_TC_{g}")

    def test_fastq_counts(self):
        # 時点ごとに1回ずつ流す（fastq_input.count_by_group。2026-11-29 受託者判断）。ホワイトリストと想定細胞数はその時点のもの
        wdl = (REPO_ROOT / "workflows" / "fastq_counts" / "main.wdl").read_text(encoding="utf-8")
        block = re.search(r"workflow fastq_counts \{\s*input \{(.*?)\}", wdl, re.S).group(1)
        names = set(re.findall(r"^\s*\S+\s+(\w+)", block, re.M))
        self.assertEqual(self.M.sample_ids(self.real), [f"GSE98664_TC_{g}" for g in self.GROUPS])
        for g, n in self.GROUPS.items():
            with self.subTest(group=g):
                x = self.M.fastq_counts_inputs(self.sample(self.filled(), g), self.refs, self.chems, "bucket", "registry.example")
                self.assertEqual(x["sample_id"], f"GSE98664_TC_{g}")
                self.assertEqual(x["r1_fastq_gz"], [f"s3://bucket/raw/fastq/GSE98664_TC/GSE98664_TC_{g}_R1.fastq.gz"])
                self.assertEqual(x["r2_fastq_gz"], [f"s3://bucket/raw/fastq/GSE98664_TC/GSE98664_TC_{g}_R2.fastq.gz"])
                self.assertEqual(x["star_index_tar"], "s3://bucket/references/star/ensembl84_sjdb150/ensembl84.star_index.tar")
                self.assertEqual(x["cb_whitelist"], f"s3://bucket/inputs/GSE98664/GSE98664_TC_{g}.barcodes.tsv")
                self.assertEqual((x["cb_start"], x["cb_len"], x["umi_start"], x["umi_len"]), (1, 16, 17, 12))
                # 仮の UMI はリードごとに全部違うので、重複除きは Exact・絞り込みは -（版7。docs/architecture.md 12節の21）
                self.assertEqual((x["cb_match_wl_type"], x["umi_dedup"], x["umi_filtering"], x["solo_strand"], x["expected_cells"]),
                                 ("Exact", "Exact", "-", "Unstranded", n))
                self.assertNotIn("read_map_number", x)
                self.assertLessEqual(set(x), names)
                # 実際の datasets.yaml の記録から s3_deleted を消した形（作り直した後）でも同じ R1・R2
                d = copy.deepcopy(self.real)
                for f in d["files"]:
                    f.pop("s3_deleted", None)
                r = self.M.fastq_counts_inputs(self.sample(d, g), self.refs, self.chems, "bucket", "registry.example")
                self.assertEqual((r["r1_fastq_gz"], r["r2_fastq_gz"]), (x["r1_fastq_gz"], x["r2_fastq_gz"]))
        # 時点のホワイトリストの細胞の数が、細胞の表の時点の細胞の数と同じ（scripts/gse98664_cells.py が作ったもの。files の記録）
        files = {f["name"]: f for f in self.real["files"]}
        for g in self.GROUPS:
            self.assertEqual(files[f"GSE98664_TC_{g}.barcodes.tsv"]["size"], 17 * self.GROUPS[g])
        # 試料を選ばない・無い時点・FASTQ の記録が無いときは止まる
        with self.assertRaises(SystemExit):
            self.M.select_sample(self.real, "GSE98664_TC_96h")
        d = copy.deepcopy(self.real)
        d["files"] = [f for f in d["files"] if f["mode"] != "fastq"]
        with self.assertRaises(SystemExit):
            self.M.fastq_counts_inputs(self.sample(d, "00h"), self.refs, self.chems, "bucket", "registry.example")
        # count_by_group のときに、ホワイトリスト・想定細胞数を全体に書くと止まる（グループごとに書く）
        for k, v in (("cb_whitelist", "GSE98664_TC.barcodes.tsv"), ("expected_cells", 421)):
            d = copy.deepcopy(self.real)
            d["fastq_input"][k] = v
            with self.assertRaises(SystemExit):
                self.M.select_sample(d, "GSE98664_TC_00h")
        d = copy.deepcopy(self.real)
        d["fastq_input"]["count_by_group"] = False
        with self.assertRaises(SystemExit):
            self.M.sample_ids(d)

    def test_other_chemistries_have_no_strand(self):
        # 10x などは solo_strand・umi_filtering を渡さない（fastq_counts 版6・版7 の既定 = 版5と同じ）
        self.assertEqual([k for k, c in self.chems.items() if "solo_strand" in c], ["pseudo10x_smartseq_unstranded"])
        self.assertEqual([k for k, c in self.chems.items() if "umi_filtering" in c], ["pseudo10x_smartseq_unstranded"])

    def test_fastq_compare_and_annotated_input(self):
        for g, n in self.GROUPS.items():
            with self.subTest(group=g):
                x = self.M.fastq_compare_inputs(self.sample(self.real, g), self.refs, "bucket", "registry.example", self.COUNTS_RUN)
                out = f"s3://bucket/healthomics-runs/{self.COUNTS_RUN}/out"
                self.assertEqual(x["solo_out_tar"], f"{out}/solo_out_tar/GSE98664_TC_{g}.Solo.out.tar.gz")
                self.assertEqual((x["refiltered_barcodes"], x["cell_set_label"], x["expected_cells"]),
                                 (f"s3://bucket/inputs/GSE98664/GSE98664_TC_{g}.barcodes.tsv", "author_cells", n))
        runs = [f"GSE98664_TC_{g}={i + 1}" for i, g in enumerate(self.GROUPS)]
        x = self.M.fastq_annotated_input_inputs(self.real, "bucket", "registry.example", runs)
        self.assertEqual(x["starsolo_h5ads"], [f"s3://bucket/healthomics-runs/{i + 1}/out/h5ad_refiltered/"
                                               f"GSE98664_TC_{g}.starsolo.author_cells.h5ad" for i, g in enumerate(self.GROUPS)])
        self.assertEqual(x["starsolo_samples"], [f"GSE98664_TC_{g}" for g in self.GROUPS])
        self.assertEqual((x["cell_id_map"], x["cell_id_map_column"]),
                         (["s3://bucket/inputs/GSE98664/GSE98664_TC.cell_id_map.tsv"], "cell_name"))
        self.assertEqual((x["cell_id_column"], x["label_column"], x["embedding_columns"]), ("cell_name", "time", []))
        self.assertNotIn("cell_id_regex", x)
        self.assertEqual(x["annotation_csv"], "s3://bucket/inputs/GSE98664/GSE98664_TC.annotation.csv")
        # 時点が足りない・run ID の形が違うと止まる
        for bad in (runs[:4], [r.split("=")[1] for r in runs]):
            with self.assertRaises(SystemExit):
                self.M.fastq_annotated_input_inputs(self.real, "bucket", "registry.example", bad)

    def test_cell_id_map_matches_table(self):
        # 手元で作った試料・バーコード → 細胞 ID の表（S3 に置いたもの）が、細胞の表と一致する（手元に無ければ飛ばす）
        path = REPO_ROOT / "local" / "inputs" / "GSE98664" / "GSE98664_TC.cell_id_map.tsv"
        if not path.exists():
            self.skipTest("local/inputs/GSE98664/GSE98664_TC.cell_id_map.tsv が無い")
        import hashlib
        files = {f["name"]: f for f in self.real["files"]}
        self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), files["GSE98664_TC.cell_id_map.tsv"]["sha256"])
        head = self.rows[0]
        rows = [dict(zip(head, r)) for r in self.rows[1:]]
        want = ["sample_id\tcell_barcode\tcell_name"] + [f"GSE98664_TC_{r['group']}\t{r['barcode']}\t{r['cell_id']}" for r in rows]
        self.assertEqual(path.read_text(encoding="utf-8").splitlines(), want)


if __name__ == "__main__":
    unittest.main()
