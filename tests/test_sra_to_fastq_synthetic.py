"""sra_to_fastq（workflows/sra_to_fastq/main.wdl）のタスクのコマンドを、小さな合成の SRA で fastq イメージの中で通すテスト。

- WDL の fasterq_dump の command <<< >>> をそのまま取り出し、~{...} を値に置き換えて、fastq イメージの bash で実行する
  （tests/test_star_index_synthetic.py と同じやり方。WDL を直せばテストもそれを使う）。
- 合成データ（乱数の種を固定）
  - 2本のリード：10x v2 の形の 2,000 spot（R1 26 bp、R2 151 bp）。spot 10 だけ R2 を 140 bp にする
    （全体の集計で、長さの違いが記録だけされ、止まらないことを確かめるため）。
    fastq イメージの latf-load（SRR9201794 の登録にも使われたローダ）で読み込み、kar で1ファイルの SRA にする。
  - 3本のリード（版2）：GSE146736 と同じ形の 300 spot（I1 8 bp・R1 26 bp が technical、R2 58 bp が biological）。
    GSE146736 の登録に使われた fastq-load（experiment.xml の SPOT_DECODE_SPEC で読みを切る）で読み込む。r1_read = 2、r2_read = 3。
  ファイル名は拡張子の無い SRR0000001 など（HealthOmics に渡す SRA と同じ形）。
- 実行の条件：HealthOmics の run に合わせて、ネットワークを切る（--network none）。作業ディレクトリは 200 文字を超える深さにする
  （fasterq-dump の一時ファイル -t を作業ディレクトリの下に置いても、パスの長さで問題が出ないことを確かめる）。
- 確かめること
  - R1・R2 の fastq.gz ができ、配列と品質が元の FASTQ と同じ順・同じ中身であること（3本のリードでは、I1 が消え、
    出力の名前が <run>_2・<run>_3 になること）
  - 集計（read_stats.tsv）：リードの数（2,000）、長さごとの数、期待した長さとの一致（R1 yes、R2 no）、gz の sha256
  - 展開した FASTQ・一時ファイルが残らないこと
  - spot 数の期待値が違えば、fasterq-dump の前に止まること。先頭の spot の長さが期待と違っても止まること
  - 版3：run の spot 数で選ぶ vCPU とメモリ（5 千万未満 4・8 GiB、2 億未満 8・16 GiB、それ以上 16・32 GiB）。WDL の式を
    miniwdl（1.16.0、python:3.12-slim のコンテナに入れる。README.md の構文チェックと同じ）の Python の API でそのまま評価する
- Mac の上で動かす（Docker が要る。python3 の標準ライブラリだけ）。Docker が無い環境では飛ばす。
    python3 -I tests/test_sra_to_fastq_synthetic.py -v
  イメージは config/containers.yaml の fastq（環境変数 FASTQ_IMAGE で変えられる）。
"""

import gzip
import hashlib
import json
import importlib.util
import random
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
WDL = REPO_ROOT / "workflows" / "sra_to_fastq" / "main.wdl"

# fastq イメージの名前と、~{...} の置き換えは star_index のテストのものを使う
_spec = importlib.util.spec_from_file_location("star_test", REPO_ROOT / "tests" / "test_star_index_synthetic.py")
_star = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_star)
fastq_image = _star.fastq_image
render = _star.render

ACC = "SRR0000001"
N_SPOTS = 2000
SHORT_SPOT = 10        # この spot（1 始まり）だけ R2 を短くする
SHORT_LEN = 140
# 作業ディレクトリ（コンテナの中）。HealthOmics（/mnt/workflow/<run ID>/call-<タスク>/work）よりずっと長くする
LONG_WORK = "/data/" + "/".join(["call-sra_to_fastq-" + "x" * 50] * 3) + "/work"


def task_command(task="fasterq_dump"):
    text = WDL.read_text(encoding="utf-8")
    m = re.search(r"^task " + task + r" \{.*?command <<<\n(.*?)\n\s*>>>", text, re.S | re.M)
    if not m:
        raise AssertionError(f"{task} の command が見つかりません")
    return m.group(1)


def write_fastq(d):
    """合成の R1・R2（非圧縮）を書き、(配列, 品質) の対の並びを返す。"""
    rng = random.Random(20261119)
    quals = "#-7<AFJ"
    reads = {1: [], 2: []}
    for s in range(1, N_SPOTS + 1):
        for r, n in ((1, 26), (2, SHORT_LEN if s == SHORT_SPOT else 151)):
            seq = "".join(rng.choice("ACGT") for _ in range(n))
            qual = "".join(rng.choice(quals) for _ in range(n))
            reads[r].append((seq, qual))
    for r in (1, 2):
        with open(d / f"src_{r}.fastq", "w") as f:
            for i, (seq, qual) in enumerate(reads[r], 1):
                # 見出し行は空白の無い名前だけにする（latf-load 3.4.1 は「syn.1 1/1」「syn.1 1 length=26」の形を
                # 途中の spot から読めなくなった。2026-11-19 に確認）
                f.write(f"@syn.{i}\n{seq}\n+\n{qual}\n")
    return reads


def values_for(acc, sra, spots, read_lengths, r1_read, r2_read):
    """タスクの入力と、タスクの中の宣言（n_reads・expected_r1_length・expected_r2_length）の値。"""
    return {
        "run_accession": acc, "sra": sra, "expected_spots": spots, "read_lengths": [str(x) for x in read_lengths],
        "r1_read": r1_read, "r2_read": r2_read, "n_reads": len(read_lengths),
        "expected_r1_length": read_lengths[r1_read - 1], "expected_r2_length": read_lengths[r2_read - 1], "cpu": 2,
    }


def docker_bash(data_dir, workdir, script):
    cmd = ["docker", "run", "--rm", "--platform", "linux/amd64", "--network", "none",
           "-v", f"{data_dir}:/data", "-w", workdir, fastq_image(), "bash", "-c", script]
    return subprocess.run(cmd, capture_output=True, text=True)


def read_gz_fastq(path):
    with gzip.open(path, "rt") as f:
        lines = f.read().splitlines()
    return [(lines[i + 1], lines[i + 3]) for i in range(0, len(lines), 4)], [lines[i] for i in range(0, len(lines), 4)]


@unittest.skipUnless(shutil.which("docker"), "Docker が無い（Mac で実行する）")
class TestSraToFastqSynthetic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        r = subprocess.run(["docker", "image", "inspect", fastq_image()], capture_output=True)
        if r.returncode != 0:
            raise unittest.SkipTest(f"{fastq_image()} が手元に無い（scripts/build_push.sh でビルドする）")
        cls.tmp = tempfile.TemporaryDirectory()
        cls.d = Path(cls.tmp.name)
        cls.reads = write_fastq(cls.d)
        # 合成の SRA を作る（latf-load → kar）。in/ には SRA だけを置く
        (cls.d / "in").mkdir()
        mk = docker_bash(cls.d, "/data", (
            "set -euo pipefail\n"
            "latf-load --read1PairFiles src_1.fastq --read2PairFiles src_2.fastq "
            "--platform ILLUMINA --quality PHRED_33 -o vdb_load\n"
            f"kar --create in/{ACC} -d vdb_load\n"))
        if mk.returncode != 0:
            raise AssertionError("合成の SRA を作れません: " + (mk.stdout + mk.stderr)[-2000:])
        cls.values = values_for(ACC, f"/data/in/{ACC}", N_SPOTS, [26, 151], 1, 2)
        cls.work = cls.d / LONG_WORK[len("/data/"):]
        cls.work.mkdir(parents=True)
        cls.task = docker_bash(cls.d, LONG_WORK, render(task_command(), cls.values))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def stats(self):
        lines = (self.work / f"{ACC}.read_stats.tsv").read_text().splitlines()
        self.assertEqual(lines[0], "key\tvalue")
        return dict(line.split("\t", 1) for line in lines[1:])

    def test_long_workdir(self):
        # HealthOmics の作業ディレクトリ（数十文字）よりずっと長い
        self.assertGreater(len(LONG_WORK), 200)

    def test_run(self):
        self.assertEqual(self.task.returncode, 0, (self.task.stdout + self.task.stderr)[-3000:])
        # 作業ディレクトリに残るのは出力の3つだけ（展開した FASTQ、一時ファイル、HOME も消えている）
        self.assertEqual(sorted(p.name for p in self.work.iterdir()),
                         [f"{ACC}.read_stats.tsv", f"{ACC}_1.fastq.gz", f"{ACC}_2.fastq.gz"])
        self.assertNotIn("警告", self.task.stderr)

    def test_fastq_content(self):
        self.assertEqual(self.task.returncode, 0, self.task.stderr[-2000:])
        for r in (1, 2):
            got, headers = read_gz_fastq(self.work / f"{ACC}_{r}.fastq.gz")
            self.assertEqual(got, self.reads[r], f"R{r}")
            self.assertTrue(headers[0].startswith(f"@{ACC}.1 "), headers[0])

    def test_stats(self):
        self.assertEqual(self.task.returncode, 0, self.task.stderr[-2000:])
        s = self.stats()
        self.assertEqual(s["run_accession"], ACC)
        self.assertEqual(s["n_spots_sra"], str(N_SPOTS))
        self.assertEqual(s["reads_match_spots"], "yes")
        self.assertEqual((s["r1_reads"], s["r2_reads"]), (str(N_SPOTS), str(N_SPOTS)))
        self.assertEqual(s["r1_bases"], str(N_SPOTS * 26))
        self.assertEqual(s["r2_bases"], str((N_SPOTS - 1) * 151 + SHORT_LEN))
        self.assertEqual((s["r1_min_length"], s["r1_max_length"]), ("26", "26"))
        self.assertEqual((s["r2_min_length"], s["r2_max_length"]), (str(SHORT_LEN), "151"))
        self.assertEqual(s["r1_length:26"], str(N_SPOTS))
        self.assertEqual(s[f"r2_length:{SHORT_LEN}"], "1")
        self.assertEqual(s["r2_length:151"], str(N_SPOTS - 1))
        # 長さの違いは記録だけ（止めない）
        self.assertEqual((s["r1_length_matches"], s["r2_length_matches"]), ("yes", "no"))
        for r in (1, 2):
            gz = self.work / f"{ACC}_{r}.fastq.gz"
            self.assertEqual(s[f"r{r}_fastq_gz_sha256"], hashlib.sha256(gz.read_bytes()).hexdigest())
            self.assertEqual(s[f"r{r}_fastq_gz_bytes"], str(gz.stat().st_size))
            self.assertGreater(int(s[f"r{r}_fastq_bytes"]), int(s[f"r{r}_fastq_gz_bytes"]))
        self.assertEqual(s["fasterq_dump_version"], "3.4.1")
        self.assertGreater(int(s["peak_work_bytes"]), 0)

    def check_stops_early(self, name, values, message):
        w = self.d / name
        w.mkdir()
        r = docker_bash(self.d, f"/data/{name}", render(task_command(), {**self.values, **values}))
        self.assertNotEqual(r.returncode, 0)
        self.assertIn(message, r.stderr)
        # fasterq-dump の前に止まる（fq/ を作っていない）
        self.assertFalse((w / "fq").exists())

    def test_wrong_spots_stops_early(self):
        self.check_stops_early("work_spots", {"expected_spots": N_SPOTS + 1}, "SRA の spot 数（2000）が期待値（2001）と違います")

    def test_wrong_first_length_stops_early(self):
        self.check_stops_early("work_len", {"read_lengths": ["28", "151"]}, "先頭の spot のリードの長さ（26,151）が期待（28,151）と違います")

    def test_stats_layout(self):
        self.assertEqual(self.task.returncode, 0, self.task.stderr[-2000:])
        s = self.stats()
        self.assertEqual((s["read_lengths_expected"], s["r1_read"], s["r2_read"]), ("26,151", "1", "2"))
        self.assertEqual(s["other_reads_deleted"], "none")


# 3本のリード（GSE146736 と同じ形：I1 8・R1 26 が technical、R2 58 が biological）
ACC3 = "SRR0000003"
N_SPOTS3 = 300
LENS3 = [8, 26, 58]


def write_spots3(d):
    """fastq-load 用の1本につないだ FASTQ（92 bp）と experiment.xml・run.xml を書き、リードごとの (配列, 品質) を返す。"""
    rng = random.Random(20261121)
    quals = "#-7<AFJ"
    reads = {1: [], 2: [], 3: []}
    with open(d / "spots3.fastq", "w") as f:
        for i in range(1, N_SPOTS3 + 1):
            seq = "".join(rng.choice("ACGT") for _ in range(sum(LENS3)))
            qual = "".join(rng.choice(quals) for _ in range(sum(LENS3)))
            f.write(f"@syn.{i}\n{seq}\n+\n{qual}\n")
            p = 0
            for r, n in enumerate(LENS3, 1):
                reads[r].append((seq[p:p + n], qual[p:p + n]))
                p += n
    specs = []
    coord = 1
    for k, (n, cls) in enumerate(zip(LENS3, ("Technical Read", "Technical Read", "Application Read"))):
        specs.append(f"<READ_SPEC><READ_INDEX>{k}</READ_INDEX><READ_CLASS>{cls}</READ_CLASS>"
                     f"<READ_TYPE>Forward</READ_TYPE><BASE_COORD>{coord}</BASE_COORD></READ_SPEC>")
        coord += n
    (d / "experiment.xml").write_text(
        '<?xml version="1.0"?><EXPERIMENT_SET><EXPERIMENT alias="e1"><DESIGN><LIBRARY_DESCRIPTOR>'
        "<LIBRARY_STRATEGY>RNA-Seq</LIBRARY_STRATEGY><LIBRARY_SOURCE>TRANSCRIPTOMIC</LIBRARY_SOURCE>"
        "<LIBRARY_SELECTION>cDNA</LIBRARY_SELECTION><LIBRARY_LAYOUT><SINGLE/></LIBRARY_LAYOUT></LIBRARY_DESCRIPTOR>"
        f"<SPOT_DESCRIPTOR><SPOT_DECODE_SPEC><SPOT_LENGTH>{sum(LENS3)}</SPOT_LENGTH>{''.join(specs)}"
        "</SPOT_DECODE_SPEC></SPOT_DESCRIPTOR></DESIGN><PLATFORM><ILLUMINA><INSTRUMENT_MODEL>NextSeq 500"
        "</INSTRUMENT_MODEL></ILLUMINA></PLATFORM></EXPERIMENT></EXPERIMENT_SET>\n")
    (d / "run.xml").write_text(
        '<?xml version="1.0"?><RUN_SET><RUN alias="r1"><EXPERIMENT_REF refname="e1"/><DATA_BLOCK><FILES>'
        '<FILE filename="spots3.fastq" filetype="fastq" quality_scoring_system="phred" quality_encoding="ascii" '
        'ascii_offset="!"/></FILES></DATA_BLOCK></RUN></RUN_SET>\n')
    return reads


@unittest.skipUnless(shutil.which("docker"), "Docker が無い（Mac で実行する）")
class TestSraToFastqThreeReads(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        r = subprocess.run(["docker", "image", "inspect", fastq_image()], capture_output=True)
        if r.returncode != 0:
            raise unittest.SkipTest(f"{fastq_image()} が手元に無い（scripts/build_push.sh でビルドする）")
        cls.tmp = tempfile.TemporaryDirectory()
        cls.d = Path(cls.tmp.name)
        cls.reads = write_spots3(cls.d)
        (cls.d / "in").mkdir()
        mk = docker_bash(cls.d, "/data", (
            "set -euo pipefail\n"
            "export HOME=/data/home_load\nmkdir -p \"$HOME\"\n"
            "fastq-load -r run.xml -e experiment.xml -o vdb_load3 -i .\n"
            f"kar --create in/{ACC3} -d vdb_load3\n"
            f"vdb-dump -R 1 -C READ_TYPE /data/in/{ACC3}\n"))
        if mk.returncode != 0:
            raise AssertionError("合成の SRA（3本のリード）を作れません: " + (mk.stdout + mk.stderr)[-2000:])
        cls.load_info = mk.stdout
        cls.values = values_for(ACC3, f"/data/in/{ACC3}", N_SPOTS3, LENS3, 2, 3)
        cls.work = cls.d / "work3"
        cls.work.mkdir()
        cls.task = docker_bash(cls.d, "/data/work3", render(task_command(), cls.values))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def stats(self):
        lines = (self.work / f"{ACC3}.read_stats.tsv").read_text().splitlines()
        return dict(line.split("\t", 1) for line in lines[1:])

    def test_technical_reads_in_sra(self):
        # I1・R1 は technical、R2 は biological（GSE146736 の SRA と同じ）
        self.assertIn("SRA_READ_TYPE_TECHNICAL, SRA_READ_TYPE_TECHNICAL, SRA_READ_TYPE_BIOLOGICAL", self.load_info)

    def test_run(self):
        self.assertEqual(self.task.returncode, 0, (self.task.stdout + self.task.stderr)[-3000:])
        # I1（_1）は消え、R1（_2）・R2（_3）の gz と集計だけが残る
        self.assertEqual(sorted(p.name for p in self.work.iterdir()),
                         [f"{ACC3}.read_stats.tsv", f"{ACC3}_2.fastq.gz", f"{ACC3}_3.fastq.gz"])
        self.assertNotIn("警告", self.task.stderr)

    def test_fastq_content(self):
        self.assertEqual(self.task.returncode, 0, self.task.stderr[-2000:])
        for r in (2, 3):
            got, _ = read_gz_fastq(self.work / f"{ACC3}_{r}.fastq.gz")
            self.assertEqual(got, self.reads[r], f"リード {r}")

    def test_stats(self):
        self.assertEqual(self.task.returncode, 0, self.task.stderr[-2000:])
        s = self.stats()
        self.assertEqual((s["r1_reads"], s["r2_reads"], s["reads_match_spots"]), (str(N_SPOTS3), str(N_SPOTS3), "yes"))
        self.assertEqual((s["r1_length:26"], s["r2_length:58"]), (str(N_SPOTS3), str(N_SPOTS3)))
        self.assertEqual((s["r1_length_matches"], s["r2_length_matches"]), ("yes", "yes"))
        self.assertEqual((s["read_lengths_expected"], s["r1_read"], s["r2_read"]), ("8,26,58", "2", "3"))
        self.assertRegex(s["other_reads_deleted"], r"^1:\d+ $")
        for k, r in ((1, 2), (2, 3)):
            gz = self.work / f"{ACC3}_{r}.fastq.gz"
            self.assertEqual(s[f"r{k}_fastq_gz_sha256"], hashlib.sha256(gz.read_bytes()).hexdigest())

    def test_wrong_layout_stops_early(self):
        # リードの並びを2本（R1・R2）と思い込んでいると、先頭の spot の確認で止まる
        w = self.d / "work3_len"
        w.mkdir()
        r = docker_bash(self.d, "/data/work3_len", render(task_command(), values_for(ACC3, f"/data/in/{ACC3}", N_SPOTS3, [26, 58], 1, 2)))
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("先頭の spot のリードの長さ（8,26,58）が期待（26,58）と違います", r.stderr)
        self.assertFalse((w / "fq").exists())

    def test_bad_read_index_stops(self):
        w = self.d / "work3_idx"
        w.mkdir()
        r = docker_bash(self.d, "/data/work3_idx", render(task_command(), values_for(ACC3, f"/data/in/{ACC3}", N_SPOTS3, LENS3, 3, 3)))
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("r1_read（3）・r2_read（3）は 1〜3 の違う番号にしてください", r.stderr)


# WDL の workflow の宣言 run_cpu と、call の memory の式を、miniwdl で spot 数ごとに評価する（コンテナの中で動かす）
EVAL_CPU = r'''
import json, sys
import WDL
doc = WDL.load("sra_to_fastq/main.wdl")
wf = doc.workflow
lib = WDL.StdLib.Base("1.1")
env = WDL.Env.Bindings()
for d in wf.inputs:
    if d.expr is not None and isinstance(d.type, WDL.Type.Int):
        env = env.bind(d.name, d.expr.eval(env, stdlib=lib))
sc = [n for n in wf.body if isinstance(n, WDL.Tree.Scatter) and n.variable == "i"][0]
decl = [n for n in sc.body if isinstance(n, WDL.Tree.Decl) and n.name == "run_cpu"][0]
call = [n for n in sc.body if isinstance(n, WDL.Tree.Call)][0]
assert str(call.inputs["cpu"]) == "run_cpu", str(call.inputs["cpu"])
out = {}
for spots in json.loads(sys.argv[1]):
    e = env.bind("expected_spots", WDL.Value.Array(WDL.Type.Int(), [WDL.Value.Int(spots)])).bind("i", WDL.Value.Int(0))
    cpu = decl.expr.eval(e, stdlib=lib)
    e = e.bind("run_cpu", cpu)
    out[str(spots)] = [call.inputs["cpu"].eval(e, stdlib=lib).value, call.inputs["memory"].eval(e, stdlib=lib).value]
print(json.dumps(out))
'''


@unittest.skipUnless(shutil.which("docker"), "Docker が無い（Mac で実行する）")
class TestCpuBySpots(unittest.TestCase):
    """版3：run の spot 数で vCPU とメモリが変わること（GSE288441 の小さい run 0.3〜3 千万 spot は 4 vCPU）。"""

    EXPECTED = {3000000: [4, "8 GiB"], 49999999: [4, "8 GiB"], 50000000: [8, "16 GiB"],
                108000000: [8, "16 GiB"], 199999999: [8, "16 GiB"], 200000000: [16, "32 GiB"], 700000000: [16, "32 GiB"]}

    def test_cpu_memory(self):
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "eval_cpu.py").write_text(EVAL_CPU, encoding="utf-8")
            r = subprocess.run(
                ["docker", "run", "--rm", "--platform", "linux/amd64", "-v", f"{REPO_ROOT / 'workflows'}:/wf:ro",
                 "-v", f"{tmp}:/t:ro", "-w", "/wf", "python:3.12-slim", "sh", "-c",
                 "pip install -q miniwdl==1.16.0 >/dev/null 2>&1 && python -I /t/eval_cpu.py \"$0\"",
                 json.dumps(list(self.EXPECTED))],
                capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, (r.stdout + r.stderr)[-2000:])
        got = json.loads(r.stdout.strip().splitlines()[-1])
        self.assertEqual(got, {str(k): v for k, v in self.EXPECTED.items()})


if __name__ == "__main__":
    unittest.main()
