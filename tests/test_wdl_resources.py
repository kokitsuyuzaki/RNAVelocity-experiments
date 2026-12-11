"""scripts/wdl_resources.py の単体テスト（標準ライブラリだけ。どのイメージでもよい）。

本リポジトリの WDL を読み、call ごとの資源と打ち切り時間、インスタンスの見込みが期待どおりかを確かめる。
velocyto_repro のインスタンスの期待値は、run（collect_run.py の要約）で実際に選ばれたもの（omics.m.4xlarge）と同じ。
velocity_batch は版5で資源を見直し、版6でデータ確認・整形を 16 GiB に戻した（docs/architecture.md 12節の5）。
並列処理のソケットのパスの長さ（TMPDIR の下）も確かめる（12節の4）。版4の run で実際に選ばれたのは omics.r.large（データ確認・整形）、
omics.m.large（前処理・可視化と評価）、omics.c.xlarge（定常状態モデル）、omics.c.4xlarge（動的モデル）、omics.c.large（まとめ）。
"""

import importlib.util
import re
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("wdl_resources", REPO_ROOT / "scripts" / "wdl_resources.py")
W = importlib.util.module_from_spec(spec)
spec.loader.exec_module(W)


# 並列処理（multiprocessing の Manager）のソケットは TMPDIR の下の pymp-XXXXXXXX/listener-XXXXXXXX に作られる。
# AF_UNIX のパスは 107 文字まで（Linux の sun_path は終端を含めて 108 バイト）。
# velocity_batch 版5・6は TMPDIR を作業ディレクトリの下にしたため、パスが上限を超えて動的モデルが止まった（docs/architecture.md 12節の4）。
SOCKET_SUFFIX = len("/pymp-XXXXXXXX/listener-XXXXXXXX")
SOCKET_MAX = 107
# HealthOmics の作業ディレクトリの形（velocity_batch 版6の run で見たもの。run ID は 7 桁）：
#   /mnt/workflow/<run ID>/call-run_one-0-GSE132188698e5af/call-velocity_dynamical/work
# 見込みは多めに取る：run ID は 10 桁、scatter の添字は 3 桁、データの名前の部分は 32 文字とする。
RUN_ID = "9" * 10
SCATTER_PART = "-999-" + "x" * 32


def work_dir(call: str) -> str:
    """call のパス（run_one/velocity_dynamical など）から、作業ディレクトリの長さの見込みを作る。"""
    parts = call.split("/")
    dirs = [f"call-{p}{SCATTER_PART}" for p in parts[:-1]] + [f"call-{parts[-1]}"]
    return "/mnt/workflow/" + RUN_ID + "/" + "/".join(dirs) + "/work"


def task_commands() -> dict:
    """workflows/*/main.wdl のタスク名 → command の中身（smoketest を除く）。"""
    out = {}
    for path in sorted((REPO_ROOT / "workflows").glob("*/main.wdl")):
        if path.parent.name == "smoketest":
            continue
        text = path.read_text(encoding="utf-8")
        for m in re.finditer(r"\btask\s+(\w+)\s*\{", text):
            cm = re.search(r"command\s*<<<(.*?)>>>", text[m.end():], flags=re.S)
            if cm:
                out.setdefault(m.group(1), cm.group(1))
    return out


def tmpdirs(command: str) -> list:
    """command の中で設定している TMPDIR の値（コメント行は除く）。"""
    lines = [ln for ln in command.splitlines() if not ln.strip().startswith("#")]
    return re.findall(r'TMPDIR=["\']?([^"\'\s;]+)', "\n".join(lines))


def socket_len(tmpdir: str, call: str) -> int:
    return len(tmpdir.replace("${PWD}", "$PWD").replace("$PWD", work_dir(call))) + SOCKET_SUFFIX


def rows(name):
    return {r["call"]: r for r in W.expand(W.parse(REPO_ROOT / "workflows" / name / "main.wdl"))}


class TestWdlResources(unittest.TestCase):
    def test_velocyto_repro(self):
        r = rows("velocyto_repro")
        self.assertEqual(list(r), ["velocyto_fit", "evaluate"])
        fit = r["velocyto_fit"]
        self.assertEqual((fit["cpu"], fit["memory"], fit["timeout"]), ("16", "64 GiB", "3h"))
        self.assertTrue(fit["instance"].startswith("omics.m.4xlarge"))
        ev = r["evaluate"]
        self.assertEqual((ev["cpu"], ev["memory"], ev["timeout"]), ("2", "8 GiB", "30m"))

    def test_velocity_batch_call_overrides(self):
        r = rows("velocity_batch")
        dyn = r["run_one/velocity_dynamical"]
        self.assertEqual((dyn["task"], dyn["cpu"], dyn["memory"], dyn["timeout"]), ("velocity", "16", "32 GiB", "2h"))
        self.assertTrue(dyn["instance"].startswith("omics.c.4xlarge"))
        sto = r["run_one/velocity_stochastic"]
        self.assertEqual((sto["cpu"], sto["memory"], sto["timeout"]), ("2", "4 GiB", "30m"))
        self.assertTrue(sto["instance"].startswith("omics.c.large"))
        for call in ("inspect_input", "prepare"):
            self.assertEqual(r[f"run_one/{call}"]["memory"], "16 GiB")
            self.assertTrue(r[f"run_one/{call}"]["instance"].startswith("omics.r.large"))
        for call in ("preprocess", "summarize_stochastic", "summarize_dynamical"):
            self.assertEqual(r[f"run_one/{call}"]["memory"], "4 GiB")
            self.assertTrue(r[f"run_one/{call}"]["instance"].startswith("omics.c.large"))
        self.assertTrue(r["run_one/finalize"]["instance"].startswith("omics.c.large"))
        # 打ち切り時間は版4と同じ
        for call, rec in r.items():
            if call != "run_one/velocity_dynamical":
                self.assertEqual(rec["timeout"], "30m", call)
        self.assertEqual(len(r), 8)

    def test_star_index(self):
        # 2026-11-17 受託者判断：genome_generate は omics.r.2xlarge 相当（8 vCPU・64 GiB）・3 時間
        r = rows("star_index")
        self.assertEqual(list(r), ["filter_gtf", "genome_generate"])
        gen = r["genome_generate"]
        self.assertEqual((gen["cpu"], gen["memory"], gen["timeout"]), ("8", "64 GiB", "3h"))
        self.assertTrue(gen["instance"].startswith("omics.r.2xlarge"))
        flt = r["filter_gtf"]
        self.assertEqual((flt["cpu"], flt["memory"], flt["timeout"]), ("2", "4 GiB", "30m"))

    def test_sra_to_fastq(self):
        # 2026-11-19：16 vCPU・32 GiB（omics.c.4xlarge）・10 時間。版3は spot 数で 4〜16 vCPU（式なので、表示はタスクの既定の上の端）
        r = rows("sra_to_fastq")
        self.assertEqual(list(r), ["fasterq_dump"])
        rec = r["fasterq_dump"]
        self.assertEqual((rec["cpu"], rec["memory"], rec["timeout"]), ("16", "32 GiB", "10h"))
        self.assertTrue(rec["instance"].startswith("omics.c.4xlarge"))

    def test_fastq_counts(self):
        # 版2（本番前の修正）：starsolo は 16 vCPU・64 GiB（omics.m.4xlarge）・12 時間（版1は 128 GiB。練習 B の最大 36.9 GiB）
        r = rows("fastq_counts")
        self.assertEqual(list(r), ["starsolo", "cell_filter"])
        rec = r["starsolo"]
        self.assertEqual((rec["cpu"], rec["memory"], rec["timeout"]), ("16", "64 GiB", "12h"))
        self.assertTrue(rec["instance"].startswith("omics.m.4xlarge"))
        # 版4（2026-11-24）：starsolo のメモリは workflow の入力 starsolo_memory（既定 64 GiB）で変えられる。
        # 小さいゲノム（WBPS19。GSE146736 の最大 23.6 GiB）では 32 GiB にし、16 vCPU で omics.c.4xlarge になる
        wdl = (REPO_ROOT / "workflows" / "fastq_counts" / "main.wdl").read_text(encoding="utf-8")
        block = re.search(r"workflow fastq_counts \{\s*input \{(.*?)\}", wdl, re.S).group(1)
        self.assertRegex(block, r'\n\s*String starsolo_memory = "64 GiB"\n')
        call = re.search(r"call starsolo \{\s*input:(.*?)\n  \}", wdl, re.S).group(1)
        self.assertRegex(call, r"\n\s*memory = starsolo_memory$")
        self.assertTrue(W.instance("16", "32 GiB").startswith("omics.c.4xlarge"))
        # 版4：cell_filter は 16 → 4 GiB（GSE146736 の最大 1.4 GiB。Run Analyzer の推奨）
        cf = r["cell_filter"]
        self.assertEqual((cf["cpu"], cf["memory"], cf["timeout"]), ("2", "4 GiB", "1h"))
        self.assertTrue(cf["instance"].startswith("omics.c.large"))

    def test_fastq_compare(self):
        # 版2（本番前の修正）：to_anndata は 2 vCPU・16 GiB（omics.r.large）・1 時間（版1は 4 vCPU・32 GiB。練習 B の最大 4.1 GiB）
        r = rows("fastq_compare")
        # 版5（2026-11-24）：to_anndata 16 → 8 GiB、qc 8 → 4 GiB（GSE146736 の最大 2.9 GiB・0.7 GiB。Run Analyzer の推奨は 4 GiB）
        rec = r["to_anndata"]
        self.assertEqual((rec["cpu"], rec["memory"], rec["timeout"]), ("2", "8 GiB", "1h"))
        self.assertTrue(rec["instance"].startswith("omics.m.large"))
        rec = r["qc"]
        self.assertEqual((rec["cpu"], rec["memory"], rec["timeout"]), ("2", "4 GiB", "30m"))
        self.assertTrue(rec["instance"].startswith("omics.c.large"))
        self.assertEqual(r["compare_published"]["memory"], "16 GiB")

    def test_seurat_labels(self):
        # 2026-11-21：extract_labels は 8 vCPU・64 GiB（omics.r.2xlarge）・2 時間（rds.gz 3.5 GiB。展開後は未確認）
        r = rows("seurat_labels")
        self.assertEqual(list(r), ["extract_labels"])
        rec = r["extract_labels"]
        self.assertEqual((rec["cpu"], rec["memory"], rec["timeout"]), ("8", "64 GiB", "2h"))
        self.assertTrue(rec["instance"].startswith("omics.r.2xlarge"))

    def test_fastq_annotated_input(self):
        # 2026-11-21：annotated_input は fastq_velocity_input の velocity_input と同じ 2 vCPU・16 GiB・30 分
        r = rows("fastq_annotated_input")
        self.assertEqual(list(r), ["annotated_input"])
        # 版2（2026-11-24）：16 → 8 GiB（GSE146736 の最大 0.9 GiB。Run Analyzer の推奨は 4 GiB）
        rec = r["annotated_input"]
        self.assertEqual((rec["cpu"], rec["memory"], rec["timeout"]), ("2", "8 GiB", "30m"))
        self.assertTrue(rec["instance"].startswith("omics.m.large"))

    def test_socket_path_model(self):
        # 見込みの作業ディレクトリは、版6の run で見たもの（run ID の7桁を 0 に置き換えた）より長い
        seen = "/mnt/workflow/0000000/call-run_one-0-GSE132188698e5af/call-velocity_dynamical/work"
        self.assertGreaterEqual(len(work_dir("run_one/velocity_dynamical")), len(seen))
        # 版5・6の形（作業ディレクトリの下の tmp）は上限を超える。既定の /tmp は超えない
        self.assertGreater(len(seen + "/tmp") + SOCKET_SUFFIX, SOCKET_MAX)
        self.assertGreater(socket_len("$PWD/tmp", "run_one/velocity_dynamical"), SOCKET_MAX)
        self.assertLessEqual(len("/tmp") + SOCKET_SUFFIX, SOCKET_MAX)
        self.assertEqual(tmpdirs('mkdir -p tmp\n    export TMPDIR="$PWD/tmp"\n'), ["$PWD/tmp"])
        self.assertEqual(tmpdirs("    # export TMPDIR=$PWD/tmp\n"), [])

    def test_tmpdir_socket_path(self):
        # TMPDIR を設定するタスクは、その下のソケットのパスが上限を超えない（設定しなければ /tmp で問題ない）
        cmds = task_commands()
        for name in ("velocity_batch", "velocyto_repro", "star_index", "sra_to_fastq", "fastq_counts", "fastq_compare",
                     "fastq_annotated_input", "seurat_labels"):
            for call, rec in rows(name).items():
                for t in tmpdirs(cmds[rec["task"]]):
                    with self.subTest(workflow=name, call=call, tmpdir=t):
                        self.assertLessEqual(socket_len(t, call), SOCKET_MAX)
        # velocity_batch のタスクは TMPDIR を設定しない（版4までと同じ。版7で戻した）
        for call, rec in rows("velocity_batch").items():
            self.assertEqual(tmpdirs(cmds[rec["task"]]), [], call)

    def test_instance(self):
        self.assertTrue(W.instance("1", "1 GiB").startswith("omics.c.large"))
        self.assertTrue(W.instance("8", "64 GiB").startswith("omics.r.2xlarge"))
        self.assertTrue(W.instance("2", "512 MiB").startswith("omics.c.large"))
        self.assertEqual(W.instance("200", "1 GiB"), "（該当なし）")


if __name__ == "__main__":
    unittest.main()
