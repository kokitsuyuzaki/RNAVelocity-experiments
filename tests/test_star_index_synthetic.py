"""star_index（workflows/star_index/main.wdl）のタスクのコマンドを、小さな合成ゲノムで fastq イメージの中で通すテスト。

- WDL の各タスクの command <<< >>> をそのまま取り出し、~{...} を値に置き換えて、fastq イメージの bash で実行する
  （コマンドを書き写さないので、WDL を直せばテストもそれを使う）。
- 合成データ：2 本の染色体（計 10 kb、乱数の種を固定）と、5 遺伝子の GTF（3 つが残す biotype、2 つが除く biotype）。
- 確かめること
  - filter_gtf：絞る前後の遺伝子数（5 → 3）と期待値との一致、除く biotype の行が残らないこと、コメント行が残ること。
    「絞らない」設定（filter_biotypes = false。版3）では、全ての行が残り、遺伝子数は exon の行の gene_id の種類の数（5）で照合されること
  - filter_gtf の 10x の GRCh38-2020-A と同じ絞り方（filter_method = "10x_2020"。版4）：GENCODE の形の合成 GTF（6 遺伝子）で、
    transcript の gene_type と transcript_type の両方が許可され、readthrough_transcript・PAR の印の無い transcript がある遺伝子だけが残り、
    その遺伝子の全ての行（許可されない transcript_type の transcript も）が残ること。gene_id・transcript_id・exon_id の版の番号が除かれること
  - genome_generate：STAR の genomeGenerate → tar まで通ること。tar に Genome・SA・SAindex・geneInfo.tab・Log.out が入ること。
    ログの写し（star_log）ができ、展開したインデックスが消えていること
  - genome_generate の後片付け：Log.out が無くても止まらず、警告だけ出すこと（STAR を偽物に差し替えて確かめる）
- Mac の上で動かす（Docker が要る。python3 の標準ライブラリだけ）。Docker が無い環境（scvelo イメージの中など）では飛ばす。
    python3 -I tests/test_star_index_synthetic.py -v
  イメージは config/containers.yaml の fastq（rnavelocity/fastq:<tag>。手元にビルドしたもの）。環境変数 FASTQ_IMAGE で変えられる。
"""

import gzip
import os
import random
import re
import shutil
import subprocess
import tarfile
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
WDL = REPO_ROOT / "workflows" / "star_index" / "main.wdl"


def fastq_image():
    if os.environ.get("FASTQ_IMAGE"):
        return os.environ["FASTQ_IMAGE"]
    text = (REPO_ROOT / "config" / "containers.yaml").read_text(encoding="utf-8")
    block = re.search(r"^  fastq:\n((?:    .*\n)+)", text, re.M).group(1)
    repo = re.search(r"repository:\s*(\S+)", block).group(1)
    tag = re.search(r"tag:\s*(\S+)", block).group(1)
    return f"{repo}:{tag}"


def task_command(task):
    """WDL のタスクの command <<< >>> の中身。"""
    text = WDL.read_text(encoding="utf-8")
    m = re.search(r"^task " + task + r" \{.*?command <<<\n(.*?)\n\s*>>>", text, re.S | re.M)
    if not m:
        raise AssertionError(f"{task} の command が見つかりません")
    return m.group(1)


def render(command, values):
    """~{sep(",", 名前)}、~{length(名前)}（配列の長さ）、~{if 名前 then "a" else "b"}（Boolean）、~{"文字列" + 名前}（名前が None なら空）と ~{名前} を
    値に置き換える。置き換え残しがあれば止める。"""
    def sep(m):
        return m.group(1).join(str(x) for x in values[m.group(2)])

    def boolean(m):
        v = values[m.group(1)]
        if not isinstance(v, bool):
            raise AssertionError(f"{m.group(1)} は Boolean にしてください: {v!r}")
        return m.group(2) if v else m.group(3)
    def concat(m):
        # WDL 1.1 の placeholder の中の「文字列 + 省略できる値」：値が無ければ（None）全体が空になる
        v = values[m.group(2)]
        return "" if v is None else m.group(1) + str(v)
    out = re.sub(r'~\{sep\("([^"]*)",\s*(\w+)\)\}', sep, command)
    out = re.sub(r'~\{length\((\w+)\)\}', lambda m: str(len(values[m.group(1)])), out)
    out = re.sub(r'~\{if\s+(\w+)\s+then\s+"([^"]*)"\s+else\s+"([^"]*)"\}', boolean, out)
    out = re.sub(r'~\{"([^"]*)"\s*\+\s*(\w+)\}', concat, out)
    out = re.sub(r"~\{(\w+)\}", lambda m: str(values[m.group(1)]), out)
    if "~{" in out:
        raise AssertionError(f"置き換えていない式があります: {out[out.index('~{'):][:40]}")
    return out


# 合成ゲノム（2 本、計 10 kb）と GTF。座標は 1 始まり
CHROMS = {"1": 6000, "2": 4000}
GENES = [
    # (gene_id, 名前, biotype, 染色体, 鎖, エキソン)
    ("GSYN0001", "Pc1", "protein_coding", "1", "+", [(1001, 1300), (2001, 2400)]),
    ("GSYN0002", "Linc1", "lincRNA", "1", "-", [(3001, 3500)]),
    ("GSYN0003", "As1", "antisense", "2", "+", [(501, 800), (1201, 1500)]),
    ("GSYN0004", "Mir1", "miRNA", "2", "+", [(2501, 2580)]),
    ("GSYN0005", "Ps1", "processed_pseudogene", "1", "+", [(4501, 4900)]),
]
KEEP = ["protein_coding", "lincRNA", "antisense"]


def write_inputs(d):
    rng = random.Random(20261118)
    with gzip.open(d / "genome.fa.gz", "wt") as f:
        for name, n in CHROMS.items():
            seq = "".join(rng.choice("ACGT") for _ in range(n))
            f.write(f">{name} dna:chromosome synthetic\n")
            for i in range(0, n, 60):
                f.write(seq[i:i + 60] + "\n")
    lines = ["#!genome-build SYN1", "#!genome-version SYN1"]
    for gid, gname, bt, chrom, strand, exons in GENES:
        start, end = exons[0][0], exons[-1][1]
        tid = gid.replace("G", "T", 1)
        ga = f'gene_id "{gid}"; gene_name "{gname}"; gene_source "synthetic"; gene_biotype "{bt}";'
        ta = ga + f' transcript_id "{tid}"; transcript_name "{gname}-201"; transcript_biotype "{bt}";'
        lines.append("\t".join([chrom, "synthetic", "gene", str(start), str(end), ".", strand, ".", ga]))
        lines.append("\t".join([chrom, "synthetic", "transcript", str(start), str(end), ".", strand, ".", ta]))
        for k, (s, e) in enumerate(exons, 1):
            lines.append("\t".join([chrom, "synthetic", "exon", str(s), str(e), ".", strand, ".",
                                    ta + f' exon_number "{k}";']))
    with gzip.open(d / "genes.gtf.gz", "wt") as f:
        f.write("\n".join(lines) + "\n")


# GENCODE の形の合成 GTF（版4の 10x_2020）。(gene_id, gene_type, [(transcript_id, transcript_type, tags)])
GENCODE_GENES = [
    ("ENSGSYN01.5", "protein_coding", [("ENSTSYN01.3", "protein_coding", [])]),                       # 残る
    ("ENSGSYN02.2", "protein_coding", [("ENSTSYN02.1", "retained_intron", []),                         # 残る（1つ許可）。
                                       ("ENSTSYN03.4", "protein_coding", ["basic"])]),                  #  retained_intron の行も残る
    ("ENSGSYN03.1", "lncRNA", [("ENSTSYN04.1", "lncRNA", ["readthrough_transcript"])]),                  # 除く（readthrough だけ）
    ("ENSGSYN04.1", "misc_RNA", [("ENSTSYN05.1", "misc_RNA", [])]),                                     # 除く（biotype）
    ("ENSGSYN05.7", "protein_coding", [("ENSTSYN06.2", "protein_coding", ["PAR"])]),                    # 除く（PAR だけ）
    ("ENSGSYN06.1", "TR_V_gene", [("ENSTSYN07.1", "TR_V_gene", [])]),                                   # 残る
]
BIOTYPES_2020A = ["protein_coding", "lncRNA", "IG_C_gene", "IG_D_gene", "IG_J_gene", "IG_LV_gene", "IG_V_gene",
                  "IG_V_pseudogene", "IG_J_pseudogene", "IG_C_pseudogene", "TR_C_gene", "TR_D_gene", "TR_J_gene",
                  "TR_V_gene", "TR_V_pseudogene", "TR_J_pseudogene"]


def write_gencode_gtf(path):
    lines = ["##description: synthetic GENCODE-like", "##provider: SYN"]
    pos = 100
    for gid, gt, txs in GENCODE_GENES:
        ga = f'gene_id "{gid}"; gene_type "{gt}"; gene_name "N{gid[7:9]}"; level 2;'
        lines.append("\t".join(["chr1", "SYN", "gene", str(pos), str(pos + 500), ".", "+", ".", ga]))
        for tid, tt, tags in txs:
            ta = (f'gene_id "{gid}"; transcript_id "{tid}"; gene_type "{gt}"; transcript_type "{tt}";'
                  + "".join(f' tag "{t}";' for t in tags))
            lines.append("\t".join(["chr1", "SYN", "transcript", str(pos), str(pos + 500), ".", "+", ".", ta]))
            eid = tid.replace("ENST", "ENSE", 1)
            lines.append("\t".join(["chr1", "SYN", "exon", str(pos), str(pos + 200), ".", "+", ".",
                                    ta + f' exon_number 1; exon_id "{eid}";']))
        pos += 1000
    with gzip.open(path, "wt") as f:
        f.write("\n".join(lines) + "\n")


def docker_bash(data_dir, workdir, script, extra_path=None):
    # イメージの入口（micromamba の _entrypoint.sh）が PATH の先頭に /opt/conda/bin を入れ直すので、
    # 差し替えるコマンドの場所は、スクリプトの中で PATH の先頭に足す
    if extra_path:
        script = f'export PATH="{extra_path}:$PATH"\n' + script
    cmd = ["docker", "run", "--rm", "--platform", "linux/amd64", "-v", f"{data_dir}:/data", "-w", workdir,
           fastq_image(), "bash", "-c", script]
    return subprocess.run(cmd, capture_output=True, text=True)


@unittest.skipUnless(shutil.which("docker"), "Docker が無い（Mac で実行する）")
class TestStarIndexSynthetic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        r = subprocess.run(["docker", "image", "inspect", fastq_image()], capture_output=True)
        if r.returncode != 0:
            raise unittest.SkipTest(f"{fastq_image()} が手元に無い（scripts/build_push.sh でビルドする）")
        cls.tmp = tempfile.TemporaryDirectory()
        cls.d = Path(cls.tmp.name)
        write_inputs(cls.d)
        # filter_gtf（WDL の既定の資源。値は合成データ用）
        (cls.d / "work_filter").mkdir()
        cls.filter = docker_bash(cls.d, "/data/work_filter", render(task_command("filter_gtf"), {
            "reference_id": "syn", "gtf_gz": "/data/genes.gtf.gz", "gene_biotypes": KEEP, "filter_biotypes": True,
            "expected_genes": 3, "filter_method": "gene_biotype",
        }))
        # filter_gtf の「絞らない」設定（版3。ヒト・マウス以外の GTF）。gene_biotypes は使わない
        (cls.d / "work_nofilter").mkdir()
        cls.nofilter = docker_bash(cls.d, "/data/work_nofilter", render(task_command("filter_gtf"), {
            "reference_id": "syn", "gtf_gz": "/data/genes.gtf.gz", "gene_biotypes": [], "filter_biotypes": False,
            "expected_genes": len(GENES), "filter_method": "gene_biotype",
        }))
        # filter_gtf の 10x の 2020-A と同じ絞り方（版4。GENCODE の形の GTF）
        write_gencode_gtf(cls.d / "gencode.gtf.gz")
        (cls.d / "work_10x").mkdir()
        cls.f10x = docker_bash(cls.d, "/data/work_10x", render(task_command("filter_gtf"), {
            "reference_id": "syn", "gtf_gz": "/data/gencode.gtf.gz", "gene_biotypes": BIOTYPES_2020A,
            "filter_biotypes": True, "expected_genes": 3, "filter_method": "10x_2020",
        }))
        # genome_generate（小さいゲノムなので --genomeSAindexNbases は min(14, log2(10000)/2 − 1) = 5）
        (cls.d / "work_genome").mkdir()
        cls.genome_values = {
            "reference_id": "syn", "genome_fasta_gz": "/data/genome.fa.gz",
            "filtered_gtf": "/data/work_filter/syn.filtered.gtf", "sjdb_overhang": 99,
            "genome_sa_index_nbases": 5, "cpu": 2, "memory": "16 GiB",
        }
        cls.genome = None
        if cls.filter.returncode == 0:
            cls.genome = docker_bash(cls.d, "/data/work_genome",
                                     render(task_command("genome_generate"), cls.genome_values))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_filter_gtf(self):
        self.assertEqual(self.filter.returncode, 0, self.filter.stderr[-2000:])
        summary = dict(line.split("\t", 1) for line in
                       (self.d / "work_filter" / "syn.filter_summary.tsv").read_text().splitlines()[1:])
        self.assertEqual(summary["n_genes_before"], "5")
        self.assertEqual(summary["n_genes_after"], "3")
        self.assertEqual(summary["matches_expected"], "yes")
        self.assertEqual(summary["gene_biotypes"], ",".join(KEEP))
        self.assertEqual((summary["filter_biotypes"], summary["genes_counted_by"]), ("yes", "gene_lines"))
        self.assertEqual((summary["n_gene_lines_after"], summary["n_exon_gene_ids_after"]), ("3", "3"))
        self.assertEqual(summary["before_biotype:miRNA"], "1")
        gtf = (self.d / "work_filter" / "syn.filtered.gtf").read_text()
        self.assertTrue(gtf.startswith("#!genome-build SYN1\n"))
        self.assertNotIn("miRNA", gtf)
        self.assertNotIn("processed_pseudogene", gtf)
        # gene 3 + transcript 3 + exon 5
        self.assertEqual(int(summary["n_lines_after"]), 11)

    def test_filter_gtf_10x_2020(self):
        self.assertEqual(self.f10x.returncode, 0, (self.f10x.stdout + self.f10x.stderr)[-2000:])
        w = self.d / "work_10x"
        summary = dict(line.split("\t", 1) for line in (w / "syn.filter_summary.tsv").read_text().splitlines()[1:])
        self.assertEqual((summary["filter_method"], summary["genes_counted_by"]), ("10x_2020", "gene_lines"))
        self.assertEqual((summary["n_genes_before"], summary["n_genes_after"], summary["matches_expected"]), ("6", "3", "yes"))
        self.assertEqual((summary["before_biotype:protein_coding"], summary["before_biotype:misc_RNA"]), ("3", "1"))
        gtf = (w / "syn.filtered.gtf").read_text()
        body = [x.split("\t") for x in gtf.splitlines() if not x.startswith("#")]
        self.assertTrue(gtf.startswith("##description"))
        gene_ids = sorted({re.search(r'gene_id "([^"]*)"', x[8]).group(1) for x in body})
        self.assertEqual(gene_ids, ["ENSGSYN01", "ENSGSYN02", "ENSGSYN06"])
        # 許可されない transcript_type（retained_intron）の transcript も、遺伝子が残れば残る（10x と同じ）
        self.assertIn('transcript_id "ENSTSYN02"', gtf)
        # 版の番号が除かれる（gene_id・transcript_id・exon_id）。他の属性・列は変わらない
        self.assertNotRegex(gtf, r'(gene|transcript|exon)_id "[^"]*\.\d+"')
        self.assertIn('exon_id "ENSESYN03"', gtf)
        self.assertTrue(all(len(x) == 9 for x in body))
        self.assertIn('tag "basic"', gtf)
        # gene 3 + transcript 4 + exon 4
        self.assertEqual(int(summary["n_lines_after"]), 11)
        # 知らない絞り方は止まる
        (self.d / "work_10x_bad").mkdir()
        r = docker_bash(self.d, "/data/work_10x_bad", render(task_command("filter_gtf"), {
            "reference_id": "syn", "gtf_gz": "/data/gencode.gtf.gz", "gene_biotypes": BIOTYPES_2020A,
            "filter_biotypes": True, "expected_genes": 3, "filter_method": "cellranger",
        }))
        self.assertNotEqual(r.returncode, 0)

    def test_filter_gtf_no_filter(self):
        self.assertEqual(self.nofilter.returncode, 0, self.nofilter.stderr[-2000:])
        w = self.d / "work_nofilter"
        summary = dict(line.split("\t", 1) for line in (w / "syn.filter_summary.tsv").read_text().splitlines()[1:])
        self.assertEqual((summary["filter_biotypes"], summary["gene_biotypes"], summary["genes_counted_by"]),
                         ("no", "none", "exon_gene_ids"))
        self.assertEqual((summary["n_genes_before"], summary["n_genes_after"]), ("5", "5"))
        self.assertEqual(summary["matches_expected"], "yes")
        # 絞らないので、元の GTF と同じ中身（コメント行も含む）
        with gzip.open(self.d / "genes.gtf.gz", "rt") as f:
            self.assertEqual((w / "syn.filtered.gtf").read_text(), f.read())
        # 期待値と違っても止めない（記録だけ）
        (self.d / "work_nofilter_ne").mkdir()
        r = docker_bash(self.d, "/data/work_nofilter_ne", render(task_command("filter_gtf"), {
            "reference_id": "syn", "gtf_gz": "/data/genes.gtf.gz", "gene_biotypes": [], "filter_biotypes": False,
            "expected_genes": 4, "filter_method": "gene_biotype",
        }))
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        self.assertIn("matches_expected\tno", (self.d / "work_nofilter_ne" / "syn.filter_summary.tsv").read_text())

    def test_genome_generate(self):
        self.assertIsNotNone(self.genome, "filter_gtf が失敗したので実行していません")
        self.assertEqual(self.genome.returncode, 0, (self.genome.stdout + self.genome.stderr)[-3000:])
        self.assertNotIn("警告", self.genome.stderr)
        w = self.d / "work_genome"
        with tarfile.open(w / "syn.star_index.tar") as t:
            names = {Path(n).name for n in t.getnames()}
            gene_info = t.extractfile("./geneInfo.tab").read().decode().splitlines()
        for n in ("Genome", "SA", "SAindex", "chrNameLength.txt", "sjdbList.out.tab", "geneInfo.tab",
                  "exonGeTrInfo.tab", "genomeParameters.txt", "Log.out"):
            self.assertIn(n, names)
        self.assertEqual(gene_info[0], "3")
        self.assertEqual(sorted(x.split("\t")[0] for x in gene_info[1:]), ["GSYN0001", "GSYN0002", "GSYN0003"])
        log = (w / "syn.star_index.Log.out").read_text()
        self.assertIn("--sjdbOverhang 99", log)
        self.assertIn("--genomeSAindexNbases 5", log)
        # 展開したインデックス・展開した FASTA は残さない（出力は tar とログの写しだけ）
        self.assertFalse((w / "star_index").exists())
        self.assertFalse((w / "genome.fa").exists())

    def test_genome_generate_without_log(self):
        # STAR を偽物（インデックスのファイルだけ作り、Log.out を作らない）に差し替え、後片付けで止まらないことを確かめる
        w = self.d / "work_nolog"
        fake = self.d / "fakebin"
        w.mkdir()
        fake.mkdir()
        (fake / "STAR").write_text(
            "#!/bin/bash\n"
            '[ "${1:-}" = "--version" ] && { echo fake; exit 0; }\n'
            'while [ $# -gt 0 ]; do [ "$1" = "--genomeDir" ] && dir="$2"; shift; done\n'
            'echo index > "$dir/Genome"\n')
        (fake / "STAR").chmod(0o755)
        r = docker_bash(self.d, "/data/work_nolog", render(task_command("genome_generate"), self.genome_values),
                        extra_path="/data/fakebin")
        self.assertEqual(r.returncode, 0, (r.stdout + r.stderr)[-2000:])
        self.assertIn("警告: STAR の Log.out が見つかりません", r.stderr)
        self.assertTrue((w / "syn.star_index.tar").exists())
        self.assertFalse((w / "syn.star_index.Log.out").exists())


if __name__ == "__main__":
    unittest.main()
