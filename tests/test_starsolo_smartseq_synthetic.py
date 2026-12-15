"""STARsolo の SmartSeq モード（--soloType SmartSeq）で、Velocyto の行列（spliced・unspliced・ambiguous）が出るかを、
小さな合成データで fastq イメージの中で確かめるテスト（本番 GSE98664〔RamDA-seq〕の準備）。

- 合成データ（乱数の種を固定）
  - ゲノム・GTF・インデックス：tests/test_fastq_counts_synthetic.py と同じもの（2 本の染色体、遺伝子 3 つ。star_index の
    filter_gtf・genome_generate のコマンドで作る）。
  - リード：細胞ごとの FASTQ（片側 76 bp、UMI・バーコード無し。RamDA-seq の形）。鎖の区別の無いライブラリ（Nextera XT）なので、
    半分のリードは遺伝子と逆向きにする。細胞 6 個。1 遺伝子あたり、エキソンをまたぐリード・エキソンの中のリード・イントロンにかかるリードを数本ずつ。
    細胞ごとに、エキソンをまたぐリードのうち数本を、まったく同じ配列の写し（PCR の重複の形）にする。
  - 細胞の一覧は STAR の --readFilesManifest（1 行 1 細胞：read1 のパス、read2 は「-」、細胞名）で渡す。
- 確かめること
  - SmartSeq モード（--soloType SmartSeq、--readFilesManifest）に --soloFeatures Velocyto を付けると、STAR 2.7.11b は
    「--soloFeatures Velocyto is presently not compatible with --soloType SmartSeq」で止まること（2026-11-29 に確認。
    STAR の版を上げて使えるようになったら、このテストが失敗するので気づける）
  - SmartSeq モードの Gene・GeneFull：細胞（barcodes.tsv）が manifest の細胞名と一致し、--soloUMIdedup NoDedup（リードをすべて数える）で
    Gene がエキソンの中のリード ＋ エキソンをまたぐリードと一致すること（鎖の区別無し〔--soloStrand Unstranded〕で、逆向きのリードも数えること）。
    --soloUMIdedup Exact（UMI が無いときは、リードの始まりと終わりが同じものを1つにまとめる）で、写しの分以上 Gene が減ること
  - 代わりの案（仮のバーコード）：細胞ごとに 16 塩基の仮のバーコード、リードごとに違う 12 塩基の仮の UMI を R1 として作り、
    10x と同じ CB_UMI_Simple（--soloUMIdedup Exact。UMI がすべて違うので、リードをすべて数える）で数えると、
    Velocyto の spliced・unspliced・ambiguous が出て、spliced がエキソンをまたぐリード（写しを含む）以上、unspliced がイントロンにかかるリードと
    一致すること。Gene が SmartSeq モードの NoDedup と一致すること
- 実行の条件：HealthOmics の run に合わせて、ネットワークを切る（--network none）。
- Mac の上で動かす（Docker が要る。python3 の標準ライブラリだけ）。Docker が無い環境では飛ばす。
    python3 -I tests/test_starsolo_smartseq_synthetic.py -v
  イメージは config/containers.yaml の fastq（環境変数 FASTQ_IMAGE で変えられる）。
"""

import gzip
import importlib.util
import random
import shutil
import subprocess
import tempfile
import unittest
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent

# ゲノム・GTF・インデックスの作り方は fastq_counts のテストのものを使う
_spec = importlib.util.spec_from_file_location("fc_test", REPO_ROOT / "tests" / "test_fastq_counts_synthetic.py")
_fc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_fc)
_star = _fc._star

READ_LEN = 76
MIN_OVERHANG = 25
N_CELLS = 6
N_DUP = 3                  # 細胞ごとに、写し（同じ配列）を作るエキソンをまたぐリードの数
CELL_NAMES = [f"RamDA_SYN_{t:02d}h_A{i:02d}" for t, i in ((0, 1), (0, 2), (12, 1), (24, 1), (48, 1), (72, 1))]


def read_genome(path):
    seqs, name = {}, None
    with gzip.open(path, "rt") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif line:
                seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def make_read(rng, pre, iv, kind):
    """遺伝子の向きのリードを1本作る（_fc.make_reads と同じ考え方で、長さを READ_LEN にしたもの）。"""
    if kind == "junction":
        k = rng.randrange(len(iv) - 1)
        left = rng.randint(MIN_OVERHANG, READ_LEN - MIN_OVERHANG)
        return pre[iv[k][1] - left:iv[k][1]] + pre[iv[k + 1][0]:iv[k + 1][0] + READ_LEN - left]
    if kind == "exon":
        s, e = iv[rng.randrange(len(iv))]
        p = rng.randint(s, e - READ_LEN)
        return pre[p:p + READ_LEN]
    k = rng.randrange(len(iv) - 1)
    i0, i1 = iv[k][1], iv[k + 1][0]
    if rng.random() < 0.5:
        p = rng.randint(i0, i1 - READ_LEN)
    else:
        p = i0 - rng.randint(MIN_OVERHANG, READ_LEN - MIN_OVERHANG)
    return pre[p:p + READ_LEN]


def write_cells(d):
    """細胞ごとの FASTQ と manifest を書き、期待値（(細胞, 遺伝子, 種類) ごとのリードの数、写しの数）を返す。"""
    rng = random.Random(20261129)
    genome = read_genome(d / "genome.fa.gz")
    models = {g[0]: _fc.gene_model(genome, g[2], g[3], g[4]) for g in _fc.GENES}
    expect, dups = Counter(), Counter()
    manifest = []
    for cell in CELL_NAMES:
        reads = []
        for gid in models:
            for kind, n in (("junction", rng.randint(4, 8)), ("exon", rng.randint(2, 4)), ("intron", rng.randint(3, 6))):
                for _ in range(n):
                    reads.append((make_read(rng, *models[gid], kind), (cell, gid, kind)))
                    expect[(cell, gid, kind)] += 1
        for seq, key in [r for r in reads if r[1][2] == "junction"][:N_DUP]:
            reads.append((seq, key))
            expect[key] += 1
            dups[(key[0], key[1])] += 1
        rng.shuffle(reads)
        path = d / f"{cell}.fastq.gz"
        with gzip.open(path, "wt") as f:
            for i, (seq, _) in enumerate(reads, 1):
                # 鎖の区別の無いライブラリ：半分は遺伝子と逆向き（写しは元のリードと同じ向きにするため、配列ごとに向きを決める）
                if random.Random(seq).random() < 0.5:
                    seq = _fc.revcomp(seq)
                f.write(f"@{cell}.{i} {i}/1\n{seq}\n+\n{'E' * len(seq)}\n")
        manifest.append(f"/data/{path.name}\t-\t{cell}")
    (d / "manifest.tsv").write_text("\n".join(manifest) + "\n")
    return expect, dups


def build_index(d):
    """fastq_counts のテストと同じ合成のゲノム・GTF を書き、star_index のコマンドでインデックスを作る。"""
    _fc.write_inputs(d)   # ゲノム・GTF のほかに 10x の形のリードも書くが、ここでは使わない
    (d / "work_filter").mkdir()
    (d / "work_index").mkdir()
    for task, wd, values in (
        ("filter_gtf", "work_filter", {"reference_id": "syn", "gtf_gz": "/data/genes.gtf.gz",
                                       "gene_biotypes": ["protein_coding"], "filter_biotypes": True, "filter_method": "gene_biotype",
                                       "expected_genes": len(_fc.GENES)}),
        ("genome_generate", "work_index", {"reference_id": "syn", "genome_fasta_gz": "/data/genome.fa.gz",
                                           "filtered_gtf": "/data/work_filter/syn.filtered.gtf",
                                           "sjdb_overhang": 150, "genome_sa_index_nbases": 6,
                                           "cpu": 2, "memory": "16 GiB"}),
    ):
        r = _fc.docker_bash(d, f"/data/{wd}", _star.render(_star.task_command(task), values))
        if r.returncode != 0:
            raise AssertionError(f"合成のインデックスを作れません（{task}）: " + (r.stdout + r.stderr)[-2000:])
    (d / "star_index").mkdir()
    r = _fc.docker_bash(d, "/data", "tar -xf /data/work_index/syn.star_index.tar -C /data/star_index")
    if r.returncode != 0:
        raise AssertionError(r.stdout + r.stderr)


def run_smartseq(d, out, dedup, features="Gene GeneFull"):
    script = f"""set -euo pipefail
mkdir -p /data/{out}
STAR --runThreadN 2 --genomeDir /data/star_index \\
  --readFilesManifest /data/manifest.tsv --readFilesCommand zcat \\
  --soloType SmartSeq --soloUMIdedup {dedup} --soloStrand Unstranded \\
  --soloFeatures {features} --soloCellFilter None \\
  --outSAMtype None --outFileNamePrefix /data/{out}/
"""
    return _fc.docker_bash(d, "/data", script)


def pseudo_barcode(i, length=16):
    """i 番目の細胞の仮のバーコード（4 進数で書いた番号。どの2つも少なくとも1塩基違う）。"""
    out = []
    for _ in range(length):
        out.append("ACGT"[i % 4])
        i //= 4
    return "".join(reversed(out))


def write_pseudo_10x(d):
    """細胞ごとの FASTQ を1 対の R1（仮のバーコード 16 ＋ 仮の UMI 12）・R2（cDNA）にまとめ、ホワイトリストを書く。"""
    wl = []
    with gzip.open(d / "pseudo_r1.fastq.gz", "wt") as f1, gzip.open(d / "pseudo_r2.fastq.gz", "wt") as f2:
        k = 0
        for i, cell in enumerate(CELL_NAMES):
            bc = pseudo_barcode(i + 1)   # 0（すべて A）は使わない
            wl.append(bc)
            lines = gzip.open(d / f"{cell}.fastq.gz", "rt").read().splitlines()
            for j in range(0, len(lines), 4):
                # STARsolo は同じ塩基だけの UMI（AAAAAAAAAAAA など）を数えないので、0 から始めない（本番では C・G・T だけのものも飛ばす）
                umi = pseudo_barcode(k + 1, 12)
                k += 1
                f1.write(f"@{cell}.{j // 4 + 1}\n{bc}{umi}\n+\n{'E' * 28}\n")
                f2.write(f"@{cell}.{j // 4 + 1}\n{lines[j + 1]}\n+\n{lines[j + 3]}\n")
    (d / "pseudo_whitelist.txt").write_text("\n".join(wl) + "\n")
    return dict(zip(wl, CELL_NAMES))


def run_pseudo_10x(d, out):
    script = f"""set -euo pipefail
mkdir -p /data/{out}
STAR --runThreadN 2 --genomeDir /data/star_index \\
  --readFilesIn /data/pseudo_r2.fastq.gz /data/pseudo_r1.fastq.gz --readFilesCommand zcat \\
  --soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 12 \\
  --soloCBwhitelist /data/pseudo_whitelist.txt --soloCBmatchWLtype Exact --soloUMIdedup Exact --soloStrand Unstranded \\
  --soloFeatures Gene GeneFull Velocyto --soloCellFilter None \\
  --outSAMtype None --outFileNamePrefix /data/{out}/
"""
    return _fc.docker_bash(d, "/data", script)


def read_matrix(dirpath, name):
    (n_rows, n_cols), m = _fc.read_mtx((dirpath / name).read_bytes())
    genes = _fc.read_tsv_col((dirpath / "features.tsv").read_bytes())
    cells = _fc.read_tsv_col((dirpath / "barcodes.tsv").read_bytes())
    return {(cells[c - 1], genes[r - 1]): v for (r, c), v in m.items()}, cells


@unittest.skipUnless(shutil.which("docker"), "Docker が無い（Mac で実行する）")
class TestStarsoloSmartSeqSynthetic(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        r = subprocess.run(["docker", "image", "inspect", _star.fastq_image()], capture_output=True)
        if r.returncode != 0:
            raise unittest.SkipTest(f"{_star.fastq_image()} が手元に無い（scripts/build_push.sh でビルドする）")
        cls.tmp = tempfile.TemporaryDirectory()
        cls.d = Path(cls.tmp.name)
        build_index(cls.d)
        cls.expect, cls.dups = write_cells(cls.d)
        cls.velocyto_try = run_smartseq(cls.d, "out_velocyto", "NoDedup", "Gene GeneFull Velocyto")
        cls.runs = {dedup: run_smartseq(cls.d, f"out_{dedup}", dedup) for dedup in ("NoDedup", "Exact")}
        cls.bc2cell = write_pseudo_10x(cls.d)
        cls.pseudo = run_pseudo_10x(cls.d, "out_pseudo")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def solo(self, dedup):
        r = self.runs[dedup]
        self.assertEqual(r.returncode, 0, (r.stdout + r.stderr)[-3000:])
        return self.d / f"out_{dedup}" / "Solo.out"

    def n(self, cell, gid, kinds):
        return sum(self.expect[(cell, gid, k)] for k in kinds)

    def test_smartseq_velocyto_not_supported(self):
        r = self.velocyto_try
        self.assertNotEqual(r.returncode, 0, "STAR が SmartSeq モードで Velocyto を受け付けた（版が変わった？ 案を見直す）")
        self.assertIn("--soloFeatures Velocyto is presently not compatible with --soloType SmartSeq", r.stdout + r.stderr)

    def test_cells_match_manifest(self):
        for dedup in self.runs:
            for feat in ("Gene", "GeneFull"):
                cells = _fc.read_tsv_col((self.solo(dedup) / feat / "raw" / "barcodes.tsv").read_bytes())
                self.assertEqual(sorted(cells), sorted(CELL_NAMES), (dedup, feat))

    def test_smartseq_gene_nodedup(self):
        gene, _ = read_matrix(self.solo("NoDedup") / "Gene" / "raw", "matrix.mtx")
        for cell in CELL_NAMES:
            for gid, *_ in _fc.GENES:
                with self.subTest(cell=cell, gene=gid):
                    self.assertEqual(gene.get((cell, gid), 0), self.n(cell, gid, ["junction", "exon"]))

    def test_smartseq_exact_removes_duplicates(self):
        no, _ = read_matrix(self.solo("NoDedup") / "Gene" / "raw", "matrix.mtx")
        ex, _ = read_matrix(self.solo("Exact") / "Gene" / "raw", "matrix.mtx")
        for cell in CELL_NAMES:
            for gid, *_ in _fc.GENES:
                with self.subTest(cell=cell, gene=gid):
                    # 写しのほかに、偶然に始まりと終わりが同じになったリードもまとめられるので、写しの数以上
                    self.assertGreaterEqual(no.get((cell, gid), 0) - ex.get((cell, gid), 0), self.dups[(cell, gid)])

    def pseudo_matrix(self, feat, name):
        r = self.pseudo
        self.assertEqual(r.returncode, 0, (r.stdout + r.stderr)[-3000:])
        m, cells = read_matrix(self.d / "out_pseudo" / "Solo.out" / feat / "raw", name)
        return {(self.bc2cell[c], g): v for (c, g), v in m.items()}

    def test_pseudo_velocyto_counts(self):
        raw = self.d / "out_pseudo" / "Solo.out" / "Velocyto" / "raw"
        sp = self.pseudo_matrix("Velocyto", "spliced.mtx")
        un = self.pseudo_matrix("Velocyto", "unspliced.mtx")
        self.assertTrue((raw / "ambiguous.mtx").exists())
        for cell in CELL_NAMES:
            for gid, *_ in _fc.GENES:
                with self.subTest(cell=cell, gene=gid):
                    self.assertGreaterEqual(sp.get((cell, gid), 0), self.n(cell, gid, ["junction"]))
                    self.assertLessEqual(sp.get((cell, gid), 0), self.n(cell, gid, ["junction", "exon"]))
                    self.assertEqual(un.get((cell, gid), 0), self.n(cell, gid, ["intron"]))

    def test_pseudo_gene_equals_smartseq_nodedup(self):
        ps = self.pseudo_matrix("Gene", "matrix.mtx")
        no, _ = read_matrix(self.solo("NoDedup") / "Gene" / "raw", "matrix.mtx")
        self.assertEqual({k: v for k, v in ps.items() if v}, {k: v for k, v in no.items() if v})


if __name__ == "__main__":
    unittest.main()
