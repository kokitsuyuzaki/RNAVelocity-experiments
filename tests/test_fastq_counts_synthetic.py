"""fastq_counts（workflows/fastq_counts/main.wdl）のタスクのコマンドを、小さな合成データで fastq イメージの中で通すテスト。

- WDL の各タスクの command <<< >>> をそのまま取り出し、~{...} を値に置き換えて、fastq イメージの bash で実行する
  （tests/test_star_index_synthetic.py と同じやり方。WDL を直せばテストもそれを使う）。
- 合成データ（乱数の種を固定）
  - ゲノム：2 本の染色体（計 28 kb）。遺伝子 3 つ（+ 鎖 2、− 鎖 1。それぞれエキソン 2〜3、イントロンあり）。
    インデックスは star_index の filter_gtf・genome_generate のコマンドで作る（tests/test_star_index_synthetic.py と同じ）。
  - ホワイトリスト：16 塩基のバーコード 500 個（本物の 10x のホワイトリストは再配布できないので、合成したものを使う）。
  - リード：10x v2 の形（R1 26 bp = バーコード 16 ＋ UMI 10、R2 98 bp = cDNA、遺伝子と同じ向き）。
    リードは2つのレーン（L1・L2）のファイルに交互に分ける（1試料が複数の run に分かれている形。版3）。
    ホワイトリストの一部のバーコードだけを使う：細胞 40 個（1 遺伝子あたり、エキソンをまたぐリード・エキソンの中のリード・
    イントロンにかかるリードを数本ずつ）、空の液滴 40 個（リード 1 本）、ホワイトリストに無いバーコード 5 個。
    UMI はすべてのリードで違うものにする（UMI の重複除去で数が変わらないように）。
- 確かめること
  - starsolo：STAR → Solo.out の tar.gz まで通ること。Gene・GeneFull・Velocyto の raw と filtered、Velocyto の
    spliced・unspliced・ambiguous の行列が入ること。数：Gene は「エキソンのリード」、Velocyto の spliced はエキソンをまたぐリード以上、
    unspliced はイントロンにかかるリードと一致すること。filtered の細胞は合成した細胞 40 個と一致すること。
    Log.final.out・Summary.csv・集計（starsolo_stats.tsv）ができ、展開したインデックスと Solo.out が残らないこと
  - cell_filter：tar.gz の raw の行列から soloCellFiltering で判定をやり直し、細胞の数とバーコードが出ること。
    STAR 2.7.11b の soloCellFiltering は raw の最後の列のバーコードを判定から落とす（2026-11-20 に確認）。
    合成データではホワイトリストの最後のバーコードを細胞にしておき、落ちることと、それが集計（last_raw_barcode_*）に出ることを確かめる
    （STAR の版を上げて直ったら、このテストが失敗するので気づける）
- BAM の入力（版8。TestFastqCountsBam）：同じリードを Cell Ranger の BAM の形（CR・CY・UR・UY のタグ）にして2つの BAM に分け、
  BAM から数えた行列が FASTQ と同じ期待値になることを確かめる。Cell Ranger の BAM に合わせて、リードの一部を
  位置の合わないリード（flag 4）、逆鎖に位置合わせされたリード（flag 16。配列は逆相補、品質は逆順で入っている）、重複の印の付いたリード（flag 1024）にし、
  二次の位置合わせ（flag 256・272。同じ名前の写し）を足す（-F 0x900 で除かれ、STAR のリードの数が写しを除いた数になることを確かめる）。
- 実行の条件：HealthOmics の run に合わせて、ネットワークを切る（--network none）。作業ディレクトリは 200 文字を超える深さにする。
- Mac の上で動かす（Docker が要る。python3 の標準ライブラリだけ）。Docker が無い環境では飛ばす。
    python3 -I tests/test_fastq_counts_synthetic.py -v
  イメージは config/containers.yaml の fastq（環境変数 FASTQ_IMAGE で変えられる）。
"""

import gzip
import importlib.util
import io
import random
import re
import shutil
import subprocess
import tarfile
import tempfile
import unittest
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
WDL = REPO_ROOT / "workflows" / "fastq_counts" / "main.wdl"

# fastq イメージの名前、~{...} の置き換え、star_index のコマンドは star_index のテストのものを使う
_spec = importlib.util.spec_from_file_location("star_test", REPO_ROOT / "tests" / "test_star_index_synthetic.py")
_star = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_star)
fastq_image = _star.fastq_image
render = _star.render

SAMPLE = "SYN0000001"
R2_LEN = 98
MIN_OVERHANG = 25          # エキソンをまたぐリード・イントロンにかかるリードの、両側の最短の長さ
N_WHITELIST = 500
N_CELLS = 40
N_EMPTY = 40
N_OFFLIST = 5
LANES = ("L1", "L2")       # リードを分けるレーン（1試料の複数の run）
LONG_WORK = "/data/" + "/".join(["call-fastq_counts-" + "x" * 50] * 3) + "/work"

CHROMS = {"1": 20000, "2": 8000}
# (gene_id, 名前, 染色体, 鎖, エキソン〔1 始まり、両端を含む〕)
GENES = [
    ("GSYN0001", "Ga", "1", "+", [(2001, 2400), (4001, 4400), (6001, 6500)]),
    ("GSYN0002", "Gb", "1", "-", [(10001, 10500), (12001, 12400)]),
    ("GSYN0003", "Gc", "2", "+", [(1001, 1400), (3001, 3500)]),
]
COMP = str.maketrans("ACGT", "TGCA")
# ケミストリ（fastq_counts の入力のうち、バーコードと UMI に関わるもの）。10x v2 の形と、MARS-seq の形（GSE288441：CB 11 ＝ ライブラリ 4 ＋ ウェル 7、
# UMI 8。著者の STARsolo の設定 --soloCBmatchWLtype 1MM --soloUMIdedup Exact）。MARS-seq では、同じ細胞・遺伝子で UMI が1塩基だけ違うリードを足し、
# Exact では別の分子として数える（1MM_All なら1つにまとまる）ことを確かめる
CHEM_10X = {"cb_start": 1, "cb_len": 16, "umi_start": 17, "umi_len": 10}
CHEM_MARS = {"cb_start": 1, "cb_len": 11, "umi_start": 12, "umi_len": 8,
             "cb_match_wl_type": "1MM", "umi_dedup": "Exact"}
N_UMI_1MM = 30             # MARS-seq の形で足す、UMI が1塩基違いのリードの数


def revcomp(s):
    return s.translate(COMP)[::-1]


def task_command(task):
    text = WDL.read_text(encoding="utf-8")
    m = re.search(r"^task " + task + r" \{.*?command <<<\n(.*?)\n\s*>>>", text, re.S | re.M)
    if not m:
        raise AssertionError(f"{task} の command が見つかりません")
    return m.group(1)


def gene_model(genome, chrom, strand, exons):
    """遺伝子の向きの pre-mRNA と、その中のエキソンの区間（0 始まり、右端を含まない）。"""
    start, end = exons[0][0], exons[-1][1]
    pre = genome[chrom][start - 1:end]
    if strand == "+":
        iv = [(s - start, e - start + 1) for s, e in exons]
    else:
        pre = revcomp(pre)
        iv = sorted((end - e, end - s + 1) for s, e in exons)
    return pre, iv


def make_reads(rng, pre, iv, kind):
    """遺伝子の向きの R2 を1本作る。kind：junction（エキソンをまたぐ）、exon（エキソンの中）、intron（イントロンにかかる）。"""
    if kind == "junction":
        k = rng.randrange(len(iv) - 1)
        left = rng.randint(MIN_OVERHANG, R2_LEN - MIN_OVERHANG)
        a = pre[iv[k][1] - left:iv[k][1]]
        b = pre[iv[k + 1][0]:iv[k + 1][0] + R2_LEN - left]
        return a + b
    if kind == "exon":
        s, e = iv[rng.randrange(len(iv))]
        p = rng.randint(s, e - R2_LEN)
        return pre[p:p + R2_LEN]
    # intron：半分はイントロンの中だけ、半分はエキソンとイントロンの境界にかかる
    k = rng.randrange(len(iv) - 1)
    i0, i1 = iv[k][1], iv[k + 1][0]
    if rng.random() < 0.5:
        p = rng.randint(i0, i1 - R2_LEN)
    else:
        p = i0 - rng.randint(MIN_OVERHANG, R2_LEN - MIN_OVERHANG)
    return pre[p:p + R2_LEN]


def write_bam_sam(d, reads):
    """リード（バーコード, cDNA, _, UMI）を Cell Ranger の BAM の形の SAM（レーンごと）に書く。BAM にするのは fastq イメージの samtools。

    i % 5 で flag を変える：0 は位置の合わないリード（4）、1・2 は順鎖（0）、3 は逆鎖（16）、4 は逆鎖で重複の印（1040）。
    i % 3 == 0 の読みには、二次の位置合わせ（256 か 272）の写しを足す。品質はわざと左右非対称にする（逆鎖では逆順で入れる）。
    """
    head = "@HD\tVN:1.4\tSO:unsorted\n" + "".join(f"@SQ\tSN:{c}\tLN:{n}\n" for c, n in CHROMS.items())
    lanes = {ln: [head] for ln in LANES}
    n_secondary = 0
    for i, (bc, seq, _, umi) in enumerate(reads, 1):
        ln = LANES[i % len(LANES)]
        qual = "A" + "F" * (len(seq) - 2) + "J"
        tags = f"CR:Z:{bc}\tCY:Z:{'F' * len(bc)}\tUR:Z:{umi}\tUY:Z:{'F' * len(umi)}\tUB:Z:{umi}"
        mode = i % 5
        flag = {0: 4, 1: 0, 2: 0, 3: 16, 4: 1040}[mode]
        if flag & 16:
            s_, q_ = revcomp(seq), qual[::-1]
        else:
            s_, q_ = seq, qual
        if flag & 4:
            pos = "*\t0\t0\t*"
        else:
            pos = f"1\t{100 + i % 1000}\t255\t{len(seq)}M"
        lanes[ln].append(f"{SAMPLE}.{i}\t{flag}\t{pos}\t*\t0\t0\t{s_}\t{q_}\t{tags}\n")
        if i % 3 == 0:
            sflag = 272 if i % 2 else 256
            ss, sq = (revcomp(seq), qual[::-1]) if sflag & 16 else (seq, qual)
            lanes[ln].append(f"{SAMPLE}.{i}\t{sflag}\t2\t{500 + i % 1000}\t0\t{len(seq)}M\t*\t0\t0\t{ss}\t{sq}\t{tags}\n")
            n_secondary += 1
    for ln, lines in lanes.items():
        (d / f"reads_{ln}.sam").write_text("".join(lines))
    return n_secondary


def write_inputs(d, chem=CHEM_10X):
    """合成のゲノム・GTF・ホワイトリスト・R1・R2 を書き、期待値を返す。chem はバーコード・UMI の長さ（CHEM_10X か CHEM_MARS）。"""
    rng = random.Random(20261120)
    cb_len, umi_len = chem["cb_len"], chem["umi_len"]
    exact = chem.get("umi_dedup") == "Exact"
    genome = {c: "".join(rng.choice("ACGT") for _ in range(n)) for c, n in CHROMS.items()}
    with gzip.open(d / "genome.fa.gz", "wt") as f:
        for c, seq in genome.items():
            f.write(f">{c} dna:chromosome synthetic\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i:i + 60] + "\n")
    lines = ["#!genome-build SYN1"]
    for gid, gname, chrom, strand, exons in GENES:
        tid = gid.replace("G", "T", 1)
        ga = f'gene_id "{gid}"; gene_name "{gname}"; gene_source "synthetic"; gene_biotype "protein_coding";'
        ta = ga + f' transcript_id "{tid}"; transcript_name "{gname}-201"; transcript_biotype "protein_coding";'
        s, e = str(exons[0][0]), str(exons[-1][1])
        lines.append("\t".join([chrom, "synthetic", "gene", s, e, ".", strand, ".", ga]))
        lines.append("\t".join([chrom, "synthetic", "transcript", s, e, ".", strand, ".", ta]))
        for k, (a, b) in enumerate(exons, 1):
            lines.append("\t".join([chrom, "synthetic", "exon", str(a), str(b), ".", strand, ".",
                                    ta + f' exon_number "{k}";']))
    with gzip.open(d / "genes.gtf.gz", "wt") as f:
        f.write("\n".join(lines) + "\n")

    whitelist = set()
    while len(whitelist) < N_WHITELIST:
        whitelist.add("".join(rng.choice("ACGT") for _ in range(cb_len)))
    whitelist = sorted(whitelist)
    (d / "whitelist.txt").write_text("\n".join(whitelist) + "\n")
    # ホワイトリストの最後のバーコード（raw の行列の最後の列）は必ず細胞にする（soloCellFiltering が最後の列を落とすことを確かめるため）
    used = [whitelist[-1]] + rng.sample(whitelist[:-1], N_CELLS + N_EMPTY - 1)
    cells, empties = sorted(used[:N_CELLS]), used[N_CELLS:]
    offlist = []
    while len(offlist) < N_OFFLIST:
        bc = "".join(rng.choice("ACGT") for _ in range(cb_len))
        # ホワイトリストのどれとも 2 塩基以上違うもの（1 塩基違いは STAR が直すので使わない）
        if all(sum(a != b for a, b in zip(bc, w)) >= 2 for w in whitelist):
            offlist.append(bc)

    models = {g[0]: gene_model(genome, g[2], g[3], g[4]) for g in GENES}
    umis = set()

    def new_umi():
        while True:
            u = "".join(rng.choice("ACGT") for _ in range(umi_len))
            # 1塩基違いの UMI を足すときに、偶然の衝突が起きないよう、既にある UMI と2塩基以上違うものだけ使う（MARS-seq の形）
            if u not in umis and not (exact and any(sum(a != b for a, b in zip(u, w)) < 2 for w in umis)):
                umis.add(u)
                return u

    # 期待値：(バーコード, 遺伝子, 種類) ごとのリードの数
    expect = Counter()
    reads = []
    for bc in cells:
        for gid in models:
            for kind, n in (("junction", rng.randint(4, 8)), ("exon", rng.randint(2, 4)), ("intron", rng.randint(3, 6))):
                for _ in range(n):
                    reads.append((bc, make_reads(rng, *models[gid], kind), (bc, gid, kind)))
                    expect[(bc, gid, kind)] += 1
    for bc in empties:
        gid = rng.choice(list(models))
        reads.append((bc, make_reads(rng, *models[gid], "exon"), (bc, gid, "exon")))
        expect[(bc, gid, "exon")] += 1
    for bc in offlist:
        reads.append((bc, make_reads(rng, *models["GSYN0001"], "junction"), None))
    rng.shuffle(reads)
    # 読みに UMI を付ける（版4までと同じ順）。MARS-seq の形では、細胞の junction のリードのうち N_UMI_1MM 本に、
    # UMI が1塩基だけ違う写しを足す（Exact では別の分子なので、期待値に足す）
    reads = [(bc, seq, key, new_umi()) for bc, seq, key in reads]
    if exact:
        cell_set = set(cells)
        picks = [r for r in reads if r[0] in cell_set and r[2][2] == "junction"][:N_UMI_1MM]
        assert len(picks) == N_UMI_1MM
        for bc, seq, key, u in picks:
            k = rng.randrange(umi_len)
            reads.append((bc, seq, key, u[:k] + rng.choice([c for c in "ACGT" if c != u[k]]) + u[k + 1:]))
            expect[key] += 1
    # リードを2つのレーン（L1・L2）に交互に分ける（版3：1試料の複数の run を --readFilesIn のカンマ区切りで渡す）
    lanes = [(gzip.open(d / f"r1_{ln}.fastq.gz", "wt"), gzip.open(d / f"r2_{ln}.fastq.gz", "wt")) for ln in LANES]
    for i, (bc, seq, _, umi) in enumerate(reads, 1):
        f1, f2 = lanes[i % len(LANES)]
        r1 = bc + umi
        f1.write(f"@{SAMPLE}.{i}\n{r1}\n+\n{'F' * len(r1)}\n")
        f2.write(f"@{SAMPLE}.{i}\n{seq}\n+\n{'F' * len(seq)}\n")
    for f1, f2 in lanes:
        f1.close()
        f2.close()
    n_secondary = write_bam_sam(d, reads)
    return {"n_secondary": n_secondary, "cells": cells, "empties": empties, "whitelist": whitelist, "expect": expect, "n_reads": len(reads),
            "umi_copies": [(bc, key[1]) for bc, _, key, _ in reads[len(reads) - N_UMI_1MM:]] if exact else []}


def docker_bash(data_dir, workdir, script):
    cmd = ["docker", "run", "--rm", "--platform", "linux/amd64", "--network", "none",
           "-v", f"{data_dir}:/data", "-w", workdir, fastq_image(), "bash", "-c", script]
    return subprocess.run(cmd, capture_output=True, text=True)


def read_mtx(data):
    """MatrixMarket（行 = 遺伝子、列 = バーコード）を {(行, 列): 値} にする。"""
    lines = [x for x in data.decode().splitlines() if not x.startswith("%")]
    n_rows, n_cols, nnz = map(int, lines[0].split()[:3])
    out = {}
    for x in lines[1:]:
        r, c, v = x.split()[:3]
        out[(int(r), int(c))] = int(v)
    assert len(out) == nnz, (len(out), nnz)
    return (n_rows, n_cols), out


def read_tsv_col(data, col=0):
    return [x.split("\t")[col] for x in data.decode().splitlines() if x]


def run_fastq_counts(d, expected_cells=(10000,), chem=CHEM_10X, input_format="fastq"):
    """合成データを d に書き、インデックス → starsolo → cell_filter（想定細胞数ごと）を fastq イメージで通す。

    tests/test_fastq_compare_synthetic.py からも使う。戻り値：(write_inputs の期待値, starsolo の結果, {想定細胞数: cell_filter の結果})。
    starsolo の出力は d / LONG_WORK、cell_filter の出力は d / work_cf<想定細胞数> に置かれる。
    """
    data = write_inputs(d, chem)
    # インデックス（star_index のコマンド。--sjdbOverhang は R2 − 1、--genomeSAindexNbases は min(14, log2(28000)/2 − 1) = 6）
    (d / "work_filter").mkdir()
    (d / "work_index").mkdir()
    for task, wd, values in (
        ("filter_gtf", "work_filter", {"reference_id": "syn", "gtf_gz": "/data/genes.gtf.gz",
                                       "gene_biotypes": ["protein_coding"], "filter_biotypes": True, "filter_method": "gene_biotype",
                                       "expected_genes": len(GENES)}),
        ("genome_generate", "work_index", {"reference_id": "syn", "genome_fasta_gz": "/data/genome.fa.gz",
                                           "filtered_gtf": "/data/work_filter/syn.filtered.gtf",
                                           "sjdb_overhang": R2_LEN - 1, "genome_sa_index_nbases": 6,
                                           "cpu": 2, "memory": "16 GiB"}),
    ):
        r = docker_bash(d, f"/data/{wd}", render(_star.task_command(task), values))
        if r.returncode != 0:
            raise AssertionError(f"合成のインデックスを作れません（{task}）: " + (r.stdout + r.stderr)[-2000:])
    work = d / LONG_WORK[len("/data/"):]
    work.mkdir(parents=True)
    if input_format == "bam":
        # 版8：SAM を fastq イメージの samtools で BAM にする（位置で並べ替えはしない。Cell Ranger の BAM は位置順だが、STAR は並びを使わない）
        r = docker_bash(d, "/data", " && ".join(f"samtools view -b -o /data/reads_{ln}.bam /data/reads_{ln}.sam" for ln in LANES))
        if r.returncode != 0:
            raise AssertionError("合成の BAM を作れません: " + (r.stdout + r.stderr)[-2000:])
        inputs = {"r1_fastq_gz": [], "r2_fastq_gz": [], "bam": [f"/data/reads_{ln}.bam" for ln in LANES]}
    else:
        inputs = {"r1_fastq_gz": [f"/data/r1_{ln}.fastq.gz" for ln in LANES],
                  "r2_fastq_gz": [f"/data/r2_{ln}.fastq.gz" for ln in LANES], "bam": []}
    solo = docker_bash(d, LONG_WORK, render(task_command("starsolo"), {
        "sample_id": SAMPLE, "star_index_tar": "/data/work_index/syn.star_index.tar",
        "cb_whitelist": "/data/whitelist.txt",
        **inputs,
        **{k: chem[k] for k in ("cb_start", "cb_len", "umi_start", "umi_len")},
        # 照合と重複の除き方は、WDL の既定（STAR の既定）か、ケミストリの指定（MARS-seq）
        "cb_match_wl_type": chem.get("cb_match_wl_type", "1MM_multi"), "umi_dedup": chem.get("umi_dedup", "1MM_All"),
        "solo_strand": chem.get("solo_strand", "Forward"),
        # 版7：UMI の絞り込みと読むリードの数（WDL の既定 = STAR の既定）
        "umi_filtering": chem.get("umi_filtering", "-"), "read_map_number": -1,
        "solo_cell_filter": "CellRanger2.2 3000 0.99 10", "cpu": 2,
    }))
    refilter = {}
    if solo.returncode == 0:
        for n in expected_cells:
            (d / f"work_cf{n}").mkdir()
            refilter[n] = docker_bash(d, f"/data/work_cf{n}", render(task_command("cell_filter"), {
                "sample_id": SAMPLE, "solo_out_tar": f"{LONG_WORK}/{SAMPLE}.Solo.out.tar.gz",
                "expected_cells": n, "cpu": 2, "name": f"{SAMPLE}.Gene.refiltered_{n}",
            }))
    return data, solo, refilter


@unittest.skipUnless(shutil.which("docker"), "Docker が無い（Mac で実行する）")
class TestFastqCountsSynthetic(unittest.TestCase):
    CHEM = CHEM_10X
    INPUT = "fastq"

    @classmethod
    def setUpClass(cls):
        r = subprocess.run(["docker", "image", "inspect", fastq_image()], capture_output=True)
        if r.returncode != 0:
            raise unittest.SkipTest(f"{fastq_image()} が手元に無い（scripts/build_push.sh でビルドする）")
        cls.tmp = tempfile.TemporaryDirectory()
        cls.d = Path(cls.tmp.name)
        cls.data, cls.solo, cls.refilter = run_fastq_counts(cls.d, (10000, 20), cls.CHEM, cls.INPUT)
        cls.work = cls.d / LONG_WORK[len("/data/"):]

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def setUp(self):
        self.assertEqual(self.solo.returncode, 0, (self.solo.stdout + self.solo.stderr)[-4000:])

    def solo_files(self):
        with tarfile.open(self.work / f"{SAMPLE}.Solo.out.tar.gz", "r:gz") as t:
            return {m.name: t.extractfile(m).read() for m in t.getmembers() if m.isfile()}

    def stats(self, path):
        lines = path.read_text().splitlines()
        self.assertEqual(lines[0], "key\tvalue")
        return dict(x.split("\t", 1) for x in lines[1:])

    def test_outputs(self):
        self.assertNotIn("警告", self.solo.stderr)
        # 作業ディレクトリに残るのは出力だけ（展開したインデックス、_STARtmp、Solo.out は消えている）
        self.assertEqual(sorted(p.name for p in self.work.iterdir()), sorted(
            [f"{SAMPLE}.Solo.out.tar.gz", f"{SAMPLE}.Log.final.out", f"{SAMPLE}.Gene.Summary.csv",
             f"{SAMPLE}.GeneFull.Summary.csv", f"{SAMPLE}.Velocyto.Summary.csv", f"{SAMPLE}.starsolo_stats.tsv",
             f"{SAMPLE}.Log.out",
             # STAR が作業ディレクトリに書くもの（出力にはしない）
             "Log.final.out", "Log.out", "Log.progress.out", "SJ.out.tab"]))
        self.assertIn("Uniquely mapped reads %", (self.work / f"{SAMPLE}.Log.final.out").read_text())
        log = (self.work / f"{SAMPLE}.Log.out").read_text()
        c = self.CHEM
        for opt in ("--soloType CB_UMI_Simple", f"--soloCBlen {c['cb_len']}", f"--soloUMIstart {c['umi_start']}",
                    f"--soloUMIlen {c['umi_len']}", "--soloFeatures Gene   GeneFull   Velocyto", "--outSAMtype None",
                    # 版5：照合と重複の除き方を明示する（既定は STAR の既定と同じ値）
                    f"--soloCBmatchWLtype {c.get('cb_match_wl_type', '1MM_multi')}",
                    f"--soloUMIdedup {c.get('umi_dedup', '1MM_All')}",
                    # 版7：UMI の絞り込みを明示する（既定は STAR の既定 -）
                    f"--soloUMIfiltering {c.get('umi_filtering', '-')}"):
            self.assertIn(opt, log)
        s = self.stats(self.work / f"{SAMPLE}.starsolo_stats.tsv")
        self.assertEqual((s["cb_match_wl_type"], s["umi_dedup"]),
                         (c.get("cb_match_wl_type", "1MM_multi"), c.get("umi_dedup", "1MM_All")))
        self.check_read_options(log, s)

    def check_read_options(self, log, s):
        self.assertIn("--readFilesCommand zcat", log)
        # リードは R2 を先、R1 を後。2つのレーンはカンマ区切り
        self.assertRegex(log, r"--readFilesIn /data/r2_L1\.fastq\.gz,/data/r2_L2\.fastq\.gz\s+"
                              r"/data/r1_L1\.fastq\.gz,/data/r1_L2\.fastq\.gz")
        self.assertEqual((s["n_fastq_pairs"], s["n_bam"]), ("2", "0"))

    def test_solo_out_contents(self):
        files = self.solo_files()
        for f in ("Gene", "GeneFull"):
            for sub in ("raw", "filtered"):
                for n in ("barcodes.tsv", "features.tsv", "matrix.mtx"):
                    self.assertIn(f"Solo.out/{f}/{sub}/{n}", files)
        for n in ("spliced.mtx", "unspliced.mtx", "ambiguous.mtx", "barcodes.tsv", "features.tsv"):
            self.assertIn(f"Solo.out/Velocyto/raw/{n}", files)
        self.assertIn("Solo.out/Barcodes.stats", files)

    def counts(self, files, feature, matrix="matrix.mtx"):
        """{(バーコード, 遺伝子): 値}（raw の行列）。"""
        genes = read_tsv_col(files[f"Solo.out/{feature}/raw/features.tsv"])
        bcs = read_tsv_col(files[f"Solo.out/{feature}/raw/barcodes.tsv"])
        self.assertEqual(sorted(bcs), self.data["whitelist"])
        _, m = read_mtx(files[f"Solo.out/{feature}/raw/{matrix}"])
        return {(bcs[c - 1], genes[r - 1]): v for (r, c), v in m.items()}

    def expected(self, kinds):
        out = Counter()
        for (bc, gid, kind), n in self.data["expect"].items():
            if kind in kinds:
                out[(bc, gid)] += n
        return dict(out)

    def test_gene_counts(self):
        files = self.solo_files()
        # Gene：エキソンのリード（エキソンをまたぐリードとエキソンの中のリード）。ホワイトリストに無いバーコードは数えない
        self.assertEqual(self.counts(files, "Gene"), self.expected({"junction", "exon"}))
        # GeneFull：イントロンにかかるリードも数える
        self.assertEqual(self.counts(files, "GeneFull"), self.expected({"junction", "exon", "intron"}))

    def test_velocyto_counts(self):
        files = self.solo_files()
        sp = self.counts(files, "Velocyto", "spliced.mtx")
        un = self.counts(files, "Velocyto", "unspliced.mtx")
        amb = self.counts(files, "Velocyto", "ambiguous.mtx")
        # unspliced はイントロンにかかるリードと一致する
        self.assertEqual({k: v for k, v in un.items() if v}, self.expected({"intron"}))
        # エキソンをまたぐリードは spliced。エキソンの中のリードは spliced か ambiguous のどちらか
        junction, exonic = self.expected({"junction"}), self.expected({"exon"})
        for k in set(junction) | set(exonic):
            with self.subTest(k=k):
                self.assertGreaterEqual(sp.get(k, 0), junction.get(k, 0))
                self.assertEqual(sp.get(k, 0) + amb.get(k, 0), junction.get(k, 0) + exonic.get(k, 0))
        self.assertGreater(sum(sp.values()), 0)

    def test_filtered_cells(self):
        files = self.solo_files()
        cells = sorted(self.data["cells"])
        self.assertEqual(sorted(read_tsv_col(files["Solo.out/Gene/filtered/barcodes.tsv"])), cells)
        self.assertEqual(sorted(read_tsv_col(files["Solo.out/GeneFull/filtered/barcodes.tsv"])), cells)
        # Velocyto の filtered は Gene の判定の細胞（STAR 2.7.11b）
        self.assertEqual(sorted(read_tsv_col(files["Solo.out/Velocyto/filtered/barcodes.tsv"])), cells)
        for n in ("spliced.mtx", "unspliced.mtx", "ambiguous.mtx"):
            self.assertIn(f"Solo.out/Velocyto/filtered/{n}", files)
        s = self.stats(self.work / f"{SAMPLE}.starsolo_stats.tsv")
        self.assertEqual(s["sample_id"], SAMPLE)
        self.assertEqual(s["star_version"], "2.7.11b")
        self.assertEqual(s["solo_cell_filter"], "CellRanger2.2 3000 0.99 10")
        self.assertEqual(s["n_whitelist"], str(N_WHITELIST))
        self.assertEqual((s["n_cells_filtered_gene"], s["n_cells_filtered_genefull"], s["n_cells_filtered_velocyto"]),
                         (str(N_CELLS),) * 3)
        self.assertEqual(s["n_genes"], str(len(GENES)))
        self.assertGreater(int(s["index_bytes"]), 0)
        self.assertGreater(int(s["peak_work_bytes"]), int(s["index_bytes"]))
        self.assertEqual(s["solo_out_tar_gz_bytes"], str((self.work / f"{SAMPLE}.Solo.out.tar.gz").stat().st_size))

    def test_summary_csv(self):
        text = (self.work / f"{SAMPLE}.Gene.Summary.csv").read_text()
        self.assertIn("Number of Reads,", text)
        self.assertIn(f"Estimated Number of Cells,{N_CELLS}", text)

    def test_cell_filter(self):
        for n, r in self.refilter.items():
            with self.subTest(expected_cells=n):
                self.assertEqual(r.returncode, 0, (r.stdout + r.stderr)[-3000:])
                w = self.d / f"work_cf{n}"
                name = f"{SAMPLE}.Gene.refiltered_{n}"
                # Log.out は STAR が作業ディレクトリに書くもの（出力にはしない）
                self.assertEqual(sorted(p.name for p in w.iterdir()), sorted(
                    [f"{name}.tar.gz", f"{name}.barcodes.tsv", f"{SAMPLE}.cell_filter_stats.tsv", "Log.out"]))
                s = self.stats(w / f"{SAMPLE}.cell_filter_stats.tsv")
                self.assertEqual(s["cell_filter"], f"CellRanger2.2 {n} 0.99 10")
                self.assertEqual(s["n_barcodes_raw"], str(N_WHITELIST))
                bcs = read_tsv_col((w / f"{name}.barcodes.tsv").read_bytes())
                self.assertEqual(s["n_cells"], str(len(bcs)))
                last = self.data["whitelist"][-1]
                self.assertEqual(s["last_raw_barcode"], last)
                self.assertEqual(s["last_raw_barcode_umis"], str(sum(self.expected({"junction", "exon"}).get((last, g[0]), 0)
                                                                     for g in GENES)))
                self.assertEqual(s["last_raw_barcode_in_cells"], "no")
                self.assertNotIn(last, bcs)
                with tarfile.open(w / f"{name}.tar.gz", "r:gz") as t:
                    names = {Path(m.name).name for m in t.getmembers() if m.isfile()}
                self.assertEqual(names, {"barcodes.tsv", "features.tsv", "matrix.mtx"})
        last = self.data["whitelist"][-1]

        def got(n):
            return sorted(read_tsv_col((self.d / f"work_cf{n}" / f"{SAMPLE}.Gene.refiltered_{n}.barcodes.tsv").read_bytes()))

        # 想定細胞数が少ない（20）と、最も多い細胞の 1/10 が下限になり、合成した細胞（最後の列を除く 39 個）が残る
        self.assertEqual(got(20), sorted(set(self.data["cells"]) - {last}))
        # 想定細胞数が多い（10,000）と、下限が 1 UMI になり、空の液滴も含めて UMI のあるバーコードがすべて残る（最後の列を除く）
        nonzero = {bc for bc, _ in self.expected({"junction", "exon"})}
        self.assertEqual(got(10000), sorted(nonzero - {last}))



class TestFastqCountsBam(TestFastqCountsSynthetic):
    """Cell Ranger の BAM（CR・CY・UR・UY のタグ）を入力にして同じ確認をする（fastq_counts 版8、本番 ② GSE122662）。

    期待値は FASTQ と同じ。2026-12-05 に、わざと壊した場合に失敗することを確かめた：
    - 逆鎖の読みに flag 16 を付けずに逆相補のまま入れると、鎖の向き（Forward）で数えられず、test_gene_counts など7つが失敗する
      （STAR 2.7.11b は flag 16 のリードを元の向きに戻して読む）。
    - -F 0x900 を外すと、二次の位置合わせの写しもリードとして入る。写しは同じバーコード・UMI・遺伝子なので重複除きでまとまり、
      行列の数は変わらないが、リードの数（Log.final.out）と位置合わせの率が変わる。test_secondary_reads_present が失敗する。
    """
    INPUT = "bam"

    def check_read_options(self, log, s):
        self.assertIn("--readFilesType SAM   SE", log)
        self.assertIn("--readFilesCommand samtools   view   -@   4   -F   0x900", log)
        self.assertIn("--soloInputSAMattrBarcodeSeq CR   UR", log)
        self.assertIn("--soloInputSAMattrBarcodeQual CY   UY", log)
        self.assertRegex(log, r"--readFilesIn /data/reads_L1\.bam,/data/reads_L2\.bam")
        self.assertEqual((s["n_fastq_pairs"], s["n_bam"]), ("0", "2"))

    def test_secondary_reads_present(self):
        # 合成の BAM に二次の位置合わせの写しが入っていること（入っていなければ、除く確認にならない）
        self.assertGreater(self.data["n_secondary"], 100)
        # STAR が読んだリードの数は、写しを除いたリードの数と同じ
        self.assertIn(f"Number of input reads |\t{self.data['n_reads']}", (self.work / f"{SAMPLE}.Log.final.out").read_text())


class TestFastqCountsMarsSeq(TestFastqCountsSynthetic):
    """MARS-seq の形（GSE288441。CB 11 ＋ UMI 8 のリード、著者の設定 1MM・Exact）で同じ確認をする（fastq_counts 版5、本番 GSE288441）。

    期待値には、UMI が1塩基だけ違う写し（N_UMI_1MM 本）を別の分子として含める（Exact）。test_gene_counts などがそれを確かめる。
    """
    CHEM = CHEM_MARS

    def test_umi_1mm_counted(self):
        # UMI が1塩基だけ違う写しは別の分子として数える（Exact）。写しを足した細胞・遺伝子の Gene の値は、写しを除いた期待値より写しの数だけ多い
        # （1MM_All なら写しは元の分子にまとまり、test_gene_counts の期待値と合わない）
        self.assertEqual(len(self.data["umi_copies"]), N_UMI_1MM)
        got = self.counts(self.solo_files(), "Gene")
        exp = self.expected({"junction", "exon"})
        for k, n in Counter(self.data["umi_copies"]).items():
            with self.subTest(k=k):
                self.assertEqual(got[k], exp[k])
                self.assertGreater(exp[k], n)
        self.assertEqual(len(self.data["whitelist"][0]), 11)

if __name__ == "__main__":
    unittest.main()
