"""sra_cells_to_fastq（workflows/sra_cells_to_fastq/main.wdl）のタスクを、小さな合成の SRA（1細胞 = 1 run、片側のリード）で通し、
その出力を fastq_counts（版6、鎖 Unstranded）に渡して、Velocyto の行列が正しく出ることを確かめるテスト（本番 GSE98664 の案 A）。

- 合成データ：tests/test_starsolo_smartseq_synthetic.py と同じ（合成ゲノム・遺伝子 3 つ、細胞 6 個の細胞ごとの 76 bp のリード。
  半分は遺伝子と逆向き、エキソンをまたぐリード・エキソンの中のリード・イントロンにかかるリード、同じ配列の写し）。
  細胞ごとの FASTQ を fastq イメージの latf-load（片側）と kar で1細胞1ファイルの SRA にする（ファイル名は SRR1000001 など）。
  グループは時点（細胞名の 00h・12h など。00h は 2 細胞）。3番目の細胞（12h）だけは、SRA ではなく登録者の FASTQ（gz）で渡す。
- 確かめること
  - グループごとの R2 が、細胞の順に、元のリードと同じ配列・品質であること。R1 が「仮のバーコード 16 ＋ 仮の UMI 12」（28 bp、品質 I）で、
    UMI が細胞の中で全て違い、リードの名前が R1・R2 で同じであること。集計（cells.tsv・group_stats.tsv）のリードの数
  - fastq_counts の starsolo（CB_UMI_Simple、照合 Exact・UMI Exact・鎖 Unstranded）で、Gene がエキソンの中 ＋ エキソンをまたぐリード
    （写しも数える）と一致し、Velocyto の unspliced がイントロンにかかるリードと一致し、spliced がエキソンをまたぐリード以上であること
    （tests/test_starsolo_smartseq_synthetic.py の SmartSeq モードの NoDedup と同じ数え方）
  - 鎖を Forward（既定）にすると、逆向きのリードが Gene に数えられず少なくなること（Unstranded を渡し忘れたときに気づけること）
  - fastq_counts 版7：UMI の重複除きを 1MM_All（STAR の既定）にすると、1塩基違いの仮の UMI（番号が隣りのリード）がまとめられて
    リードの数より少なくなること（案 A は Exact・UMI の絞り込み - にする。docs/architecture.md 12節の21）。--soloUMIfiltering - を
    明示して渡し、starsolo_stats に umi_filtering・位置合わせと集計の秒数（seconds_mapping・seconds_solo。STAR の Log.out から）が
    出ること。read_map_number（--readMapNumber。測定用）で先頭のグループのリードだけにすると、そのグループの細胞だけがリードの数どおりに数えられること
  - UMI の番号の飛ばし：umi_start_index を 1365 × 4097 − 3 にすると、同じ塩基だけの UMI（CCCCCCCCCCCC）を飛ばすこと。
    番号が 12 桁を超えると止まること。spot 数の期待値が違う・バーコードの重複・FASTQ（gz）のリードの数が期待値と違うと止まること
- 実行の条件：ネットワークを切る（--network none）。Mac の上で動かす（Docker が要る。python3 の標準ライブラリだけ）。
    python3 -I tests/test_sra_cells_to_fastq_synthetic.py -v
  イメージは config/containers.yaml の fastq（環境変数 FASTQ_IMAGE で変えられる）。
"""

import gzip
import importlib.util
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
WDL = REPO_ROOT / "workflows" / "sra_cells_to_fastq" / "main.wdl"

_spec = importlib.util.spec_from_file_location("ss_test", REPO_ROOT / "tests" / "test_starsolo_smartseq_synthetic.py")
_ss = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_ss)
_fc = _ss._fc
_star = _ss._star

SAMPLE = "SYN_TC"
CELLS = _ss.CELL_NAMES
RUNS = [f"SRR{1000001 + i}" for i in range(len(CELLS))]
FASTQ_CELL = 2   # この細胞（12h）だけ、SRA ではなく登録者の FASTQ（gz）で渡す（GSE98664 の SRR5516740・SRR5517136 の形）
BARCODES = [_ss.pseudo_barcode(i + 1) for i in range(len(CELLS))]
GROUPS = [re.search(r"_(\d\dh)_", c).group(1) for c in CELLS]
GROUP_IDS = list(dict.fromkeys(GROUPS))
SKIP_K = 1365 * 4096 + 1365   # 前半・後半とも CCCCCC になる番号（飛ばす）


def task_command(task="cells_to_pseudo10x"):
    text = WDL.read_text(encoding="utf-8")
    m = re.search(r"^task " + task + r" \{.*?command <<<\n(.*?)\n\s*>>>", text, re.S | re.M)
    if not m:
        raise AssertionError(f"{task} の command が見つかりません")
    return m.group(1)


def umi(k):
    out = []
    for _ in range(12):
        out.append("ACGT"[k % 4])
        k //= 4
    return "".join(reversed(out))


def read_gz(path):
    with gzip.open(path, "rt") as f:
        lines = f.read().splitlines()
    return [tuple(lines[i:i + 4]) for i in range(0, len(lines), 4)]


def input_path(i):
    return f"/data/sra/{RUNS[i]}.fastq.gz" if i == FASTQ_CELL else f"/data/sra/{RUNS[i]}"


def group_values(g, idx, spots, **kw):
    v = {
        "sample_id": SAMPLE, "group_id": g, "prefix": f"{SAMPLE}_{g}",
        "cell_ids": [CELLS[i] for i in idx], "cell_barcodes": [BARCODES[i] for i in idx],
        "run_accessions": [RUNS[i] for i in idx], "sras": [input_path(i) for i in idx],
        "expected_spots": [spots[i] for i in idx], "parallel_cells": 2, "umi_start_index": 0,
    }
    v.update(kw)
    return v


@unittest.skipUnless(shutil.which("docker"), "Docker が無い（Mac で実行する）")
class TestSraCellsToFastqSynthetic(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        r = subprocess.run(["docker", "image", "inspect", _star.fastq_image()], capture_output=True)
        if r.returncode != 0:
            raise unittest.SkipTest(f"{_star.fastq_image()} が手元に無い（scripts/build_push.sh でビルドする）")
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.d = Path(cls.tmp.name)
        _ss.build_index(d)
        cls.expect, cls.dups = _ss.write_cells(d)
        # 細胞ごとの元のリード（配列・品質）と、片側の SRA
        cls.src = {}
        (d / "sra").mkdir()
        script = ["set -euo pipefail"]
        for i, (cell, acc) in enumerate(zip(CELLS, RUNS)):
            recs = read_gz(d / f"{cell}.fastq.gz")
            cls.src[cell] = [(s, q) for _, s, _, q in recs]
            if i == FASTQ_CELL:
                with gzip.open(d / "sra" / f"{acc}.fastq.gz", "wt") as f:
                    for j, (s, q) in enumerate(cls.src[cell], 1):
                        f.write(f"@NS500723:14:SYN:1:11101:{j}:1053 1:N:0:CCTAAGAC+NTTAATAG\n{s}\n+\n{q}\n")
                continue
            with open(d / f"{acc}.fastq", "w") as f:
                for i, (s, q) in enumerate(cls.src[cell], 1):
                    f.write(f"@syn.{i}\n{s}\n+\n{q}\n")
            script.append(f"latf-load --quality PHRED_33 --platform ILLUMINA -o vdb_{acc} {acc}.fastq")
            script.append(f"kar --create sra/{acc} -d vdb_{acc}")
        mk = _fc.docker_bash(d, "/data", "\n".join(script) + "\n")
        if mk.returncode != 0:
            raise AssertionError("合成の SRA を作れません: " + (mk.stdout + mk.stderr)[-2000:])
        cls.spots = [len(cls.src[c]) for c in CELLS]
        cls.tasks = {}
        for g in GROUP_IDS:
            idx = [i for i, x in enumerate(GROUPS) if x == g]
            (d / f"work_{g}").mkdir()
            cls.tasks[g] = _fc.docker_bash(d, f"/data/work_{g}", _star.render(task_command(), group_values(g, idx, cls.spots)))
        # fastq_counts の starsolo（鎖 Unstranded と Forward、UMI 1MM_All、先頭のグループだけ〔read_map_number〕）
        (d / "whitelist.txt").write_text("\n".join(BARCODES) + "\n")
        cls.first_group_reads = sum(cls.spots[i] for i, x in enumerate(GROUPS) if x == GROUP_IDS[0])
        variants = {
            "Unstranded": {},
            "Forward": {"solo_strand": "Forward"},
            "1MM_All": {"umi_dedup": "1MM_All"},
            "first_group": {"read_map_number": cls.first_group_reads},
        }
        cls.solo = {}
        for name, kw in variants.items():
            (d / f"work_solo_{name}").mkdir()
            values = {
                "sample_id": SAMPLE, "star_index_tar": "/data/work_index/syn.star_index.tar",
                "cb_whitelist": "/data/whitelist.txt",
                "r1_fastq_gz": [f"/data/work_{g}/{SAMPLE}_{g}_R1.fastq.gz" for g in GROUP_IDS],
                "r2_fastq_gz": [f"/data/work_{g}/{SAMPLE}_{g}_R2.fastq.gz" for g in GROUP_IDS], "bam": [],
                "cb_start": 1, "cb_len": 16, "umi_start": 17, "umi_len": 12,
                "cb_match_wl_type": "Exact", "umi_dedup": "Exact", "solo_strand": "Unstranded",
                "umi_filtering": "-", "read_map_number": -1,
                "solo_cell_filter": "CellRanger2.2 3000 0.99 10", "cpu": 2,
            }
            values.update(kw)
            cls.solo[name] = _fc.docker_bash(d, f"/data/work_solo_{name}", _star.render(_fc.task_command("starsolo"), values))
            if cls.solo[name].returncode == 0:
                r = _fc.docker_bash(d, f"/data/work_solo_{name}", f"mkdir -p x && pigz -dc {SAMPLE}.Solo.out.tar.gz | tar -xf - -C x")
                if r.returncode != 0:
                    raise AssertionError(r.stdout + r.stderr)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def task_ok(self, g):
        r = self.tasks[g]
        self.assertEqual(r.returncode, 0, (r.stdout + r.stderr)[-3000:])
        return self.d / f"work_{g}"

    def test_group_fastq(self):
        for g in GROUP_IDS:
            w = self.task_ok(g)
            r1 = read_gz(w / f"{SAMPLE}_{g}_R1.fastq.gz")
            r2 = read_gz(w / f"{SAMPLE}_{g}_R2.fastq.gz")
            idx = [i for i, x in enumerate(GROUPS) if x == g]
            want = [(BARCODES[i], s, q) for i in idx for s, q in self.src[CELLS[i]]]
            self.assertEqual(len(r1), len(want))
            self.assertEqual([(x[1], x[3]) for x in r2], [(s, q) for _, s, q in want], g)
            self.assertEqual([x[0] for x in r1], [x[0] for x in r2], g)
            pos = 0
            for i in idx:
                n = len(self.src[CELLS[i]])
                recs = r1[pos:pos + n]
                pos += n
                self.assertEqual([x[1] for x in recs], [BARCODES[i] + umi(k) for k in range(1, n + 1)])
                self.assertTrue(all(x[3] == "I" * 28 and x[2] == "+" for x in recs))
            # 作業の残りが無いこと
            self.assertEqual(sorted(p.name for p in w.iterdir()),
                             sorted([f"{SAMPLE}_{g}_R1.fastq.gz", f"{SAMPLE}_{g}_R2.fastq.gz", f"{SAMPLE}_{g}.cells.tsv",
                                     f"{SAMPLE}_{g}.group_stats.tsv"]))

    def test_stats(self):
        for g in GROUP_IDS:
            w = self.task_ok(g)
            idx = [i for i, x in enumerate(GROUPS) if x == g]
            rows = [ln.split("\t") for ln in (w / f"{SAMPLE}_{g}.cells.tsv").read_text().splitlines()]
            self.assertEqual(rows[0][:6], ["cell_id", "barcode", "run_accession", "input_format", "n_spots_expected", "n_reads"])
            self.assertEqual([r[0] for r in rows[1:]], [CELLS[i] for i in idx])
            self.assertEqual([r[3] for r in rows[1:]], ["fastq_gz" if i == FASTQ_CELL else "sra" for i in idx])
            self.assertEqual([int(r[5]) for r in rows[1:]], [self.spots[i] for i in idx])
            self.assertEqual([int(r[9]) for r in rows[1:]], [self.spots[i] for i in idx])   # 最後の UMI の番号
            st = dict(ln.split("\t") for ln in (w / f"{SAMPLE}_{g}.group_stats.tsv").read_text().splitlines()[1:])
            total = sum(self.spots[i] for i in idx)
            self.assertEqual((st["n_cells"], st["n_reads"], st["r1_reads_reread"], st["r2_reads_reread"]),
                             (str(len(idx)), str(total), str(total), str(total)))
            self.assertEqual(st["max_length"], "76")
            self.assertEqual(st["n_cells_fastq_gz"], str(sum(1 for i in idx if i == FASTQ_CELL)))

    def matrix(self, strand, feat, name):
        r = self.solo[strand]
        self.assertEqual(r.returncode, 0, (r.stdout + r.stderr)[-3000:])
        m, _ = _ss.read_matrix(self.d / f"work_solo_{strand}" / "x" / "Solo.out" / feat / "raw", name)
        bc2cell = dict(zip(BARCODES, CELLS))
        return {(bc2cell[c], g): v for (c, g), v in m.items()}

    def n(self, cell, gid, kinds):
        return sum(self.expect[(cell, gid, k)] for k in kinds)

    def test_counts_unstranded(self):
        gene = self.matrix("Unstranded", "Gene", "matrix.mtx")
        sp = self.matrix("Unstranded", "Velocyto", "spliced.mtx")
        un = self.matrix("Unstranded", "Velocyto", "unspliced.mtx")
        self.assertTrue((self.d / "work_solo_Unstranded" / "x" / "Solo.out" / "Velocyto" / "raw" / "ambiguous.mtx").exists())
        for cell in CELLS:
            for gid, *_ in _fc.GENES:
                with self.subTest(cell=cell, gene=gid):
                    self.assertEqual(gene.get((cell, gid), 0), self.n(cell, gid, ["junction", "exon"]))
                    self.assertGreaterEqual(sp.get((cell, gid), 0), self.n(cell, gid, ["junction"]))
                    self.assertLessEqual(sp.get((cell, gid), 0), self.n(cell, gid, ["junction", "exon"]))
                    self.assertEqual(un.get((cell, gid), 0), self.n(cell, gid, ["intron"]))

    def test_forward_counts_fewer(self):
        un = sum(self.matrix("Unstranded", "Gene", "matrix.mtx").values())
        fw = sum(self.matrix("Forward", "Gene", "matrix.mtx").values())
        self.assertLess(fw, un * 0.8)
        stats = (self.d / "work_solo_Unstranded" / f"{SAMPLE}.starsolo_stats.tsv").read_text()
        self.assertIn("solo_strand\tUnstranded", stats)

    def stats(self, name):
        lines = (self.d / f"work_solo_{name}" / f"{SAMPLE}.starsolo_stats.tsv").read_text().splitlines()[1:]
        return dict(ln.split("\t", 1) for ln in lines)

    def test_umi_1mm_all_merges_pseudo_umis(self):
        # 1MM_All では、番号が隣りの仮の UMI（1塩基違い）が同じ分子とされ、Gene の数がリードの数より少なくなる。Exact はリードの数どおり
        exact = self.matrix("Unstranded", "Gene", "matrix.mtx")
        mm = self.matrix("1MM_All", "Gene", "matrix.mtx")
        n_reads = sum(self.n(c, gid, ["junction", "exon"]) for c in CELLS for gid, *_ in _fc.GENES)
        self.assertEqual(sum(exact.values()), n_reads)
        self.assertLess(sum(mm.values()), n_reads * 0.8)
        self.assertEqual(self.stats("1MM_All")["umi_dedup"], "1MM_All")

    def test_umi_filtering_and_seconds(self):
        s = self.stats("Unstranded")
        self.assertEqual((s["umi_dedup"], s["umi_filtering"], s["read_map_number"]), ("Exact", "-", "-1"))
        log = (self.d / "work_solo_Unstranded" / f"{SAMPLE}.Log.out").read_text()
        self.assertRegex(log, r"--soloUMIfiltering\s+-")
        for k in ("seconds_mapping", "seconds_solo"):
            with self.subTest(k=k):
                self.assertRegex(s[k], r"^[0-9]+$", "\n".join(ln for ln in log.splitlines() if re.search(r"\.\.\.\.\. |genome", ln))[-1500:])

    def test_read_map_number_first_group(self):
        # 細胞はグループの順・グループの中の細胞の順に並ぶので、先頭のグループのリードの数で切ると、そのグループの細胞だけが数えられる
        gene = self.matrix("first_group", "Gene", "matrix.mtx")
        un = self.matrix("first_group", "Velocyto", "unspliced.mtx")
        self.assertEqual(self.stats("first_group")["read_map_number"], str(self.first_group_reads))
        for i, cell in enumerate(CELLS):
            for gid, *_ in _fc.GENES:
                with self.subTest(cell=cell, gene=gid):
                    first = GROUPS[i] == GROUP_IDS[0]
                    self.assertEqual(gene.get((cell, gid), 0), self.n(cell, gid, ["junction", "exon"]) if first else 0)
                    self.assertEqual(un.get((cell, gid), 0), self.n(cell, gid, ["intron"]) if first else 0)

    def run_variant(self, name, **kw):
        g = GROUP_IDS[0]
        idx = [i for i, x in enumerate(GROUPS) if x == g]
        values = group_values(g, idx, self.spots)
        values.update(kw)
        (self.d / name).mkdir()
        return _fc.docker_bash(self.d, f"/data/{name}", _star.render(task_command(), values)), self.d / name

    def test_umi_skips_homopolymer(self):
        start = SKIP_K - 3
        r, w = self.run_variant("work_skip", umi_start_index=start)
        self.assertEqual(r.returncode, 0, (r.stdout + r.stderr)[-3000:])
        g = GROUP_IDS[0]
        recs = read_gz(w / f"{SAMPLE}_{g}_R1.fastq.gz")
        n0 = len(self.src[CELLS[0]])
        ks = [k for k in range(start + 1, start + n0 + 2) if k != SKIP_K][:n0]
        self.assertEqual([x[1][16:] for x in recs[:n0]], [umi(k) for k in ks])
        self.assertNotIn("C" * 12, [x[1][16:] for x in recs])

    def test_umi_overflow_stops(self):
        r, _ = self.run_variant("work_overflow", umi_start_index=4096 * 4096 - 5)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("12 桁を超えました", r.stdout + r.stderr)

    def test_wrong_spots_stops(self):
        g = GROUP_IDS[0]
        idx = [i for i, x in enumerate(GROUPS) if x == g]
        r, _ = self.run_variant("work_spots", expected_spots=[self.spots[i] + 1 for i in idx])
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("spot 数", r.stdout + r.stderr)

    def test_fastq_gz_wrong_count_stops(self):
        g = GROUPS[FASTQ_CELL]
        idx = [i for i, x in enumerate(GROUPS) if x == g]
        values = group_values(g, idx, [n + 1 if i == FASTQ_CELL else n for i, n in enumerate(self.spots)])
        (self.d / "work_fqcount").mkdir()
        r = _fc.docker_bash(self.d, "/data/work_fqcount", _star.render(task_command(), values))
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("期待値", r.stdout + r.stderr)

    def test_duplicate_barcode_stops(self):
        r, _ = self.run_variant("work_dup", cell_barcodes=[BARCODES[0], BARCODES[0]])
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("重複", r.stdout + r.stderr)


if __name__ == "__main__":
    unittest.main()
