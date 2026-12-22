"""GSE98664（RamDA-seq、マウス ES → 原始内胚葉の時間経過）の細胞の表・ホワイトリスト・細胞型アノテーションの CSV を、run と細胞の対応表から作る。

細胞セットは著者の TPM の表の 421 細胞（2026-11-29 受託者判断。④ GSE146736 で決めた「著者の細胞セットを使う」に合わせる）。
入力
  - docs/reports/GSE98664/GSE98664_timecourse_runs.tsv（456 run。# の行は説明。in_author_tpm = 1 が 421 細胞）
  - （省略可）scripts/copy_sra.sh --record の TSV（run・大きさ・CRC64NVME。東京の S3 に写して照合した印）
出力
  - config/cells/GSE98664_TC.cells.tsv（リポジトリに置く。scripts/make_run_inputs.py sra_cells_to_fastq が読む）
    列：cell_id・group（時点 00h など）・time_h・run_accession・gsm・expected_spots（ENA の read_count）・barcode（仮の細胞バーコード）・
    input_format（sra か fastq_gz）・sra_size・sra_crc64nvme（入力のファイルの写しの照合の値。未記録なら空）。行は時点・細胞 ID の順。
    fastq_gz は、公開の S3（sra-pub-run-odp）に SRA の正規化したファイルが無く、登録者の FASTQ（sra-pub-src-1）を
    raw/fastq_src/<SRR>/<SRR>.fastq.gz に写した run（--fastq-src-record。GSE98664 では SRR5516740・SRR5517136）。
  - <出力のディレクトリ>/GSE98664_TC.barcodes.tsv：仮のバーコード（1行に1つ。fastq_counts のホワイトリストと、fastq_compare の著者の細胞セット）
  - <出力のディレクトリ>/GSE98664_TC_<時点>.barcodes.tsv：時点ごとの仮のバーコード（時点ごとに数える fastq_counts のホワイトリストと細胞セット。
    datasets.yaml の fastq_input.groups の barcodes。2026-11-29 受託者判断で時点ごとに分けて流す）
  - <出力のディレクトリ>/GSE98664_TC.cell_id_map.tsv：fastq_annotated_input の試料・バーコード → 細胞 ID の表（列 sample_id〔GSE98664_TC_<時点>〕・
    cell_barcode・cell_name）。時点ごとの STARsolo の h5ad をまとめ、細胞名を元の細胞 ID にする
  - <出力のディレクトリ>/GSE98664_TC.annotation.csv：fastq_annotated_input の細胞型アノテーションの CSV（barcode〔細胞 ID の列。STARsolo の細胞名と同じ〕・
    cell_name・time〔ラベル〕・time_h・run_accession・gsm）
  - 標準出力に、456 と 421 の差（時点ごとの内訳と、除いた 35 細胞）
仮のバーコード：表の i 番目（0 始まり）の細胞に、i + 1 を 4 進の 16 桁（A=0・C=1・G=2・T=3）にしたもの
  （tests/test_starsolo_smartseq_synthetic.py の pseudo_barcode と同じ。0〔すべて A〕は使わない）。

使い方（リポジトリの最上位で。標準ライブラリだけ。解析の計算ではなく表の整形）
  python3 -I scripts/gse98664_cells.py docs/reports/GSE98664/GSE98664_timecourse_runs.tsv local/inputs/GSE98664 \\
    [--sra-record local/inputs/GSE98664/sra_record.tsv] [--fastq-src-record local/inputs/GSE98664/fastq_src_record.tsv]
"""

import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
PREFIX = "GSE98664_TC"
CELLS_TSV = REPO_ROOT / "config" / "cells" / f"{PREFIX}.cells.tsv"
COLUMNS = ["cell_id", "group", "time_h", "run_accession", "gsm", "expected_spots", "barcode", "input_format", "sra_size", "sra_crc64nvme"]


def pseudo_barcode(i, length=16):
    out = []
    for _ in range(length):
        out.append("ACGT"[i % 4])
        i //= 4
    return "".join(reversed(out))


def read_runs(path):
    with open(path, encoding="utf-8") as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    rows = list(csv.DictReader(lines, delimiter="\t"))
    need = {"cell_id", "run_accession", "gsm", "time_h", "read_count", "in_author_tpm"}
    if not rows or not need <= set(rows[0]):
        sys.exit(f"{path} に列 {sorted(need)} がありません")
    for r in rows:
        m = re.fullmatch(r"RamDA_mESC_(\d\d)h_[A-P]\d\d", r["cell_id"])
        if not m or int(m.group(1)) != int(r["time_h"]):
            sys.exit(f"細胞 ID と時点が合いません: {r['cell_id']}・{r['time_h']}")
    return rows


def read_record(path):
    rec = {}
    if path is None:
        return rec
    with open(path, encoding="utf-8") as f:
        for ln in f:
            if not ln.strip():
                continue
            run, size, crc = ln.rstrip("\n").split("\t")
            if run in rec and rec[run] != (size, crc):
                sys.exit(f"{path}: {run} の記録が2つあり、値が違います")
            rec[run] = (size, crc)
    return rec


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("runs_tsv")
    p.add_argument("out_dir")
    p.add_argument("--sra-record")
    p.add_argument("--fastq-src-record", help="登録者の FASTQ（gz）を写した run の記録（run・大きさ・CRC64NVME。SRA が公開の S3 に無い run）")
    a = p.parse_args()
    rows = read_runs(a.runs_tsv)
    rec = read_record(a.sra_record)
    fq = read_record(a.fastq_src_record)
    both = sorted(set(rec) & set(fq))
    if both:
        sys.exit(f"SRA と FASTQ の両方に記録がある run があります: {both}")
    keep = sorted((r for r in rows if r["in_author_tpm"] == "1"), key=lambda r: (int(r["time_h"]), r["cell_id"]))
    drop = sorted((r for r in rows if r["in_author_tpm"] != "1"), key=lambda r: (int(r["time_h"]), r["cell_id"]))
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    CELLS_TSV.parent.mkdir(parents=True, exist_ok=True)
    bcs = [pseudo_barcode(i + 1) for i in range(len(keep))]
    unknown = sorted((set(rec) | set(fq)) - {r["run_accession"] for r in keep})
    if unknown:
        sys.exit(f"--sra-record に 421 細胞に無い run があります: {unknown[:5]}")
    with open(CELLS_TSV, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        for r, bc in zip(keep, bcs):
            run = r["run_accession"]
            fmt = "fastq_gz" if run in fq else "sra"
            size, crc = (fq if run in fq else rec).get(run, ("", ""))
            w.writerow([r["cell_id"], f"{int(r['time_h']):02d}h", r["time_h"], run, r["gsm"], r["read_count"], bc, fmt, size, crc])
    (out / f"{PREFIX}.barcodes.tsv").write_text("".join(b + "\n" for b in bcs), encoding="utf-8")
    groups = sorted({f"{int(r['time_h']):02d}h" for r in keep})
    for g in groups:
        (out / f"{PREFIX}_{g}.barcodes.tsv").write_text(
            "".join(bc + "\n" for r, bc in zip(keep, bcs) if f"{int(r['time_h']):02d}h" == g), encoding="utf-8")
    with open(out / f"{PREFIX}.cell_id_map.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["sample_id", "cell_barcode", "cell_name"])
        for r, bc in zip(keep, bcs):
            w.writerow([f"{PREFIX}_{int(r['time_h']):02d}h", bc, r["cell_id"]])
    with open(out / f"{PREFIX}.annotation.csv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["barcode", "cell_name", "time", "time_h", "run_accession", "gsm"])
        for r, bc in zip(keep, bcs):
            w.writerow([bc, r["cell_id"], f"{int(r['time_h']):02d}h", r["time_h"], r["run_accession"], r["gsm"]])
    n_all = Counter(f"{int(r['time_h']):02d}h" for r in rows)
    n_keep = Counter(f"{int(r['time_h']):02d}h" for r in keep)
    print(f"{CELLS_TSV.relative_to(REPO_ROOT)}: {len(keep)} 細胞（写しの記録 SRA {sum(1 for r in keep if r['run_accession'] in rec)} 件・"
          f"登録者の FASTQ {sum(1 for r in keep if r['run_accession'] in fq)} 件）")
    print("時点\t456 の run\t421 の細胞\t除いた細胞")
    for g in sorted(n_all):
        print(f"{g}\t{n_all[g]}\t{n_keep[g]}\t{n_all[g] - n_keep[g]}")
    print(f"計\t{len(rows)}\t{len(keep)}\t{len(drop)}")
    print("除いた細胞（著者の TPM の表に無い）: " + "、".join(r["cell_id"] for r in drop))


if __name__ == "__main__":
    main()
