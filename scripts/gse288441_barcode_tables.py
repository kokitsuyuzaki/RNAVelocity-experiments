#!/usr/bin/env python3
"""GSE288441（イソギンチャク、MARS-seq）の SoxC>KikGR の細胞の、試料（pool）ごとのホワイトリスト・バーコード → Well_ID の表・著者の細胞セットを作る。

データの整形（解析の計算ではない）。scvelo イメージの python で、リポジトリの最上位で実行する（docs/reports/GSE288441/summary.md）:
  docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rnavelocity/scvelo:scvelo0.3.4-9 \
    python -I scripts/gse288441_barcode_tables.py local/inputs/GSE288441

入力（<dir> に GEO から取得したもの。config/datasets.yaml の GSE288441 の files）
  - GSE288441_cellBarcodeToCellIdentifier_DemultiplexingPool*_forSOLODemultiplexing.txt.gz：著者の pool ごとの表
    （Demultiplexing_pool・Library_identifier・Cell_identifier_Well_ID・Cell_barcode〔11 塩基 = ライブラリ 4 ＋ ウェル 7〕・Cell_or_control_empty_well）
  - GSE288441_cell_metadata_GlobalKikGRclustering.txt.gz：著者の細胞型アノテーション（Well_ID・Library_identifier・Reporter_line など）
出力（<dir> に書く）
  - GSE288441_SoxC_<pool>.whitelist.txt：試料ごとのホワイトリスト（STARsolo の --soloCBwhitelist。11 塩基、1行に1つ。空のウェルも含む）
  - GSE288441_SoxC_<pool>.author_cells.barcodes.tsv：著者の SoxC の細胞のバーコード（fastq_compare の細胞セット author_cells）
  - GSE288441_SoxC.barcode_to_well.tsv：試料・バーコード・Well_ID・ライブラリ・ウェルの種類・出どころ（全試料）
決めたこと（2026-11-24）
  - 試料は著者の pool（SB34withResequencedLibraries・SB40・SB41。SoxC の細胞のある pool）。pool の間でバーコードが重なる
    （例：ライブラリの 4 塩基 CGCC は RP0777_E〔SB34〕と RP0838_E〔SB40〕の両方）ので、pool ごとに STARsolo を流す。
  - 表に無い4つの O のライブラリ（RP0762_O・RP0773_O・RP0777_O・RP0789_O。再シーケンスしたもの）は、リードの先頭 4 塩基（各 run の先頭
    5,000 spot で 100% 同じ）と、全ライブラリで共通のウェルの 7 塩基（O は奇数のウェル。表の全ライブラリで同じ対応）から作り、
    SB34 の試料に入れる（SB34 の SoxC のライブラリの 4 塩基と重ならない）。
"""
import collections
import csv
import glob
import gzip
import sys
from pathlib import Path

REPORTER = "SoxC>KikGR"
# 表に無い O のライブラリの 4 塩基（リードから決めた。docs/reports/GSE288441/summary.md 2節）
RECONSTRUCTED = {"RP0762_O": "AGTC", "RP0773_O": "TGAT", "RP0777_O": "ACTT", "RP0789_O": "TTTC"}
RECONSTRUCTED_POOL = "SB34withResequencedLibraries"
SAMPLE = {"SB34withResequencedLibraries": "SoxC_SB34", "SB40": "SoxC_SB40", "SB41": "SoxC_SB41"}


def read_space_table(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter=" "))


def main(d):
    d = Path(d)
    meta = read_space_table(d / "GSE288441_cell_metadata_GlobalKikGRclustering.txt.gz")
    libs = {m["Library_identifier"] for m in meta if m["Reporter_line"] == REPORTER}
    cells = {m["Well_ID"] for m in meta if m["Reporter_line"] == REPORTER}
    rows, well_o, well_e = [], {}, {}
    for f in sorted(glob.glob(str(d / "GSE288441_cellBarcodeToCellIdentifier_DemultiplexingPool*_forSOLODemultiplexing.txt.gz"))):
        for r in read_space_table(f):
            lib, wid, bc = r["Library_identifier"], r["Cell_identifier_Well_ID"], r["Cell_barcode"]
            plate, w = wid.split("_W")
            if plate != lib[:-2] or len(bc) != 11:
                sys.exit(f"想定と違う行: {r}")
            # ウェルの 7 塩基 → ウェルの番号（半分のプレート O・E ごと。全ライブラリで同じであることを確かめる）
            half = well_o if lib.endswith("_O") else well_e
            if half.setdefault(bc[4:], (w, r["Cell_or_control_empty_well"])) != (w, r["Cell_or_control_empty_well"]):
                sys.exit(f"ウェルの 7 塩基の対応がライブラリで違います: {r}")
            if lib in libs:
                rows.append((SAMPLE[r["Demultiplexing_pool"]], bc, wid, lib, r["Cell_or_control_empty_well"],
                             "author_table_" + r["Demultiplexing_pool"]))
    if len(well_o) != 192 or len(well_e) != 192:
        sys.exit(f"ウェルの 7 塩基の数が 192 ではありません: O {len(well_o)}、E {len(well_e)}")
    if any(int(w) % 2 != 1 for w, _ in well_o.values()) or any(int(w) % 2 != 0 for w, _ in well_e.values()):
        sys.exit("O が奇数、E が偶数のウェルになっていません")
    for lib, pre in RECONSTRUCTED.items():
        if any(x[3] == lib for x in rows):
            sys.exit(f"{lib} は著者の表にあります（作り直さない）")
        for s7, (w, kind) in well_o.items():
            rows.append((SAMPLE[RECONSTRUCTED_POOL], pre + s7, f"{lib[:-2]}_W{w}", lib, kind, "reconstructed_from_reads"))
    got = {x[3] for x in rows}
    if got != libs:
        sys.exit(f"表に無い SoxC のライブラリ: {sorted(libs - got)}")
    by = collections.defaultdict(list)
    for x in rows:
        by[x[0]].append(x)
    for smp, v in by.items():
        if len({x[1] for x in v}) != len(v) or len({x[2] for x in v}) != len(v):
            sys.exit(f"{smp}: バーコードか Well_ID が重なっています")
    wells = {x[2]: x for x in rows}
    missing = cells - set(wells)
    if missing:
        sys.exit(f"バーコードの無い著者の細胞: {len(missing)}")
    if any(wells[c][4] != "Cell" for c in cells):
        sys.exit("空のウェル（NegControl_NoCell）に著者の細胞があります")
    with open(d / "GSE288441_SoxC.barcode_to_well.tsv", "w", encoding="utf-8") as f:
        f.write("sample_id\tcell_barcode\twell_id\tlibrary\twell_kind\tsource\n")
        for x in sorted(rows):
            f.write("\t".join(x) + "\n")
    for smp, v in sorted(by.items()):
        (d / f"GSE288441_{smp}.whitelist.txt").write_text("".join(b + "\n" for b in sorted(x[1] for x in v)), encoding="utf-8")
        cs = sorted(x[1] for x in v if x[2] in cells)
        (d / f"GSE288441_{smp}.author_cells.barcodes.tsv").write_text("".join(b + "\n" for b in cs), encoding="utf-8")
        print(f"{smp}: ウェル {len(v)}、ライブラリ {len({x[3] for x in v})}、著者の細胞 {len(cs)}、"
              f"リードから作ったウェル {sum(x[5] == 'reconstructed_from_reads' for x in v)}")
    print(f"著者の SoxC の細胞 {len(cells)}（全てバーコードあり）")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
