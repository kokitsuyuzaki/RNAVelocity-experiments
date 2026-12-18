"""GSE122662（マウス線維芽細胞の初期化、Schiebinger 2019）の細胞型アノテーションの CSV・試料とバーコード → 細胞 ID の表・著者の細胞のバーコードを、
Waddington-OT（wot）のチュートリアルの公開データ（data.zip の中の小さいファイル）から作る。

対象は、選んだライブラリ（既定：serum の D14・D16.5・D18 の C1・C2）の、wot の細胞（著者の細胞セット。cell_days.txt にある細胞）。

入力（https://broadinstitute.github.io/wot/tutorial/ の「Download tutorial input data」の data.zip から取り出したもの。
docs/reports/GSE122662/summary.md 4節）
  - cell_days.txt：id（<ライブラリ>_<バーコード16文字>-1）・day。
  - serum_cell_ids.txt：serum の細胞の id（1行に1つ。Dox の時期〔day 0〜8〕と serum の時期の細胞）。
  - major_cell_sets.gmt：大きい細胞の集合（IPS・Stromal・Neural・Trophoblast・Epithelial）。GMT（名前・説明・細胞 id…）。
  - cell_sets.gmt：大きい集合に MET と細かい集合（神経：RadialGlia・OPC・Astrocyte・Neuron、栄養膜：ProgenitorTropho・SpongioTropho・
    SpiralArteryTrophoGiant）を足したもの。細かい集合は署名の得点の検定で決めたもので、重なりがある（論文の STAR Methods）。
  - fle_coords.txt：id・x・y（力学的レイアウト FLE。全時点・両条件の 251,203 細胞で作られたもの）。
ラベル（cell_set の列）の決め方
  - 大きい集合に1つだけ属す細胞：細かい集合（その大きい集合の中のもの）に1つだけ属せば細かい集合の名前、それ以外は大きい集合の名前。
  - 大きい集合に2つ以上属す細胞：Multiple。どれにも属さない細胞：MET に属せば MET、属さなければ Unassigned。
  - 細かい集合に属すのに、その大きい集合（神経は Neural、栄養膜は Trophoblast）に属さない細胞があれば止める。
出力（<出力のディレクトリ>/ に）
  - GSE122662_<名前>.annotation.csv：1行 = 1細胞（fastq_annotated_input の細胞型アノテーションの CSV）。列は cell（wot の id）、sample（ライブラリ）、day、
    cell_set（ラベル）、major_set（大きい集合。Multiple・MET・Unassigned を含む）、subsets（属す細かい集合を ; でつないだもの）、fle_1、fle_2。
    行の並びはライブラリの順、その中は cell_days.txt の順。
  - GSE122662_<名前>.barcode_to_cell.tsv：sample_id・cell_barcode・cell_id（fastq_annotated_input の cell_id_map）。
  - GSE122662_<ライブラリ>.author_cells.barcodes.tsv：ライブラリごとの著者の細胞のバーコード（16文字。fastq_input.cell_set）。
  細胞 id の形が合わない・重複・serum でない・FLE の座標の欠け・1つのライブラリに2つの day があれば止める。

使い方（リポジトリの最上位で。pandas を使うので scvelo イメージで動かす。解析の計算ではなく表の整形）
  docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rnavelocity/scvelo:scvelo0.3.4-11 \\
    python -I scripts/gse122662_annotation.py local/inputs/GSE122662/wot \\
      D14_serum_C1,D14_serum_C2,D16.5_serum_C1,D16.5_serum_C2,D18_serum_C1,D18_serum_C2 serum_late local/inputs/GSE122662
"""

import re
import sys
from pathlib import Path

import pandas as pd

MAJOR = ["IPS", "Stromal", "Epithelial", "Trophoblast", "Neural"]
SUBSETS = {"Neural": ["RadialGlia", "OPC", "Astrocyte", "Neuron"],
           "Trophoblast": ["ProgenitorTropho", "SpongioTropho", "SpiralArteryTrophoGiant"]}


def read_gmt(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        x = line.split("\t")
        if x[0] in out:
            sys.exit(f"{path}: 集合 {x[0]} が2回あります")
        out[x[0]] = set(c for c in x[2:] if c)
    return out


def label_of(cell, major_sets, all_sets):
    """(ラベル, 大きい集合, 細かい集合の並び)。"""
    majors = [m for m in MAJOR if cell in major_sets[m]]
    subs = [s for ss in SUBSETS.values() for s in ss if cell in all_sets[s]]
    for m, ss in SUBSETS.items():
        if any(s in subs for s in ss) and m not in majors:
            sys.exit(f"{cell}: 細かい集合 {subs} に属すのに、大きい集合 {m} に属していません")
    if len(majors) > 1:
        return "Multiple", "Multiple", subs
    if not majors:
        major = "MET" if cell in all_sets["MET"] else "Unassigned"
        return major, major, subs
    major = majors[0]
    inner = [s for s in SUBSETS.get(major, []) if s in subs]
    return (inner[0] if len(inner) == 1 else major), major, subs


def make_annotation(wot_dir, libraries):
    """アノテーションの表（DataFrame）、バーコード → 細胞 ID の表、ライブラリごとのバーコードを返す。合わないところがあれば SystemExit。"""
    w = Path(wot_dir)
    days = pd.read_csv(w / "cell_days.txt", sep="\t", dtype={"id": str, "day": str})
    if list(days.columns) != ["id", "day"]:
        sys.exit(f"cell_days.txt の列が id・day ではありません: {list(days.columns)}")
    if days["id"].duplicated().any():
        sys.exit("cell_days.txt の id に重複があります")
    serum = set(Path(w / "serum_cell_ids.txt").read_text().split())
    fle = pd.read_csv(w / "fle_coords.txt", sep="\t", dtype={"id": str})
    if list(fle.columns) != ["id", "x", "y"]:
        sys.exit(f"fle_coords.txt の列が id・x・y ではありません: {list(fle.columns)}")
    if fle["id"].duplicated().any():
        sys.exit("fle_coords.txt の id に重複があります")
    fle = fle.set_index("id")
    major_sets = read_gmt(w / "major_cell_sets.gmt")
    all_sets = read_gmt(w / "cell_sets.gmt")
    for m in MAJOR:
        if m not in major_sets:
            sys.exit(f"major_cell_sets.gmt に {m} がありません")
        if all_sets.get(m) != major_sets[m]:
            sys.exit(f"cell_sets.gmt の {m} が major_cell_sets.gmt と違います")
    for s in ["MET"] + [s for ss in SUBSETS.values() for s in ss]:
        if s not in all_sets:
            sys.exit(f"cell_sets.gmt に {s} がありません")
    if len(set(libraries)) != len(libraries):
        sys.exit(f"ライブラリに重複があります: {libraries}")

    rows, maps, barcodes = [], [], {}
    for lib in libraries:
        pat = re.compile(rf"^{re.escape(lib)}_([ACGT]{{16}})-1$")
        sub = days[days["id"].str.startswith(lib + "_")]
        sub = sub[sub["id"].map(lambda s: s.rsplit("_", 1)[0] == lib)]
        if sub.empty:
            sys.exit(f"cell_days.txt に {lib} の細胞がありません")
        bc = sub["id"].map(lambda s: (pat.match(s) or [None, None])[1])
        if bc.isna().any():
            sys.exit(f"{lib}: 細胞 id が {lib}_<バーコード16文字>-1 の形でない行があります（例: {sub.loc[bc.isna(), 'id'].tolist()[:3]}）")
        if bc.duplicated().any():
            sys.exit(f"{lib}: バーコードに重複があります")
        if sub["day"].nunique() != 1:
            sys.exit(f"{lib}: day が1つではありません: {sorted(sub['day'].unique())}")
        not_serum = ~sub["id"].isin(serum)
        if not_serum.any():
            sys.exit(f"{lib}: serum_cell_ids.txt に無い細胞が {int(not_serum.sum())} 個あります")
        lack = ~sub["id"].isin(fle.index)
        if lack.any():
            sys.exit(f"{lib}: FLE の座標が無い細胞が {int(lack.sum())} 個あります（例: {sub.loc[lack, 'id'].tolist()[:3]}）")
        for cid, day, b in zip(sub["id"], sub["day"], bc):
            label, major, subs = label_of(cid, major_sets, all_sets)
            rows.append({"cell": cid, "sample": lib, "day": day, "cell_set": label, "major_set": major,
                         "subsets": ";".join(subs), "fle_1": fle.at[cid, "x"], "fle_2": fle.at[cid, "y"]})
            maps.append({"sample_id": lib, "cell_barcode": b, "cell_id": cid})
        barcodes[lib] = bc.tolist()
    return pd.DataFrame(rows), pd.DataFrame(maps), barcodes


def main(wot_dir, libraries, name, out_dir):
    out = Path(out_dir)
    libs = [x for x in libraries.split(",") if x]
    a, m, bcs = make_annotation(wot_dir, libs)
    prefix = f"GSE122662_{name}"
    a.to_csv(out / f"{prefix}.annotation.csv", index=False)
    m.to_csv(out / f"{prefix}.barcode_to_cell.tsv", sep="\t", index=False)
    for lib, bc in bcs.items():
        (out / f"GSE122662_{lib}.author_cells.barcodes.tsv").write_text("".join(b + "\n" for b in bc))
    print(f"{out / (prefix + '.annotation.csv')}: {len(a)} 細胞、列 {list(a.columns)}")
    print(pd.crosstab(a["cell_set"], a["day"], margins=True).to_string())
    print(pd.crosstab(a["cell_set"], a["sample"]).to_string())


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit("使い方: python scripts/gse122662_annotation.py <wot の data のディレクトリ> <ライブラリ,ライブラリ,...> <名前> <出力のディレクトリ>")
    main(*sys.argv[1:])
