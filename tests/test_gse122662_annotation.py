"""scripts/gse122662_annotation.py の単体テスト（合成の wot の表で。unittest）。

選んだライブラリの細胞型アノテーションの CSV・試料とバーコード → 細胞 ID の表・ライブラリごとのバーコードができること、
ラベルの決め方（細かい集合に1つだけ属せばその名前、重なれば大きい集合の名前、Multiple・MET・Unassigned）、
形の合わない表で止まることを確かめる。pandas を使うので scvelo イメージで実行する。
"""

import importlib.util
import os
import tempfile
import unittest
from pathlib import Path

import pandas as pd

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "gse122662_annotation.py"
spec = importlib.util.spec_from_file_location("gse122662_annotation", SCRIPT)
G = importlib.util.module_from_spec(spec)
spec.loader.exec_module(G)

B = ["AAACCTGAGTATCTCG", "AAACCTGCAAGCGAGT", "AAACCTGGTCTCTTAT", "TTTGTCATCTTGCATT", "GGGGGGGGGGGGGGGG",
     "CCCCCCCCCCCCCCCC", "ACGTACGTACGTACGT", "TGCATGCATGCATGCA"]
L1, L2 = "D14_serum_C1", "D16.5_serum_C2"


def cid(lib, i):
    return f"{lib}_{B[i]}-1"


def base_sets():
    """細胞ごとの所属（期待するラベル）。"""
    return {
        cid(L1, 0): (["Neural"], ["RadialGlia"], "RadialGlia"),
        cid(L1, 1): (["Neural"], ["RadialGlia", "OPC"], "Neural"),        # 細かい集合が重なる → 大きい集合の名前
        cid(L1, 2): (["Trophoblast"], ["SpongioTropho"], "SpongioTropho"),
        cid(L1, 3): (["Stromal", "Trophoblast"], [], "Multiple"),
        cid(L2, 4): ([], ["MET"], "MET"),
        cid(L2, 5): ([], [], "Unassigned"),
        cid(L2, 6): (["IPS"], [], "IPS"),
        cid(L2, 7): (["Neural"], [], "Neural"),
    }


def write_inputs(d, sets=None, days=None, serum_drop=(), fle_drop=(), extra_days=()):
    sets = base_sets() if sets is None else sets
    if days is None:
        days = [(c, "14" if c.startswith(L1) else "16.5") for c in sets]
    days = list(days) + list(extra_days) + [("D0_Dox_C1_ACACACACACACACAC-1", "0")]
    pd.DataFrame(days, columns=["id", "day"]).to_csv(os.path.join(d, "cell_days.txt"), sep="\t", index=False)
    Path(d, "serum_cell_ids.txt").write_text("".join(c + "\n" for c, _ in days if c not in serum_drop))
    pd.DataFrame([(c, 1.5 * i, -2.0 * i) for i, (c, _) in enumerate(days) if c not in fle_drop],
                 columns=["id", "x", "y"]).to_csv(os.path.join(d, "fle_coords.txt"), sep="\t", index=False)
    members = {}
    for c, (maj, sub, _) in sets.items():
        for n in maj + sub:
            members.setdefault(n, []).append(c)
    names_major = G.MAJOR
    names_all = G.MAJOR + ["MET"] + [s for ss in G.SUBSETS.values() for s in ss]
    for fn, names in (("major_cell_sets.gmt", names_major), ("cell_sets.gmt", names_all)):
        Path(d, fn).write_text("".join("\t".join([n, "-"] + members.get(n, [])) + "\n" for n in names))


class TestGse122662Annotation(unittest.TestCase):
    def test_outputs(self):
        with tempfile.TemporaryDirectory() as d:
            write_inputs(d)
            G.main(d, f"{L1},{L2}", "syn", d)
            a = pd.read_csv(os.path.join(d, "GSE122662_syn.annotation.csv"), dtype=str, keep_default_na=False)
            self.assertEqual(list(a.columns), ["cell", "sample", "day", "cell_set", "major_set", "subsets", "fle_1", "fle_2"])
            exp = base_sets()
            self.assertEqual(a["cell"].tolist(), list(exp))
            self.assertEqual(a["cell_set"].tolist(), [v[2] for v in exp.values()])
            self.assertEqual(a["major_set"].tolist(), ["Neural", "Neural", "Trophoblast", "Multiple", "MET", "Unassigned", "IPS", "Neural"])
            self.assertEqual(a["subsets"][1], "RadialGlia;OPC")
            self.assertEqual(a["sample"].tolist(), [L1] * 4 + [L2] * 4)
            self.assertEqual(a["day"].tolist(), ["14"] * 4 + ["16.5"] * 4)
            # FLE は細胞 id で対応づく（3行目の細胞は fle の表の3行目）
            self.assertAlmostEqual(float(a["fle_1"][2]), 3.0)
            self.assertAlmostEqual(float(a["fle_2"][2]), -4.0)
            m = pd.read_csv(os.path.join(d, "GSE122662_syn.barcode_to_cell.tsv"), sep="\t", dtype=str)
            self.assertEqual(list(m.columns), ["sample_id", "cell_barcode", "cell_id"])
            self.assertEqual(m["cell_id"].tolist(), list(exp))
            self.assertEqual(m["cell_barcode"].tolist(), B)
            self.assertEqual(Path(d, f"GSE122662_{L1}.author_cells.barcodes.tsv").read_text().split(), B[:4])
            self.assertEqual(Path(d, f"GSE122662_{L2}.author_cells.barcodes.tsv").read_text().split(), B[4:])

    def test_stops(self):
        sets = base_sets()
        bad_sub = dict(sets)
        bad_sub[cid(L1, 0)] = (["IPS"], ["RadialGlia"], "")
        cases = {
            "細胞 id の形": dict(extra_days=[(f"{L1}_ACGT-1", "14")]),
            "2つの day": dict(days=[(c, "14" if c != cid(L1, 1) else "14.5") for c in sets]),
            "serum でない": dict(serum_drop=[cid(L2, 4)]),
            "FLE の欠け": dict(fle_drop=[cid(L1, 2)]),
            "細かい集合と大きい集合が合わない": dict(sets=bad_sub),
        }
        for name, kw in cases.items():
            with self.subTest(name), tempfile.TemporaryDirectory() as d:
                write_inputs(d, **kw)
                with self.assertRaises(SystemExit):
                    G.make_annotation(d, [L1, L2])
        with self.subTest("ライブラリが無い"), tempfile.TemporaryDirectory() as d:
            write_inputs(d)
            with self.assertRaises(SystemExit):
                G.make_annotation(d, [L1, "D18_serum_C1"])
        with self.subTest("ライブラリの重複"), tempfile.TemporaryDirectory() as d:
            write_inputs(d)
            with self.assertRaises(SystemExit):
                G.make_annotation(d, [L1, L1])


if __name__ == "__main__":
    unittest.main()
