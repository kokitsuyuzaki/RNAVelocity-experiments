"""2つの metrics.json（velocity_batch の出力）を比べる。再実行の結果が前と同じかを確かめるため（README 7節）。

使い方（Python の標準ライブラリだけ）：
    python3 scripts/compare_metrics.py <前の metrics.json> <新しい metrics.json> [--tol 1e-6]

比べるもの（stochastic・dynamical のそれぞれ）：
- velocity 遺伝子の数（n_velocity_genes_used）と細胞の数
- 埋め込みごと・遷移ペアごとの CBDir（score）と境界の細胞の数（n_boundary_cells）
- クラスタごとの ICVCoh（score）と、その単純な平均
差の絶対値が --tol を超えたものに「違う」と印を付け、最後に件数を出す。違いが1つでもあれば終了コード 1。
"""
import argparse
import json
import math
import sys


def num(x):
    return None if x is None or (isinstance(x, float) and math.isnan(x)) else x


def mean(vals):
    vals = [v for v in vals if v is not None]
    return sum(vals) / len(vals) if vals else None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("old")
    p.add_argument("new")
    p.add_argument("--tol", type=float, default=1e-6)
    a = p.parse_args()
    old, new = json.load(open(a.old, encoding="utf-8")), json.load(open(a.new, encoding="utf-8"))
    diffs = 0
    rows = []

    def cmp(label, x, y):
        nonlocal diffs
        x, y = num(x), num(y)
        if x is None and y is None:
            same = True
        elif x is None or y is None:
            same = False
        elif isinstance(x, (int, float)) and isinstance(y, (int, float)):
            same = abs(x - y) <= a.tol
        else:
            same = x == y
        diffs += 0 if same else 1
        rows.append((label, x, y, "" if same else "違う"))

    for model in sorted(set(old["models"]) | set(new["models"])):
        mo, mn = old["models"].get(model, {}), new["models"].get(model, {})
        cmp(f"{model} 細胞", mo.get("n_cells"), mn.get("n_cells"))
        cmp(f"{model} velocity 遺伝子", mo.get("n_velocity_genes_used"), mn.get("n_velocity_genes_used"))
        for emb in sorted(set(mo.get("cbdir", {})) | set(mn.get("cbdir", {}))):
            po = mo.get("cbdir", {}).get(emb, {}).get("per_pair", {})
            pn = mn.get("cbdir", {}).get(emb, {}).get("per_pair", {})
            for pair in list(po) + [k for k in pn if k not in po]:
                cmp(f"{model} CBDir {emb} {pair}", po.get(pair, {}).get("score"), pn.get(pair, {}).get("score"))
                cmp(f"{model} 境界の細胞 {emb} {pair}", po.get(pair, {}).get("n_boundary_cells"),
                    pn.get(pair, {}).get("n_boundary_cells"))
            cmp(f"{model} CBDir {emb} 平均", mean([v.get("score") for v in po.values()]),
                mean([v.get("score") for v in pn.values()]))
        co = mo.get("icvcoh", {}).get("per_cluster", {})
        cn = mn.get("icvcoh", {}).get("per_cluster", {})
        for cl in list(co) + [k for k in cn if k not in co]:
            cmp(f"{model} ICVCoh {cl}", co.get(cl, {}).get("score"), cn.get(cl, {}).get("score"))
        cmp(f"{model} ICVCoh 平均", mean([v.get("score") for v in co.values()]), mean([v.get("score") for v in cn.values()]))

    for label, x, y, mark in rows:
        fx = f"{x:.6f}" if isinstance(x, float) else str(x)
        fy = f"{y:.6f}" if isinstance(y, float) else str(y)
        print(f"{label}\t{fx}\t{fy}\t{mark}")
    print(f"比べた項目 {len(rows)}、違う項目 {diffs}（許す差 {a.tol}）")
    return 1 if diffs else 0


if __name__ == "__main__":
    sys.exit(main())
