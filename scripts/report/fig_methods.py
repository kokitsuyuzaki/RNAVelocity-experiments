#!/usr/bin/env python3
"""報告書の評価の指標と判定の基準の模式図（図1・図2）と、10の解析の指標を並べた図（図22）を描く（docs/report/report.md）。

- 図1（3.3 節）：境界の細胞・CBDir・ICVCoh の模式図。データの値は使わない（説明のための絵）
- 図2（3.4 節）：遷移ペアから整合の判定までの流れ図
- 図22（6.3 節）：(a) ICVCoh の平均（2つのモデル）、(b)(c) 遷移ペアごとの CBDir（stochastic・dynamical）。
  判断に使う遷移ペア（caution なし・境界の細胞 20 以上）と、使わない遷移ペアを色で分ける

図22 の値は手で書かず、各データの metrics.json（docs/reports/）の主な埋め込み（role が primary）から読む。
次のどれかが合わないときは、図を作らずに止まる（終わりの状態 1）。
- ICVCoh の平均（小数第3位）が docs/report/figures/unspliced_vs_velocity.tsv（表6-2 と同じ値）と合う
- 遷移ペアの数・順・境界の細胞・CBDir（表に書いた桁）が report.md の表6-3・表6-4 と合う
- 判断に使う遷移ペアの数が report.md の表3-2 と合う
- 境界の細胞の目安（20）が report.md の 3.3 節と合う

日本語のフォント（Noto Sans CJK JP）が要るので、report イメージで動かす（scripts/build_report.sh が PDF・Word を作る前に動かす）。
出力：docs/report/figures/fig_method_cbdir.png、fig_method_judge.png、fig_metrics_all.png
"""
import csv
import json
import math
import os
import re
import sys

REPORT = "docs/report/report.md"
UNSPLICED = "docs/report/figures/unspliced_vs_velocity.tsv"
OUTDIR = "docs/report/figures"
MIN_BOUNDARY = 20

# 10の解析：表の名前（表6-3・表6-4 のデータの列の先頭）、図の短い名前（概要図・表3-1 と同じ）、metrics.json、unspliced_vs_velocity.tsv の stage
ANALYSES = [
    ("膵臓 A", "マウス膵臓（練習 A）", "docs/reports/GSE132188/GSE132188.metrics.json", "GSE132188", "practice_A"),
    ("膵臓 B", "マウス膵臓（練習 B）", "docs/reports/GSE132188/practiceB/GSE132188_B.metrics.json", "GSE132188", "practice_B"),
    ("歯状回", "マウス歯状回（練習 A）", "docs/reports/GSE95315/GSE95315.metrics.json", "GSE95315", "practice_A"),
    ("プラナリア", "プラナリア（練習 A）", "docs/reports/GSE103633/GSE103633.metrics.json", "GSE103633", "practice_A"),
    ("GSE98664", "マウス ES 細胞", "docs/reports/GSE98664/GSE98664_TC.metrics.json", "GSE98664", "production_1"),
    ("GSE229578", "ヒト胚モデル", "docs/reports/GSE229578/GSE229578_SEM.metrics.json", "GSE229578", "production_2"),
    ("GSE122662", "マウス初期化", "docs/reports/GSE122662/GSE122662_serum_late.metrics.json", "GSE122662", "production_2b"),
    ("GSE288441", "イソギンチャク成体", "docs/reports/GSE288441/GSE288441_SoxC.metrics.json", "GSE288441", "production_3"),
    ("GSE146736", "住血吸虫", "docs/reports/GSE146736/GSE146736_Female3.metrics.json", "GSE146736", "production_4"),
    ("GSE200198", "イソギンチャク幼生", "docs/reports/GSE200198/GSE200198_planula2d.metrics.json", "GSE200198", "production_4b"),
]
# 表3-2 の「解析」の列の名前
T32_NAME = {"膵臓 A": "膵臓（練習 A）", "膵臓 B": "膵臓（練習 B）", "歯状回": "歯状回（練習 A）", "プラナリア": "プラナリア（scVelo での試行）"}
MODELS = ("stochastic", "dynamical")

problems = []


def need(cond, msg):
    if not cond:
        problems.append(msg)
    return cond


report = open(REPORT, encoding="utf-8").read()


def table_after(caption_prefix):
    m = re.search(r"^" + re.escape(caption_prefix) + r".*?\n\n((?:\|.*\n)+)", report, re.M)
    if not need(m is not None, f"{REPORT} に「{caption_prefix}」の表がありません"):
        return []
    rows = [[c.strip() for c in l.strip().strip("|").split("|")] for l in m.group(1).splitlines()]
    return rows[2:]   # 見出しと区切りの行を除く


def num(s):
    s = s.replace("−", "-").strip()
    return None if s == "測れない" else float(s)


# ---------------------------------------------------------------- 材料を読む
with open(UNSPLICED, encoding="utf-8") as f:
    uns = {(r["geo"], r["stage"]): r for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t")}

need(f"境界の細胞が {MIN_BOUNDARY} 未満の遷移ペアは" in report, f"{REPORT} の 3.3 節に境界の細胞の目安（{MIN_BOUNDARY}）が見つかりません")
t63 = table_after("表6-3")
t64 = table_after("表6-4")
t32 = table_after("表3-2")
rows_by_data = {}
for r in t63 + t64:
    key = next((a[0] for a in ANALYSES if a[0] in r[0]), None)   # 「膵臓 A」や「マウス ES 細胞 GSE98664」
    if need(key is not None, f"表6-3・6-4 のデータの名前が読めません：{r[0]}"):
        rows_by_data.setdefault(key, []).append(r)

data = []
for key, short, path, geo, stage in ANALYSES:
    d = json.load(open(path, encoding="utf-8"))
    item = {"key": key, "short": short, "icv": {}, "pairs": []}
    u = uns.get((geo, stage))
    need(u is not None, f"{UNSPLICED} に {geo} {stage} がありません")
    per_model = {}
    for mdl in MODELS:
        m = d["models"][mdl]
        prim = [v for v in m["cbdir"].values() if v.get("role") == "primary"]
        need(len(prim) == 1, f"{path} の {mdl} に主な埋め込みが1つではありません")
        per_model[mdl] = list(prim[0]["per_pair"].values()) if prim else []
        icv = m["icvcoh"]["mean"]
        item["icv"][mdl] = icv
        if u:
            col = "icv_sto" if mdl == "stochastic" else "icv_dyn"
            need(f"{icv:.3f}" == u[col], f"{key} の ICVCoh の平均 {icv:.3f}（{mdl}）が {UNSPLICED} の {u[col]} と合いません")
    ps, pd_ = per_model["stochastic"], per_model["dynamical"]
    need(len(ps) == len(pd_), f"{key} の遷移ペアの数がモデルで違います")
    trows = rows_by_data.get(key, [])
    need(len(trows) == len(ps), f"{key} の遷移ペアの数 {len(ps)} が表6-3・6-4 の {len(trows)} 行と合いません")
    for k, (a, b) in enumerate(zip(ps, pd_)):
        need(a["n_boundary_cells"] == b["n_boundary_cells"] and a["caution"] == b["caution"], f"{key} の {k + 1} 番目の遷移ペアがモデルで食い違います")
        pair = {"label": f"{a['source']} → {a['target']}", "nb": a["n_boundary_cells"], "caution": bool(a["caution"]),
                "stochastic": a["score"], "dynamical": b["score"]}
        pair["used"] = (not pair["caution"]) and pair["nb"] >= MIN_BOUNDARY
        if k < len(trows):
            r = trows[k]
            need(("（c）" in r[1]) == pair["caution"], f"{key} の {pair['label']} の caution の印が表と合いません")
            need(int(r[3].replace(",", "")) == pair["nb"], f"{key} の {pair['label']} の境界の細胞 {pair['nb']} が表の {r[3]} と合いません")
            for mdl, cell in zip(MODELS, (r[4], r[5])):
                v, tv = pair[mdl], num(cell)
                if v is None or tv is None:
                    need(v is None and tv is None, f"{key} の {pair['label']} の {mdl} が表の {cell} と合いません")
                    continue
                nd = len(cell.split(".")[1]) if "." in cell else 0
                need(abs(round(v, nd) - tv) < 1e-9, f"{key} の {pair['label']} の {mdl} {v:.4f} が表の {cell} と合いません")
        item["pairs"].append(pair)
    n_used = sum(p["used"] for p in item["pairs"])
    t = [r for r in t32 if T32_NAME.get(key, key) in r[0]]
    if need(len(t) == 1, f"表3-2 に {key} の行が1つではありません"):
        need(int(t[0][1]) == n_used, f"{key} の判断に使う遷移ペアの数 {n_used} が表3-2 の {t[0][1]} と合いません")
    data.append(item)

if problems:
    print("材料が合わないので、図を作らずに止めます：", file=sys.stderr)
    for p in problems:
        print("  - " + p, file=sys.stderr)
    sys.exit(1)

# ---------------------------------------------------------------- 描く
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager as fm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Arc, Ellipse, FancyBboxPatch  # noqa: E402

for f in fm.findSystemFonts():
    if os.path.basename(f) in ("NotoSansCJK-Regular.ttc", "NotoSansCJK-Bold.ttc"):
        fm.fontManager.addfont(f)
if "Noto Sans CJK JP" not in {f.name for f in fm.fontManager.ttflist}:
    sys.exit("日本語のフォント（Noto Sans CJK JP）がありません。report イメージで動かしてください")
plt.rcParams["font.family"] = "Noto Sans CJK JP"

INK, SUB, LINE, GRID = "#222", "#555", "#cfcfd8", "#e6e6e6"
CA, CAbg, CB, CBbg = "#3d6fb6", "#e8f0fa", "#c4772b", "#fbf0e4"   # クラスタ A・B（概要図と同じ色）
ACC, ACCbg, GR, GRbg = "#5b4bd0", "#efedfb", "#7a7a86", "#f1f1f4"
OK_C, PART_C, NG_C = "#1f7a4d", "#c98a12", "#7a7a86"
STO, DYN = "#257de0", "#f47230"   # 2つのモデル（図21 と同じ）
USED, UNUSED = "#5b4bd0", "#b4b4bf"
W, DPI = 7.2, 250


def save(fig, fname):
    fig.savefig(os.path.join(OUTDIR, fname), dpi=DPI, metadata={"Software": None})
    plt.close(fig)
    print(f"{OUTDIR}/{fname}")


def rbox(ax, x, y, w, h, fc, ec, lw=1.0, r=0.012, ls="-"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw, ls=ls))


def arr(ax, x1, y1, x2, y2, c=INK, lw=1.4, ms=10, ls="-"):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="-|>", color=c, lw=lw, mutation_scale=ms, linestyle=ls, shrinkA=0, shrinkB=0))


# ---------- 図1 CBDir・ICVCoh の模式図
fig = plt.figure(figsize=(W, 6.4), dpi=DPI)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 1)
ax.set_ylim(0, 6.4 / W)
ax.axis("off")
H = 6.4 / W
ax.text(0.02, H - 0.03, "(a) 境界の細胞と CBDir（境界での向きの正しさ。埋め込みの上で計算）", fontsize=10.5, weight="bold", color=INK, va="top")
# 2つのクラスタ（決まった配置。説明のための絵で、データではない）
cy = H - 0.30
ax.add_patch(Ellipse((0.20, cy), 0.30, 0.30, fc=CAbg, ec=CA, lw=1.0))
ax.add_patch(Ellipse((0.50, cy), 0.26, 0.28, fc=CBbg, ec=CB, lw=1.0))
ax.text(0.20, cy + 0.175, "クラスタ A（起点）", ha="center", fontsize=9, color=CA, weight="bold")
ax.text(0.50, cy + 0.175, "クラスタ B（終点）", ha="center", fontsize=9, color=CB, weight="bold")
pa = [(0.10, cy + 0.06), (0.13, cy - 0.05), (0.17, cy + 0.02), (0.20, cy + 0.09), (0.21, cy - 0.08), (0.24, cy - 0.01),
      (0.15, cy - 0.10), (0.27, cy + 0.07), (0.30, cy - 0.06), (0.31, cy + 0.02)]
pb = [(0.41, cy + 0.07), (0.43, cy - 0.03), (0.47, cy + 0.03), (0.50, cy - 0.08), (0.52, cy + 0.08), (0.55, cy),
      (0.58, cy - 0.05), (0.46, cy - 0.10), (0.56, cy + 0.10)]
boundary = {7, 8, 9}
for k, (x, y) in enumerate(pa):
    ax.plot(x, y, "o", ms=6, color=CA, zorder=3)
    if k in boundary:
        ax.plot(x, y, "o", ms=12, mfc="none", mec=INK, mew=1.1, zorder=4)
for x, y in pb:
    ax.plot(x, y, "o", ms=6, color=CB, zorder=3)
# 境界の細胞 c と、近傍の B の細胞への向き、velocity の矢印
c = pa[9]
nbs = [pb[0], pb[1], pb[2]]
for x, y in nbs:
    ax.plot([c[0], x], [c[1], y], color=CB, lw=1.0, ls=(0, (3, 2)), zorder=2)
v = (0.075, 0.035)
arr(ax, c[0], c[1], c[0] + v[0], c[1] + v[1], c=ACC, lw=2.0, ms=12)
ang_v = math.degrees(math.atan2(v[1], v[0]))
d = (nbs[1][0] - c[0], nbs[1][1] - c[1])
ang_d = math.degrees(math.atan2(d[1], d[0]))
ax.add_patch(Arc(c, 0.07, 0.07, theta1=min(ang_v, ang_d), theta2=max(ang_v, ang_d), color=INK, lw=0.9))
ax.text(c[0] + 0.043, c[1] - 0.004, "θ", fontsize=9, color=INK, va="center")
ax.annotate("velocity の矢印 v(c)", xy=(c[0] + v[0] * 0.8, c[1] + v[1] * 0.8), xytext=(0.34, cy + 0.215), fontsize=8, color=ACC,
            arrowprops=dict(arrowstyle="-", color=ACC, lw=0.7))
ax.annotate("近傍の B の細胞への向き\nx(c′) − x(c)", xy=(0.40, cy - 0.02), xytext=(0.36, cy - 0.215), fontsize=8, color=CB,
            arrowprops=dict(arrowstyle="-", color=CB, lw=0.7))
ax.annotate("境界の細胞：A の細胞のうち、\n近傍（kNN）に B の細胞を持つもの", xy=(pa[8][0], pa[8][1] - 0.012), xytext=(0.03, cy - 0.235),
            fontsize=8, color=INK, arrowprops=dict(arrowstyle="-", color=INK, lw=0.7))
# 右：cos θ の読み方
rx = 0.66
rbox(ax, rx, cy - 0.22, 0.32, 0.43, GRbg, LINE, 0.9)
ax.text(rx + 0.015, cy + 0.185, "境界の細胞の cos θ の平均", fontsize=8.5, weight="bold", color=INK, va="center")
ex = [("+1", "B の方へ\n（既知の向き）", 0), ("0", "B と関係の\n無い向き", 90), ("−1", "B から離れる\n（逆向き）", 180)]
for k, (val, txt, deg) in enumerate(ex):
    yy = cy + 0.10 - k * 0.11
    x0 = rx + 0.065
    ax.plot(x0, yy, "o", ms=6, color=CA)
    ax.plot(x0 + 0.075, yy, "o", ms=6, color=CB)
    ax.plot([x0, x0 + 0.075], [yy, yy], color=CB, lw=0.9, ls=(0, (3, 2)))
    th = math.radians(deg)
    arr(ax, x0, yy, x0 + 0.05 * math.cos(th), yy + 0.05 * math.sin(th), c=ACC, lw=1.8, ms=10)
    ax.text(rx + 0.17, yy, val, fontsize=11, weight="bold", color=INK, va="center", ha="center")
    ax.text(rx + 0.20, yy, txt, fontsize=7.8, color=SUB, va="center", linespacing=1.3)
ax.text(rx + 0.015, cy - 0.195, "遷移ペアの値＝境界の細胞の平均（−1〜1）。\n境界の細胞が 20 未満なら判断に使わない", fontsize=7.6, color=SUB, va="center",
        linespacing=1.35)
# (b) ICVCoh
ax.plot([0.02, 0.98], [cy - 0.29, cy - 0.29], color=LINE, lw=0.8)
ax.text(0.02, cy - 0.31, "(b) ICVCoh（クラスタの中の向きのそろい方。高次元〔遺伝子ごと〕で計算）", fontsize=10.5, weight="bold", color=INK, va="top")
by = cy - 0.475
rnd = [10, 200, 75, 300, 150, 250, 20, 120, 330, 60, 280, 180]
for j, (title, sub, angs) in enumerate([("高い（1 に近い）", "同じクラスタの近傍どうしで、\n矢印の向きがそろう", [25 + (k % 3 - 1) * 6 for k in range(12)]),
                                        ("低い（0 に近い）", "矢印の向きがばらばら", rnd)]):
    x0 = 0.05 + j * 0.31
    ax.add_patch(Ellipse((x0 + 0.12, by), 0.24, 0.17, fc=CAbg, ec=CA, lw=1.0))
    pts = [(x0 + 0.04 + (k % 4) * 0.05, by - 0.05 + (k // 4) * 0.05) for k in range(12)]
    for (x, y), a in zip(pts, angs):
        ax.plot(x, y, "o", ms=4.5, color=CA, zorder=3)
        arr(ax, x, y, x + 0.032 * math.cos(math.radians(a)), y + 0.032 * math.sin(math.radians(a)), c=ACC, lw=1.3, ms=7)
    ax.text(x0 + 0.12, by + 0.115, title, ha="center", fontsize=9, weight="bold", color=INK)
    ax.text(x0 + 0.12, by - 0.125, sub, ha="center", va="top", fontsize=7.8, color=SUB, linespacing=1.35)
rbox(ax, 0.66, by - 0.095, 0.32, 0.20, GRbg, LINE, 0.9)
ax.text(0.675, by - 0.015, "細胞ごとに、同じクラスタの近傍との\nvelocity の cos を平均し、\nクラスタの中で平均したもの。\n\n"
        "向きが既知の方向と合うかは\n示さない（そろって逆を向いても高い）", fontsize=7.8, color=INK, va="center", linespacing=1.4)
save(fig, "fig_method_cbdir.png")

# ---------- 図2 判定の流れ
fig = plt.figure(figsize=(W, 6.6), dpi=DPI)
ax = fig.add_axes([0, 0, 1, 1])
H = 6.6 / W
ax.set_xlim(0, 1)
ax.set_ylim(0, H)
ax.axis("off")
ax.text(0.02, H - 0.025, "遷移ペアごと（3.3 節の CBDir を使う）", fontsize=10.5, weight="bold", color=INK, va="top")
y1 = H - 0.15
rbox(ax, 0.02, y1 - 0.045, 0.22, 0.09, GRbg, GR)
ax.text(0.13, y1 + 0.012, "遷移ペア A → B", ha="center", va="center", fontsize=9, weight="bold", color=INK)
ax.text(0.13, y1 - 0.022, "既知の分化の向き", ha="center", va="center", fontsize=7.6, color=SUB)
checks = [("論文・図に\n向きの根拠がある", 0.30), ("caution の\n印が無い", 0.49), ("境界の細胞が\n20 以上", 0.68)]
for t, x in checks:
    rbox(ax, x, y1 - 0.045, 0.15, 0.09, ACCbg, ACC)
    ax.text(x + 0.075, y1, t, ha="center", va="center", fontsize=8.2, color=INK, linespacing=1.3)
arr(ax, 0.24, y1, 0.30, y1, c=SUB)
arr(ax, 0.45, y1, 0.49, y1, c=SUB)
arr(ax, 0.64, y1, 0.68, y1, c=SUB)
arr(ax, 0.83, y1, 0.87, y1, c=SUB)
ax.text(0.85, y1 + 0.012, "はい", fontsize=7, color=SUB, ha="center")
rbox(ax, 0.87, y1 - 0.06, 0.12, 0.12, "white", ACC, 1.6)
ax.text(0.93, y1, "判断に使う\n遷移ペア", ha="center", va="center", fontsize=8.6, weight="bold", color=ACC, linespacing=1.3)
# 使わない側
yn = y1 - 0.16
rbox(ax, 0.30, yn - 0.045, 0.53, 0.09, "white", GR, 0.9, ls="--")
ax.text(0.565, yn, "1つでも満たさない → 判断に使わない（参考として書く）。\nはっきり逆向きなら「他の結果との矛盾」に数える",
        ha="center", va="center", fontsize=7.6, color=SUB, linespacing=1.4)
for _, x in checks:
    arr(ax, x + 0.075, y1 - 0.045, x + 0.075, yn + 0.04, c=GR, lw=0.9, ms=7)
# 合うか
y2 = yn - 0.15
rbox(ax, 0.62, y2 - 0.05, 0.37, 0.10, ACCbg, ACC)
ax.text(0.805, y2, "両モデル（stochastic・dynamical）で\nCBDir が正か", ha="center", va="center", fontsize=8.4, color=INK, linespacing=1.3)
arr(ax, 0.93, y1 - 0.06, 0.93, y2 + 0.05, c=SUB)
rbox(ax, 0.30, y2 + 0.01, 0.24, 0.07, "white", OK_C, 1.3)
ax.text(0.42, y2 + 0.045, "合う", ha="center", va="center", fontsize=9, weight="bold", color=OK_C)
rbox(ax, 0.30, y2 - 0.09, 0.24, 0.08, "white", NG_C, 1.3)
ax.text(0.42, y2 - 0.05, "合わない（両モデルで負、または\nモデルで符号が分かれる）", ha="center", va="center", fontsize=7.6, color=INK, linespacing=1.3)
arr(ax, 0.62, y2 + 0.045, 0.54, y2 + 0.045, c=OK_C)
ax.text(0.58, y2 + 0.058, "はい", fontsize=7, color=OK_C, ha="center")
arr(ax, 0.62, y2 - 0.05, 0.54, y2 - 0.05, c=NG_C)
ax.text(0.58, y2 - 0.037, "いいえ", fontsize=7, color=NG_C, ha="center")
# データごと
ax.plot([0.02, 0.98], [y2 - 0.115, y2 - 0.115], color=LINE, lw=0.8)
ax.text(0.02, y2 - 0.13, "データごと（判断に使う遷移ペアの結果と、流線・latent time を合わせる）", fontsize=10.5, weight="bold", color=INK, va="top")
y3 = y2 - 0.30
cards = [("おおむね整合", OK_C, "判断に使う遷移ペアが 2 つ以上あり、\nすべて合う。latent time など\n他の結果とも矛盾しない"),
         ("部分的に整合", PART_C, "判断に使う遷移ペアの一部が\n合わない。または 1 つ以下だが、\n流線・latent time で一部が合う"),
         ("判断できない", NG_C, "判断に使う遷移ペアが無く、\nほかの結果でも決められない")]
for k, (t, col, s) in enumerate(cards):
    x = 0.02 + k * 0.33
    rbox(ax, x, y3 - 0.10, 0.30, 0.22, "white", col, 1.5)
    ax.plot(x + 0.03, y3 + 0.075, "o", ms=10, color=col)
    ax.text(x + 0.055, y3 + 0.075, t, fontsize=10, weight="bold", color=INK, va="center")
    ax.text(x + 0.02, y3 + 0.03, s, fontsize=7.8, color=SUB, va="top", linespacing=1.4)
ax.text(0.02, 0.012, "練習の図の再現（「おおむね再現」など）と、velocyto.py による論文結果の再現（「部分的に再現」）は、この判定とは別の軸で書く。",
        fontsize=7.2, color=SUB)
save(fig, "fig_method_judge.png")

# ---------- 図22 10の解析の ICVCoh の平均と、遷移ペアごとの CBDir
n = len(data)
fig, axes = plt.subplots(1, 3, figsize=(W, 5.4), dpi=DPI, sharey=True, gridspec_kw=dict(width_ratios=[1.0, 1.25, 1.25], wspace=0.08))
fig.subplots_adjust(left=0.215, right=0.985, top=0.86, bottom=0.17)
ys = list(range(n))[::-1]
a0 = axes[0]
for y, it in zip(ys, data):
    a0.barh(y + 0.19, it["icv"]["stochastic"], height=0.36, color=STO)
    a0.barh(y - 0.19, it["icv"]["dynamical"], height=0.36, color=DYN)
a0.set_xlim(0, 1)
a0.set_yticks(ys)
a0.set_yticklabels([it["short"] for it in data], fontsize=7.6)
a0.set_title("(a) ICVCoh の平均", loc="left", fontsize=9, color=INK)
a0.set_xlabel("ICVCoh", fontsize=7.5, color=SUB)
for k, mdl in enumerate(MODELS):
    ax = axes[k + 1]
    ax.axvline(0, color="#9e9e9e", lw=0.9, zorder=1)
    for y, it in zip(ys, data):
        ps = [p for p in it["pairs"] if p[mdl] is not None]
        m = len(ps)
        for j, p in enumerate(sorted(ps, key=lambda p: p["used"])):
            dy = (j - (m - 1) / 2) * min(0.13, 0.7 / max(m, 1))
            if p["used"]:
                ax.plot(p[mdl], y + dy, "o", ms=6.5, color=USED, mec="white", mew=0.8, zorder=3)
            else:
                ax.plot(p[mdl], y + dy, "o", ms=5.5, mfc="white", mec=UNUSED, mew=1.2, zorder=2)
    ax.set_xlim(-1.05, 1.05)
    ax.set_xticks([-1, -0.5, 0, 0.5, 1])
    ax.set_title(f"({'bc'[k]}) CBDir（{mdl}）", loc="left", fontsize=9, color=INK)
    ax.set_xlabel("CBDir（正＝既知の向き）", fontsize=7.5, color=SUB)
for ax in axes:
    ax.grid(True, axis="x", color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#9e9e9e")
    ax.tick_params(axis="x", labelsize=7, colors=SUB)
    ax.tick_params(axis="y", length=0)
h = [Line2D([], [], ls="", marker="s", ms=7, color=STO, label="stochastic"),
     Line2D([], [], ls="", marker="s", ms=7, color=DYN, label="dynamical"),
     Line2D([], [], ls="", marker="o", ms=6.5, color=USED, mec="white", label="判断に使う遷移ペア"),
     Line2D([], [], ls="", marker="o", ms=5.5, mfc="white", mec=UNUSED, mew=1.2, label="判断に使わない遷移ペア（caution・境界の細胞 20 未満）")]
fig.legend(handles=h, loc="lower center", ncol=2, fontsize=7.4, frameon=False, bbox_to_anchor=(0.6, 0.0))
n_none = sum(1 for it in data for p in it["pairs"] if p["stochastic"] is None)
fig.text(0.215, 0.935, f"10の解析（{sum(len(it['pairs']) for it in data)} の遷移ペア。境界の細胞が 0 で測れない {n_none} 遷移ペアは点が無い）",
         fontsize=8, color=SUB)
save(fig, "fig_metrics_all.png")
