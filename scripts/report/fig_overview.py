#!/usr/bin/env python3
"""報告書の概要図1〜3（要旨の直後の2ページ）を描く（docs/report/report.md の要旨の後、docs/report/README.md）。

- 概要図1（行ったこと）：10の解析の分類（①〜④）・練習／本番・名前と、候補20件の内訳（解析完了・見送り・未着手）
- 概要図2（主な結果）：整合の判定の内訳と、unspliced の割合
- 概要図3（ウニに向けた要点）：解析の前に確かめたいこと（報告書 7.3 節の①〜⑥）と、表7-1 の目安

数値と項目は手で書かず、次の材料から読む。値が材料どうしで合わないときは、図を作らずに止まる（終わりの状態 1）。
- docs/status.tsv：分類（category）、実施状況（status）。候補の件数・解析完了・見送り・未着手を数える
- config/datasets.yaml：生物種の通称（species_common）。図の中の短い名前の生物種の部分が、これと合うかを確かめる
- docs/report/figures/unspliced_vs_velocity.tsv：10の解析（行）、練習／本番（stage）、方法（method）、unspliced の割合。
  reads=1（RamDA-seq のリードの数）は棒から除き、注に値を書く
- docs/reports/production_summary.md：整合の判定の行（1節 本番、2節 練習）
- docs/report/report.md：表7-1 の目安の値と、要旨・表7-1 のイソギンチャク・ウニの値、7.4 節の手順（①〜⑦）
- docs/report/client_provided_20261215.md：ウニの unspliced の割合（依頼者の提供。本業務で測った値ではない）

日本語のフォント（Noto Sans CJK JP）が要るので、report イメージ（containers/report。pandoc3.14-2 から matplotlib 入り）で動かす：
  docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rnavelocity/report:<タグ> python scripts/report/fig_overview.py
（scripts/build_report.sh が PDF・Word を作る前に動かす）
出力：docs/report/figures/fig_overview1.png、fig_overview2.png、fig_overview3.png
"""
import csv
import os
import re
import sys

import yaml

STATUS = "docs/status.tsv"
DATASETS = "config/datasets.yaml"
UNSPLICED = "docs/report/figures/unspliced_vs_velocity.tsv"
PROD_SUMMARY = "docs/reports/production_summary.md"
REPORT = "docs/report/report.md"
PROVIDED = "docs/report/client_provided_20261215.md"
OUTDIR = "docs/report/figures"

# 図の中の短い名前（表示の言葉だけ。生物種の部分は datasets.yaml の species_common に含まれることを確かめる）
SHORT_NAMES = {
    "GSE95315": ("マウス", "歯状回"),
    "GSE132188": ("マウス", "膵臓"),
    "GSE98664": ("マウス", " ES 細胞"),
    "GSE229578": ("ヒト", "胚モデル"),
    "GSE122662": ("マウス", "初期化"),
    "GSE288441": ("イソギンチャク", "成体"),
    "GSE103633": ("プラナリア", ""),
    "GSE146736": ("住血吸虫", ""),
    "GSE200198": ("イソギンチャク", "幼生"),
}
# 判定の内訳（production_summary.md の判定の行と一致することを確かめる。合わなければ止まる）
EXPECTED_JUDGE = {"本番": {"おおむね整合": 1, "部分的に整合": 5}, "練習": {"おおむね整合": 0, "部分的に整合": 4}}
# 表7-1 の目安（report.md の表7-1 と同じであることを確かめる）
THRESH = {"genes": "2,000", "vgenes": "300", "unspliced": "0.05", "boundary": "20"}

problems = []


def need(cond, msg):
    if not cond:
        problems.append(msg)
    return cond


# ---------------------------------------------------------------- 材料を読む
def read_tsv(path):
    with open(path, encoding="utf-8") as f:
        lines = [l for l in f if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


status = read_tsv(STATUS)
status_by_geo = {r["geo_id"]: r for r in status}
datasets = {d["geo_id"]: d for d in yaml.safe_load(open(DATASETS, encoding="utf-8"))["datasets"]}
uns = read_tsv(UNSPLICED)

need(len(status) == len(datasets), f"{STATUS} の {len(status)} 件と {DATASETS} の {len(datasets)} 件が合いません")
n_cand = len(status)
count = {}
for r in status:
    count[r["status"]] = count.get(r["status"], 0) + 1
done = sorted(r["geo_id"] for r in status if r["status"] == "解析完了")
n_skip = count.get("情報不足で見送り", 0)
n_todo = count.get("未着手", 0)
n_fail = count.get("実行上の問題で未完了", 0)
need(sum(count.values()) == n_cand and set(count) <= {"解析完了", "情報不足で見送り", "未着手", "実行上の問題で未完了"},
     f"{STATUS} の status に知らない値があります：{count}")

# 10の解析（unspliced_vs_velocity.tsv の行）
analyses = []
for r in uns:
    geo = r["geo"]
    kind = "練習" if r["stage"].startswith("practice") else "本番" if r["stage"].startswith("production") else None
    need(kind is not None, f"{UNSPLICED} の stage が読めません：{r['stage']}")
    need(geo in status_by_geo, f"{geo} が {STATUS} にありません")
    need(geo in SHORT_NAMES, f"{geo} の短い名前がありません（SHORT_NAMES）")
    if geo in datasets and geo in SHORT_NAMES:
        sp = SHORT_NAMES[geo][0]
        need(sp in datasets[geo]["species_common"], f"{geo} の短い名前の生物種「{sp}」が species_common「{datasets[geo]['species_common']}」と合いません")
    need(r["reads"] in ("0", "1"), f"{geo} の reads が 0・1 ではありません")
    need(re.fullmatch(r"0\.\d{3}", r["unspliced"]) is not None, f"{geo} の unspliced の値が小数第3位までではありません：{r['unspliced']}")
    analyses.append(dict(geo=geo, stage=r["stage"], kind=kind, method=r["method"], reads=r["reads"] == "1",
                         u=float(r["unspliced"]), u_str=r["unspliced"],
                         cat=int(status_by_geo[geo]["category"]) if geo in status_by_geo else 0))
geos = sorted({a["geo"] for a in analyses})
need(geos == done, f"{UNSPLICED} のデータ {geos} と {STATUS} の解析完了 {done} が合いません")
n_an = len(analyses)
n_kind = {k: sum(1 for a in analyses if a["kind"] == k) for k in ("練習", "本番")}


def name(geo):
    sp, sub = SHORT_NAMES[geo]
    return sp + sub


# 判定の行（production_summary.md）
def judge_row(section_title):
    text = open(PROD_SUMMARY, encoding="utf-8").read()
    m = re.search(r"^## " + re.escape(section_title) + r".*?(?=^## )", text, re.S | re.M)
    if not need(m is not None, f"{PROD_SUMMARY} に「## {section_title}」がありません"):
        return []
    rows = [l for l in m.group(0).splitlines() if l.startswith("|")]
    head = [c.strip() for c in rows[0].strip("|").split("|")]
    jr = [l for l in rows if l.startswith("| 整合の判定")]
    if not need(len(jr) == 1, f"{PROD_SUMMARY} の「{section_title}」に整合の判定の行が1つではありません"):
        return []
    cells = [c.strip().replace("**", "") for c in jr[0].strip("|").split("|")]
    out = []
    for h, c in zip(head[1:], cells[1:]):
        j = "おおむね整合" if c.startswith("おおむね整合") else "部分的に整合" if c.startswith("部分的に整合") else None
        need(j is not None, f"{PROD_SUMMARY} の判定が読めません：{h} {c[:20]}")
        out.append((re.match(r"GSE\d+", h).group(0), j))
    return out


judge = {"本番": judge_row("1. 本番"), "練習": judge_row("2. 練習")}
for k in ("本番", "練習"):
    got = {j: sum(1 for _, x in judge[k] if x == j) for j in ("おおむね整合", "部分的に整合")}
    need(got == EXPECTED_JUDGE[k], f"{k}の判定の内訳 {got} が図の内訳 {EXPECTED_JUDGE[k]} と合いません")
    need(len(judge[k]) == n_kind[k], f"{k}の判定の数 {len(judge[k])} が {UNSPLICED} の{k}の解析 {n_kind[k]} と合いません")
good_names = [name(g) for g, j in judge["本番"] if j == "おおむね整合"]

# 表7-1 と、イソギンチャクの値（report.md）
report = open(REPORT, encoding="utf-8").read()
m = re.search(r"^表7-1.*?\n\n(.*?)\n\n", report, re.S | re.M)
t71 = m.group(1).splitlines() if need(m is not None, f"{REPORT} に表7-1 がありません") else []


def t71_row(key):
    r = [l for l in t71 if l.startswith("| " + key)]
    need(len(r) == 1, f"表7-1 に「{key}」の行が1つではありません")
    return r[0] if r else ""


need(f"{THRESH['genes']} を下回る" in t71_row("前処理"), f"表7-1 の前処理の目安が {THRESH['genes']} ではありません")
need(f"{THRESH['vgenes']} 前後" in t71_row("velocity 遺伝子"), f"表7-1 の velocity 遺伝子の目安が {THRESH['vgenes']} ではありません")
need(f"{THRESH['unspliced']} 前後" in t71_row("unspliced の割合"), f"表7-1 の unspliced の割合の目安が {THRESH['unspliced']} ではありません")
need(f"{THRESH['boundary']} 以上" in t71_row("境界の細胞") and f"{THRESH['boundary']} 未満" in t71_row("境界の細胞"),
     f"表7-1 の境界の細胞の目安が {THRESH['boundary']} ではありません")
by_geo = {a["geo"]: a for a in analyses}
larva, adult = by_geo.get("GSE200198"), by_geo.get("GSE288441")
if need(larva is not None and adult is not None, "イソギンチャクの2件（GSE200198・GSE288441）がありません"):
    need(larva["method"].startswith("10x") and adult["method"] == "MARS-seq", "イソギンチャクの2件の方法が 10x・MARS-seq ではありません")
    need(f"10x {larva['u_str']}、MARS-seq {adult['u_str']}" in report, f"要旨に「10x {larva['u_str']}、MARS-seq {adult['u_str']}」がありません")
    need(f"イソギンチャクは {larva['u_str']}〜{adult['u_str']}" in t71_row("unspliced の割合"), "表7-1 のイソギンチャクの値が合いません")
# ウニの値（依頼者の提供）と、10x などの範囲（RamDA-seq のリードの数を除く）
prov = open(PROVIDED, encoding="utf-8").read()
m = re.search(r"^\| ウニの unspliced の割合（全サンプルの平均） \| (0\.\d+) \|", prov, re.M)
urchin = m.group(1) if need(m is not None, f"{PROVIDED} にウニの平均の行がありません") else "?"
lo = min((a for a in analyses if not a["reads"]), key=lambda a: a["u"])["u_str"]
hi = max((a for a in analyses if not a["reads"]), key=lambda a: a["u"])["u_str"]
need(f"ウニは {urchin}（依頼者の提供）で、10x の値（{lo}〜{hi}）より高い" in t71_row("unspliced の割合"), "表7-1 のウニの値が合いません")
need(f"今回の 10x の範囲（{lo}〜{hi}）より高いときは、遺伝子アノテーションの抜けも候補として確かめる（⑤。未検証）" in t71_row("unspliced の割合"),
     "表7-1 の unspliced の割合の目安が概要図3 と合いません")
need(f"全サンプルの平均で {urchin} だった" in report, f"要旨にウニの値 {urchin} がありません")
# 7.4 節の手順が①〜⑦で、⑤・⑦が未検証であること
m = re.search(r"^## 7\.4 .*?(?=^# )", report, re.S | re.M)
steps74 = re.findall(r"^\*\*([①-⑦]) (.+?)\*\*$", m.group(0), re.M) if m else []
need([s for s, _ in steps74] == list("①②③④⑤⑥⑦"), f"7.4 節の手順が①〜⑦ではありません：{steps74}")
need(len(steps74) == 7 and "未検証" in steps74[4][1] and "未検証" in steps74[6][1], "7.4 節の⑤・⑦が未検証の案になっていません")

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
from matplotlib.patches import FancyBboxPatch  # noqa: E402

for f in fm.findSystemFonts():
    if os.path.basename(f) in ("NotoSansCJK-Regular.ttc", "NotoSansCJK-Bold.ttc"):
        fm.fontManager.addfont(f)
if "Noto Sans CJK JP" not in {f.name for f in fm.fontManager.ttflist}:
    sys.exit("日本語のフォント（Noto Sans CJK JP）がありません。report イメージで動かしてください")
plt.rcParams["font.family"] = "Noto Sans CJK JP"
plt.rcParams["svg.hashsalt"] = "overview"

INK, SUB, LINE = "#222", "#555", "#cfcfd8"
HM, HMbg, OT, OTbg = "#3d6fb6", "#e8f0fa", "#c4772b", "#fbf0e4"
GR, GRbg, ACC, ACCbg = "#7a7a86", "#f1f1f4", "#5b4bd0", "#efedfb"
OK_C, PART_C = "#1f7a4d", "#c98a12"
W = 7.2      # 図の幅（インチ）。本文の幅（174 mm＝6.85 インチ）に置くと 0.95 倍
DPI = 250


def canvas(h):
    fig = plt.figure(figsize=(W, h), dpi=DPI)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    return fig, ax


def box(ax, x, y, w, h, fc, ec, lw=1.0, r=0.015, ls="-"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw, ls=ls))


def arrow(ax, x1, y1, x2, y2, c=SUB):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-|>", color=c, lw=1.1, mutation_scale=10))


def save(fig, fname):
    fig.savefig(os.path.join(OUTDIR, fname), dpi=DPI, metadata={"Software": None})
    plt.close(fig)
    print(f"{OUTDIR}/{fname}")


# ---------- 概要図1 行ったこと
fig, ax = canvas(4.3)
ax.text(0.02, 0.955, "行ったこと", fontsize=13, weight="bold", color=INK, va="top")
ax.text(0.02, 0.875, f"候補{n_cand}件のうち{len(done)}件（{n_an}の解析）を、同じ処理で解析した", fontsize=8.5, color=SUB, va="top")
gx, gy, cw, ch = 0.10, 0.105, 0.284, 0.31
ax.text(gx + cw / 2, gy + 2 * ch + 0.025, "比較的単純な系", ha="center", fontsize=8.5, weight="bold", color=INK)
ax.text(gx + cw * 1.5, gy + 2 * ch + 0.025, "複雑な系", ha="center", fontsize=8.5, weight="bold", color=INK)
ax.text(gx - 0.015, gy + ch * 1.5, "ヒト・\nマウス", ha="right", va="center", fontsize=8.5, weight="bold", color=HM)
ax.text(gx - 0.015, gy + ch * 0.5, "その他の\n生物種", ha="right", va="center", fontsize=8.5, weight="bold", color=OT)
pos = {1: (0, 1), 2: (1, 1), 3: (0, 0), 4: (1, 0)}
mark = {1: "①", 2: "②", 3: "③", 4: "④"}
for cat, (i, j) in pos.items():
    c, bg = (HM, HMbg) if cat <= 2 else (OT, OTbg)
    x, y = gx + i * cw + 0.004, gy + j * ch + 0.004
    box(ax, x, y, cw - 0.008, ch - 0.008, bg, c, 1.0)
    ax.text(x + 0.012, y + ch - 0.045, mark[cat], fontsize=10.5, weight="bold", color=c, va="center")
    items = {}
    for a in analyses:
        if a["cat"] != cat:
            continue
        key = (a["kind"], a["geo"])
        items.setdefault(key, []).append(a["stage"])
    # 練習を先（GEO の番号順）、本番を後（stage の順）
    order = sorted(items, key=lambda k: (k[0] != "練習", int(k[1][3:]) if k[0] == "練習" else min(items[k])))
    for k, (kind, geo) in enumerate(order):
        yy = y + ch - 0.10 - k * 0.066
        tc = GR if kind == "練習" else c
        ab = "（" + "・".join(s.split("_")[1] for s in sorted(items[(kind, geo)])) + "）" if len(items[(kind, geo)]) > 1 else ""
        ax.add_patch(FancyBboxPatch((x + 0.012, yy - 0.022), 0.046, 0.044, boxstyle="round,pad=0,rounding_size=0.008",
                                    fc="white", ec=tc, lw=0.9))
        ax.text(x + 0.035, yy, kind, ha="center", va="center", fontsize=6.6, color=tc, weight="bold")
        ax.text(x + 0.066, yy, f"{geo} {name(geo)}{ab}", va="center", fontsize=6.9, color=INK)
rest = [f"情報不足で見送り{n_skip}", f"未着手{n_todo}"] + ([f"実行上の問題で未完了{n_fail}"] if n_fail else [])
ax.text(0.02, 0.04, f"練習＝論文で velocity が実施済み（再現）／本番＝未実施のデータ。残り{n_cand - len(done)}件：" + "・".join(rest),
        fontsize=6.8, color=SUB, va="center")
px, pw = 0.705, 0.28
steps = [("公開データ", "SRA・BAM・解析済みファイル", GRbg, GR),
         ("集計（STARsolo）", "spliced・unspliced を数える", ACCbg, ACC),
         ("推定（scVelo）", "2つのモデル：stochastic・dynamical", ACCbg, ACC),
         ("評価", "CBDir・ICVCoh・流線・latent time", ACCbg, ACC),
         ("判定", "論文の既知の分化方向と比べる", GRbg, GR)]
ax.text(px + pw / 2, 0.905, f"処理の流れ（{n_an}の解析で共通）", ha="center", fontsize=8.5, weight="bold", color=INK)
ax.text(px + pw / 2, 0.845, "点線の中は AWS HealthOmics\n（WDL・コンテナ）で計算", ha="center", va="center", fontsize=6.6, color=ACC, linespacing=1.25)
bh, y0, dy = 0.112, 0.665, 0.145
for k, (t, s, bg, c) in enumerate(steps):
    y = y0 - k * dy
    box(ax, px, y, pw, bh, bg, c, 1.0)
    ax.text(px + pw / 2, y + bh * 0.67, t, ha="center", va="center", fontsize=8, weight="bold", color=INK)
    ax.text(px + pw / 2, y + bh * 0.28, s, ha="center", va="center", fontsize=6.6, color=SUB)
    if k < 4:
        arrow(ax, px + pw / 2, y - 0.002, px + pw / 2, y - dy + bh + 0.004)
box(ax, px - 0.012, y0 - 3 * dy - 0.014, pw + 0.024, 2 * dy + bh + 0.028, "none", ACC, 0.9, 0.02, "--")
save(fig, "fig_overview1.png")

# ---------- 概要図2 主な結果
fig, ax = canvas(4.1)
ax.text(0.02, 0.955, "主な結果", fontsize=13, weight="bold", color=INK, va="top")
ax.text(0.03, 0.80, "論文の既知の方向との整合", fontsize=9, weight="bold", color=INK)


def dots(y, kind):
    js = judge[kind]
    n_ok = sum(1 for _, j in js if j == "おおむね整合")
    n_pt = len(js) - n_ok
    ax.text(0.03, y + 0.05, f"{kind} {len(js)}件", fontsize=8, color=INK, weight="bold")
    for k in range(len(js)):
        ax.plot(0.045 + k * 0.045, y, "o", ms=11, color=OK_C if k < n_ok else PART_C)
    if n_ok:
        sub = f"おおむね整合 {n_ok}（{'・'.join(good_names)}）・部分的に整合 {n_pt}"
    else:
        sub = f"{len(js)}件とも部分的に整合（図はおおむね再現したものも）"
    ax.text(0.03, y - 0.065, sub, fontsize=7.2, color=SUB)


dots(0.68, "本番")
dots(0.49, "練習")
ax.plot(0.045, 0.37, "o", ms=7, color=OK_C)
ax.text(0.062, 0.37, "おおむね整合", fontsize=7, va="center", color=SUB)
ax.plot(0.20, 0.37, "o", ms=7, color=PART_C)
ax.text(0.217, 0.37, "部分的に整合", fontsize=7, va="center", color=SUB)
box(ax, 0.03, 0.05, 0.40, 0.27, GRbg, LINE, 0.9)
ax.text(0.045, 0.28, "見えた傾向", fontsize=8, weight="bold", color=INK, va="center")
for k, t in enumerate(["・前駆に近い側の移行は合いやすい",
                       "・成熟の終わりの段階や、境界の細胞が",
                       "　少ない遷移ペアは、合わないか判断できない",
                       "・4分類だけでは違いは説明できない"]):
    ax.text(0.045, 0.225 - k * 0.048, t, fontsize=7.4, color=INK, va="center")
bars = sorted([a for a in analyses if not a["reads"]], key=lambda a: -a["u"])
excl = [a for a in analyses if a["reads"]]
has_ab = {g for g in geos if sum(1 for a in analyses if a["geo"] == g and a["kind"] == "練習") > 1}


def bar_label(a):
    m = "10x" if a["method"].startswith("10x") else a["method"]
    if a["kind"] == "練習":
        m += "・練習" + (" " + a["stage"].split("_")[1] if a["geo"] in has_ab else "")
    return f"{name(a['geo'])}  {m}"


ax.text(0.50, 0.80, "unspliced（スプライシング前）のリードの割合", fontsize=9, weight="bold", color=INK)
bx = fig.add_axes([0.70, 0.19, 0.25, 0.57])
ys = list(range(len(bars)))[::-1]
for y, a in zip(ys, bars):
    bx.barh(y, a["u"], color=HM if a["cat"] <= 2 else OT, height=0.62)
    lab = f"{a['u']:.3f}"
    if lab != a["u_str"]:
        sys.exit(f"{a['geo']} の値の表示 {lab} が材料 {a['u_str']} と合いません")
    bx.text(a["u"] + 0.004, y, lab, va="center", fontsize=6.8, color=INK)
bx.set_yticks(ys)
bx.set_yticklabels([bar_label(a) for a in bars], fontsize=7)
xmax = max(a["u"] for a in bars)
bx.set_xlim(0, round(xmax + 0.05, 2))
bx.set_xlabel("unspliced の割合", fontsize=7, color=SUB, labelpad=2)
for s in ["top", "right"]:
    bx.spines[s].set_visible(False)
bx.tick_params(axis="x", labelsize=6.5, colors=SUB)
bx.tick_params(axis="y", length=2, pad=2)
ax.add_patch(plt.Rectangle((0.50, 0.075), 0.018, 0.028, color=HM))
ax.text(0.523, 0.089, "ヒト・マウス", fontsize=7, va="center", color=SUB)
ax.add_patch(plt.Rectangle((0.63, 0.075), 0.018, 0.028, color=OT))
ax.text(0.653, 0.089, "その他の生物種", fontsize=7, va="center", color=SUB)
for k, a in enumerate(excl):
    ax.text(0.50, 0.03 - k * 0.035, f"{name(a['geo'])}（{a['method']}）の {a['u_str']} は数え方が違うので除いた",
            fontsize=6.8, color=SUB, va="center")
save(fig, "fig_overview2.png")

# ---------- 概要図3 ウニに向けた要点
# 1ページを使い切る高さにする（本文の幅に置くと PDF で 0.95 倍、Word で 0.93 倍）。
# 枠の中の文字は 8.8 pt 以上にして、紙面で 8 pt 以上になるようにする
fig, ax = canvas(9.5)
ax.text(0.02, 0.977, "ウニに向けた要点：解析の前に確かめたいこと（提案。どれも仮説）", fontsize=13, weight="bold", color=INK, va="top")
box(ax, 0.02, 0.715, 0.96, 0.215, OTbg, OT, 1.0)
ax.text(0.04, 0.8225, "仮説の\n見直し", fontsize=10.5, weight="bold", color=OT, va="center", linespacing=1.4)
ax.text(0.145, 0.8225,
        f"ウニの unspliced の割合は {urchin}（依頼者の提供）で、本報告の値（{lo}〜{hi}）より高い。\n"
        "「unspliced が少ないとうまくいかない」は、ウニの主な理由ではない。\n"
        "別の候補（どちらも未確認）：\n"
        "・遺伝子アノテーションの抜け：スプライス済みのリードが\n"
        "　イントロン扱いになり、unspliced が高く出る（⑤）\n"
        "・全身の細胞を測るのでクラスタが多い（依頼者の仮説。⑦）",
        fontsize=9.6, color=INK, va="center", linespacing=1.55)
st = [("①", "試薬キット\nの版は\n合って\nいるか", "違うと細胞\nを拾えない\n（リードの\n先頭で\n確かめる）"),
      ("②", "velocity\nに足りる\n情報が\nあるか", "unspliced\nの割合と\nvelocity\n遺伝子の数\nを見る"),
      ("③", "比べる\n条件は\nそろって\nいるか", "集計の道具\nや参照が\n違うと値が\n変わる"),
      ("④", "細胞の\n分け方は\n信頼\nできるか", "著者の\n細胞セット\nとラベル\nを使う"),
      ("⑤", "遺伝子の\nアノテー\nションは\n確かか", "エキソンの\n抜けを見る。\n3' 側を\n延ばしても\n数える"),
      ("⑥", "向きは\n確かか", "2つの\nモデルと\n固定した\n埋め込みで\n一致を見る"),
      ("⑦", "クラスタを\n絞ると\n変わるか", "全体と\n系列ごとの\n解析を\n比べる")]
n_st = len(st)
g, x0, y, h = 0.010, 0.02, 0.345, 0.335
w = (0.96 - g * (n_st - 1)) / n_st
for k, (n, t, s) in enumerate(st):
    x = x0 + k * (w + g)
    box(ax, x, y, w, h, ACCbg, ACC, 1.5 if n == "②" else 0.9)
    ax.text(x + 0.010, y + h - 0.025, n, ha="left", va="center", fontsize=13, weight="bold", color=ACC)
    ax.plot([x + 0.010, x + w - 0.010], [y + h * 0.50, y + h * 0.50], color=LINE, lw=0.7)
    ax.text(x + w / 2, y + h * 0.71, t, ha="center", va="center", fontsize=10, weight="bold", color=INK, linespacing=1.35)
    ax.text(x + w / 2, y + h * 0.25, s, ha="center", va="center", fontsize=8.8, color=SUB, linespacing=1.45)
    if n in ("⑤", "⑦"):
        ax.text(x + w - 0.008, y + h - 0.025, "未検証", ha="right", va="center", fontsize=8.8, color="white",
                bbox=dict(boxstyle="round,pad=0.22", fc=OT, ec="none"))
    if k < n_st - 1:
        arrow(ax, x + w + 0.0005, y + h / 2, x + w + g - 0.0005, y + h / 2)
box(ax, 0.02, 0.03, 0.96, 0.29, GRbg, LINE, 0.9)
ax.text(0.04, 0.287, f"② の目安（案。今回の{n_an}の解析の値から。合否の基準ではない）", fontsize=10.5, weight="bold", color=INK, va="center")
tips = [f"前処理の後に残る遺伝子が {THRESH['genes']} を下回る → 深さ・細胞の数・条件を見直してから進める",
        f"velocity 遺伝子が {THRESH['vgenes']} 前後かそれより少ない → 向きの解釈を慎重にする",
        f"unspliced の割合が {THRESH['unspliced']} 前後以下 → 割合だけで止めず、細胞あたりの unspliced の数も見る\n"
        f"今回の 10x の範囲（{lo}〜{hi}）より高い → 遺伝子アノテーションの抜けも\n"
        f"候補として確かめる（⑤。未検証）",
        f"見たい遷移ペアの境界の細胞が {THRESH['boundary']} 未満 → 試料を足す"]
yy = 0.255
for t in tips:
    ax.text(0.045, yy, "・", fontsize=9.6, color=INK, va="top")
    ax.text(0.07, yy, t, fontsize=9.6, color=INK, va="top", linespacing=1.5)
    yy -= 0.022 * (t.count("\n") + 1) + 0.024
save(fig, "fig_overview3.png")
