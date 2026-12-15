"""報告書 6.2 節の図21：unspliced の割合と、velocity 遺伝子の数・ICVCoh の平均の散布図（練習4件・本番6件）。

値は docs/report/figures/unspliced_vs_velocity.tsv（summary.md から写したもの）。新しい計算はしない。
scvelo イメージ（matplotlib 3.10.8）の中で動かす。イメージに日本語のフォントが無いので、図の中の文字は ASCII にし、説明は報告書の図の題に書く。

使い方（リポジトリの最上位で）：
  docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rnavelocity/scvelo:<タグ> \
    python scripts/report/fig_unspliced_vs_velocity.py
出力：docs/report/figures/fig_unspliced_vs_velocity.png
"""
import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

SRC = "docs/report/figures/unspliced_vs_velocity.tsv"
OUT = "docs/report/figures/fig_unspliced_vs_velocity.png"
STO, DYN = "#257de0", "#f47230"   # 2つのモデル（分類の色の1・2番目）
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"

# 名前の置き場所：図ごとに（点の選び方〔max・sto・dyn〕、ずれ〔ポイント〕、寄せ方）。重ならないように手で決めた
L, R = "left", "right"
PLACE = {
    "a": {"Pancreas A": ("max", 8, 4, L), "Pancreas B": ("max", -8, 0, R), "Reprogramming": ("max", 8, 2, L),
          "Dentate gyrus A": ("max", 8, -4, L), "Planarian A": ("max", 8, -4, L), "Human SEM": ("max", 8, 2, L),
          "ES->PrE (RamDA)": ("max", -8, 8, R), "Nematostella adult": ("max", 8, -4, L),
          "Schistosoma": ("max", 8, 2, L), "Nematostella larva": ("max", -4, 10, L)},
    "b": {"Pancreas A": ("max", 8, 2, L), "Pancreas B": ("max", 10, 26, L), "Reprogramming": ("dyn", 0, -16, "center"),
          "Dentate gyrus A": ("max", -8, 6, R), "Planarian A": ("max", 8, -4, L), "Human SEM": ("max", 8, 0, L),
          "ES->PrE (RamDA)": ("max", -8, 6, R), "Nematostella adult": ("dyn", 8, -4, L),
          "Schistosoma": ("max", -8, 6, R), "Nematostella larva": ("dyn", 8, -8, L)},
}


def read():
    with open(SRC, encoding="utf-8") as f:
        rows = [r for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t")]
    for r in rows:
        for k in ("unspliced", "vgenes_sto", "vgenes_dyn", "icv_sto", "icv_dyn"):
            r[k] = float(r[k])
    return rows


def panel(ax, rows, ks, kd, ylabel, place):
    for r in rows:
        x = r["unspliced"]
        ax.plot([x, x], [r[ks], r[kd]], color="#bdbdbd", lw=1.5, zorder=1)
        mk = "s" if r["tool"] == "velocyto" else "o"
        face_s = "white" if r["reads"] == "1" else STO
        face_d = "white" if r["reads"] == "1" else DYN
        ax.scatter([x], [r[ks]], s=60, marker=mk, facecolor=face_s, edgecolor=STO, lw=2, zorder=3)
        ax.scatter([x], [r[kd]], s=60, marker=mk, facecolor=face_d, edgecolor=DYN, lw=2, zorder=3)
        where, dx, dy, ha = PLACE[place][r["label"]]
        y = {"max": max(r[ks], r[kd]), "sto": r[ks], "dyn": r[kd]}[where]
        ax.annotate(r["label"], (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=8.5,
                    color=INK2, ha=ha, va="center",
                    # 離して置いた名前には細い引き出し線を付ける
                    arrowprops=dict(arrowstyle="-", color="#9e9e9e", lw=0.8, shrinkA=2, shrinkB=5)
                    if abs(dx) > 12 or abs(dy) > 12 else None)
    ax.set_xlabel("unspliced fraction  u/(s+u)", color=INK)
    ax.set_ylabel(ylabel, color=INK)
    ax.set_xlim(0, 0.42)
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#9e9e9e")
    ax.tick_params(colors=INK2)


def main():
    rows = read()
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), dpi=200)
    panel(axes[0], rows, "vgenes_sto", "vgenes_dyn", "velocity genes", "a")
    axes[0].set_ylim(0, 2000)
    axes[0].set_title("(a) velocity genes", loc="left", color=INK, fontsize=11)
    panel(axes[1], rows, "icv_sto", "icv_dyn", "mean ICVCoh", "b")
    axes[1].set_ylim(0.5, 1.0)
    axes[1].set_title("(b) mean ICVCoh", loc="left", color=INK, fontsize=11)
    # 凡例：色はモデル、形は集計のツール、白抜きはリードの数（RamDA-seq）
    from matplotlib.lines import Line2D
    h = [Line2D([], [], ls="", marker="o", markersize=8, markerfacecolor=STO, markeredgecolor=STO, label="stochastic"),
         Line2D([], [], ls="", marker="o", markersize=8, markerfacecolor=DYN, markeredgecolor=DYN, label="dynamical"),
         Line2D([], [], ls="", marker="o", markersize=8, markerfacecolor="#9e9e9e", markeredgecolor="#9e9e9e", label="STARsolo (UMI)"),
         Line2D([], [], ls="", marker="s", markersize=8, markerfacecolor="#9e9e9e", markeredgecolor="#9e9e9e", label="velocyto (public file)"),
         Line2D([], [], ls="", marker="o", markersize=8, markerfacecolor="white", markeredgecolor="#9e9e9e", label="read counts (RamDA-seq)")]
    fig.legend(handles=h, loc="lower center", ncol=5, frameon=False, fontsize=9, labelcolor=INK)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(OUT, facecolor="white")
    print(OUT)


if __name__ == "__main__":
    main()
