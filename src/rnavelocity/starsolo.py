"""B（FASTQ からの処理）：STARsolo の出力を h5ad にし、品質を集計し、公開 h5ad と突き合わせる（docs/architecture.md 2.2節・2.3節）。

HealthOmics のタスク（workflows/fastq_compare/main.wdl）から、次の形で呼ぶ。scvelo イメージ。
  python -m rnavelocity.starsolo to_anndata --solo-out Solo.out --cells <名前>=<barcodes.tsv> [--cells ...]
                                            [--velocyto-filtered-barcodes B] --sample-id ID --out-prefix P
  python -m rnavelocity.starsolo qc         --raw-barcodes P.raw_barcodes.tsv.gz --to-anndata-info P.to_anndata.json
                                            --published H --log-final L --summary <名前>=<Summary.csv> [...] --out-prefix P
  python -m rnavelocity.starsolo compare    --geo-id G --sample-id ID --published H --starsolo <名前>=<h5ad> [...] --gtf G --gene-biotypes a,b,c
                                            --container URI --container-digest D --out-prefix P
  python -m rnavelocity.starsolo annotated_input --name N --starsolo [<試料>=]S [--starsolo ...] [--cell-id-map M.tsv
                                            --cell-id-map-column well_id] --annotation A.csv --cell-id-column C --label-column L
                                            --embedding-columns UMAP_1,UMAP_2 [--cell-id-regex R --sample-filter 列=値 ...
                                            --embedding-key X_umap --color-column COL --max-missing-fraction 0.05 --x-source spliced]
                                            --out-prefix N
  python -m rnavelocity.starsolo velocity_input --name N --published H --starsolo S --gtf G --gene-biotypes a,b,c
                                            --label-column clusters --obsm X_umap[,...] [--x-source spliced|gene] [--geo-id G --sample-id ID
                                            --container URI --container-digest D] --out-prefix N

to_anndata
  - Gene の raw の行列（matrix.mtx）を X に、Velocyto の raw の行列（spliced・unspliced・ambiguous）を layers に持つ h5ad を、
    細胞セット（--cells。例：expected_3000 = STARsolo の filtered、expected_10000 = cell_filter の判定）ごとに作る。
    どちらの細胞セットも raw の行列から同じ方法で切り出す（filtered の行列は使わない。細胞セットの間で数え方をそろえるため）。
  - 細胞名（obs_names）はバーコードの先頭16文字（公開 h5ad と同じ形。docs/survey/practice_candidates.md 6.1）。元の名前は obs の barcode。
  - 遺伝子（var_names）は遺伝子 ID（features.tsv の1列目）。遺伝子名は var の gene_symbols、種類は feature_types。
  - 値は float32（公開 h5ad と同じ）。整数でない値があれば記録する（STARsolo の既定では整数）。
  - あわせて、raw で数のあるバーコードの合計の表（P.raw_barcodes.tsv.gz。qc で使う）と、記録（P.to_anndata.json）を書く。
qc
  - 公開 h5ad の細胞が、各細胞セットの判定に入った数、raw で Gene の UMI が1以上の数、Velocyto の数が1以上の数
    （公開 h5ad の無い本番のデータでは --published を省き、これらの値は書かない）。
  - spliced・unspliced・ambiguous の合計と割合（raw の全バーコード、各細胞セット、公開 h5ad の細胞）。
  - STAR の Log.final.out と Summary.csv の値。
compare
  - 公開 h5ad と各細胞セットの h5ad を、共通の細胞（16文字）・共通の遺伝子（遺伝子 ID）で比べる。
  - 公開 h5ad には遺伝子 ID が無い（var_names は遺伝子名を anndata の var_names_make_unique で一意にしたもの）。
    GTF を gene_biotypes で絞った遺伝子の並び（Cell Ranger の genes.tsv と同じ、GTF に現れる順）で遺伝子名を同じ方法で一意にし、
    公開 h5ad の名前と照らして遺伝子 ID を付ける。並びが完全に一致したかも記録する。
  - 細胞・遺伝子の重なり、unspliced の割合（全体と細胞ごとの中央値）、細胞ごと・遺伝子ごとの spliced・unspliced の合計の相関
    （Pearson と Spearman。参考に log1p の Pearson）、散布図。
velocity_input（練習 B の velocity の入力。workflows/fastq_velocity_input）
  - STARsolo の h5ad（to_anndata の出力）から、公開 h5ad と同じ細胞・同じ遺伝子を公開 h5ad の並びで取り出し、
    公開 h5ad の obs（clusters など）・obsm（X_umap など）・色（uns の <列>_colors）を付けた h5ad を書く。
    var_names は公開 h5ad の遺伝子名（A と同じ名前）、遺伝子 ID は var の gene_ids。数の値は STARsolo のまま。
    X は既定で STARsolo の spliced（公開 h5ad の X が spliced と同じなので、前処理の条件をそろえる。--x-source gene で Gene）。
  - ラベルごとの unspliced の割合（公開と STARsolo）の表と図、下に外れる細胞の内訳も書く。
annotated_input（本番の velocity の入力。workflows/fastq_annotated_input）
  - 公開 h5ad の無い本番のデータ用。STARsolo の h5ad（to_anndata の出力）と細胞型アノテーションの CSV（細胞 ID・ラベル・埋め込み。
    Seurat の rds などから取り出したもの）から、細胞型アノテーションの CSV の細胞・STARsolo の全遺伝子の h5ad を作る。
    細胞 ID は正規表現（名前付きグループ barcode）で16文字のバーコードにして STARsolo の細胞名と対応づける。X は既定で spliced。
  - 試料を分けて STARsolo を流したデータ（GSE288441 の pool ごと）は、試料ごとの h5ad（--starsolo <試料>=<h5ad>）と、
    試料・バーコード → 細胞 ID の表（--cell-id-map）を渡す。細胞名を細胞 ID にしてから試料を縦にまとめ、細胞型アノテーションの CSV の細胞 ID と
    そのまま対応づける（正規表現は使わない）。
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import platform
import re
import sys
import time
from importlib import metadata

import numpy as np

from . import __version__

BARCODE_LEN = 16
VELOCYTO_LAYERS = ("spliced", "unspliced", "ambiguous")
PACKAGES = ("anndata", "numpy", "scipy", "pandas", "matplotlib", "h5py")
# mtx を読むときの1回分の行数（メモリを抑えるため、分けて読む）
MTX_CHUNK = 20_000_000


def log(*x):
    print(*x, file=sys.stderr, flush=True)


def package_versions():
    out = {}
    for p in PACKAGES:
        try:
            out[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            out[p] = None
    return out


def write_json(path, obj):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=2, default=_json_default)
        f.write("\n")


def _json_default(x):
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.floating):
        return float(x)
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    raise TypeError(f"JSON にできない値です: {type(x)}")


def parse_named(items, what):
    """["名前=パス", ...] を [(名前, パス), ...] にする。名前の重複は止める。"""
    out = []
    for s in items:
        if "=" not in s:
            raise SystemExit(f"{what} は <名前>=<パス> の形にしてください: {s}")
        k, v = s.split("=", 1)
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", k):
            raise SystemExit(f"{what} の名前は英数字と _ . - だけにしてください: {k}")
        out.append((k, v))
    names = [k for k, _ in out]
    if len(set(names)) != len(names):
        raise SystemExit(f"{what} の名前が重複しています: {names}")
    return out


# ---------------------------------------------------------------- 読み込み


def read_lines(path, col=0):
    """タブ区切りの1列目（など）の一覧。空行は除く。"""
    with open(path, encoding="utf-8") as f:
        return [x.rstrip("\n").split("\t")[col] for x in f if x.strip()]


def read_features(path):
    """features.tsv（遺伝子 ID、遺伝子名、種類）を3つの一覧にする。"""
    ids, names, types = [], [], []
    with open(path, encoding="utf-8") as f:
        for x in f:
            if not x.strip():
                continue
            p = x.rstrip("\n").split("\t")
            ids.append(p[0])
            names.append(p[1] if len(p) > 1 else p[0])
            types.append(p[2] if len(p) > 2 else "Gene Expression")
    return ids, names, types


def read_mtx(path, keep_cols=None, chunksize=MTX_CHUNK):
    """MatrixMarket（座標形式。行 = 遺伝子、列 = バーコード）を分けて読む。

    戻り値：dict
      shape（行, 列）、nnz、col_sums（列ごとの合計。float64）、
      rows・cols・vals（keep_cols〔列の数の bool の配列〕が True の列の要素だけ。0 始まり）、
      all_integer（値がすべて整数か）
    値の列が複数ある場合（STARsolo の多重マップの指定など）は、3列目（最初の値）だけを使う。
    """
    import pandas as pd

    n_skip = 0
    with open(path, encoding="utf-8") as f:
        for line in f:
            n_skip += 1
            if not line.startswith("%"):
                n_rows, n_cols, nnz = (int(v) for v in line.split()[:3])
                break
        else:
            raise ValueError(f"{path}: 大きさの行がありません")
    if keep_cols is not None and len(keep_cols) != n_cols:
        raise ValueError(f"{path}: keep_cols の長さ {len(keep_cols)} が列の数 {n_cols} と違います")
    col_sums = np.zeros(n_cols, dtype=np.float64)
    parts = []
    n = 0
    all_integer = True
    if nnz > 0:
        reader = pd.read_csv(path, sep=r"\s+", header=None, skiprows=n_skip, usecols=[0, 1, 2],
                             names=["r", "c", "v"], dtype={"r": np.int64, "c": np.int64, "v": np.float64},
                             chunksize=chunksize, engine="c")
        with reader:
            for ch in reader:
                r = ch["r"].to_numpy() - 1
                c = ch["c"].to_numpy() - 1
                v = ch["v"].to_numpy()
                if len(r) and (r.min() < 0 or r.max() >= n_rows or c.min() < 0 or c.max() >= n_cols):
                    raise ValueError(f"{path}: 行・列の番号が大きさ（{n_rows} × {n_cols}）の外にあります")
                n += len(r)
                col_sums += np.bincount(c, weights=v, minlength=n_cols)
                if all_integer and not np.all(v == np.round(v)):
                    all_integer = False
                if keep_cols is not None:
                    m = keep_cols[c]
                    parts.append((r[m], c[m], v[m]))
    if n != nnz:
        raise ValueError(f"{path}: 要素の数 {n} が見出しの {nnz} と違います")
    if parts:
        rows = np.concatenate([p[0] for p in parts])
        cols = np.concatenate([p[1] for p in parts])
        vals = np.concatenate([p[2] for p in parts])
    else:
        rows = cols = np.zeros(0, dtype=np.int64)
        vals = np.zeros(0, dtype=np.float64)
    return {"shape": (n_rows, n_cols), "nnz": nnz, "col_sums": col_sums, "rows": rows, "cols": cols,
            "vals": vals, "all_integer": all_integer}


def cells_by_genes(m, col_index, n_cells):
    """read_mtx の結果（行 = 遺伝子、列 = バーコード）から、細胞 × 遺伝子の CSR（float32）を作る。

    col_index：raw の列の番号 → 細胞の番号（対象でない列は -1）。
    """
    import scipy.sparse as sp

    ci = col_index[m["cols"]]
    keep = ci >= 0
    x = sp.coo_matrix((m["vals"][keep].astype(np.float32), (ci[keep], m["rows"][keep])),
                      shape=(n_cells, m["shape"][0])).tocsr()
    x.sum_duplicates()
    x.sort_indices()
    return x


# ---------------------------------------------------------------- to_anndata


def to_anndata(solo_out, cell_sets, sample_id, out_prefix, velocyto_filtered_barcodes=None):
    import anndata as ad
    import pandas as pd

    t0 = time.time()
    gene_dir = os.path.join(solo_out, "Gene", "raw")
    velo_dir = os.path.join(solo_out, "Velocyto", "raw")
    ids, names, types = read_features(os.path.join(gene_dir, "features.tsv"))
    vids, _, _ = read_features(os.path.join(velo_dir, "features.tsv"))
    if ids != vids:
        raise SystemExit("Gene と Velocyto の features.tsv の遺伝子 ID（と並び）が違います")
    if len(set(ids)) != len(ids):
        raise SystemExit("features.tsv の遺伝子 ID に重複があります")
    raw_bcs = read_lines(os.path.join(gene_dir, "barcodes.tsv"))
    velo_bcs = read_lines(os.path.join(velo_dir, "barcodes.tsv"))
    if raw_bcs != velo_bcs:
        raise SystemExit("Gene と Velocyto の raw の barcodes.tsv が違います")
    if len(set(raw_bcs)) != len(raw_bcs):
        raise SystemExit("raw の barcodes.tsv に重複があります")
    pos = {b: i for i, b in enumerate(raw_bcs)}
    log(f"遺伝子 {len(ids)}、raw のバーコード {len(raw_bcs)}")

    sets = []
    union = np.zeros(len(raw_bcs), dtype=bool)
    for label, path in cell_sets:
        bcs = read_lines(path)
        missing = [b for b in bcs if b not in pos]
        if missing:
            raise SystemExit(f"{label}: raw の barcodes.tsv に無いバーコードがあります（{len(missing)} 件。例: {missing[:3]}）")
        if len(set(bcs)) != len(bcs):
            raise SystemExit(f"{label}: バーコードに重複があります")
        short = [b[:BARCODE_LEN] for b in bcs]
        if len(set(short)) != len(short):
            raise SystemExit(f"{label}: 先頭 {BARCODE_LEN} 文字にすると重複するバーコードがあります")
        idx = np.array([pos[b] for b in bcs], dtype=np.int64)
        union[idx] = True
        sets.append({"label": label, "file": os.path.basename(path), "barcodes": bcs, "idx": idx})
        log(f"{label}: {len(bcs)} 細胞")

    # 対象の細胞（細胞セットの和集合）の列だけを残して読む。列ごとの合計は全バーコードについて出す
    u_idx = np.flatnonzero(union)
    col_index = np.full(len(raw_bcs), -1, dtype=np.int64)
    col_index[u_idx] = np.arange(len(u_idx))
    mats, sums, info_m = {}, {}, {}
    for key, path in [("X", os.path.join(gene_dir, "matrix.mtx"))] + \
            [(k, os.path.join(velo_dir, f"{k}.mtx")) for k in VELOCYTO_LAYERS]:
        t = time.time()
        m = read_mtx(path, keep_cols=union)
        if m["shape"] != (len(ids), len(raw_bcs)):
            raise SystemExit(f"{path}: 大きさ {m['shape']} が features・barcodes（{len(ids)} × {len(raw_bcs)}）と違います")
        mats[key] = cells_by_genes(m, col_index, len(u_idx))
        sums[key] = m["col_sums"]
        info_m[key] = {"file": os.path.relpath(path, solo_out), "nnz": int(m["nnz"]), "total": float(m["col_sums"].sum()),
                       "all_integer": bool(m["all_integer"]), "seconds": round(time.time() - t, 1)}
        log(f"{key}: nnz {m['nnz']}、合計 {m['col_sums'].sum():.0f}、{time.time() - t:.0f} 秒")
        del m

    var = pd.DataFrame({"gene_symbols": names, "feature_types": types}, index=pd.Index(ids, name="gene_ids"))
    out_sets = []
    for s in sets:
        rows = col_index[s["idx"]]
        obs = pd.DataFrame({"barcode": s["barcodes"]}, index=pd.Index([b[:BARCODE_LEN] for b in s["barcodes"]]))
        obs["n_umi_gene"] = sums["X"][s["idx"]]
        for k in VELOCYTO_LAYERS:
            obs[f"n_{k}"] = sums[k][s["idx"]]
        a = ad.AnnData(X=mats["X"][rows], obs=obs, var=var.copy(),
                       layers={k: mats[k][rows] for k in VELOCYTO_LAYERS})
        a.uns["starsolo"] = {
            "sample_id": sample_id,
            "cell_set": s["label"],
            "cell_barcodes_file": s["file"],
            "X": "Solo.out/Gene/raw/matrix.mtx を cell_set の細胞で切り出した",
            "layers": "Solo.out/Velocyto/raw/{spliced,unspliced,ambiguous}.mtx を cell_set の細胞で切り出した",
            "obs_names": f"バーコードの先頭 {BARCODE_LEN} 文字（元の名前は obs の barcode）",
            "var_names": "遺伝子 ID（features.tsv の1列目）。遺伝子名は var の gene_symbols",
        }
        path = f"{out_prefix}.starsolo.{s['label']}.h5ad"
        a.write_h5ad(path, compression="gzip")
        tot = {k: float(a.obs["n_umi_gene" if k == "X" else f"n_{k}"].sum()) for k in ("X",) + VELOCYTO_LAYERS}
        out_sets.append({
            "label": s["label"], "cell_barcodes_file": s["file"], "h5ad": os.path.basename(path),
            "n_cells": int(a.n_obs), "n_genes": int(a.n_vars), "totals": tot,
            "n_cells_zero_gene_umi": int((a.obs["n_umi_gene"] == 0).sum()),
            "n_cells_zero_velocyto": int((a.obs[[f"n_{k}" for k in VELOCYTO_LAYERS]].sum(axis=1) == 0).sum()),
        })
        log(f"{path}: {a.n_obs} × {a.n_vars}")

    # raw で数のあるバーコードの合計（qc で使う）
    any_count = (sums["X"] > 0) | (sums["spliced"] > 0) | (sums["unspliced"] > 0) | (sums["ambiguous"] > 0)
    keep = np.flatnonzero(any_count)
    tab = pd.DataFrame({"barcode": [raw_bcs[i] for i in keep], "gene_umis": sums["X"][keep]})
    for k in VELOCYTO_LAYERS:
        tab[k] = sums[k][keep]
    for s in sets:
        flag = np.zeros(len(raw_bcs), dtype=np.int8)
        flag[s["idx"]] = 1
        tab[f"in_{s['label']}"] = flag[keep]
    # 細胞セットの細胞は、数が 0 でも表に入れる（判定に入った細胞の数を表から数えられるように）
    extra = np.setdiff1d(u_idx, keep)
    if len(extra):
        e = pd.DataFrame({"barcode": [raw_bcs[i] for i in extra], "gene_umis": sums["X"][extra]})
        for k in VELOCYTO_LAYERS:
            e[k] = sums[k][extra]
        for s in sets:
            e[f"in_{s['label']}"] = np.isin(extra, s["idx"]).astype(np.int8)
        tab = pd.concat([tab, e], ignore_index=True)
    raw_path = f"{out_prefix}.raw_barcodes.tsv.gz"
    with gzip.open(raw_path, "wt", encoding="utf-8", compresslevel=6) as f:
        tab.to_csv(f, sep="\t", index=False, float_format="%.10g")

    info = {
        "sample_id": sample_id,
        "solo_out": os.path.basename(os.path.normpath(solo_out)),
        "n_genes": len(ids),
        "n_raw_barcodes": len(raw_bcs),
        "n_raw_barcodes_any_count": int(any_count.sum()),
        "n_raw_barcodes_gene_umi_ge1": int((sums["X"] >= 1).sum()),
        "last_raw_barcode": raw_bcs[-1],
        "matrices": info_m,
        "cell_sets": out_sets,
        "raw_barcodes_table": os.path.basename(raw_path),
        "seconds": round(time.time() - t0, 1),
        "rnavelocity_version": __version__,
        "revision": os.environ.get("RNAVELOCITY_REVISION"),
        "python": platform.python_version(),
        "packages": package_versions(),
    }
    if velocyto_filtered_barcodes:
        vf = read_lines(velocyto_filtered_barcodes)
        info["velocyto_filtered"] = {}
        for s in sets:
            info["velocyto_filtered"][s["label"]] = {
                "n_velocyto_filtered": len(vf),
                "same_barcodes": sorted(vf) == sorted(s["barcodes"]),
            }
    write_json(f"{out_prefix}.to_anndata.json", info)
    return info


# ---------------------------------------------------------------- 集計の補助


def fractions(s, u, a=None):
    """spliced・unspliced（・ambiguous）の合計から割合を出す。"""
    s, u = float(s), float(u)
    out = {"spliced": s, "unspliced": u}
    su = s + u
    out["unspliced_fraction"] = u / su if su > 0 else None   # u / (s + u)。A のデータ確認と同じ定義
    if a is not None:
        a = float(a)
        out["ambiguous"] = a
        tot = s + u + a
        out["total"] = tot
        out["fraction_of_total"] = {k: (v / tot if tot > 0 else None) for k, v in
                                    (("spliced", s), ("unspliced", u), ("ambiguous", a))}
        out["unspliced_fraction_with_ambiguous"] = u / tot if tot > 0 else None   # u / (s + u + a)
    return out


def per_cell_fraction(s, u, a=None):
    """細胞ごとの u / (s + u)（a があれば u / (s + u + a)）の分布。数が 0 の細胞は除く。"""
    s = np.asarray(s, dtype=float)
    u = np.asarray(u, dtype=float)
    tot = s + u + (np.asarray(a, dtype=float) if a is not None else 0)
    ok = tot > 0
    if not ok.any():
        return {"n_cells": 0}
    f = u[ok] / tot[ok]
    return {"n_cells": int(ok.sum()), "n_cells_zero": int((~ok).sum()),
            **{q: float(np.quantile(f, v)) for q, v in
               (("min", 0), ("q25", .25), ("median", .5), ("q75", .75), ("max", 1))}}


def describe(x):
    x = np.asarray(x, dtype=float)
    if len(x) == 0:
        return {"n": 0}
    return {"n": int(len(x)), "min": float(x.min()), "q25": float(np.quantile(x, .25)), "median": float(np.median(x)),
            "q75": float(np.quantile(x, .75)), "max": float(x.max()), "mean": float(x.mean())}


def correlations(x, y):
    """Pearson・Spearman と、参考に log1p の Pearson。値が一定などで計算できなければ None。"""
    from scipy import stats

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    out = {"n": int(len(x))}
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        out.update({"pearson": None, "spearman": None, "pearson_log1p": None})
        return out
    out["pearson"] = float(stats.pearsonr(x, y)[0])
    out["spearman"] = float(stats.spearmanr(x, y)[0])
    out["pearson_log1p"] = float(stats.pearsonr(np.log1p(x), np.log1p(y))[0])
    ok = x > 0
    out["ratio_y_over_x"] = describe(y[ok] / x[ok]) if ok.any() else {"n": 0}
    return out


def parse_log_final(path):
    """STAR の Log.final.out（「名前 | 値」の行）を辞書にする。"""
    out = {}
    with open(path, encoding="utf-8") as f:
        for x in f:
            if "|" not in x:
                continue
            k, v = (p.strip() for p in x.split("|", 1))
            if k:
                out[k] = v
    return out


def parse_summary_csv(path):
    """STARsolo の Summary.csv（「名前,値」の行）を辞書にする。"""
    out = {}
    with open(path, encoding="utf-8") as f:
        for x in f:
            if "," not in x:
                continue
            k, v = x.rstrip("\n").rsplit(",", 1)
            try:
                out[k] = float(v) if any(c in v for c in ".eE") else int(v)
            except ValueError:
                out[k] = v
    return out


def published_cells(adata):
    """公開 h5ad の細胞名（16文字であることを確かめる）。"""
    names = [str(x) for x in adata.obs_names]
    bad = [x for x in names if len(x) != BARCODE_LEN]
    if bad:
        raise SystemExit(f"公開 h5ad の細胞名に {BARCODE_LEN} 文字でないものがあります（{len(bad)} 件。例: {bad[:3]}）")
    if len(set(names)) != len(names):
        raise SystemExit("公開 h5ad の細胞名に重複があります")
    return names


def layer_sum(m, axis):
    return np.asarray(m.sum(axis=axis), dtype=float).ravel()


# ---------------------------------------------------------------- qc


def qc(raw_barcodes, to_anndata_info, published, log_final, summaries, out_prefix):
    import anndata as ad
    import pandas as pd

    with open(to_anndata_info, encoding="utf-8") as f:
        tinfo = json.load(f)
    tab = pd.read_csv(raw_barcodes, sep="\t", dtype={"barcode": str})
    tab.index = tab["barcode"].str.slice(0, BARCODE_LEN)
    if not tab.index.is_unique:
        raise SystemExit("raw の表の、先頭16文字のバーコードに重複があります")
    labels = [c[3:] for c in tab.columns if c.startswith("in_")]
    # 公開 h5ad が無い（本番のデータ。published が None）ときは、公開の細胞に関わる値を書かない
    has_pub = published is not None
    pcells = published_cells(ad.read_h5ad(published)) if has_pub else []
    pt = tab.loc[[c for c in pcells if c in tab.index]]
    velo = pt[list(VELOCYTO_LAYERS)].sum(axis=1)

    out = {
        "sample_id": tinfo.get("sample_id"),
        "published": {"file": os.path.basename(published), "n_cells": len(pcells)} if has_pub else None,
        "published_cells": None if not has_pub else {
            "n_cells": len(pcells),
            "n_in_raw_any_count": int(len(pt)),
            "n_raw_gene_umi_ge1": int((pt["gene_umis"] >= 1).sum()),
            "n_raw_velocyto_ge1": int((velo >= 1).sum()),
            "n_raw_zero_or_absent": int(len(pcells) - (pt["gene_umis"] >= 1).sum()),
            "gene_umis": describe(pt["gene_umis"]),
            "last_raw_barcode_is_published_cell": tinfo.get("last_raw_barcode", "")[:BARCODE_LEN] in set(pcells),
        },
        "cell_sets": {},
        "counts": {},
    }
    for lab in labels:
        ins = tab[f"in_{lab}"] == 1
        out["cell_sets"][lab] = {
            "n_cells": int(ins.sum()),
            "gene_umis_set_cells": describe(tab.loc[ins, "gene_umis"]),
            "min_gene_umis_in_set": float(tab.loc[ins, "gene_umis"].min()) if ins.any() else None,
        }
        if has_pub:
            pin = pt[f"in_{lab}"] == 1
            out["cell_sets"][lab].update({
                "n_published_cells_in_set": int(pin.sum()),
                "fraction_of_published": float(pin.sum() / len(pcells)) if pcells else None,
                "n_published_cells_not_in_set": int(len(pcells) - pin.sum()),
                "gene_umis_published_in_set": describe(pt.loc[pin, "gene_umis"]),
                "gene_umis_published_not_in_set": describe(pt.loc[~pin, "gene_umis"]),
            })

    def count_block(df):
        s, u, a = (df[k].to_numpy(dtype=float) for k in VELOCYTO_LAYERS)
        b = fractions(s.sum(), u.sum(), a.sum())
        b["n_barcodes"] = int(len(df))
        b["per_cell_unspliced_fraction"] = per_cell_fraction(s, u)
        b["per_cell_unspliced_fraction_with_ambiguous"] = per_cell_fraction(s, u, a)
        b["gene_umis"] = float(df["gene_umis"].sum())
        return b

    raw_all = count_block(tab)
    # 全バーコードの合計は to_anndata の記録（行列全体）を使う。表は数のあるバーコードだけなので同じになるはず
    m = tinfo.get("matrices", {})
    raw_all["matches_matrix_totals"] = all(
        abs(raw_all[k] - m[k]["total"]) < 0.5 for k in VELOCYTO_LAYERS if k in m) and \
        ("X" not in m or abs(raw_all["gene_umis"] - m["X"]["total"]) < 0.5)
    del raw_all["per_cell_unspliced_fraction"], raw_all["per_cell_unspliced_fraction_with_ambiguous"]
    out["counts"]["raw_all_barcodes"] = raw_all
    for lab in labels:
        out["counts"][lab] = count_block(tab[tab[f"in_{lab}"] == 1])
    if has_pub:
        out["counts"]["published_cells"] = count_block(pt)
    out["counts"]["note"] = ("spliced・unspliced・ambiguous は Velocyto の raw の行列の合計。unspliced_fraction は u / (s + u)"
                             "（A のデータ確認・公開 h5ad の値と同じ定義）、unspliced_fraction_with_ambiguous は u / (s + u + a)")

    out["star"] = {"log_final": parse_log_final(log_final)}
    for name, path in summaries:
        out["star"][f"{name}_summary"] = parse_summary_csv(path)
    out["to_anndata"] = {k: tinfo.get(k) for k in ("n_genes", "n_raw_barcodes", "n_raw_barcodes_any_count",
                                                     "n_raw_barcodes_gene_umi_ge1", "last_raw_barcode",
                                                     "velocyto_filtered")}
    out["revision"] = os.environ.get("RNAVELOCITY_REVISION")
    write_json(f"{out_prefix}.qc.json", out)
    return out


# ---------------------------------------------------------------- compare


def gtf_gene_order(gtf_gz, biotypes):
    """GTF を gene_biotype で絞ったときの遺伝子（ID、名前）を、GTF に現れる順に返す（Cell Ranger の genes.tsv の並び）。"""
    keep = set(biotypes)
    seen, out = set(), []
    opener = gzip.open if gtf_gz.endswith(".gz") else open
    rx_bt = re.compile(r'gene_biotype "([^"]*)"')
    rx_id = re.compile(r'gene_id "([^"]*)"')
    rx_nm = re.compile(r'gene_name "([^"]*)"')
    with opener(gtf_gz, "rt", encoding="utf-8") as f:
        for x in f:
            if x.startswith("#"):
                continue
            p = x.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            bt = rx_bt.search(p[8])
            if not bt or bt.group(1) not in keep:
                continue
            gid = rx_id.search(p[8])
            if not gid or gid.group(1) in seen:
                continue
            nm = rx_nm.search(p[8])
            seen.add(gid.group(1))
            out.append((gid.group(1), nm.group(1) if nm else gid.group(1)))
    return out


def unique_names(names):
    """anndata の var_names_make_unique と同じ方法で名前を一意にする（2つ目から -1、-2 …）。"""
    import anndata as ad
    import pandas as pd

    return [str(x) for x in ad.utils.make_index_unique(pd.Index(names))]


def map_published_genes(pub_names, gtf_genes):
    """公開 h5ad の遺伝子名に遺伝子 ID を付ける。戻り値：(ID の一覧〔対応しないものは None〕, 記録)。"""
    ids = [g for g, _ in gtf_genes]
    uniq = unique_names([n for _, n in gtf_genes])
    name_to_id = dict(zip(uniq, ids))
    mapped = [name_to_id.get(n) for n in pub_names]
    info = {
        "method": "GTF を gene_biotypes で絞った遺伝子名を、GTF に現れる順に anndata の make_index_unique で一意にし、公開 h5ad の var_names と照らした",
        "n_gtf_genes": len(ids),
        "n_published_genes": len(pub_names),
        "n_mapped": int(sum(m is not None for m in mapped)),
        "published_names_equal_gtf_order": list(pub_names) == uniq,
        "n_duplicated_names_in_gtf": int(len(uniq) - len(set(n for _, n in gtf_genes))),
    }
    if len(set(m for m in mapped if m is not None)) != info["n_mapped"]:
        raise SystemExit("公開 h5ad の遺伝子名から付けた遺伝子 ID に重複があります")
    return mapped, info


def scatter_figure(path, title, panels):
    """panels：[(題名, x, y, x の名前, y の名前, 相関), ...]（2 × 2）。log1p の軸で描く。"""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(10, 9.5))
    for ax, (ptitle, x, y, xl, yl, cor) in zip(axes.ravel(), panels):
        lx, ly = np.log1p(np.asarray(x, dtype=float)), np.log1p(np.asarray(y, dtype=float))
        ax.scatter(lx, ly, s=3, alpha=0.4, linewidths=0, rasterized=True)
        hi = float(max(lx.max(initial=0), ly.max(initial=0))) * 1.03 or 1.0
        ax.plot([0, hi], [0, hi], color="0.4", lw=0.8, ls="--")
        ax.set_xlim(0, hi)
        ax.set_ylim(0, hi)
        ax.set_xlabel(f"log1p({xl})")
        ax.set_ylabel(f"log1p({yl})")
        def fmt(v):
            return "NA" if v is None else f"{v:.3f}"
        ax.set_title(f"{ptitle}\nn={cor['n']}, Pearson={fmt(cor['pearson'])}, Spearman={fmt(cor['spearman'])}",
                     fontsize=10)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def fraction_figure(path, title, pub_frac, star_frac):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
    bins = np.linspace(0, max(0.5, float(np.nanmax(np.r_[pub_frac, star_frac, 0]))), 51)
    axes[0].hist(pub_frac, bins=bins, alpha=0.6, label=f"published (median {np.median(pub_frac):.3f})")
    axes[0].hist(star_frac, bins=bins, alpha=0.6, label=f"STARsolo (median {np.median(star_frac):.3f})")
    axes[0].set_xlabel("unspliced / (spliced + unspliced) per cell")
    axes[0].set_ylabel("cells")
    axes[0].legend(fontsize=9)
    axes[1].scatter(pub_frac, star_frac, s=3, alpha=0.4, linewidths=0, rasterized=True)
    hi = float(bins[-1])
    axes[1].plot([0, hi], [0, hi], color="0.4", lw=0.8, ls="--")
    axes[1].set_xlim(0, hi)
    axes[1].set_ylim(0, hi)
    axes[1].set_xlabel("published")
    axes[1].set_ylabel("STARsolo")
    axes[1].set_title("per-cell unspliced fraction (common cells, common genes)", fontsize=10)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def redact_registry(uri):
    """コンテナの URI のレジストリ（環境固有の値）を置き換え記号にする。"""
    if "/" in uri and "." in uri.split("/", 1)[0]:
        return "<ECR_REGISTRY>/" + uri.split("/", 1)[1]
    return uri


def compare(published, starsolo_sets, gtf, biotypes, out_prefix, container="", container_digest="", geo_id="", sample_id=""):
    import anndata as ad
    import pandas as pd

    pub = ad.read_h5ad(published)
    for k in ("spliced", "unspliced"):
        if k not in pub.layers:
            raise SystemExit(f"公開 h5ad に layers の {k} がありません")
    pcells = published_cells(pub)
    pub_names = [str(x) for x in pub.var_names]
    gtf_genes = gtf_gene_order(gtf, biotypes)
    pub_ids, gene_map = map_published_genes(pub_names, gtf_genes)
    gtf_ids = [g for g, _ in gtf_genes]

    ps_all, pu_all = pub.layers["spliced"], pub.layers["unspliced"]
    pub_cell_s, pub_cell_u = layer_sum(ps_all, 1), layer_sum(pu_all, 1)
    result = {
        "geo_id": geo_id,
        "sample_id": sample_id,
        "published": {
            "file": os.path.basename(published),
            "n_cells": len(pcells),
            "n_genes": len(pub_names),
            "counts": fractions(layer_sum(ps_all, 1).sum(), layer_sum(pu_all, 1).sum()),
            "per_cell_unspliced_fraction": per_cell_fraction(pub_cell_s, pub_cell_u),
            "all_integer": bool(all(np.all(m.data == np.round(m.data)) for m in (ps_all, pu_all))),
        },
        "gene_mapping": gene_map,
        "cell_sets": {},
        "container": {"uri": redact_registry(container), "digest": container_digest,
                      "revision": os.environ.get("RNAVELOCITY_REVISION")},
        "rnavelocity_version": __version__,
        "python": platform.python_version(),
        "packages": package_versions(),
        "gene_biotypes": list(biotypes),
        "notes": [
            "細胞は名前（16文字のバーコード）、遺伝子は遺伝子 ID で照らした。公開 h5ad の遺伝子 ID は gene_mapping の方法で付けた",
            "unspliced_fraction は u / (s + u)。STARsolo の ambiguous は含めない（含めた値は unspliced_fraction_with_ambiguous）",
            "相関は共通の細胞 × 共通の遺伝子の合計で計算した。pearson_log1p は参考",
            "ratio_y_over_x は STARsolo / 公開（x が 0 の点は除く）",
        ],
    }
    rows = []
    gene_only = []
    pub_id_set = {g for g in pub_ids if g is not None}
    pub_name_of = {g: n for n, g in zip(pub_names, pub_ids) if g is not None}
    gene_only +=[("published_only_unmapped_name", "", n) for n, g in zip(pub_names, pub_ids) if g is None]

    for label, path in starsolo_sets:
        st = ad.read_h5ad(path)
        st_ids = [str(x) for x in st.var_names]
        st_sym = dict(zip(st_ids, st.var["gene_symbols"].astype(str))) if "gene_symbols" in st.var else {}
        st_cells = [str(x) for x in st.obs_names]
        st_pos = {c: i for i, c in enumerate(st_cells)}
        common_cells = [c for c in pcells if c in st_pos]
        pi = np.array([i for i, c in enumerate(pcells) if c in st_pos], dtype=np.int64)
        si = np.array([st_pos[c] for c in common_cells], dtype=np.int64)
        st_gpos = {g: i for i, g in enumerate(st_ids)}
        common_genes = [(j, st_gpos[g]) for j, g in enumerate(pub_ids) if g is not None and g in st_gpos]
        pj = np.array([j for j, _ in common_genes], dtype=np.int64)
        sj = np.array([k for _, k in common_genes], dtype=np.int64)
        pub_only = [g for g in pub_id_set if g not in st_gpos]
        st_only = [g for g in st_ids if g not in pub_id_set]
        gene_only += [(f"{label}:published_only", g, pub_name_of[g]) for g in sorted(pub_only)]
        gene_only += [(f"{label}:starsolo_only", g, st_sym.get(g, "")) for g in st_only]

        st_s_all, st_u_all, st_a_all = (layer_sum(st.layers[k], 1) for k in VELOCYTO_LAYERS)
        block = {
            "h5ad": os.path.basename(path),
            "cells": {
                "n_published": len(pcells),
                "n_starsolo": len(st_cells),
                "n_common": len(common_cells),
                "fraction_of_published": len(common_cells) / len(pcells) if pcells else None,
                "n_published_only": len(pcells) - len(common_cells),
                "n_starsolo_only": len(st_cells) - len(common_cells),
            },
            "genes": {
                "n_published": len(pub_names),
                "n_published_with_id": len(pub_id_set),
                "n_starsolo": len(st_ids),
                "n_common": len(common_genes),
                "n_published_only": len(pub_only) + int(sum(g is None for g in pub_ids)),
                "n_starsolo_only": len(st_only),
                "starsolo_ids_equal_gtf_ids": sorted(st_ids) == sorted(gtf_ids),
            },
            "starsolo_all": {
                "counts": fractions(st_s_all.sum(), st_u_all.sum(), st_a_all.sum()),
                "per_cell_unspliced_fraction": per_cell_fraction(st_s_all, st_u_all),
                "per_cell_unspliced_fraction_with_ambiguous": per_cell_fraction(st_s_all, st_u_all, st_a_all),
            },
        }
        if len(common_cells) and len(common_genes):
            P = {k: pub.layers[k][pi][:, pj] for k in ("spliced", "unspliced")}
            S = {k: st.layers[k][si][:, sj] for k in VELOCYTO_LAYERS}
            pc = {k: layer_sum(P[k], 1) for k in P}
            sc = {k: layer_sum(S[k], 1) for k in S}
            pg = {k: layer_sum(P[k], 0) for k in P}
            sg = {k: layer_sum(S[k], 0) for k in S}
            block["common"] = {
                "published": {"counts": fractions(pc["spliced"].sum(), pc["unspliced"].sum()),
                              "per_cell_unspliced_fraction": per_cell_fraction(pc["spliced"], pc["unspliced"])},
                "starsolo": {"counts": fractions(sc["spliced"].sum(), sc["unspliced"].sum(), sc["ambiguous"].sum()),
                             "per_cell_unspliced_fraction": per_cell_fraction(sc["spliced"], sc["unspliced"]),
                             "per_cell_unspliced_fraction_with_ambiguous":
                                 per_cell_fraction(sc["spliced"], sc["unspliced"], sc["ambiguous"])},
                "per_cell_total_correlation": {k: correlations(pc[k], sc[k]) for k in ("spliced", "unspliced")},
                "per_gene_total_correlation": {k: correlations(pg[k], sg[k]) for k in ("spliced", "unspliced")},
                "genes_zero": {
                    k: {"n_published_zero_starsolo_positive": int(((pg[k] == 0) & (sg[k] > 0)).sum()),
                        "n_published_positive_starsolo_zero": int(((pg[k] > 0) & (sg[k] == 0)).sum()),
                        "n_both_zero": int(((pg[k] == 0) & (sg[k] == 0)).sum())}
                    for k in ("spliced", "unspliced")},
            }
            # 細胞ごとの u / (s + u) の差（STARsolo − 公開）
            def frac(s, u):
                t = s + u
                return np.divide(u, t, out=np.full_like(t, np.nan), where=t > 0)
            pf, sf = frac(pc["spliced"], pc["unspliced"]), frac(sc["spliced"], sc["unspliced"])
            ok = ~np.isnan(pf) & ~np.isnan(sf)
            block["common"]["per_cell_unspliced_fraction_difference"] = describe(sf[ok] - pf[ok])
            block["common"]["per_cell_unspliced_fraction_correlation"] = correlations(pf[ok], sf[ok])

            title = f"{label}: published vs STARsolo ({len(common_cells)} cells, {len(common_genes)} genes)"
            c = block["common"]
            scatter_figure(f"{out_prefix}.compare.{label}.scatter.png", title, [
                ("per-cell spliced total", pc["spliced"], sc["spliced"], "published", "STARsolo",
                 c["per_cell_total_correlation"]["spliced"]),
                ("per-cell unspliced total", pc["unspliced"], sc["unspliced"], "published", "STARsolo",
                 c["per_cell_total_correlation"]["unspliced"]),
                ("per-gene spliced total", pg["spliced"], sg["spliced"], "published", "STARsolo",
                 c["per_gene_total_correlation"]["spliced"]),
                ("per-gene unspliced total", pg["unspliced"], sg["unspliced"], "published", "STARsolo",
                 c["per_gene_total_correlation"]["unspliced"]),
            ])
            fraction_figure(f"{out_prefix}.compare.{label}.unspliced_fraction.png", title, pf[ok], sf[ok])

            # 細胞ごと・遺伝子ごとの表
            cells_tab = pd.DataFrame({
                "cell": common_cells,
                "published_spliced": pc["spliced"], "published_unspliced": pc["unspliced"],
                "starsolo_spliced": sc["spliced"], "starsolo_unspliced": sc["unspliced"],
                "starsolo_ambiguous": sc["ambiguous"],
            })
            cells_tab.to_csv(f"{out_prefix}.compare.{label}.cells.tsv.gz", sep="\t", index=False, float_format="%.10g")
            genes_tab = pd.DataFrame({
                "gene_id": [pub_ids[j] for j in pj], "gene_name": [pub_names[j] for j in pj],
                "published_spliced": pg["spliced"], "published_unspliced": pg["unspliced"],
                "starsolo_spliced": sg["spliced"], "starsolo_unspliced": sg["unspliced"],
                "starsolo_ambiguous": sg["ambiguous"],
            })
            genes_tab.to_csv(f"{out_prefix}.compare.{label}.genes.tsv.gz", sep="\t", index=False, float_format="%.10g")
        result["cell_sets"][label] = block

        # 比較の表（1行 = 1つの値）
        def add(measure, value):
            rows.append((label, measure, value))
        add("n_cells_published", block["cells"]["n_published"])
        add("n_cells_starsolo", block["cells"]["n_starsolo"])
        add("n_cells_common", block["cells"]["n_common"])
        add("n_genes_published", block["genes"]["n_published"])
        add("n_genes_starsolo", block["genes"]["n_starsolo"])
        add("n_genes_common", block["genes"]["n_common"])
        add("unspliced_fraction_published_all", result["published"]["counts"]["unspliced_fraction"])
        add("per_cell_unspliced_fraction_median_published_all", result["published"]["per_cell_unspliced_fraction"].get("median"))
        add("unspliced_fraction_starsolo_all", block["starsolo_all"]["counts"]["unspliced_fraction"])
        add("per_cell_unspliced_fraction_median_starsolo_all", block["starsolo_all"]["per_cell_unspliced_fraction"].get("median"))
        add("unspliced_fraction_with_ambiguous_starsolo_all", block["starsolo_all"]["counts"]["unspliced_fraction_with_ambiguous"])
        if "common" in block:
            c = block["common"]
            add("unspliced_fraction_published_common", c["published"]["counts"]["unspliced_fraction"])
            add("per_cell_unspliced_fraction_median_published_common", c["published"]["per_cell_unspliced_fraction"].get("median"))
            add("unspliced_fraction_starsolo_common", c["starsolo"]["counts"]["unspliced_fraction"])
            add("per_cell_unspliced_fraction_median_starsolo_common", c["starsolo"]["per_cell_unspliced_fraction"].get("median"))
            add("ambiguous_fraction_of_total_starsolo_common", c["starsolo"]["counts"]["fraction_of_total"]["ambiguous"])
            for scope in ("per_cell_total_correlation", "per_gene_total_correlation"):
                for k in ("spliced", "unspliced"):
                    for m in ("pearson", "spearman", "pearson_log1p"):
                        add(f"{scope}.{k}.{m}", c[scope][k][m])
                    add(f"{scope}.{k}.ratio_starsolo_over_published_median", c[scope][k].get("ratio_y_over_x", {}).get("median"))

    pd.DataFrame(rows, columns=["cell_set", "measure", "value"]).to_csv(
        f"{out_prefix}.compare.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(gene_only, columns=["kind", "gene_id", "gene_name"]).to_csv(
        f"{out_prefix}.compare.genes_only.tsv", sep="\t", index=False)
    write_json(f"{out_prefix}.compare.json", result)
    return result


# ---------------------------------------------------------------- velocity_input


def frac_su(s, u):
    """細胞ごとの u / (s + u)。s + u が 0 なら nan。"""
    s = np.asarray(s, dtype=float)
    u = np.asarray(u, dtype=float)
    t = s + u
    return np.divide(u, t, out=np.full_like(t, np.nan), where=t > 0)


def fraction_by_label(labels, pub_s, pub_u, st_s, st_u):
    """ラベル（clusters）ごとの unspliced の割合（公開と STARsolo）と、下に外れる細胞の数。

    下に外れる細胞：細胞ごとの割合の差（STARsolo − 公開）が、全細胞の差の Tukey の下限（Q1 − 1.5 × IQR）より小さい細胞。
    返り値：(表の行の list, 下限などの dict, 細胞ごとの差の配列)
    """
    labels = np.asarray([str(x) for x in labels], dtype=object)
    pf, sf = frac_su(pub_s, pub_u), frac_su(st_s, st_u)
    diff = sf - pf
    ok = ~np.isnan(diff)
    q1, q3 = (float(np.quantile(diff[ok], q)) for q in (.25, .75))
    fence = q1 - 1.5 * (q3 - q1)
    low = ok & (diff < fence)
    rows = []
    for lab in sorted(set(labels)):
        m = labels == lab
        mo = m & ok
        ps, pu, ss, su = (float(np.sum(np.asarray(v, dtype=float)[m])) for v in (pub_s, pub_u, st_s, st_u))
        rows.append({
            "label": lab,
            "n_cells": int(m.sum()),
            "published_unspliced_fraction": pu / (ps + pu) if ps + pu > 0 else None,
            "starsolo_unspliced_fraction": su / (ss + su) if ss + su > 0 else None,
            "published_per_cell_median": float(np.median(pf[mo])) if mo.any() else None,
            "starsolo_per_cell_median": float(np.median(sf[mo])) if mo.any() else None,
            "difference_per_cell_median": float(np.median(diff[mo])) if mo.any() else None,
            "n_cells_below_fence": int((m & low).sum()),
            "fraction_of_label_below_fence": float((m & low).sum() / m.sum()) if m.any() else None,
            "fraction_of_below_fence": float((m & low).sum() / low.sum()) if low.any() else None,
        })
    info = {"definition": "差 = STARsolo − 公開（細胞ごとの u / (s + u)）。下に外れる = 差 < Q1 − 1.5 × IQR（全細胞）",
            "q1": q1, "q3": q3, "fence": fence, "n_cells": int(ok.sum()), "n_cells_below_fence": int(low.sum())}
    return rows, info, diff


def label_colors(adata, label):
    """公開 h5ad の uns の色を、ラベル → 色 の辞書にする（色とカテゴリの数が合わなければ None）。"""
    key = f"{label}_colors"
    col = adata.obs.get(label)
    if col is None or key not in adata.uns or not hasattr(col, "cat"):
        return None
    cats = [str(c) for c in col.cat.categories]
    colors = [str(c) for c in adata.uns[key]]
    return dict(zip(cats, colors)) if len(cats) == len(colors) else None


def fraction_by_label_figure(path, title, labels, pf, sf, rows, colors, fence):
    """左：細胞ごとの unspliced の割合（公開 × STARsolo、ラベルで色分け）、右：ラベルごとの差の箱ひげ図。"""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    labels = np.asarray([str(x) for x in labels], dtype=object)
    order = [r["label"] for r in sorted(rows, key=lambda r: (r["difference_per_cell_median"] is None,
                                                               r["difference_per_cell_median"] or 0))]
    cmap = plt.get_cmap("tab20")
    col = {lab: (colors or {}).get(lab, cmap(i % 20)) for i, lab in enumerate(order)}
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    hi = float(max(0.5, np.nanmax(np.r_[pf, sf, 0])))
    for lab in order:
        m = labels == lab
        axes[0].scatter(pf[m], sf[m], s=4, alpha=0.6, linewidths=0, color=col[lab], label=lab, rasterized=True)
    axes[0].plot([0, hi], [0, hi], color="0.4", lw=0.8, ls="--")
    axes[0].set_xlim(0, hi)
    axes[0].set_ylim(0, hi)
    axes[0].set_xlabel("published: unspliced / (spliced + unspliced)")
    axes[0].set_ylabel("STARsolo: unspliced / (spliced + unspliced)")
    axes[0].legend(fontsize=8, markerscale=3, loc="upper left")
    d = sf - pf
    data = [d[(labels == lab) & ~np.isnan(d)] for lab in order]
    bp = axes[1].boxplot(data, vert=False, showfliers=True, flierprops={"markersize": 2}, patch_artist=True)
    for patch, lab in zip(bp["boxes"], order):
        patch.set_facecolor(col[lab])
        patch.set_alpha(0.6)
    axes[1].set_yticks(range(1, len(order) + 1))
    axes[1].set_yticklabels([f"{lab} (n={int((labels == lab).sum())})" for lab in order], fontsize=8)
    axes[1].axvline(0, color="0.4", lw=0.8, ls="--")
    axes[1].axvline(fence, color="tab:red", lw=0.8, ls=":", label=f"lower fence {fence:.3f}")
    axes[1].set_xlabel("STARsolo − published (per-cell unspliced fraction)")
    axes[1].legend(fontsize=8, loc="lower right")
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def sha256_of(path):
    import hashlib

    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


X_SOURCES = ("spliced", "gene")


def velocity_input(published, starsolo, gtf, biotypes, name, label_column, obsm_keys, out_prefix,
                   container="", container_digest="", geo_id="", sample_id="", x_source="spliced"):
    """STARsolo の h5ad から公開 h5ad と同じ細胞・同じ遺伝子を取り出し、公開 h5ad の obs・埋め込み・色を付ける（練習 B の velocity の入力）。

    - 細胞：公開 h5ad の細胞（16文字のバーコード）を、公開 h5ad の並びで取り出す。STARsolo に無い細胞があれば止める。
    - 遺伝子：公開 h5ad の遺伝子（compare と同じ方法で遺伝子 ID を付ける）を、公開 h5ad の並びで取り出す。
      var_names は公開 h5ad の遺伝子名（A と同じ名前で比べられるように）。遺伝子 ID は var の gene_ids。対応しない遺伝子があれば止める。
    - X：x_source が spliced（既定）なら STARsolo の spliced（公開 h5ad の X が spliced と同じため、前処理の条件をそろえる）、
      gene なら STARsolo の Gene。layers = STARsolo の spliced・unspliced・ambiguous と gene（Gene。値は変えない）。
    - obs：公開 h5ad の obs の列（clusters など）をそのまま。STARsolo の集計の列は starsolo_ を付けて足す。
    - obsm：obsm_keys（例：X_umap）を公開 h5ad から写す。uns：公開 h5ad の <列>_colors（カテゴリの列の色）。
    - あわせて、ラベルごとの unspliced の割合（公開と STARsolo）の表と図を書く（練習 B の突き合わせの散布図で下に外れる細胞の確認）。
    """
    import anndata as ad
    import pandas as pd

    if x_source not in X_SOURCES:
        raise SystemExit(f"x_source は {X_SOURCES} のどれかにしてください: {x_source}")
    pub = ad.read_h5ad(published)
    st = ad.read_h5ad(starsolo)
    for k in ("spliced", "unspliced"):
        if k not in pub.layers:
            raise SystemExit(f"公開 h5ad に layers の {k} がありません")
    for k in VELOCYTO_LAYERS:
        if k not in st.layers:
            raise SystemExit(f"STARsolo の h5ad に layers の {k} がありません")
    if label_column not in pub.obs.columns:
        raise SystemExit(f"公開 h5ad の obs に {label_column} がありません（obs の列: {list(pub.obs.columns)}）")
    miss_obsm = [k for k in obsm_keys if k not in pub.obsm]
    if miss_obsm:
        raise SystemExit(f"公開 h5ad の obsm に {miss_obsm} がありません（obsm: {list(pub.obsm.keys())}）")

    pcells = published_cells(pub)
    st_pos = {str(c): i for i, c in enumerate(st.obs_names)}
    missing_cells = [c for c in pcells if c not in st_pos]
    if missing_cells:
        raise SystemExit(f"公開 h5ad の細胞のうち {len(missing_cells)} 個が STARsolo の h5ad にありません（例: {missing_cells[:3]}）")
    pub_names = [str(x) for x in pub.var_names]
    pub_ids, gene_map = map_published_genes(pub_names, gtf_gene_order(gtf, biotypes))
    st_gpos = {str(g): i for i, g in enumerate(st.var_names)}
    missing_genes = [n for n, g in zip(pub_names, pub_ids) if g is None or g not in st_gpos]
    if missing_genes:
        raise SystemExit(f"公開 h5ad の遺伝子のうち {len(missing_genes)} 個に STARsolo の遺伝子が対応しません（例: {missing_genes[:3]}）")
    si = np.array([st_pos[c] for c in pcells], dtype=np.int64)
    sj = np.array([st_gpos[g] for g in pub_ids], dtype=np.int64)

    def take(m):
        return m[si][:, sj].tocsr().astype(np.float32)

    obs = pub.obs.copy()
    for c in st.obs.columns:
        obs[f"starsolo_{c}"] = st.obs[c].to_numpy()[si]
    var = pd.DataFrame(index=pd.Index(pub_names))
    var["gene_ids"] = pub_ids
    if "gene_symbols" in st.var:
        var["gene_symbols"] = st.var["gene_symbols"].astype(str).to_numpy()[sj]
    layers = {k: take(st.layers[k]) for k in VELOCYTO_LAYERS}
    layers["gene"] = take(st.X)
    out = ad.AnnData(X=(layers["spliced"] if x_source == "spliced" else layers["gene"]).copy(), obs=obs, var=var,
                     layers=layers)
    for k in obsm_keys:
        out.obsm[k] = np.asarray(pub.obsm[k])
    copied_uns = []
    for c in pub.obs.columns:
        key = f"{c}_colors"
        if key in pub.uns and hasattr(pub.obs[c], "cat"):
            out.uns[key] = np.asarray(pub.uns[key]).astype(str)
            copied_uns.append(key)
    out.uns["velocity_input"] = {
        "name": name, "geo_id": geo_id, "sample_id": sample_id,
        "published": os.path.basename(published), "starsolo": os.path.basename(starsolo),
        "x": f"STARsolo {'spliced' if x_source == 'spliced' else 'Gene'}",
        "layers": "STARsolo Velocyto（spliced・unspliced・ambiguous）と Gene（gene）",
        "obs_obsm_uns": "公開 h5ad から写した",
    }
    h5ad = f"{out_prefix}.h5ad"
    out.write_h5ad(h5ad, compression="gzip")

    # 記録：公開 h5ad の X が何か（spliced と同じか）と、作った h5ad の合計
    def same(a, b):
        d = (a - b)
        return bool(d.nnz == 0 or np.all(d.data == 0))
    pub_x_total = float(pub.X.sum())
    pub_s_total = float(pub.layers["spliced"].sum())

    # ラベルごとの unspliced の割合（公開と STARsolo。全遺伝子の合計）
    ps, pu = layer_sum(pub.layers["spliced"], 1), layer_sum(pub.layers["unspliced"], 1)
    ss, su = layer_sum(out.layers["spliced"], 1), layer_sum(out.layers["unspliced"], 1)
    labels = pub.obs[label_column].astype(str).to_numpy()
    rows, fence_info, diff = fraction_by_label(labels, ps, pu, ss, su)
    pd.DataFrame(rows).to_csv(f"{out_prefix}.unspliced_fraction_by_{label_column}.tsv", sep="\t", index=False,
                              float_format="%.6g")
    fraction_by_label_figure(f"{out_prefix}.unspliced_fraction_by_{label_column}.png",
                             f"{name}: per-cell unspliced fraction by {label_column} ({len(pcells)} cells)",
                             labels, frac_su(ps, pu), frac_su(ss, su), rows, label_colors(pub, label_column),
                             fence_info["fence"])
    # 下に外れる細胞の、他のカテゴリの列（clusters_coarse など）での内訳
    low = ~np.isnan(diff) & (diff < fence_info["fence"])
    other = {}
    for c in pub.obs.columns:
        if c != label_column and hasattr(pub.obs[c], "cat"):
            vc = pub.obs[c].astype(str)[low].value_counts()
            other[c] = {str(k): int(v) for k, v in vc.items()}
    fence_info["below_fence_by_other_columns"] = other
    fence_info["below_fence_umi"] = describe(out.obs["starsolo_n_umi_gene"].to_numpy()[low]) \
        if "starsolo_n_umi_gene" in out.obs else None
    fence_info["others_umi"] = describe(out.obs["starsolo_n_umi_gene"].to_numpy()[~low]) \
        if "starsolo_n_umi_gene" in out.obs else None

    info = {
        "name": name,
        "geo_id": geo_id,
        "sample_id": sample_id,
        "h5ad": os.path.basename(h5ad),
        "h5ad_size": os.path.getsize(h5ad),
        "h5ad_sha256": sha256_of(h5ad),
        "n_cells": int(out.n_obs),
        "n_genes": int(out.n_vars),
        "published": {"file": os.path.basename(published), "n_cells": len(pcells), "n_genes": len(pub_names),
                      "x_total": pub_x_total, "spliced_total": pub_s_total,
                      "unspliced_total": float(pub.layers["unspliced"].sum()),
                      "x_equals_spliced": same(pub.X, pub.layers["spliced"])},
        "starsolo": {"file": os.path.basename(starsolo), "n_cells": int(st.n_obs), "n_genes": int(st.n_vars),
                     "n_cells_not_used": int(st.n_obs - len(pcells)), "n_genes_not_used": int(st.n_vars - len(sj))},
        "x_source": x_source,
        "output_totals": {"X": float(out.X.sum()), **{k: float(out.layers[k].sum()) for k in out.layers},
                          "x_equals_spliced": same(out.X, out.layers["spliced"])},
        "counts": fractions(ss.sum(), su.sum(), float(out.layers["ambiguous"].sum())),
        "per_cell_unspliced_fraction": per_cell_fraction(ss, su),
        "gene_mapping": gene_map,
        "label_column": label_column,
        "obsm_keys": list(obsm_keys),
        "obs_columns": [str(c) for c in out.obs.columns],
        "uns_copied": copied_uns,
        "fraction_by_label": rows,
        "below_fence": fence_info,
        "container": {"uri": redact_registry(container), "digest": container_digest,
                      "revision": os.environ.get("RNAVELOCITY_REVISION")},
        "rnavelocity_version": __version__,
        "python": platform.python_version(),
        "packages": package_versions(),
    }
    write_json(f"{out_prefix}.velocity_input.json", info)
    return info


# ---------------------------------------------------------------- 本番の velocity の入力（細胞型アノテーションの CSV）

DEFAULT_CELL_ID_REGEX = r"^(?P<barcode>[ACGTN]{16})"


def parse_sample_filter(items):
    """["列=値", ...] を [(列, 値), ...] にする。"""
    out = []
    for s in items or []:
        if "=" not in s:
            raise SystemExit(f"--sample-filter は <列>=<値> の形にしてください: {s}")
        k, v = s.split("=", 1)
        if not k:
            raise SystemExit(f"--sample-filter の列名が空です: {s}")
        out.append((k, v))
    return out


MAP_SAMPLE_COLUMN = "sample_id"
MAP_BARCODE_COLUMN = "cell_barcode"


def load_starsolo_samples(starsolo, cell_id_map=None, cell_id_map_column="cell_id"):
    """STARsolo の h5ad（[(試料, パス), ...]）を読み、1つの AnnData と記録を返す。

    - cell_id_map が無いとき：h5ad は1つだけ（試料の名前は無くてよい）。細胞名はそのまま（バーコードの先頭16文字）。
    - cell_id_map があるとき：表（タブ区切り。列 sample_id・cell_barcode・<cell_id_map_column>）で、試料ごとに細胞名（バーコード）を
      細胞 ID にしてから縦にまとめる。表に無いバーコード・試料の名前の重複・まとめた後の細胞 ID の重複・試料の間の遺伝子の違いは止める。
      obs の sample に試料の名前を入れる（annotated_input で starsolo_sample になる）。
    """
    import anndata as ad
    import pandas as pd
    import scipy.sparse as sp

    if not starsolo:
        raise SystemExit("--starsolo がありません")
    if cell_id_map is None:
        if len(starsolo) != 1:
            raise SystemExit("試料が複数のときは --cell-id-map（試料・バーコード → 細胞 ID の表）が必要です")
        st = ad.read_h5ad(starsolo[0][1])
        for k in VELOCYTO_LAYERS:
            if k not in st.layers:
                raise SystemExit(f"STARsolo の h5ad に layers の {k} がありません")
        return st, None
    samples = [s for s, _ in starsolo]
    if any(not s for s in samples):
        raise SystemExit("--cell-id-map を使うときは、--starsolo を <試料>=<h5ad> の形にしてください")
    if len(set(samples)) != len(samples):
        raise SystemExit(f"--starsolo の試料の名前が重複しています: {samples}")
    m = pd.read_csv(cell_id_map, sep="\t", dtype=str, keep_default_na=False)
    need = [MAP_SAMPLE_COLUMN, MAP_BARCODE_COLUMN, cell_id_map_column]
    miss = [c for c in need if c not in m.columns]
    if miss:
        raise SystemExit(f"--cell-id-map に列 {miss} がありません（列: {list(m.columns)}）")
    if m.duplicated([MAP_SAMPLE_COLUMN, MAP_BARCODE_COLUMN]).any():
        raise SystemExit("--cell-id-map に、同じ試料・同じバーコードの行が重複しています")
    parts, per_sample, var = [], [], None
    for sample, path in starsolo:
        st = ad.read_h5ad(path)
        for k in VELOCYTO_LAYERS:
            if k not in st.layers:
                raise SystemExit(f"{sample}: STARsolo の h5ad に layers の {k} がありません")
        if var is None:
            var = st.var.copy()
        elif list(st.var_names) != list(var.index):
            raise SystemExit(f"{sample}: 遺伝子（var_names）とその並びが、最初の試料と違います")
        mm = m.loc[m[MAP_SAMPLE_COLUMN] == sample]
        if len(mm) == 0:
            raise SystemExit(f"--cell-id-map に試料 {sample} の行がありません（試料: {sorted(set(m[MAP_SAMPLE_COLUMN]))}）")
        cmap = dict(zip(mm[MAP_BARCODE_COLUMN], mm[cell_id_map_column]))
        bcs = [str(b) for b in st.obs_names]
        unmapped = [b for b in bcs if b not in cmap]
        if unmapped:
            raise SystemExit(f"{sample}: --cell-id-map に無いバーコードが {len(unmapped)} 個あります（例: {unmapped[:3]}）")
        st.obs_names = pd.Index([cmap[b] for b in bcs])
        st.obs["sample"] = sample
        parts.append(st)
        per_sample.append({"sample": sample, "file": os.path.basename(path), "n_cells": int(st.n_obs)})
    names = [str(c) for p_ in parts for c in p_.obs_names]
    if len(set(names)) != len(names):
        dup = pd.Series(names)[pd.Series(names).duplicated()].tolist()
        raise SystemExit(f"試料をまとめると細胞 ID が重複します（{len(dup)} 個。例: {dup[:3]}）")
    obs = pd.concat([p_.obs for p_ in parts])
    layers = {k: sp.vstack([sp.csr_matrix(p_.layers[k]) for p_ in parts]).tocsr() for k in VELOCYTO_LAYERS}
    X = sp.vstack([sp.csr_matrix(p_.X) for p_ in parts]).tocsr()
    st = ad.AnnData(X=X, obs=obs, var=var, layers=layers)
    return st, {"file": os.path.basename(cell_id_map), "cell_id_column": cell_id_map_column, "samples": per_sample}


def annotated_input(starsolo, annotation, cell_id_column, label_column, embedding_columns, name, out_prefix,
                    cell_id_regex=DEFAULT_CELL_ID_REGEX, sample_filter=(), embedding_key="X_umap", color_column=None,
                    max_missing_fraction=0.05, x_source="spliced", container="", container_digest="", geo_id="",
                    sample_id="", cell_id_map=None, cell_id_map_column="cell_id"):
    """STARsolo の h5ad（to_anndata の出力）と細胞型アノテーションの CSV（細胞 ID・ラベル・埋め込み）から、本番の velocity の入力を作る。

    公開 h5ad の無い本番のデータ用（docs/architecture.md 2.3節）。練習 B の velocity_input と同じく、X は既定で STARsolo の spliced。
    - 細胞型アノテーションの CSV の行を sample_filter（[(列, 値), ...]。全て一致する行だけ）で1試料に絞る。
    - starsolo は [(試料, h5ad), ...]（文字列1つなら1試料）。cell_id_map があれば load_starsolo_samples で細胞名を細胞 ID にして
      まとめ、細胞型アノテーションの CSV の細胞 ID とそのまま対応づける（cell_id_regex は使わない）。
    - 細胞 ID（cell_id_column の列）から、cell_id_regex の名前付きグループ barcode（16文字）を取り出し、STARsolo の細胞名
      （to_anndata の obs_names。バーコードの先頭16文字）と対応づける。例：Seurat で試料を合わせた「AAAC…-1_3」は既定の正規表現で、
      「Female3_AAAC…-1」は r"^Female3_(?P<barcode>[ACGTN]{16})" で。正規表現に合わない行・重複は止める。
    - STARsolo の細胞セットに無い細胞は除き、数を記録する。その割合が max_missing_fraction を超えたら止める
      （STARsolo の細胞の判定が著者より厳しすぎる。fastq_counts の expected_cells を見直す）。
    - 細胞の並びは細胞型アノテーションの CSV の並び。遺伝子は STARsolo の全遺伝子（var_names は遺伝子 ID、gene_symbols は遺伝子名）。
    - X：x_source が spliced（既定）なら STARsolo の spliced、gene なら Gene。layers = spliced・unspliced・ambiguous・gene。
    - obs：細胞型アノテーションの CSV の列（文字列。label_column はカテゴリ）、元の細胞 ID（annotation_cell_id）、STARsolo の集計の列（starsolo_）。
    - obsm[embedding_key]：embedding_columns の列（数値。欠けがあれば止める）。embedding_columns が空（[]）なら埋め込みを入れない
      （著者の埋め込みが公開されていないデータ。velocity_batch で作り直す〔analysis.embeddings の from: recompute〕。GSE229578）。
    - uns[<label_column>_colors]：color_column があれば、カテゴリの順の色（同じラベルに違う色があれば止める）。
    - あわせて、ラベルごとの unspliced の割合の表（<out_prefix>.unspliced_fraction_by_<label_column>.tsv）と記録（.annotated_input.json）を書く。
    """
    import anndata as ad
    import pandas as pd

    if x_source not in X_SOURCES:
        raise SystemExit(f"x_source は {X_SOURCES} のどれかにしてください: {x_source}")
    if not (0 <= max_missing_fraction < 1):
        raise SystemExit(f"max_missing_fraction は 0 以上 1 未満にしてください: {max_missing_fraction}")
    rx = re.compile(cell_id_regex)
    if "barcode" not in rx.groupindex:
        raise SystemExit(f"cell_id_regex に名前付きグループ (?P<barcode>...) がありません: {cell_id_regex}")
    if isinstance(starsolo, str):
        starsolo = [("", starsolo)]
    st, map_info = load_starsolo_samples(list(starsolo), cell_id_map, cell_id_map_column)
    tab = pd.read_csv(annotation, dtype=str, keep_default_na=False)
    need = [cell_id_column, label_column] + list(embedding_columns) + [c for c, _ in sample_filter] + \
        ([color_column] if color_column else [])
    miss = [c for c in dict.fromkeys(need) if c not in tab.columns]
    if miss:
        raise SystemExit(f"細胞型アノテーションの CSV に列 {miss} がありません（列: {list(tab.columns)}）")
    if len(embedding_columns) not in (0, 2):
        raise SystemExit(f"embedding_columns は2列（埋め込みが無いときは空）にしてください: {embedding_columns}")
    n_rows = int(len(tab))
    keep = np.ones(n_rows, dtype=bool)
    for c, v in sample_filter:
        keep &= (tab[c] == v).to_numpy()
    tab = tab.loc[keep].reset_index(drop=True)
    if len(tab) == 0:
        raise SystemExit(f"sample_filter {sample_filter} に合う行がありません")

    ids = tab[cell_id_column].astype(str).tolist()
    if map_info is not None:
        # 細胞名を細胞 ID にしてあるので、そのまま対応づける
        barcodes = list(ids)
        if len(set(barcodes)) != len(barcodes):
            dup = pd.Series(barcodes)[pd.Series(barcodes).duplicated()].tolist()
            raise SystemExit(f"細胞型アノテーションの CSV の細胞 ID に重複があります（{len(dup)} 個。例: {dup[:3]}）")
    else:
        barcodes, bad = [], []
        for x in ids:
            m = rx.search(x)
            if not m or len(m.group("barcode")) != BARCODE_LEN:
                bad.append(x)
                barcodes.append(None)
            else:
                barcodes.append(m.group("barcode"))
        if bad:
            raise SystemExit(f"細胞 ID のうち {len(bad)} 個が cell_id_regex（{cell_id_regex}）に合いません（例: {bad[:3]}）")
        if len(set(barcodes)) != len(barcodes):
            dup = pd.Series(barcodes)[pd.Series(barcodes).duplicated()].tolist()
            raise SystemExit(f"変換した細胞 ID（バーコード）に重複があります（{len(dup)} 個。例: {dup[:3]}）。sample_filter で1試料に絞ってください")

    st_pos = {str(c): i for i, c in enumerate(st.obs_names)}
    found = np.array([b in st_pos for b in barcodes])
    n_missing = int((~found).sum())
    frac_missing = n_missing / len(barcodes)
    missing_examples = [ids[i] for i in np.flatnonzero(~found)[:5]]
    if frac_missing > max_missing_fraction:
        raise SystemExit(f"細胞型アノテーションの CSV の細胞のうち {n_missing} 個（{frac_missing:.1%}）が STARsolo の h5ad にありません"
                         f"（上限 {max_missing_fraction:.1%}。例: {missing_examples}）")
    tab = tab.loc[found].reset_index(drop=True)
    barcodes = [b for b, f in zip(barcodes, found) if f]
    si = np.array([st_pos[b] for b in barcodes], dtype=np.int64)

    emb = None
    if embedding_columns:
        emb = tab[list(embedding_columns)].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float32)
    if emb is not None and np.isnan(emb).any():
        raise SystemExit(f"埋め込みの列 {embedding_columns} に数でない値・欠けがあります（{int(np.isnan(emb).any(axis=1).sum())} 細胞）")

    def take(m):
        return m[si].tocsr().astype(np.float32)

    layers = {k: take(st.layers[k]) for k in VELOCYTO_LAYERS}
    layers["gene"] = take(st.X)
    obs = pd.DataFrame(index=pd.Index(barcodes))
    obs["annotation_cell_id"] = tab[cell_id_column].to_numpy()
    for c in tab.columns:
        if c in (cell_id_column,) or c in embedding_columns:
            continue
        obs[c] = tab[c].to_numpy()
    cats = sorted(set(obs[label_column]))
    obs[label_column] = pd.Categorical(obs[label_column], categories=cats)
    for c in st.obs.columns:
        obs[f"starsolo_{c}"] = st.obs[c].to_numpy()[si]
    var = st.var.copy()
    out = ad.AnnData(X=(layers["spliced"] if x_source == "spliced" else layers["gene"]).copy(), obs=obs, var=var,
                     layers=layers)
    if emb is not None:
        out.obsm[embedding_key] = emb
    colors = None
    if color_column:
        pairs = tab[[label_column, color_column]].drop_duplicates()
        if pairs[label_column].duplicated().any():
            raise SystemExit(f"{color_column} の色が、同じ {label_column} の中で一つに決まりません")
        cmap = dict(zip(pairs[label_column], pairs[color_column]))
        colors = [cmap[c] for c in cats]
        out.uns[f"{label_column}_colors"] = np.asarray(colors).astype(str)
    out.uns["annotated_input"] = {
        "name": name, "geo_id": geo_id, "sample_id": sample_id,
        "starsolo": ",".join(os.path.basename(p_) for _, p_ in starsolo), "annotation": os.path.basename(annotation),
        "x": f"STARsolo {'spliced' if x_source == 'spliced' else 'Gene'}",
        "layers": "STARsolo Velocyto（spliced・unspliced・ambiguous）と Gene（gene）",
        "obs_obsm": "細胞型アノテーションの CSV から付けた",
    }
    h5ad = f"{out_prefix}.h5ad"
    out.write_h5ad(h5ad, compression="gzip")

    ss, su = layer_sum(out.layers["spliced"], 1), layer_sum(out.layers["unspliced"], 1)
    sa = layer_sum(out.layers["ambiguous"], 1)
    sf = frac_su(ss, su)
    labels = out.obs[label_column].astype(str).to_numpy()
    rows = []
    for lab in cats:
        m = labels == lab
        ok = m & ~np.isnan(sf)
        s_, u_ = float(ss[m].sum()), float(su[m].sum())
        rows.append({"label": lab, "n_cells": int(m.sum()), "spliced": s_, "unspliced": u_, "ambiguous": float(sa[m].sum()),
                     "unspliced_fraction": u_ / (s_ + u_) if s_ + u_ > 0 else None,
                     "per_cell_median": float(np.median(sf[ok])) if ok.any() else None})
    pd.DataFrame(rows).to_csv(f"{out_prefix}.unspliced_fraction_by_{label_column}.tsv", sep="\t", index=False,
                              float_format="%.6g")
    info = {
        "name": name,
        "geo_id": geo_id,
        "sample_id": sample_id,
        "h5ad": os.path.basename(h5ad),
        "h5ad_size": os.path.getsize(h5ad),
        "h5ad_sha256": sha256_of(h5ad),
        "n_cells": int(out.n_obs),
        "n_genes": int(out.n_vars),
        "annotation": {"file": os.path.basename(annotation), "n_rows": n_rows,
                       "sample_filter": [f"{c}={v}" for c, v in sample_filter], "n_rows_after_filter": int(len(found)),
                       "cell_id_column": cell_id_column,
                       "cell_id_regex": cell_id_regex if map_info is None else None,
                       "cell_id_map": map_info,
                       "n_missing_in_starsolo": n_missing, "fraction_missing_in_starsolo": frac_missing,
                       "max_missing_fraction": max_missing_fraction, "missing_examples": missing_examples},
        "starsolo": {"file": ",".join(os.path.basename(p_) for _, p_ in starsolo), "n_cells": int(st.n_obs),
                     "n_genes": int(st.n_vars), "n_cells_not_used": int(st.n_obs - out.n_obs),
                     "per_sample": ([{**x, "n_cells_used": int((out.obs["starsolo_sample"] == x["sample"]).sum())}
                                     for x in map_info["samples"]] if map_info else None)},
        "x_source": x_source,
        "label_column": label_column,
        "n_labels": len(cats),
        "label_counts": {r["label"]: r["n_cells"] for r in rows},
        "embedding": {"key": embedding_key, "columns": list(embedding_columns)} if embedding_columns else None,
        "label_colors": dict(zip(cats, colors)) if colors else None,
        "output_totals": {"X": float(out.X.sum()), **{k: float(out.layers[k].sum()) for k in out.layers}},
        "counts": fractions(ss.sum(), su.sum(), float(sa.sum())),
        "per_cell_unspliced_fraction": per_cell_fraction(ss, su),
        "obs_columns": [str(c) for c in out.obs.columns],
        "fraction_by_label": rows,
        "container": {"uri": redact_registry(container), "digest": container_digest,
                      "revision": os.environ.get("RNAVELOCITY_REVISION")},
        "rnavelocity_version": __version__,
        "python": platform.python_version(),
        "packages": package_versions(),
    }
    write_json(f"{out_prefix}.annotated_input.json", info)
    return info


# ---------------------------------------------------------------- コマンド


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("to_anndata")
    s.add_argument("--solo-out", required=True)
    s.add_argument("--cells", action="append", required=True, help="<名前>=<barcodes.tsv>（複数可）")
    s.add_argument("--velocyto-filtered-barcodes")
    s.add_argument("--sample-id", required=True)
    s.add_argument("--out-prefix", required=True)
    s = sub.add_parser("qc")
    s.add_argument("--raw-barcodes", required=True)
    s.add_argument("--to-anndata-info", required=True)
    s.add_argument("--published", help="公開 h5ad（本番のデータのように無ければ省く）")
    s.add_argument("--log-final", required=True)
    s.add_argument("--summary", action="append", default=[], help="<名前>=<Summary.csv>（複数可）")
    s.add_argument("--out-prefix", required=True)
    s = sub.add_parser("compare")
    s.add_argument("--geo-id", default="")
    s.add_argument("--sample-id", default="")
    s.add_argument("--published", required=True)
    s.add_argument("--starsolo", action="append", required=True, help="<名前>=<h5ad>（複数可）")
    s.add_argument("--gtf", required=True)
    s.add_argument("--gene-biotypes", required=True, help="カンマ区切り")
    s.add_argument("--container", default="")
    s.add_argument("--container-digest", default="")
    s.add_argument("--out-prefix", required=True)
    s = sub.add_parser("velocity_input")
    s.add_argument("--geo-id", default="")
    s.add_argument("--sample-id", default="")
    s.add_argument("--name", required=True, help="入力の名前（velocity_batch の DatasetSpec の geo_id に使う）")
    s.add_argument("--published", required=True)
    s.add_argument("--starsolo", required=True, help="STARsolo の h5ad（to_anndata の出力）")
    s.add_argument("--gtf", required=True)
    s.add_argument("--gene-biotypes", required=True, help="カンマ区切り")
    s.add_argument("--label-column", required=True)
    s.add_argument("--obsm", default="", help="公開 h5ad から写す obsm のキー（カンマ区切り）")
    s.add_argument("--x-source", default="spliced", choices=X_SOURCES, help="X にする行列（既定 spliced）")
    s.add_argument("--container", default="")
    s.add_argument("--container-digest", default="")
    s.add_argument("--out-prefix", required=True)
    s = sub.add_parser("annotated_input")
    s.add_argument("--geo-id", default="")
    s.add_argument("--sample-id", default="")
    s.add_argument("--name", required=True, help="入力の名前（velocity_batch の DatasetSpec の geo_id に使う）")
    s.add_argument("--starsolo", action="append", required=True,
                   help="STARsolo の h5ad（to_anndata の出力）。試料が複数なら <試料>=<h5ad> を複数")
    s.add_argument("--cell-id-map", help="試料・バーコード → 細胞 ID の表（タブ区切り。列 sample_id・cell_barcode・細胞 ID の列）")
    s.add_argument("--cell-id-map-column", default="cell_id", help="--cell-id-map の細胞 ID の列（既定 cell_id）")
    s.add_argument("--annotation", required=True, help="細胞型アノテーションの CSV（細胞 ID・ラベル・埋め込み）")
    s.add_argument("--cell-id-column", required=True)
    s.add_argument("--cell-id-regex", default=DEFAULT_CELL_ID_REGEX,
                   help="細胞 ID から16文字のバーコードを取り出す正規表現（名前付きグループ barcode）")
    s.add_argument("--sample-filter", action="append", default=[], help="<列>=<値>（複数可。全て一致する行だけ使う）")
    s.add_argument("--label-column", required=True)
    s.add_argument("--embedding-columns", required=True, help="埋め込みの2列（カンマ区切り）。空の文字列なら埋め込みを入れない")
    s.add_argument("--embedding-key", default="X_umap")
    s.add_argument("--color-column", default="")
    s.add_argument("--max-missing-fraction", type=float, default=0.05)
    s.add_argument("--x-source", default="spliced", choices=X_SOURCES, help="X にする行列（既定 spliced）")
    s.add_argument("--container", default="")
    s.add_argument("--container-digest", default="")
    s.add_argument("--out-prefix", required=True)
    a = p.parse_args(argv)

    if a.cmd == "to_anndata":
        info = to_anndata(a.solo_out, parse_named(a.cells, "--cells"), a.sample_id, a.out_prefix,
                          a.velocyto_filtered_barcodes)
        log(json.dumps({s["label"]: s["n_cells"] for s in info["cell_sets"]}, ensure_ascii=False))
    elif a.cmd == "qc":
        out = qc(a.raw_barcodes, a.to_anndata_info, a.published, a.log_final, parse_named(a.summary, "--summary"),
                 a.out_prefix)
        log(json.dumps({"published_cells": out["published_cells"],
                        "cell_sets": {k: v.get("n_published_cells_in_set", v["n_cells"]) for k, v in out["cell_sets"].items()}},
                       ensure_ascii=False, default=_json_default))
    elif a.cmd == "annotated_input":
        emb = [x for x in a.embedding_columns.split(",") if x]
        if a.cell_id_map:
            st_list = parse_named(a.starsolo, "--starsolo")
        else:
            if len(a.starsolo) != 1:
                raise SystemExit("試料が複数のときは --cell-id-map が必要です")
            st_list = [("", a.starsolo[0])]
        out = annotated_input(st_list, a.annotation, a.cell_id_column, a.label_column, emb, a.name, a.out_prefix,
                              a.cell_id_regex, parse_sample_filter(a.sample_filter), a.embedding_key,
                              a.color_column or None, a.max_missing_fraction, a.x_source, a.container,
                              a.container_digest, a.geo_id, a.sample_id, a.cell_id_map or None, a.cell_id_map_column)
        log(json.dumps({k: out[k] for k in ("n_cells", "n_genes", "n_labels", "x_source", "h5ad_sha256")}, ensure_ascii=False))
        log(json.dumps(out["annotation"], ensure_ascii=False))
    elif a.cmd == "velocity_input":
        biotypes = [x for x in a.gene_biotypes.split(",") if x]
        obsm = [x for x in a.obsm.split(",") if x]
        out = velocity_input(a.published, a.starsolo, a.gtf, biotypes, a.name, a.label_column, obsm, a.out_prefix,
                             a.container, a.container_digest, a.geo_id, a.sample_id, a.x_source)
        log(json.dumps({k: out[k] for k in ("n_cells", "n_genes", "x_source", "h5ad_sha256")}, ensure_ascii=False))
    else:
        biotypes = [x for x in a.gene_biotypes.split(",") if x]
        out = compare(a.published, parse_named(a.starsolo, "--starsolo"), a.gtf, biotypes, a.out_prefix,
                      a.container, a.container_digest, a.geo_id, a.sample_id)
        log(json.dumps({k: {"cells": v["cells"]["n_common"], "genes": v["genes"]["n_common"]}
                        for k, v in out["cell_sets"].items()}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
