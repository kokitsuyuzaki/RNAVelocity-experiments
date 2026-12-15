"""A（下流の再現）の各段階：整形 → 前処理 → velocity 推定 → 可視化・評価 → まとめ（docs/architecture.md 2.1節）。

HealthOmics のタスク（workflows/velocity_downstream/main.wdl）から、次の形で呼ぶ。
  python -m rnavelocity.pipeline prepare    --config C --matrix M --matrix-format F [--annotation A] --inspect-summary S --out-prefix P
  python -m rnavelocity.pipeline preprocess --config C --input P.prepared.h5ad --out-prefix P
  python -m rnavelocity.pipeline velocity   --config C --input P.preprocessed.h5ad --mode stochastic|dynamical --n-jobs N --out-prefix P
  python -m rnavelocity.pipeline summarize  --config C --input P.<mode>.h5ad --mode M --out-prefix P
  python -m rnavelocity.pipeline finalize   --config C --info ... --metrics ... --container URI --container-digest D --out-prefix P

--config は 1データ分の解析条件の JSON（scripts/make_run_inputs.py が config/datasets.yaml から作る。
docs/methods.md 2節）。各段階は、段階ごとの記録を <P>.<段階>.info.json に書き、finalize がまとめて
<P>.run_info.json と <P>.metrics.json にする。
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import sys
import time
from importlib import metadata

import numpy as np

from . import __version__
from . import metrics as M

MODES = ("stochastic", "dynamical")
EMBED_FROM = ("obsm", "annotation", "recompute")
ROLES = ("primary", "reference")
# クラスタの色の選び方（analysis.label_palette。docs/methods.md 2.1）
#   data   = label_color_column の列 → 無ければ matrix（h5ad）の uns の色をクラスタ名で対応づけて使う → どちらも無ければ scanpy の既定
#   scanpy = データの色を使わず、scanpy の既定のパレットにする（データの色が見分けにくいとき）
PALETTES = ("data", "scanpy")
# latent time の始点にするクラスタの細胞の印（obs の列。scv.tl.latent_time の root_key に渡す）
ROOT_KEY = "latent_time_root"
# sc.pp.neighbors の近傍の求め方（preprocess。細胞の数によらず sklearn の総当たりに固定する。2026-11-28）
NEIGHBORS_TRANSFORMER = "sklearn"
PACKAGES = ("scvelo", "scanpy", "anndata", "numpy", "scipy", "pandas", "scikit-learn", "umap-learn",
            "numba", "matplotlib", "loompy", "h5py")


def log(*x):
    print(*x, file=sys.stderr, flush=True)


# ---------------------------------------------------------------- 解析条件


def load_config(path: str) -> dict:
    """解析条件の JSON を読み、形を確かめる。"""
    with open(path, encoding="utf-8") as f:
        cfg = json.loads(f.read().strip())
    validate_config(cfg)
    return cfg


def validate_config(cfg: dict) -> None:
    def need(cond, msg):
        if not cond:
            raise ValueError(f"解析条件: {msg}")

    for k in ("geo_id", "label_column", "preprocess", "embeddings", "expected_transitions"):
        need(k in cfg, f"{k} がありません")
    pp = cfg["preprocess"]
    for k in ("min_shared_counts", "n_top_genes", "n_pcs", "n_neighbors"):
        need(isinstance(pp.get(k), int) and not isinstance(pp.get(k), bool) and pp[k] > 0,
             f"preprocess.{k} は正の整数です")
    embs = cfg["embeddings"]
    need(isinstance(embs, list) and embs, "embeddings が空です")
    bases = [e.get("basis") for e in embs]
    need(len(set(bases)) == len(bases), f"embeddings の basis が重複しています: {bases}")
    need(sum(e.get("role") == "primary" for e in embs) == 1, "embeddings の role: primary はちょうど1つです")
    for e in embs:
        need(isinstance(e.get("basis"), str) and e["basis"], "embeddings の basis がありません")
        need(e.get("from") in EMBED_FROM, f"embeddings の from は {EMBED_FROM} のどれかです: {e.get('from')}")
        need(e.get("role") in ROLES, f"embeddings の role は {ROLES} のどちらかです: {e.get('role')}")
        if e["from"] == "obsm":
            need(isinstance(e.get("key"), str), f"{e['basis']}: from: obsm には key が必要です")
        if e["from"] == "annotation":
            need(isinstance(e.get("columns"), list) and len(e["columns"]) == 2,
                 f"{e['basis']}: from: annotation には columns（2列）が必要です")
    sub = cfg.get("subset")
    if sub is not None:
        need(isinstance(sub.get("column"), str) and isinstance(sub.get("values"), list) and sub["values"],
             "subset は {column, values} です")
    # 版5で足した項目。無いとき（それより前の解析条件）は data・自動推定として扱う
    need(cfg.get("label_palette", "data") in PALETTES, f"label_palette は {PALETTES} のどちらかです: {cfg.get('label_palette')}")
    root = cfg.get("latent_time_root")
    need(root is None or (isinstance(root, str) and root), "latent_time_root はクラスタ名（文字列）か null です")
    et = cfg["expected_transitions"]
    need(et.get("label_column") == cfg["label_column"], "expected_transitions.label_column が label_column と違います")
    pairs = [tuple(p) for p in et.get("pairs") or []]
    need(pairs and all(len(p) == 2 for p in pairs), "expected_transitions.pairs は [起点, 終点] の遷移ペアの並びです")
    for c in et.get("caution") or []:
        need(tuple(c.get("pair") or ()) in pairs, f"caution の遷移ペアが pairs にありません: {c.get('pair')}")
    # 色と latent time の順位相関（analysis.color_check。GSE288441 の光変換の色）。無ければ計算しない
    cc = cfg.get("color_check")
    if cc is not None:
        need(isinstance(cc, dict), "color_check は辞書か null です")
        need(set(cc) <= COLOR_CHECK_KEYS and {"column", "value"} <= set(cc),
             f"color_check のキーは {sorted(COLOR_CHECK_KEYS)}（column・value は必須）です: {sorted(cc)}")
        need(isinstance(cc["column"], str) and cc["column"] and isinstance(cc["value"], str) and cc["value"],
             "color_check.column・value は空でない文字列です")
        need(all(isinstance(x, str) for x in cc.get("exclude_values") or []), "color_check.exclude_values は文字列の並びです")
        mc = cc.get("min_cells", 20)
        need(isinstance(mc, int) and not isinstance(mc, bool) and mc > 0, "color_check.min_cells は正の整数です")
        need(cc.get("expected_sign", "negative") in ("negative", "positive"), "color_check.expected_sign は negative・positive です")


COLOR_CHECK_KEYS = {"column", "value", "exclude_values", "min_cells", "expected_sign", "source"}


def color_check(adata, cfg: dict, mode: str):
    """analysis.color_check があれば、クラスタごとの色の割合と latent time の順位相関（metrics.color_fraction_vs_time）。

    系列（expected_transitions の遷移ペアに出てくるクラスタ）と、全クラスタ（参考）の2通り。latent time は dynamical だけにある。
    """
    cc = cfg.get("color_check")
    if not cc:
        return None
    out = {"column": cc["column"], "value": cc["value"], "expected_sign": cc.get("expected_sign", "negative")}
    if mode != "dynamical" or "latent_time" not in adata.obs:
        out["skipped"] = "latent time が無い（dynamical の latent time だけで計算する）"
        return out
    if cc["column"] not in adata.obs.columns:
        raise SystemExit(f"color_check の列 {cc['column']} が obs にありません")
    labels = adata.obs[cfg["label_column"]].astype(str).to_numpy()
    colors = adata.obs[cc["column"]].astype(str).to_numpy()
    t = adata.obs["latent_time"].to_numpy(dtype=float)
    lineage = []
    for p in cfg["expected_transitions"]["pairs"]:
        for c in p:
            if c not in lineage:
                lineage.append(c)
    kw = {"exclude_values": cc.get("exclude_values") or [], "min_cells": cc.get("min_cells", 20)}
    for key, clusters in (("lineage", lineage), ("all_clusters", None)):
        r = M.color_fraction_vs_time(labels, colors, t, cc["value"], clusters=clusters, **kw)
        rho = r["spearman_rho"]
        r["agrees"] = None if rho is None else (rho < 0 if out["expected_sign"] == "negative" else rho > 0)
        out[key] = r
    return out


def caution_map(cfg: dict) -> dict:
    return {f"{c['pair'][0]} -> {c['pair'][1]}": c.get("reason") for c in cfg["expected_transitions"].get("caution") or []}


def write_json(path: str, obj) -> None:
    with open(path, "w", encoding="utf-8") as f:
        json.dump(M.to_jsonable(obj), f, ensure_ascii=False, indent=2, allow_nan=False)
        f.write("\n")


def scanpy_palette(n: int) -> list:
    """scanpy の既定のパレット（クラスタの数で選ぶ。scanpy の _set_default_colors_for_categorical_obs と同じ区切り）。"""
    from scanpy.plotting import palettes

    for pal in (palettes.default_20, palettes.default_28, palettes.default_102):
        if n <= len(pal):
            return list(pal[:n])
    return ["#808080"] * n


def data_colors(adata, label: str):
    """matrix（h5ad）の uns の色を、クラスタ名 → 色 の辞書にする。色とカテゴリの数が合わないときは None。

    uns の色は obs のカテゴリの並び順に対応する。整形でカテゴリを並べ替えると位置がずれるので、
    並べ替える前に名前で控えておく（docs/architecture.md 12節の2）。
    """
    key = f"{label}_colors"
    if label not in adata.obs.columns or key not in adata.uns or not hasattr(adata.obs[label], "cat"):
        return None
    cats = [str(c) for c in adata.obs[label].cat.categories]
    colors = [str(c) for c in adata.uns[key]]
    return dict(zip(cats, colors)) if len(cats) == len(colors) else None


def choose_colors(cats: list, palette: str, column_map, uns_map):
    """クラスタの色（cats の順）と、その出どころの説明。色を決めないとき（scanpy に任せる）は (None, 説明)。"""
    if palette == "scanpy":
        return scanpy_palette(len(cats)), "scanpy の既定のパレット（label_palette: scanpy）"
    if column_map is not None:
        return [column_map.get(c, "#808080") for c in cats], "細胞型アノテーションの CSV の列（label_color_column）"
    if uns_map is not None and all(c in uns_map for c in cats):
        return [uns_map[c] for c in cats], "matrix の uns の色（クラスタ名で対応づけ）"
    return None, "指定なし（scanpy が既定の色を付ける）"


def figure_titles(cfg: dict, mode: str) -> dict:
    """図の題名（ASCII だけ。イメージに日本語のフォントが無く、全角文字が「□」になるため。docs/architecture.md 12節の1）。

    キーは埋め込みの basis と "latent_time"。
    """
    out = {e["basis"]: f"{cfg['geo_id']} {mode} / {e['basis']} ({e['role']})" for e in cfg["embeddings"]}
    primary = next(e["basis"] for e in cfg["embeddings"] if e["role"] == "primary")
    out["latent_time"] = f"{cfg['geo_id']} latent time / {primary} (root: {cfg.get('latent_time_root') or 'auto'})"
    return out


def write_h5ad(adata, path: str) -> None:
    # 書き出せない型が uns に残らないように、値の型をそろえてから書く
    adata.write_h5ad(path, compression="gzip")


# ---------------------------------------------------------------- 整形


def prepare(args) -> None:
    from .io import join_annotation, read_matrix

    t0 = time.time()
    cfg = load_config(args.config)
    with open(args.inspect_summary, encoding="utf-8") as f:
        insp = json.load(f)
    if not (insp.get("has_spliced") and insp.get("has_unspliced")):
        raise SystemExit(f"{cfg['geo_id']}: spliced / unspliced がありません（データ確認の summary.json）")

    adata = read_matrix(args.matrix, args.matrix_format)
    info = {"step": "prepare", "n_cells_input": int(adata.n_obs), "n_genes_input": int(adata.n_vars)}
    log("入力:", adata)
    # matrix の色は、絞り込みやカテゴリの並べ替えの前に、クラスタ名で控える
    uns_map = data_colors(adata, cfg["label_column"])

    if args.annotation:
        adata, ann_info = join_annotation(adata, args.annotation, cfg["annotation_cell_id"], cfg.get("cell_id_slice") or [])
        info["annotation"] = ann_info
        log("細胞型アノテーションの CSV と対応できた細胞:", ann_info["n_matched"])

    label = cfg["label_column"]
    if label not in adata.obs.columns:
        raise SystemExit(f"ラベルの列 {label} がありません（obs の列: {list(adata.obs.columns)}）")
    na = adata.obs[label].isna().to_numpy()
    if na.any():
        adata = adata[~na].copy()
    info["n_cells_label_missing"] = int(na.sum())

    sub = cfg.get("subset")
    if sub:
        if sub["column"] not in adata.obs.columns:
            raise SystemExit(f"絞り込みの列 {sub['column']} がありません")
        values = [str(v) for v in sub["values"]]
        present = set(adata.obs[sub["column"]].astype(str))
        missing = sorted(set(values) - present)
        if missing:
            raise SystemExit(f"絞り込みのクラスタ名がデータにありません: {missing}")
        keep = adata.obs[sub["column"]].astype(str).isin(values).to_numpy()
        adata = adata[keep].copy()
        info["subset"] = {"column": sub["column"], "values": values, "n_cells_after": int(adata.n_obs)}
        log("絞り込み後:", adata.n_obs, "細胞")

    # ラベルは文字列のカテゴリにする（図の色分けと評価のため）。順序は遷移ペアに出てくる順を先にする
    order = []
    for p in cfg["expected_transitions"]["pairs"]:
        for c in p:
            if c not in order:
                order.append(c)
    labels = adata.obs[label].astype(str)
    cats = [c for c in order if c in set(labels)] + sorted(set(labels) - set(order))
    adata.obs[label] = labels.astype("category").cat.set_categories(cats)

    # クラスタの色（analysis.label_palette。docs/methods.md 2.1）。色はカテゴリの並び順（cats）に合わせて uns に入れる
    palette = cfg.get("label_palette", "data")
    color_col = cfg.get("label_color_column")
    column_map = None
    if color_col and color_col in adata.obs.columns and adata.obs[color_col].notna().all():
        cmap = adata.obs[[label, color_col]].astype(str).drop_duplicates().set_index(label)[color_col]
        # クラスタごとに色が1つに決まるときだけ使う
        if cmap.index.is_unique:
            column_map = cmap.to_dict()
    colors, source = choose_colors(cats, palette, column_map, uns_map)
    if colors is None:
        adata.uns.pop(f"{label}_colors", None)
    else:
        adata.uns[f"{label}_colors"] = np.array(colors)
    info["label_colors"] = {"palette": palette, "source": source,
                            "colors": dict(zip(cats, colors)) if colors is not None else None}

    # 埋め込み（前処理で作り直すもの以外）
    emb_info = []
    for e in cfg["embeddings"]:
        key = f"X_{e['basis']}"
        if e["from"] == "obsm":
            if e["key"] not in adata.obsm:
                raise SystemExit(f"obsm に {e['key']} がありません（obsm: {list(adata.obsm.keys())}）")
            adata.obsm[key] = np.asarray(adata.obsm[e["key"]])[:, :2].astype(float)
            emb_info.append({**e, "status": f"obsm[{e['key']}] をそのまま使う"})
        elif e["from"] == "annotation":
            cols = e["columns"]
            miss = [c for c in cols if c not in adata.obs.columns]
            if miss:
                raise SystemExit(f"細胞型アノテーションの CSV に埋め込みの列 {miss} がありません")
            adata.obsm[key] = adata.obs[cols].to_numpy(dtype=float)
            emb_info.append({**e, "status": f"細胞型アノテーションの CSV の {cols} を使う"})
        else:
            emb_info.append({**e, "status": "前処理（preprocess）で作り直す"})
    info["embeddings"] = emb_info

    info.update({
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "cells_per_label": {str(k): int(v) for k, v in adata.obs[label].value_counts().items()},
        "seconds": round(time.time() - t0, 1),
    })
    # 不要な大きい層を落とす（ambiguous など。spliced/unspliced と X は残す）
    for k in list(adata.layers.keys()):
        if k not in ("spliced", "unspliced"):
            del adata.layers[k]
    write_h5ad(adata, f"{args.out_prefix}.prepared.h5ad")
    write_json(f"{args.out_prefix}.prepare.info.json", info)
    log(json.dumps({k: info[k] for k in ("n_cells", "n_genes")}, ensure_ascii=False))


# ---------------------------------------------------------------- 前処理


def preprocess(args) -> None:
    import anndata as ad
    import scanpy as sc
    import scvelo as scv

    t0 = time.time()
    cfg = load_config(args.config)
    pp = cfg["preprocess"]
    adata = ad.read_h5ad(args.input)
    n0 = int(adata.n_vars)

    # scVelo チュートリアルの filter_and_normalize(min_shared_counts, n_top_genes) と同じ手順を、
    # scVelo 0.3.4 の関数で明示的に行う（0.3.4 の filter_and_normalize は遺伝子の絞り込みと log をしない。docs/methods.md 2.2）
    scv.pp.filter_genes(adata, min_shared_counts=pp["min_shared_counts"])
    n1 = int(adata.n_vars)
    scv.pp.normalize_per_cell(adata)
    sc.pp.log1p(adata)
    n_top = min(pp["n_top_genes"], adata.n_vars)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top, flavor="seurat", subset=True)
    n2 = int(adata.n_vars)
    n_pcs = min(pp["n_pcs"], adata.n_vars - 1, adata.n_obs - 1)
    sc.pp.pca(adata, n_comps=n_pcs, random_state=0)
    # 近傍は sklearn の総当たり（KNeighborsTransformer、algorithm="brute"）に固定する。scanpy 1.11.5 は指定が無いと、
    # 細胞が 8,192 以上で pynndescent に切り替わり、pynndescent 0.7.0 の返す csr_array に scipy 1.16.3 では getnnz が無く止まる
    # （GSE229578、12,190 細胞。docs/architecture.md 12節）。8,192 未満では指定が無いときと同じ計算の経路になる
    sc.pp.neighbors(adata, n_neighbors=pp["n_neighbors"], n_pcs=n_pcs, random_state=0, transformer=NEIGHBORS_TRANSFORMER)
    scv.pp.moments(adata, n_pcs=None, n_neighbors=None)

    recomputed = []
    for e in cfg["embeddings"]:
        if e["from"] == "recompute":
            if e["basis"] != "umap":
                raise SystemExit(f"作り直せる埋め込みは umap だけです: {e['basis']}")
            sc.tl.umap(adata, random_state=0)
            recomputed.append("umap")

    info = {
        "step": "preprocess",
        "params": {**pp, "n_top_genes_used": n_top, "n_pcs_used": n_pcs, "neighbors_transformer": NEIGHBORS_TRANSFORMER},
        "n_cells": int(adata.n_obs),
        "n_genes_input": n0,
        "n_genes_after_min_shared_counts": n1,
        "n_genes_after_hvg": n2,
        "recomputed_embeddings": recomputed,
        "seconds": round(time.time() - t0, 1),
    }
    write_h5ad(adata, f"{args.out_prefix}.preprocessed.h5ad")
    write_json(f"{args.out_prefix}.preprocess.info.json", info)
    log(json.dumps(info, ensure_ascii=False))


# ---------------------------------------------------------------- velocity 推定


def velocity(args) -> None:
    import anndata as ad
    import scvelo as scv

    t0 = time.time()
    cfg = load_config(args.config)
    adata = ad.read_h5ad(args.input)
    info = {"step": "velocity", "mode": args.mode, "n_jobs": args.n_jobs}

    if args.mode == "dynamical":
        t = time.time()
        scv.tl.recover_dynamics(adata, n_jobs=args.n_jobs)
        info["seconds_recover_dynamics"] = round(time.time() - t, 1)
        scv.tl.velocity(adata, mode="dynamical")
    else:
        scv.tl.velocity(adata, mode="stochastic")
    info["n_velocity_genes"] = int(adata.var["velocity_genes"].sum()) if "velocity_genes" in adata.var else None

    t = time.time()
    scv.tl.velocity_graph(adata, n_jobs=args.n_jobs, show_progress_bar=False)
    info["seconds_velocity_graph"] = round(time.time() - t, 1)

    if args.mode == "dynamical":
        # 始点（analysis.latent_time_root）：指定があれば、そのクラスタの細胞を始点の候補にする（docs/architecture.md 12節の6）。
        # 指定が無ければ、scVelo の自動推定（terminal_states の root_cells）のまま
        root = cfg.get("latent_time_root")
        kw = {}
        if root:
            labels = adata.obs[cfg["label_column"]].astype(str)
            if root not in set(labels):
                raise SystemExit(f"latent_time_root のクラスタ {root!r} が {cfg['label_column']} にありません")
            adata.obs[ROOT_KEY] = (labels == root).astype(float).to_numpy()
            kw["root_key"] = ROOT_KEY
            info["latent_time_root"] = {"specified": True, "cluster": root, "n_cells": int((labels == root).sum())}
        else:
            info["latent_time_root"] = {"specified": False, "method": "scVelo の自動推定（terminal_states）"}
        try:
            scv.tl.latent_time(adata, **kw)
            info["latent_time"] = "ok"
        except Exception as e:  # 推定できなくても velocity の出力は残す
            info["latent_time"] = f"失敗: {type(e).__name__}: {e}"
            log("latent_time:", info["latent_time"])

    for e in cfg["embeddings"]:
        scv.tl.velocity_embedding(adata, basis=e["basis"])
    info["embeddings"] = [e["basis"] for e in cfg["embeddings"]]
    info["seconds"] = round(time.time() - t0, 1)
    write_h5ad(adata, f"{args.out_prefix}.{args.mode}.h5ad")
    write_json(f"{args.out_prefix}.velocity_{args.mode}.info.json", info)
    log(json.dumps(info, ensure_ascii=False))


# ---------------------------------------------------------------- 可視化・評価


def evaluate(adata, cfg: dict) -> dict:
    """遷移ペアごとの CBDir（埋め込みごと）と、クラスタごとの ICVCoh（高次元。埋め込みに依らない）。"""
    label = cfg["label_column"]
    pairs = [tuple(p) for p in cfg["expected_transitions"]["pairs"]]
    labels = adata.obs[label].astype(str).to_numpy()
    missing = sorted({c for p in pairs for c in p} - set(labels))
    if missing:
        raise SystemExit(f"{label} に無いクラスタ名があります: {missing}")
    nb = M.neighbors_from_distances(adata.obsp["distances"])
    caution = caution_map(cfg)
    cbdir = {}
    for e in cfg["embeddings"]:
        b = e["basis"]
        r = M.cross_boundary_correctness(adata.obsm[f"X_{b}"], adata.obsm[f"velocity_{b}"], labels, nb, pairs)
        for key, rec in r["per_pair"].items():
            rec["caution"] = key in caution
            rec["caution_reason"] = caution.get(key)
        cbdir[b] = {"role": e["role"], "from": e["from"], "per_pair": r["per_pair"], "mean": r["mean"]}
    mask = M.velocity_gene_mask(adata, "velocity")
    icv = M.in_cluster_coherence(adata.layers["velocity"][:, mask], labels, nb)
    k = np.diff(nb.indptr)
    return {
        "n_cells": int(adata.n_obs),
        "n_velocity_genes_used": int(mask.sum()),
        "n_neighbors_per_cell": {"min": int(k.min()), "max": int(k.max())},
        "cbdir": cbdir,
        "icvcoh": icv,
    }


def summarize(args) -> None:
    import anndata as ad
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import scvelo as scv

    t0 = time.time()
    cfg = load_config(args.config)
    adata = ad.read_h5ad(args.input)
    label = cfg["label_column"]
    figures = []

    def save(ax, name):
        fig = ax.get_figure() if hasattr(ax, "get_figure") else plt.gcf()
        fig.savefig(name, dpi=150, bbox_inches="tight")
        plt.close("all")
        figures.append(name)

    titles = figure_titles(cfg, args.mode)
    for e in cfg["embeddings"]:
        b = e["basis"]
        title = titles[b]
        ax = scv.pl.velocity_embedding_stream(adata, basis=b, color=label, title=title, show=False,
                                              legend_loc="right margin", dpi=150)
        save(ax, f"{args.out_prefix}.{args.mode}.{b}.stream.png")
        ax = scv.pl.velocity_embedding(adata, basis=b, color=label, title=title, show=False,
                                       arrow_length=3, arrow_size=2, legend_loc="right margin", dpi=150)
        save(ax, f"{args.out_prefix}.{args.mode}.{b}.arrow.png")
    if args.mode == "dynamical" and "latent_time" in adata.obs:
        b = next(e["basis"] for e in cfg["embeddings"] if e["role"] == "primary")
        ax = scv.pl.scatter(adata, basis=b, color="latent_time", color_map="gnuplot", show=False,
                            title=titles["latent_time"])
        save(ax, f"{args.out_prefix}.{args.mode}.{b}.latent_time.png")

    result = {"mode": args.mode, **evaluate(adata, cfg)}
    cc = color_check(adata, cfg, args.mode)
    if cc is not None:
        result["color_check"] = cc
    write_json(f"{args.out_prefix}.{args.mode}.metrics.json", result)
    write_json(f"{args.out_prefix}.summarize_{args.mode}.info.json",
               {"step": "summarize", "mode": args.mode, "figures": figures, "seconds": round(time.time() - t0, 1)})
    for b, r in result["cbdir"].items():
        log(f"CBDir {args.mode} / {b}:", json.dumps({k: v["score"] for k, v in r["per_pair"].items()}, ensure_ascii=False))
    log(f"ICVCoh {args.mode}:", result["icvcoh"]["mean"])
    if cc is not None and "lineage" in cc:
        log(f"color_check {args.mode}:", json.dumps({k: cc[k]["spearman_rho"] for k in ("lineage", "all_clusters")}))


# ---------------------------------------------------------------- まとめ


def package_versions() -> dict:
    out = {}
    for p in PACKAGES:
        try:
            out[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            out[p] = None
    return out


def finalize(args) -> None:
    cfg = load_config(args.config)
    steps = []
    for p in args.info:
        with open(p, encoding="utf-8") as f:
            steps.append(json.load(f))
    models = {}
    for p in args.metrics:
        with open(p, encoding="utf-8") as f:
            m = json.load(f)
        models[m.pop("mode")] = m
    metrics = {
        "metrics_version": 2,
        "geo_id": cfg["geo_id"],
        "label_column": cfg["label_column"],
        "definitions": "docs/methods.md 1節（CBDir は埋め込み上、ICVCoh は高次元。近傍は前処理の kNN）",
        "embeddings": [{"basis": e["basis"], "role": e["role"], "from": e["from"],
                        **({"key": e["key"]} if "key" in e else {}),
                        **({"columns": e["columns"]} if "columns" in e else {})} for e in cfg["embeddings"]],
        "pairs": cfg["expected_transitions"]["pairs"],
        "caution": cfg["expected_transitions"].get("caution") or [],
        "models": models,
        "revision": os.environ.get("RNAVELOCITY_REVISION"),
    }
    run_info = {
        "geo_id": cfg["geo_id"],
        "container": {
            "uri": args.container,
            "digest": args.container_digest,
            "revision": os.environ.get("RNAVELOCITY_REVISION"),
        },
        "rnavelocity_version": __version__,
        "python": platform.python_version(),
        "packages": package_versions(),
        "config": cfg,
        "steps": steps,
        "written_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }
    write_json(f"{args.out_prefix}.metrics.json", metrics)
    write_json(f"{args.out_prefix}.run_info.json", run_info)
    log("revision:", run_info["container"]["revision"], "digest:", args.container_digest)


# ---------------------------------------------------------------- CLI


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="python -m rnavelocity.pipeline", description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("prepare")
    s.add_argument("--config", required=True)
    s.add_argument("--matrix", required=True)
    s.add_argument("--matrix-format", required=True, choices=["h5ad", "loom"])
    s.add_argument("--annotation", default="")
    s.add_argument("--inspect-summary", required=True)
    s.add_argument("--out-prefix", required=True)
    s.set_defaults(func=prepare)

    s = sub.add_parser("preprocess")
    s.add_argument("--config", required=True)
    s.add_argument("--input", required=True)
    s.add_argument("--out-prefix", required=True)
    s.set_defaults(func=preprocess)

    s = sub.add_parser("velocity")
    s.add_argument("--config", required=True)
    s.add_argument("--input", required=True)
    s.add_argument("--mode", required=True, choices=MODES)
    s.add_argument("--n-jobs", type=int, default=1)
    s.add_argument("--out-prefix", required=True)
    s.set_defaults(func=velocity)

    s = sub.add_parser("summarize")
    s.add_argument("--config", required=True)
    s.add_argument("--input", required=True)
    s.add_argument("--mode", required=True, choices=MODES)
    s.add_argument("--out-prefix", required=True)
    s.set_defaults(func=summarize)

    s = sub.add_parser("finalize")
    s.add_argument("--config", required=True)
    s.add_argument("--info", nargs="+", required=True)
    s.add_argument("--metrics", nargs="+", required=True)
    s.add_argument("--container", required=True)
    s.add_argument("--container-digest", required=True)
    s.add_argument("--out-prefix", required=True)
    s.set_defaults(func=finalize)

    a = p.parse_args(argv)
    log(f"rnavelocity {__version__} {a.cmd}（revision {os.environ.get('RNAVELOCITY_REVISION')}）")
    a.func(a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
