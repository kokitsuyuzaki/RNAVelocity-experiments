"""分化方向の評価指標：CBDir（Cross-Boundary Direction Correctness）と ICVCoh（In-Cluster Coherence）。

式と前提は docs/methods.md に書いた。原典は次の2つ（式とコードは一致している）。
  - Qiao C, Huang Y. Representation learning of RNA velocity reveals robust cell transitions.
    PNAS 118(49):e2105859118 (2021). https://doi.org/10.1073/pnas.2105859118
    プレプリント（2021-03-20 版、Methods の式 (8) と CBDir・ICVCoh の式）：
    https://www.biorxiv.org/content/10.1101/2021.03.19.436127
  - 著者の実装：https://github.com/qiaochen/VeloAE の veloproj/eval_util.py
    （cross_boundary_correctness、inner_cluster_coh。コミット f5e0625、MIT License）

原典との違い（docs/methods.md 「原典の実装との違い」）
  - 近傍は scanpy / scVelo 0.3.x の obsp["distances"]（自分自身を含まない kNN。scVelo 0.3.4 の
    neighbors は必ず書く）から取る。原典のコードは uns["neighbors"]["indices"]（自分自身を含む。
    scVelo 0.3.4 では近傍の計算方法によって保存されないことがある）を使っており、ICVCoh では
    自分自身との類似度 1 が平均に入る。本実装は原典の式どおり、自分自身を含めない。
  - 境界の細胞が無い遷移ペア・クラスタは、スコアを None にし、全体の平均から外す（原典は nan になる）。
  - 長さ 0 のベクトルとの余弦類似度は 0 とする（原典が使う sklearn の cosine_similarity と同じ）。

数値の部分（cross_boundary_correctness、in_cluster_coherence）は numpy と scipy だけで動く。
AnnData から計算するときは evaluate_adata を使う。
"""

from __future__ import annotations

import math
from typing import Iterable, Sequence

import numpy as np
import scipy.sparse as sp


# ---------------------------------------------------------------- 近傍


def neighbors_from_distances(distances) -> sp.csr_matrix:
    """kNN の距離行列（scanpy の obsp["distances"]）を、近傍の CSR 行列（値は使わない）にする。

    対角（自分自身）は除く。scanpy の distances はもともと自分自身を含まないが、念のため除く。
    """
    m = sp.csr_matrix(distances, copy=True)
    if m.shape[0] != m.shape[1]:
        raise ValueError(f"距離行列が正方行列ではありません: {m.shape}")
    m.setdiag(0)
    m.eliminate_zeros()
    m.sort_indices()
    return m


def _as_neighbor_lists(neighbors, n_cells: int) -> list[np.ndarray]:
    """近傍を「細胞ごとの近傍の番号の配列」のリストにする。

    neighbors は CSR 行列（行 = 細胞、非ゼロの列 = 近傍）か、番号の配列のリスト。
    自分自身は除く。
    """
    if sp.issparse(neighbors):
        m = sp.csr_matrix(neighbors)
        if m.shape != (n_cells, n_cells):
            raise ValueError(f"近傍の行列の形が {m.shape} です（{n_cells} 細胞の正方行列が必要）")
        lists = [m.indices[m.indptr[i]:m.indptr[i + 1]] for i in range(n_cells)]
    else:
        lists = [np.asarray(x, dtype=int) for x in neighbors]
        if len(lists) != n_cells:
            raise ValueError(f"近傍のリストの長さ {len(lists)} が細胞数 {n_cells} と合いません")
    return [np.unique(nb[nb != i]) for i, nb in enumerate(lists)]


# ---------------------------------------------------------------- 余弦類似度


def _cosine_rows(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """a（1本のベクトル）と b の各行との余弦類似度。長さ 0 のベクトルとの類似度は 0。"""
    a = np.asarray(a, dtype=float).ravel()
    b = np.atleast_2d(np.asarray(b, dtype=float))
    na = np.linalg.norm(a)
    nb = np.linalg.norm(b, axis=1)
    denom = na * nb
    out = np.zeros(b.shape[0], dtype=float)
    ok = denom > 0
    out[ok] = (b[ok] @ a) / denom[ok]
    return out


def _mean_or_none(values: Sequence[float]):
    return float(np.mean(values)) if len(values) else None


def _overall(scores: dict) -> float | None:
    vals = [v["score"] for v in scores.values() if v["score"] is not None]
    return float(np.mean(vals)) if vals else None


# ---------------------------------------------------------------- CBDir


def cross_boundary_correctness(
    x_emb,
    v_emb,
    labels: Sequence[str],
    neighbors,
    pairs: Iterable[Sequence[str]],
    return_per_cell: bool = False,
) -> dict:
    """CBDir（Cross-Boundary Direction Correctness, A -> B）。

    遷移ペア (A, B) ごとに、境界の細胞 C_{A->B} = {c ∈ C_A | N(c) ∩ C_B ≠ ∅} について
      CBDir(c) = mean_{c' ∈ C_B ∩ N(c)} cos(v_c, x_{c'} - x_c)
    を求め、境界の細胞で平均する。全体の値は、遷移ペアごとの値の平均（原典と同じ）。

    x_emb   : 細胞 × 次元 の座標（原典は UMAP。obsm["X_umap"]）
    v_emb   : 同じ空間の velocity（原典は obsm["velocity_umap"]）
    labels  : 細胞ごとのクラスタ名
    neighbors : 近傍（CSR 行列か番号の配列のリスト。自分自身は除かれる）
    pairs   : [起点, 終点] の遷移ペアの並び

    戻り値 {"per_pair": {"A -> B": {...}}, "mean": 遷移ペアの平均}
      各遷移ペア：source, target, score（境界の細胞が無ければ None）, n_source_cells, n_boundary_cells,
            n_target_cells（必要なら per_cell）
    """
    x = np.asarray(x_emb, dtype=float)
    v = np.asarray(v_emb, dtype=float)
    lab = np.asarray(labels).astype(str)
    n = x.shape[0]
    if v.shape != x.shape:
        raise ValueError(f"x_emb {x.shape} と v_emb {v.shape} の形が違います")
    if lab.shape[0] != n:
        raise ValueError(f"labels の長さ {lab.shape[0]} が細胞数 {n} と合いません")
    nbs = _as_neighbor_lists(neighbors, n)

    per_pair = {}
    for pair in pairs:
        if len(pair) != 2:
            raise ValueError(f"遷移ペアは [起点, 終点] の2要素です: {pair!r}")
        a, b = str(pair[0]), str(pair[1])
        src = np.flatnonzero(lab == a)
        cell_scores = []
        for c in src:
            tgt = nbs[c][lab[nbs[c]] == b]
            if tgt.size == 0:
                continue
            cell_scores.append(float(_cosine_rows(v[c], x[tgt] - x[c]).mean()))
        rec = {
            "source": a,
            "target": b,
            "score": _mean_or_none(cell_scores),
            "n_source_cells": int(src.size),
            "n_boundary_cells": len(cell_scores),
            "n_target_cells": int((lab == b).sum()),
        }
        if return_per_cell:
            rec["per_cell"] = cell_scores
        per_pair[f"{a} -> {b}"] = rec
    return {"per_pair": per_pair, "mean": _overall(per_pair)}


# ---------------------------------------------------------------- ICVCoh


def in_cluster_coherence(
    velocity,
    labels: Sequence[str],
    neighbors,
    clusters: Iterable[str] | None = None,
    return_per_cell: bool = False,
) -> dict:
    """ICVCoh（In-Cluster Coherence。略称は論文に合わせる）。

    クラスタ A の細胞 c について
      ICVCoh(c) = mean_{c' ∈ C_A ∩ N(c)} cos(v_c, v_{c'})
    を求め（同じクラスタの近傍が無い細胞は除く）、クラスタごとに平均する。
    全体の値は、クラスタごとの値の平均（原典と同じ）。

    velocity : 細胞 × 遺伝子 の velocity（原典は layers["velocity"]。高次元で計算する）
    clusters : 計算するクラスタ（省略するとすべて）

    戻り値 {"per_cluster": {"A": {...}}, "mean": クラスタの平均}
      各クラスタ：score（同じクラスタの近傍を持つ細胞が無ければ None）, n_cells, n_scored_cells
    """
    vel = velocity.toarray() if sp.issparse(velocity) else np.asarray(velocity, dtype=float)
    lab = np.asarray(labels).astype(str)
    n = vel.shape[0]
    if lab.shape[0] != n:
        raise ValueError(f"labels の長さ {lab.shape[0]} が細胞数 {n} と合いません")
    if not np.all(np.isfinite(vel)):
        raise ValueError("velocity に nan / inf があります（evaluate_adata は該当する遺伝子を除いてから渡す）")
    nbs = _as_neighbor_lists(neighbors, n)
    cats = sorted(set(lab)) if clusters is None else [str(c) for c in clusters]

    per_cluster = {}
    for cat in cats:
        cells = np.flatnonzero(lab == cat)
        cell_scores = []
        for c in cells:
            same = nbs[c][lab[nbs[c]] == cat]
            if same.size == 0:
                continue
            cell_scores.append(float(_cosine_rows(vel[c], vel[same]).mean()))
        rec = {"score": _mean_or_none(cell_scores), "n_cells": int(cells.size), "n_scored_cells": len(cell_scores)}
        if return_per_cell:
            rec["per_cell"] = cell_scores
        per_cluster[cat] = rec
    return {"per_cluster": per_cluster, "mean": _overall(per_cluster)}


# ---------------------------------------------------------------- AnnData から


def velocity_gene_mask(adata, vkey: str = "velocity") -> np.ndarray:
    """ICVCoh に使う遺伝子：var[f"{vkey}_genes"] があればその遺伝子で、さらに全細胞で有限の値の遺伝子。"""
    vel = adata.layers[vkey]
    vel = vel.toarray() if sp.issparse(vel) else np.asarray(vel)
    mask = np.all(np.isfinite(vel), axis=0)
    key = f"{vkey}_genes"
    if key in adata.var.columns:
        mask &= adata.var[key].to_numpy(dtype=bool)
    return mask


def evaluate_adata(
    adata,
    pairs: Iterable[Sequence[str]],
    label_key: str,
    basis: str = "umap",
    vkey: str = "velocity",
    neighbors_key: str = "distances",
) -> dict:
    """scVelo で velocity と velocity_embedding を計算した AnnData から CBDir と ICVCoh を求める。

    使うもの
      obs[label_key]                : クラスタ名
      obsp[neighbors_key]           : kNN（scv.pp.moments / scanpy の neighbors が作る距離行列）
      obsm[f"X_{basis}"]            : 埋め込み（CBDir）
      obsm[f"{vkey}_{basis}"]       : 埋め込み上の velocity（scv.tl.velocity_embedding が作る。CBDir）
      layers[vkey]                  : 高次元の velocity（ICVCoh。velocity_gene_mask の遺伝子だけ）
    ICVCoh は、遷移ペアに出てくるクラスタだけでなく、すべてのクラスタについて出す。
    """
    pairs = [tuple(map(str, p)) for p in pairs]
    labels = adata.obs[label_key].astype(str).to_numpy()
    known = set(labels)
    missing = sorted({c for p in pairs for c in p} - known)
    if missing:
        raise ValueError(f"{label_key} に無いクラスタ名があります: {missing}")
    if neighbors_key not in adata.obsp:
        raise ValueError(f"obsp[{neighbors_key!r}] がありません（scv.pp.moments か scanpy の neighbors を先に実行）")
    nb = neighbors_from_distances(adata.obsp[neighbors_key])
    x_key, v_key = f"X_{basis}", f"{vkey}_{basis}"
    for k in (x_key, v_key):
        if k not in adata.obsm:
            raise ValueError(f"obsm[{k!r}] がありません（scv.tl.velocity_embedding(basis={basis!r}) を先に実行）")
    gene_mask = velocity_gene_mask(adata, vkey)
    if not gene_mask.any():
        raise ValueError(f"ICVCoh に使える遺伝子がありません（layers[{vkey!r}] と var['{vkey}_genes'] を確認）")
    vel = adata.layers[vkey][:, gene_mask]

    cbdir = cross_boundary_correctness(adata.obsm[x_key], adata.obsm[v_key], labels, nb, pairs)
    icvcoh = in_cluster_coherence(vel, labels, nb)
    k_per_cell = np.diff(nb.indptr)
    return {
        "metrics_version": 1,
        "label_key": label_key,
        "basis": basis,
        "vkey": vkey,
        "n_cells": int(adata.n_obs),
        "n_neighbors_per_cell": {"min": int(k_per_cell.min()), "max": int(k_per_cell.max())},
        "n_velocity_genes": int(gene_mask.sum()),
        "cbdir": cbdir,
        "icvcoh": icvcoh,
    }


# ---------------------------------------------------------------- 色（光変換など）と latent time の順位相関


def color_fraction_vs_time(labels, colors, latent_time, value: str, exclude_values: Iterable[str] = (),
                           clusters: Sequence[str] | None = None, min_cells: int = 20) -> dict:
    """クラスタごとの「色が value の細胞の割合」と latent time の中央値の Spearman の順位相関。

    velocity とは別の、データの中の時間の手がかり（GSE288441 の光変換の色：green = 印を付けた後に発現を始めた新しい細胞）と、
    velocity から作った latent time の向きが合うかを確かめる（docs/reports/GSE288441/summary.md 5節の案2）。
    - 割合の分母は、色が exclude_values（例：NA）でない細胞。分母が min_cells 未満のクラスタは除く。
    - latent time はクラスタの全細胞の中央値（参考に平均も書く）。
    - clusters を渡せばそのクラスタだけ（例：expected_transitions に出てくる系列のクラスタ）。None なら全クラスタ。
    - 相関（rho）は、新しい細胞が多いクラスタほど latent time が早い（負）ことが期待。3 クラスタ未満なら None。
    """
    from scipy.stats import spearmanr

    labels = np.asarray(labels).astype(str)
    colors = np.asarray(colors).astype(str)
    t = np.asarray(latent_time, dtype=float)
    excl = {str(x) for x in exclude_values}
    names = list(dict.fromkeys(clusters)) if clusters is not None else sorted(set(labels))
    rows, skipped = [], []
    for c in names:
        m = labels == c
        known = m & ~np.isin(colors, list(excl))
        n_known = int(known.sum())
        tt = t[m & np.isfinite(t)]
        if n_known < min_cells or tt.size == 0:
            skipped.append({"cluster": c, "n_cells": int(m.sum()), "n_color_known": n_known})
            continue
        rows.append({"cluster": c, "n_cells": int(m.sum()), "n_color_known": n_known,
                     "n_value": int((known & (colors == value)).sum()),
                     "fraction": float((known & (colors == value)).sum() / n_known),
                     "latent_time_median": float(np.median(tt)), "latent_time_mean": float(np.mean(tt))})
    rho = p = None
    if len(rows) >= 3:
        r = spearmanr([x["fraction"] for x in rows], [x["latent_time_median"] for x in rows])
        rho, p = float(r[0]), float(r[1])   # scipy の版で返す型が違うので、位置で取る
        rho, p = (rho if np.isfinite(rho) else None), (p if np.isfinite(p) else None)
    return {"value": value, "exclude_values": sorted(excl), "min_cells": min_cells, "n_clusters": len(rows),
            "spearman_rho": rho, "p_value": p, "per_cluster": rows, "skipped": skipped}


def to_jsonable(obj):
    """None・float の nan を JSON で扱える形にする（nan は None にする）。"""
    if isinstance(obj, dict):
        return {str(k): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, float) and math.isnan(obj):
        return None
    if isinstance(obj, np.generic):
        return to_jsonable(obj.item())
    return obj
