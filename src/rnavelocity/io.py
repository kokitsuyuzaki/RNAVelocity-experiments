"""入力の読み込み：h5ad / loom（.gz を含む）と、細胞型アノテーションの CSV の対応づけ。"""

from __future__ import annotations

import gzip
import os
import shutil
from collections import Counter

import anndata as ad
import numpy as np
import pandas as pd


def read_matrix(path: str, matrix_format: str, workdir: str = ".") -> ad.AnnData:
    """spliced/unspliced の入ったファイルを読む。loom.gz は workdir に展開して読む（/tmp は使わない）。"""
    if matrix_format == "h5ad":
        adata = ad.read_h5ad(path)
    elif matrix_format == "loom":
        if path.endswith(".gz"):
            out = os.path.join(workdir, os.path.basename(path)[:-3])
            with gzip.open(path, "rb") as fi, open(out, "wb") as fo:
                shutil.copyfileobj(fi, fo, length=16 * 1024 * 1024)
            path = out
        from anndata.io import read_loom

        # loom の CellID が obs_names、Gene が var_names になる。spliced/unspliced は layers に入る
        adata = read_loom(path, sparse=True, validate=False)
    else:
        raise ValueError(f"matrix の形式が分かりません: {matrix_format}")
    adata.var_names_make_unique()
    return adata


def join_annotation(
    adata: ad.AnnData,
    annotation_csv: str,
    cell_id_column: str,
    cell_id_slice: list[int] | None = None,
) -> tuple[ad.AnnData, dict]:
    """細胞型アノテーションの CSV の列を obs に足す。対応できなかった細胞は除く。

    matrix の細胞ID（obs_names）を cell_id_slice で切り出し（[開始, 終了] なら x[開始:終了]）、
    細胞型アノテーションの CSV の cell_id_column と照合する。細胞型アノテーションの CSV の ID に重複があれば止める。
    戻り値：(対応できた細胞だけの AnnData, 照合の記録)
    """
    # 細胞ID の列は文字列で読む（数字だけの ID の先頭の 0 が消えないように）
    ann = pd.read_csv(annotation_csv, index_col=0, dtype={cell_id_column: str})
    if cell_id_column not in ann.columns:
        raise ValueError(f"細胞型アノテーションの CSV に列 {cell_id_column} がありません")
    raw = [str(x) for x in adata.obs_names]
    if cell_id_slice:
        lo, hi = int(cell_id_slice[0]), int(cell_id_slice[1])
        ids = [x[lo:hi] for x in raw]
    else:
        ids = raw
    ann_ids = ann[cell_id_column].astype(str)
    if ann_ids.duplicated().any():
        raise ValueError(f"細胞型アノテーションの CSV の {cell_id_column} に重複があります（{int(ann_ids.duplicated().sum())} 件）")
    dup_matrix = sum(v > 1 for v in Counter(ids).values())
    if dup_matrix:
        raise ValueError(f"切り出した細胞ID に重複があります（{dup_matrix} 件）")
    table = ann.set_index(ann_ids)
    matched = np.array([x in table.index for x in ids])
    if not matched.any():
        raise ValueError(f"細胞型アノテーションの CSV の {cell_id_column} と対応できた細胞がありません（matrix の例: {ids[:3]}、細胞型アノテーションの CSV の例: {ann_ids.head(3).tolist()}）")
    out = adata[matched].copy()
    joined = table.loc[[x for x, m in zip(ids, matched) if m]]
    joined.index = out.obs_names
    for c in joined.columns:
        if c in out.obs.columns:
            continue
        out.obs[c] = joined[c].to_numpy()
    info = {
        "annotation_file": os.path.basename(annotation_csv),
        "cell_id_column": cell_id_column,
        "cell_id_slice": list(cell_id_slice) if cell_id_slice else [],
        "n_matrix_cells": len(ids),
        "n_annotation_rows": int(ann.shape[0]),
        "n_matched": int(matched.sum()),
        "n_unmatched_matrix_cells": int((~matched).sum()),
    }
    return out, info
