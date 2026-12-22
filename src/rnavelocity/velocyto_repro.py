"""プラナリア（GSE103633）の「論文結果の再現」：著者のノートブックの関数とパラメータを、現行の velocyto.py（0.17.17）でなぞる。

再現の対象（docs/architecture.md 8節の8、docs/methods.md 3節）
  rajewsky-lab/planarian_lineages の PlanariaVelocytoAnalysis.ipynb（コミット f778d76、2018-04-11 実行。論文 Fig. 3E–G）
  https://github.com/rajewsky-lab/planarian_lineages/blob/f778d76887f557764cd16aae441550caa4a0f23b/PlanariaVelocytoAnalysis.ipynb
  全 19,141細胞、細胞型アノテーションの CSV の著者の tSNE（tSNE1・tSNE2）。パラメータは config/datasets.yaml の repro_velocyto から渡す。

HealthOmics のタスク（workflows/velocyto_repro/main.wdl）から、velocyto イメージで次の形で呼ぶ。
  python -m rnavelocity.velocyto_repro fit      --config C --matrix M --annotation A --n-jobs N --out-prefix P
  python -m rnavelocity.velocyto_repro evaluate --config C --fit P.velocyto.npz --fit-info P.velocyto_fit.info.json \
                                                --container URI --container-digest D --out-prefix P

fit      : ノートブックの cell 4〜28 を同じ順で行い、図（cell 6・22・24・27・28 に当たるもの）と、
           評価に使う配列（<P>.velocyto.npz）、記録（<P>.velocyto_fit.info.json）を書く。
evaluate : <P>.velocyto.npz から、CBDir（tSNE 上）・ICVCoh（高次元）・Markov 過程の始点と終点のクラスタごとの値を
           <P>.velocyto.metrics.json に、記録をまとめて <P>.velocyto.run_info.json に書く。
           numpy・scipy と rnavelocity.metrics だけを使う（velocyto は import しない）。

現行の依存パッケージとの互換の修正は1つだけ（install_np_stack_compat。containers/velocyto/README.md）。
この module は先頭で velocyto・matplotlib を import しない（scvelo イメージの make_run_inputs.py から validate_config を使うため）。
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import platform
import shutil
import sys
import time
import types
from importlib import metadata

import numpy as np

from . import __version__
from . import metrics as M

NOTEBOOK = ("rajewsky-lab/planarian_lineages の PlanariaVelocytoAnalysis.ipynb（コミット f778d76887f5、"
            "https://github.com/rajewsky-lab/planarian_lineages/blob/f778d76887f557764cd16aae441550caa4a0f23b/"
            "PlanariaVelocytoAnalysis.ipynb）")
PACKAGES = ("velocyto", "numpy", "scipy", "scikit-learn", "numba", "matplotlib", "pandas", "loompy", "h5py", "Cython")
# params に必要なキー（値は著者のノートブックの引数。docs/methods.md 3.2）
PARAM_KEYS = ("score_cv_vs_mean", "score_detection_levels", "pca_n_comps_threshold", "knn_imputation",
              "fit_gammas", "calculate_shift", "extrapolate_cell_at_t", "estimate_transition_prob",
              "calculate_embedding_shift", "calculate_grid_arrows", "plot_grid_arrows_min_mass", "markov")
MARKOV_KEYS = ("grid_steps", "forward_n_steps", "backward_n_steps", "forward_percentiles", "backward_percentiles")
EVAL_KEYS = ("n_neighbors",)
FIG_DPI = 100


def log(*x):
    print(*x, file=sys.stderr, flush=True)


# ---------------------------------------------------------------- 解析条件


def load_config(path: str) -> dict:
    with open(path, encoding="utf-8") as f:
        cfg = json.loads(f.read().strip())
    validate_config(cfg)
    return cfg


def validate_config(cfg: dict) -> None:
    """解析条件（scripts/make_run_inputs.py が datasets.yaml の repro_velocyto などから作る）の形を確かめる。"""
    def need(cond, msg):
        if not cond:
            raise ValueError(f"解析条件（velocyto_repro）: {msg}")

    def pos_int(x):
        return isinstance(x, int) and not isinstance(x, bool) and x > 0

    for k in ("geo_id", "label_column", "annotation_cell_id", "cell_id_slice", "label_color_column",
              "embedding_columns", "seed", "params", "evaluation", "expected_transitions"):
        need(k in cfg, f"{k} がありません")
    sl = cfg["cell_id_slice"]
    need(sl == [] or (isinstance(sl, list) and len(sl) == 2 and all(isinstance(x, int) for x in sl)),
         f"cell_id_slice は [] か [開始, 終了] です: {sl}")
    need(isinstance(cfg["embedding_columns"], list) and len(cfg["embedding_columns"]) == 2,
         "embedding_columns は2列です")
    need(isinstance(cfg["seed"], int) and not isinstance(cfg["seed"], bool), "seed は整数です")
    p = cfg["params"]
    missing = [k for k in PARAM_KEYS if k not in p]
    need(not missing, f"params に {missing} がありません")
    need(pos_int(p["score_cv_vs_mean"].get("N")), "params.score_cv_vs_mean.N は正の整数です")
    need(pos_int(p["knn_imputation"].get("k")), "params.knn_imputation.k は正の整数です")
    need("n_jobs" not in p["knn_imputation"], "params.knn_imputation に n_jobs は書かない（タスクの cpu から渡す）")
    tp = p["estimate_transition_prob"]
    need(pos_int(tp.get("n_neighbors")), "params.estimate_transition_prob.n_neighbors は正の整数です")
    need(tp.get("knn_random") is True, "params.estimate_transition_prob.knn_random は true です（著者の設定）")
    mk = p["markov"]
    missing = [k for k in MARKOV_KEYS if k not in mk]
    need(not missing, f"params.markov に {missing} がありません")
    for k in ("forward_percentiles", "backward_percentiles"):
        v = mk[k]
        need(isinstance(v, list) and len(v) == 2 and 0 <= v[0] < v[1] <= 100, f"params.markov.{k} は [下, 上] です")
    ev = cfg["evaluation"]
    missing = [k for k in EVAL_KEYS if k not in ev]
    need(not missing, f"evaluation に {missing} がありません")
    need(pos_int(ev["n_neighbors"]), "evaluation.n_neighbors は正の整数です")
    et = cfg["expected_transitions"]
    need(et.get("label_column") == cfg["label_column"], "expected_transitions.label_column が label_column と違います")
    pairs = [tuple(x) for x in et.get("pairs") or []]
    need(pairs and all(len(x) == 2 for x in pairs), "expected_transitions.pairs は [起点, 終点] の遷移ペアの並びです")
    for c in et.get("caution") or []:
        need(tuple(c.get("pair") or ()) in pairs, f"caution の遷移ペアが pairs にありません: {c.get('pair')}")


def pair_clusters(cfg: dict) -> list[str]:
    """expected_transitions の遷移ペアに出てくるクラスタ（出てくる順）。"""
    out = []
    for p in cfg["expected_transitions"]["pairs"]:
        for c in p:
            if c not in out:
                out.append(str(c))
    return out


def write_json(path: str, obj) -> None:
    with open(path, "w", encoding="utf-8") as f:
        json.dump(M.to_jsonable(obj), f, ensure_ascii=False, indent=2, allow_nan=False)
        f.write("\n")


def package_versions() -> dict:
    out = {}
    for p in PACKAGES:
        try:
            out[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            out[p] = None
    return out


# ---------------------------------------------------------------- 互換の修正


class _NumpyStackCompat(types.ModuleType):
    """numpy の代理。stack だけを差し替え、ほかの名前はすべて numpy 本体を返す。"""

    def __init__(self, base):
        super().__init__(base.__name__)
        self._base = base

    def __getattr__(self, name):
        return getattr(self._base, name)

    def stack(self, arrays, *args, **kwargs):
        if isinstance(arrays, types.GeneratorType):
            arrays = list(arrays)
        return self._base.stack(arrays, *args, **kwargs)


def install_np_stack_compat(analysis_module) -> dict:
    """互換の修正（numpy 1.24 以降で np.stack が generator を受け付けない件）。containers/velocyto/README.md にも書いた。

    どこで：velocyto 0.17.17 の velocyto/analysis.py、VelocytoLoom.estimate_transition_prob（knn_random=True のとき）の
            1566行 `sampling_ixs = np.stack((np.random.choice(...) for i in range(...)), 0)`。
            numpy 1.24 以降は generator を渡すと TypeError（"arrays to stack must be passed as a sequence"）になる。
    何を  ：velocyto.analysis モジュールの中の名前 `np` だけを、stack を差し替えた numpy の代理（_NumpyStackCompat）にする。
            差し替えた stack は、generator を list にしてから numpy.stack に渡す。numpy 本体（numpy.stack）と
            ほかのモジュールは変えない。velocyto のソースも書き換えない。
    結果  ：generator の要素は同じ順で1つずつ作られる（np.random.choice を呼ぶ順序・回数は同じ）ので、計算の中身は変わらない。
    numpy を下げて避けられないのは、bioconda の velocyto.py 0.17.17（py312h1f1cfbb_7）が numpy >=1.26.4,<2 を要求するため。
    """
    if isinstance(analysis_module.np, _NumpyStackCompat):
        return {"np_stack_generator": "適用済み"}
    analysis_module.np = _NumpyStackCompat(analysis_module.np)
    return {
        "np_stack_generator": "velocyto.analysis の np だけを代理にし、np.stack に渡す generator を list にする"
                              "（estimate_transition_prob の knn_random。計算の中身は同じ）",
    }


# ---------------------------------------------------------------- 入力


def gunzip_to(path: str, workdir: str) -> str:
    """loom.gz を作業ディレクトリに展開する（/tmp は使わない）。展開済みのパスを返す。"""
    if not path.endswith(".gz"):
        return path
    out = os.path.join(workdir, os.path.basename(path)[:-3])
    with gzip.open(path, "rb") as fi, open(out, "wb") as fo:
        shutil.copyfileobj(fi, fo, length=16 * 1024 * 1024)
    return out


def author_color_dict(annotation, label: str, color_col: str) -> dict:
    """ノートブックの cell 5 と同じ作り方の、クラスタ名 → 色。

    著者は final_Id の value_counts() の順と、col_hex の value_counts() の順を zip している（クラスタと色を
    「細胞数の多い順」どうしで対応づけている）。細胞数が同じクラスタがあると、対応が細胞型アノテーションの CSV の col_hex と
    ずれることがある。図を著者の図と並べるため、この作り方のままにし、ずれたクラスタを記録する（fit の info.json）。
    """
    for c in (label, color_col):
        if c not in annotation.columns:
            raise SystemExit(f"細胞型アノテーションの CSV に列 {c} がありません")
    return dict(zip(list(annotation[label].value_counts().index), list(annotation[color_col].value_counts().index)))


# ---------------------------------------------------------------- fit


def fit(args) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    from sklearn.neighbors import NearestNeighbors

    import velocyto as vcy
    import velocyto.analysis as vcy_analysis

    t_start = time.time()
    cfg = load_config(args.config)
    p = cfg["params"]
    gid = cfg["geo_id"]
    out = args.out_prefix
    info = {"step": "velocyto_fit", "notebook": NOTEBOOK, "n_jobs": args.n_jobs, "timings": {}, "figures": []}
    info["compat"] = install_np_stack_compat(vcy_analysis)
    log("互換の修正:", info["compat"])

    # 乱数：estimate_transition_prob は自身の random_seed（既定 15071990。著者は指定していない）で np.random と
    # numba を固定し直す。それ以外（PCA、図の抜き取りなど）のために、最初に固定する
    np.random.seed(cfg["seed"])
    vcy_analysis.numba_random_seed(cfg["seed"])
    info["seed"] = {"np.random / numba（最初に固定）": cfg["seed"],
                    "estimate_transition_prob の random_seed": "既定値（15071990）。著者は指定していない"}

    def timed(name, fn):
        t = time.time()
        r = fn()
        info["timings"][name] = round(time.time() - t, 1)
        log(f"{name}: {info['timings'][name]} 秒")
        return r

    def savefig(name):
        path = f"{out}.velocyto.{name}.png"
        plt.savefig(path, dpi=FIG_DPI, bbox_inches="tight")
        plt.close("all")
        info["figures"].append(os.path.basename(path))

    # cell 4：読み込み
    loom = gunzip_to(args.matrix, ".")
    vlm = timed("VelocytoLoom", lambda: vcy.VelocytoLoom(loom))
    info["n_cells_loom"], info["n_genes_loom"] = int(vlm.S.shape[1]), int(vlm.S.shape[0])
    log("loom:", info["n_cells_loom"], "細胞 ×", info["n_genes_loom"], "遺伝子")

    # cell 5：細胞ID を切り出し（x[16:29]）、細胞型アノテーションの CSV の New_CBC と対応づける。著者は annotation.loc[velo_list] で
    # loom の全細胞を引いている（無い細胞があると止まる）。ここでも全細胞が対応することを確かめる
    lo, hi = cfg["cell_id_slice"] or [None, None]
    velo_list = [str(x)[lo:hi] for x in vlm.ca["CellID"]]
    annotation = pd.read_csv(args.annotation, delimiter=",", index_col=0, dtype={cfg["annotation_cell_id"]: str})
    annotation = annotation.set_index(cfg["annotation_cell_id"])
    if annotation.index.duplicated().any():
        raise SystemExit(f"細胞型アノテーションの CSV の {cfg['annotation_cell_id']} に重複があります")
    missing = [x for x in velo_list if x not in annotation.index]
    if missing:
        raise SystemExit(f"loom の細胞のうち {len(missing)} 個が細胞型アノテーションの CSV にありません（例: {missing[:3]}）")
    n_annotation_rows = int(annotation.shape[0])
    annotation = annotation.loc[velo_list]
    label = cfg["label_column"]
    color_col = cfg["label_color_column"]
    color_dict = author_color_dict(annotation, label, color_col)
    csv_color = annotation.groupby(label)[color_col].first()
    mismatched = sorted(c for c, col in color_dict.items() if c in csv_color.index and csv_color[c] != col)
    info["annotation"] = {"n_annotation_rows": n_annotation_rows, "n_matched": len(velo_list),
                          "cell_id_slice": cfg["cell_id_slice"], "cell_id_column": cfg["annotation_cell_id"]}
    info["colors"] = {"作り方": "ノートブックの cell 5（final_Id と col_hex の value_counts の順で zip）",
                      "n_clusters": len(color_dict),
                      "n_clusters_color_differs_from_csv": len(mismatched),
                      "clusters_color_differs_from_csv": mismatched}
    vlm.set_clusters(cluster_labels=list(np.array(annotation[label])), cluster_colors_dict=color_dict)
    vlm.ca["Clusters"] = vlm.cluster_ix
    vlm.ca["final_Id"] = np.array(annotation[label])
    vlm.ts = annotation.loc[:, cfg["embedding_columns"]].values
    labels = np.array(annotation[label]).astype(str)
    cell_ids = np.array([str(x) for x in vlm.ca["CellID"]])

    # cell 6：tSNE（クラスタの色）
    plt.figure(figsize=(15, 15))
    vcy.scatter_viz(vlm.ts[:, 0], vlm.ts[:, 1], c=vlm.colorandum, s=5)
    for i in range(max(vlm.ca["Clusters"]) + 1):
        ts_m = np.median(vlm.ts[vlm.ca["Clusters"] == i, :], 0)
        plt.text(ts_m[0], ts_m[1], str(vlm.cluster_labels[vlm.ca["Clusters"] == i][0]),
                 fontsize=13, bbox={"facecolor": "w", "alpha": 0.6})
    plt.axis("off")
    plt.title(f"{gid} velocyto tSNE (notebook cell 6)")
    savefig("tsne.clusters")

    # cell 9〜11：遺伝子の選択
    timed("normalize S/U", lambda: (vlm.normalize("S", size=True, log=False), vlm.normalize("U", size=True, log=False)))
    cv = p["score_cv_vs_mean"]
    timed("score_cv_vs_mean", lambda: vlm.score_cv_vs_mean(cv["N"], plot=True, max_expr_avg=cv["max_expr_avg"]))
    plt.close("all")
    info["n_genes_cv_mean_selected"] = int(np.sum(vlm.cv_mean_selected))
    vlm.filter_genes(by_cv_vs_mean=True)
    timed("score_detection_levels", lambda: vlm.score_detection_levels(**p["score_detection_levels"]))
    vlm.filter_genes(by_detection_levels=True)
    info["n_genes_used"] = int(vlm.S.shape[0])
    log("使う遺伝子の数:", info["n_genes_used"], "（著者のノートブックの出力は 2795）")

    # cell 13〜15：正規化、PCA、kNN の平滑化
    timed("normalize_by_total", lambda: vlm.normalize_by_total())
    timed("perform_PCA", lambda: vlm.perform_PCA())
    plt.close("all")
    cum = np.cumsum(vlm.pca.explained_variance_ratio_)
    # cell 14 と同じ決め方（寄与率が閾値を下回る最初の PC）。該当が無いと著者のコードは IndexError になるので、理由を書いて止める
    changes = np.where(np.diff(np.diff(cum) > p["pca_n_comps_threshold"]))[0]
    if changes.size == 0:
        raise SystemExit(f"PC の数を決められません（寄与率が {p['pca_n_comps_threshold']} をまたぐ PC がありません）")
    n_comps = int(changes[0])
    info["n_comps"] = n_comps
    log("使う PC の数:", n_comps, "（著者のノートブックの出力は 75）")
    kn = p["knn_imputation"]
    timed("knn_imputation", lambda: vlm.knn_imputation(n_pca_dims=n_comps, n_jobs=args.n_jobs, **kn))

    # cell 17〜19：γ の当てはめ、velocity、遷移確率
    timed("normalize_median", lambda: vlm.normalize_median())
    timed("fit_gammas", lambda: vlm.fit_gammas(**p["fit_gammas"]))
    vlm.predict_U()
    vlm.calculate_velocity()
    vlm.calculate_shift(**p["calculate_shift"])
    vlm.extrapolate_cell_at_t(**p["extrapolate_cell_at_t"])
    timed("estimate_transition_prob", lambda: vlm.estimate_transition_prob(**p["estimate_transition_prob"]))

    # cell 21：埋め込み上の velocity
    timed("calculate_embedding_shift", lambda: vlm.calculate_embedding_shift(**p["calculate_embedding_shift"]))

    # cell 22：個々の矢印（Fig. 3E 相当）。matplotlib 3.8 は edgecolor="" を受け付けないので "none" にした（見た目は同じ）
    plt.figure(None, (20, 20))
    quiver_scale = 110
    plt.scatter(vlm.embedding[:, 0], vlm.embedding[:, 1], c="0.8", alpha=0.2, s=10, edgecolor="none")
    ix_choice = np.random.choice(vlm.embedding.shape[0], size=int(vlm.embedding.shape[0] / 1.), replace=False)
    plt.scatter(vlm.embedding[ix_choice, 0], vlm.embedding[ix_choice, 1],
                c="0.8", alpha=0.4, s=10, edgecolor=(0, 0, 0, 1), lw=0.3)
    quiver_kwargs = dict(headaxislength=6, headlength=8, headwidth=7, linewidths=0.2, width=0.00045,
                         edgecolors="k", color=vlm.colorandum[ix_choice], alpha=1)
    plt.quiver(vlm.embedding[ix_choice, 0], vlm.embedding[ix_choice, 1],
               vlm.delta_embedding[ix_choice, 0], vlm.delta_embedding[ix_choice, 1],
               scale=quiver_scale, **quiver_kwargs)
    plt.axis("off")
    plt.title(f"{gid} velocyto arrows on tSNE (notebook cell 22)")
    savefig("tsne.arrows")

    # cell 24：格子の矢印（Fig. 3E 相当）
    ga = p["calculate_grid_arrows"]
    timed("calculate_grid_arrows", lambda: vlm.calculate_grid_arrows(
        smooth=ga["smooth"], steps=tuple(ga["steps"]), n_neighbors=ga["n_neighbors"]))
    plt.figure(None, (12, 12))
    vlm.plot_grid_arrows(scatter_kwargs_dict={"alpha": 0.35, "lw": 0.35, "edgecolor": "0.4", "s": 50, "rasterized": True},
                         min_mass=p["plot_grid_arrows_min_mass"], angles="xy", scale_units="xy",
                         headaxislength=2.75, headlength=5, headwidth=4.8, quiver_scale=0.5)
    plt.title(f"{gid} velocyto grid arrows on tSNE (notebook cell 24)")
    savefig("tsne.grid")

    # cell 26：Markov 過程に使う細胞（格子の点に最も近い細胞のうち、格子の対角の半分より近いもの）
    mk = p["markov"]
    steps = tuple(mk["grid_steps"])
    grs = []
    for dim_i in range(vlm.embedding.shape[1]):
        m, Mx = np.min(vlm.embedding[:, dim_i]), np.max(vlm.embedding[:, dim_i])
        m = m - 0.025 * np.abs(Mx - m)
        Mx = Mx + 0.025 * np.abs(Mx - m)
        grs.append(np.linspace(m, Mx, steps[dim_i]))
    meshes_tuple = np.meshgrid(*grs)
    gridpoints_coordinates = np.vstack([i.flat for i in meshes_tuple]).T
    nn = NearestNeighbors()
    nn.fit(vlm.embedding)
    dist, ixs = nn.kneighbors(gridpoints_coordinates, 1)
    diag_step_dist = np.sqrt((meshes_tuple[0][0, 0] - meshes_tuple[0][0, 1]) ** 2
                             + (meshes_tuple[1][0, 0] - meshes_tuple[1][1, 0]) ** 2)
    min_dist = diag_step_dist / 2
    ixs = np.unique(ixs[dist < min_dist])
    info["n_markov_cells"] = int(ixs.size)
    log("Markov 過程に使う細胞:", ixs.size)

    def markov(direction, n_steps, pct, name, title):
        t = time.time()
        vlm.prepare_markov(sigma_D=diag_step_dist, sigma_W=diag_step_dist / 2., direction=direction, cells_ixs=ixs)
        vlm.run_markov(starting_p=np.ones(len(ixs)), n_steps=n_steps)
        info["timings"][f"markov_{direction}"] = round(time.time() - t, 1)
        diffused = np.asarray(vlm.diffused, dtype=float).copy()
        # cell 27・28 の正規化（下の百分位を引き、上の百分位で割って 0〜1 に切る）。
        # cell 28 のソースは np.pe0rcentile と書かれている（誤字。出力があるので、実行の後に書き換わったと考える）。np.percentile とする
        n = diffused - np.percentile(diffused, pct[0])
        n /= np.percentile(n, pct[1])
        n = np.clip(n, 0, 1)
        plt.figure(None, (10, 7))
        vcy.scatter_viz(vlm.embedding[ixs, 0], vlm.embedding[ixs, 1], c=n, alpha=0.8, s=10, lw=0.,
                        edgecolor="none", cmap="viridis_r")
        plt.colorbar()
        plt.axis("off")
        plt.title(title)
        savefig(name)
        return diffused

    # cell 27：forward（終点。Fig. 3G 相当）、cell 28：backwards（始点。Fig. 3F 相当）
    fwd = markov("forward", mk["forward_n_steps"], mk["forward_percentiles"], "tsne.markov_end",
                 f"{gid} velocyto end points, forward Markov (notebook cell 27)")
    bwd = markov("backwards", mk["backward_n_steps"], mk["backward_percentiles"], "tsne.markov_start",
                 f"{gid} velocyto start points, backward Markov (notebook cell 28)")

    # 評価（evaluate）に使う近傍：velocyto の PCA（n_comps 成分）での kNN。自分自身は含めない
    k = cfg["evaluation"]["n_neighbors"]
    pcs = np.asarray(vlm.pcs[:, :n_comps], dtype=float)
    knn = NearestNeighbors(n_neighbors=k + 1).fit(pcs).kneighbors(pcs, return_distance=False)
    knn = np.array([row[row != i][:k] for i, row in enumerate(knn)], dtype=np.int32)

    # ICVCoh 用の高次元の velocity（遺伝子 × 細胞 → 細胞 × 遺伝子）。遷移ペアに出てくるクラスタの細胞だけ残す
    # （ICVCoh は同じクラスタの近傍だけを使うので、この絞り込みで値は変わらない）
    sub = np.flatnonzero(np.isin(labels, pair_clusters(cfg)))
    vel = np.asarray(vlm.velocity, dtype=float).T[sub]

    np.savez_compressed(
        f"{out}.velocyto.npz",
        cell_ids=cell_ids,
        labels=labels,
        embedding=np.asarray(vlm.embedding, dtype=float),
        delta_embedding=np.asarray(vlm.delta_embedding, dtype=float),
        delta_embedding_random=np.asarray(getattr(vlm, "delta_embedding_random", np.full_like(vlm.delta_embedding, np.nan)),
                                          dtype=float),
        knn_pca=knn,
        velocity_subset_index=sub.astype(np.int64),
        velocity_subset=vel.astype(np.float32),
        markov_cells=ixs.astype(np.int64),
        markov_forward=fwd,
        markov_backward=bwd,
        markov_forward_percentiles=np.asarray(mk["forward_percentiles"], dtype=float),
        markov_backward_percentiles=np.asarray(mk["backward_percentiles"], dtype=float),
    )
    info["outputs"] = {"npz": os.path.basename(f"{out}.velocyto.npz"),
                       "knn_pca": {"n_neighbors": k, "n_comps": n_comps},
                       "velocity_subset": {"n_cells": int(sub.size), "n_genes": int(vel.shape[1])}}
    info["packages"] = package_versions()
    info["python"] = platform.python_version()
    info["seconds"] = round(time.time() - t_start, 1)
    write_json(f"{out}.velocyto_fit.info.json", info)
    if os.path.abspath(loom) != os.path.abspath(args.matrix):
        os.remove(loom)
    log(json.dumps({k: info[k] for k in ("n_genes_used", "n_comps", "n_markov_cells", "seconds")}, ensure_ascii=False))


# ---------------------------------------------------------------- evaluate


def knn_to_csr(knn: np.ndarray, n: int):
    import scipy.sparse as sp

    rows = np.repeat(np.arange(knn.shape[0]), knn.shape[1])
    return sp.csr_matrix((np.ones(rows.size), (rows, knn.ravel())), shape=(n, n))


def markov_by_cluster(values: np.ndarray, cells: np.ndarray, labels: np.ndarray, pct) -> dict:
    """Markov 過程の密度を、ノートブックの図と同じ正規化（0〜1）にして、クラスタごとの平均・中央値を出す。"""
    v = np.asarray(values, dtype=float)
    n = v - np.percentile(v, pct[0])
    n /= np.percentile(n, pct[1])
    n = np.clip(n, 0, 1)
    lab = labels[cells]
    per = {}
    for c in sorted(set(lab)):
        x = n[lab == c]
        per[c] = {"mean": float(x.mean()), "median": float(np.median(x)), "n_cells": int(x.size)}
    ranked = sorted(per, key=lambda c: per[c]["mean"], reverse=True)
    return {"normalization_percentiles": [float(pct[0]), float(pct[1])], "per_cluster": per, "ranked_by_mean": ranked}


def evaluate(args) -> None:
    t0 = time.time()
    cfg = load_config(args.config)
    with open(args.fit_info, encoding="utf-8") as f:
        fit_info = json.load(f)
    z = np.load(args.fit, allow_pickle=False)
    labels = z["labels"].astype(str)
    n = labels.size
    pairs = [tuple(map(str, p)) for p in cfg["expected_transitions"]["pairs"]]
    missing = sorted({c for p in pairs for c in p} - set(labels))
    if missing:
        raise SystemExit(f"{cfg['label_column']} に無いクラスタ名があります: {missing}")
    caution = {f"{c['pair'][0]} -> {c['pair'][1]}": c.get("reason") for c in cfg["expected_transitions"].get("caution") or []}
    nb = knn_to_csr(z["knn_pca"], n)

    def cbdir(v):
        r = M.cross_boundary_correctness(z["embedding"], v, labels, nb, pairs)
        for key, rec in r["per_pair"].items():
            rec["caution"] = key in caution
            rec["caution_reason"] = caution.get(key)
        return r

    result_cbdir = {"tsne": {"role": "primary", "velocity": "delta_embedding（calculate_embedding_shift）", **cbdir(z["delta_embedding"])}}
    rnd = z["delta_embedding_random"]
    if np.all(np.isfinite(rnd)):
        result_cbdir["tsne_random_control"] = {
            "role": "negative_control",
            "velocity": "delta_embedding_random（velocyto が velocity の各行を並べ替え・符号を入れ替えて作る対照）",
            **cbdir(rnd)}

    # ICVCoh：遷移ペアに出てくるクラスタの細胞だけで、近傍もその中に絞る（同じクラスタの近傍だけを使うので値は変わらない）
    sub = z["velocity_subset_index"]
    vel = z["velocity_subset"].astype(float)
    finite = np.all(np.isfinite(vel), axis=0)
    nb_sub = nb[sub][:, sub]
    icv = M.in_cluster_coherence(vel[:, finite], labels[sub], nb_sub, clusters=pair_clusters(cfg))

    cells = z["markov_cells"]
    markov = {
        "n_cells": int(cells.size),
        "end_forward": markov_by_cluster(z["markov_forward"], cells, labels, z["markov_forward_percentiles"]),
        "start_backward": markov_by_cluster(z["markov_backward"], cells, labels, z["markov_backward_percentiles"]),
    }
    k = np.diff(nb.indptr)
    metrics = {
        "metrics_version": 1,
        "geo_id": cfg["geo_id"],
        "method": "velocyto.py（論文結果の再現。著者のノートブックの関数とパラメータ）",
        "notebook": NOTEBOOK,
        "definitions": "docs/methods.md 1節・3.4節（CBDir は著者の tSNE 上、ICVCoh は高次元。近傍は velocyto の PCA での kNN）",
        "label_column": cfg["label_column"],
        "embedding": {"basis": "tsne", "from": "annotation", "columns": cfg["embedding_columns"]},
        "neighbors": {"space": "velocyto の PCA（perform_PCA）", "n_comps": fit_info.get("n_comps"),
                      "n_neighbors": cfg["evaluation"]["n_neighbors"],
                      "n_neighbors_per_cell": {"min": int(k.min()), "max": int(k.max())}},
        "n_cells": int(n),
        "n_genes_icvcoh": int(finite.sum()),
        "pairs": cfg["expected_transitions"]["pairs"],
        "caution": cfg["expected_transitions"].get("caution") or [],
        "cbdir": result_cbdir,
        "icvcoh": icv,
        "markov": markov,
        "revision": os.environ.get("RNAVELOCITY_REVISION"),
    }
    run_info = {
        "geo_id": cfg["geo_id"],
        "container": {"uri": args.container, "digest": args.container_digest,
                      "revision": os.environ.get("RNAVELOCITY_REVISION")},
        "rnavelocity_version": __version__,
        "python": platform.python_version(),
        "packages": package_versions(),
        "config": cfg,
        "steps": [fit_info, {"step": "evaluate", "seconds": round(time.time() - t0, 1)}],
        "written_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }
    write_json(f"{args.out_prefix}.velocyto.metrics.json", metrics)
    write_json(f"{args.out_prefix}.velocyto.run_info.json", run_info)
    for b, r in result_cbdir.items():
        log(f"CBDir {b}:", json.dumps({kk: v["score"] for kk, v in r["per_pair"].items()}, ensure_ascii=False))
    log("ICVCoh:", json.dumps({kk: v["score"] for kk, v in icv["per_cluster"].items()}, ensure_ascii=False))
    log("始点（上位5）:", markov["start_backward"]["ranked_by_mean"][:5])
    log("終点（上位5）:", markov["end_forward"]["ranked_by_mean"][:5])


# ---------------------------------------------------------------- CLI


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="python -m rnavelocity.velocyto_repro", description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("fit")
    s.add_argument("--config", required=True)
    s.add_argument("--matrix", required=True)
    s.add_argument("--annotation", required=True)
    s.add_argument("--n-jobs", type=int, default=1)
    s.add_argument("--out-prefix", required=True)
    s.set_defaults(func=fit)

    s = sub.add_parser("evaluate")
    s.add_argument("--config", required=True)
    s.add_argument("--fit", required=True)
    s.add_argument("--fit-info", required=True)
    s.add_argument("--container", required=True)
    s.add_argument("--container-digest", required=True)
    s.add_argument("--out-prefix", required=True)
    s.set_defaults(func=evaluate)

    a = p.parse_args(argv)
    log(f"rnavelocity {__version__} velocyto_repro {a.cmd}（revision {os.environ.get('RNAVELOCITY_REVISION')}）")
    a.func(a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
