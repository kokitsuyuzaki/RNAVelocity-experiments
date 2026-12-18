# velocyto イメージ

プラナリア（GSE103633）の「論文結果の再現」専用の解析環境（docs/architecture.md 5節、8節の8）。
著者のノートブック（rajewsky-lab/planarian_lineages の `PlanariaVelocytoAnalysis.ipynb`。論文 Fig. 3E–G）の関数とパラメータを、現行版の velocyto.py でなぞるために使う。
scVelo での試行（scvelo イメージ）とは別の出力にする。

## 中身

| 項目 | 内容 |
|---|---|
| ベースイメージ | `mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198`（scvelo イメージと同じ） |
| プラットフォーム | linux/amd64 |
| 環境定義 | `env.yaml`（主なパッケージを `=` で固定。チャネル conda-forge、bioconda） |
| 展開済みの一覧 | `env.lock`（`micromamba env export --explicit --md5`。186 パッケージ）。`scripts/build_push.sh` がビルドのたびに照合する |
| ENTRYPOINT | 書かない。`PATH` に `/opt/conda/bin` を入れてある |
| タグ | `velocyto0.17.17-1`（`config/containers.yaml`） |
| 解析コード | `src/rnavelocity/` を `/opt/rnavelocity/src` に入れ、`PYTHONPATH` を通す（scvelo イメージと同じ形） |
| 大きさ | 約 2.3 GB（bioconda の velocyto.py が samtools・pysam に依存するため） |

固定した主な版（`env.yaml`）

| パッケージ | 版 | 理由 |
|---|---|---|
| python | 3.12.16 | scvelo イメージと同じ |
| velocyto.py | 0.17.17 | PyPI・bioconda とも最新（2019-01-31 公開。以後更新なし）。bioconda のビルド `py312h1f1cfbb_7` |
| numpy | 1.26.4 | 上のビルドが `numpy >=1.26.4,<2` を要求する |
| scipy | 1.13.1 | velocyto.py が疎行列の `.A` を使う（`calculate_embedding_shift`）。`.A` は scipy 1.14 で無くなった |
| matplotlib | 3.8.4 | velocyto.py の描画関数の一部が `plt.cm.get_cmap`（3.9 で無くなった）を使う |
| numba | 0.61.2 | |
| scikit-learn | 1.6.1 | |
| pandas | 2.2.3 | |
| loompy | 3.0.8 | |
| h5py | 3.12.1 | |

## 現行の依存パッケージとの非互換（2026-11-13、合成データで確認）

`local/` の確認用スクリプト（手元専用）で、600細胞×400遺伝子の合成 loom に、著者のノートブックと同じ関数を同じ順で適用した。

| 非互換 | 起きる場所 | 対応 |
|---|---|---|
| 疎行列の `.A` が無い（scipy 1.14 以降） | `calculate_embedding_shift` | scipy を 1.13.1 に固定 |
| Cython の関数に F の並びの配列が渡り、`ValueError: ndarray is not C-contiguous` | `estimate_transition_prob` の相関の計算（`colDeltaCorSqrtpartial`） | scipy 1.15.2 で起きた。1.13.1 では起きない（修正は不要） |
| `np.stack` に generator を渡すと `TypeError`（numpy 1.24 以降） | `estimate_transition_prob`（`knn_random=True`。著者の設定） | numpy は下げられない（上の bioconda のビルドの条件）。解析コードの側で互換の修正を入れた（次の節）。乱数を引く順序は変わらないので、計算の中身は同じ |

## 互換の修正（np.stack）：どこで何を変えたか

| 項目 | 内容 |
|---|---|
| 起きる場所 | velocyto.py 0.17.17 の `velocyto/analysis.py` 1566行（`VelocytoLoom.estimate_transition_prob`、`knn_random=True` のとき）。`sampling_ixs = np.stack((np.random.choice(...) for i in range(neigh_ixs.shape[0])), 0)` |
| 起きること | numpy 1.24 以降は、`np.stack` に generator を渡すと `TypeError: arrays to stack must be passed as a "sequence" type such as list or tuple` になる |
| 直した場所 | `src/rnavelocity/velocyto_repro.py` の `install_np_stack_compat`（と `_NumpyStackCompat`）。`fit` の最初に1回だけ呼ぶ |
| 何を変えたか | `velocyto.analysis` モジュールの中の名前 `np` だけを、numpy の代理に置き換えた。代理は `stack` だけを差し替え（generator なら list にしてから `numpy.stack` に渡す）、ほかの名前はすべて numpy 本体を返す |
| 変えていないもの | numpy 本体（`numpy.stack`）、ほかのモジュール、velocyto.py のソース（イメージの中のファイルは書き換えない） |
| 計算への影響 | 無い。generator の要素は同じ順で1つずつ作られ、`np.random.choice` を呼ぶ順序と回数は同じ。テスト（`tests/test_velocyto_repro.py` の `TestNpStackCompat`）で、同じ seed で同じ結果になることを確かめている |
| 記録 | run の出力 `<GEO_ID>.velocyto_fit.info.json` の `compat` |

- 合成データでの確認（2026-11-13）では、もう1つの修正（相関の計算に渡す配列を C の並びにする）も試したが、scipy 1.13.1 では不要だった（上の表の2行目）。解析コードには入れていない。

## 確認の記録

- 上の対応で、ノートブックの全段階（読み込み、正規化、遺伝子の選択、PCA、`knn_imputation`、`fit_gammas`、velocity、`estimate_transition_prob`、`calculate_embedding_shift`、格子の矢印、Markov 過程の始点・終点）が通った。
- 合成データでの確認は「関数が動くか」だけで、数値の妥当性は見ていない。
- 著者がどの版の velocyto.py を使ったかは、ノートブックに書かれていない（実行は 2018-04-11、Python 3.6.3）。PyPI では 0.13.8 が 2018-02-07、0.17.1 が 2018-04-18 の公開なので、0.13.x か、GitHub の開発版だった可能性がある（推測）。
- 0.13.8 と 0.17.17 の `estimate_transition_prob`（`knn_random=True`、`transform="sqrt"`）を、GitHub のタグのソースで比べた（2026-11-16）。違いの詳細は docs/methods.md 3.3。
  - 近傍を抜き取る行（`np.random.choice` と `np.stack`）は同じ。0.17 系で「I change it here since I am doing some breaking changes」というコメントが足されたが、抜き取りのコードは変わっていない。著者の設定 `sampled_fraction=1` では、近傍（自分自身を含む `n_neighbors + 1` 個）が全部選ばれる。
  - 変わったのは、移動先の発現量（`hi_dim_t`）の作り方（0.13.8 の既定は 0 で切り捨てた `Sx_sz_t`、0.17.17 は切り捨てない `Sx_sz + delta_t * delta_S`）と、sqrt 変換の `psc` の既定（0.13.8 は 1.0、0.17.17 は 1e-10）。どちらも相関（遷移確率）の値に効く。
  - 0.17.17 は、対照（velocity を並べ替えた `delta_embedding_random`）も計算する（`calculate_randomized=True` が既定）。

乱数
- `estimate_transition_prob` は自身の引数 `random_seed`（既定 15071990）で `np.random` と numba の乱数を固定する。著者は指定していないので既定値になる。
- それ以外（`perform_PCA` など）のために、解析の最初に `np.random.seed` と numba の seed を固定し、値を記録する。
- `run_markov` は、著者と同じ `mode="time_evolution"`（既定）では乱数を使わない。

## ビルドと push

```sh
scripts/build_push.sh velocyto --build-only   # ビルドと env.lock の照合だけ（push しない）
scripts/build_push.sh velocyto                # ビルド → 照合 → ECR リポジトリの用意 → push → 確認
```

- 作業ツリーに未コミットの変更が無いときだけビルドする。
- ECR リポジトリ `rnavelocity/velocyto` が無ければ作る（scvelo と同じ設定：タグ `Project=rnavelocity`、scanOnPush、IMMUTABLE、`omics.amazonaws.com` への pull を `aws:SourceAccount` で自アカウントに限定）。
