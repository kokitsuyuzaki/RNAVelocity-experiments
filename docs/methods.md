# 解析の方法

## 1. 分化方向の評価指標（CBDir、ICVCoh）

`config/datasets.yaml` の `expected_transitions`（既知の分化方向）と、推定した velocity が合っているかを数値で示す（docs/architecture.md 8節の7）。
実装は `src/rnavelocity/metrics.py`、単体テストは `tests/test_metrics.py`。

### 1.1 出典

- 論文：Qiao C, Huang Y. Representation learning of RNA velocity reveals robust cell transitions. *PNAS* 118(49): e2105859118 (2021). https://doi.org/10.1073/pnas.2105859118 （VeloAE）
- 式は、プレプリント（bioRxiv 10.1101/2021.03.19.436127、2021-03-20 版）の Methods にある「boundary cells」の定義（式 (8)）と、CBDir・ICVCoh の式から取った。https://www.biorxiv.org/content/10.1101/2021.03.19.436127
  - PNAS 版と PMC 版の本文は、取得が拒否されて読めなかった（2026-11-11）。PNAS 版で式が変わっていないかは未確認。
- 著者の実装：https://github.com/qiaochen/VeloAE の `veloproj/eval_util.py`（`cross_boundary_correctness`、`inner_cluster_coh`。最終更新のコミットは f5e0625、2021-07-09。MIT License）。
  - 式と実装は一致していた。本実装はこれを書き写したものではなく、式から書き直した。テストで、著者の実装と同じ計算（sklearn の `cosine_similarity`）と突き合わせている。
- 名前は論文に合わせて **ICVCoh**（In-Cluster Coherence。論文の略称）と書く。コード・出力のキーも `icvcoh`。

### 1.2 式

記号
- $C_A$：クラスタ A の細胞の集合
- $N(c)$：細胞 $c$ の近傍（kNN。自分自身は含まない）
- $\cos(a, b) = \dfrac{a \cdot b}{\lVert a \rVert \lVert b \rVert}$（長さ 0 のベクトルとの値は 0）

境界の細胞（A → B）：B の細胞を近傍に持つ A の細胞

$$C_{A \to B} = \{\, c \in C_A \mid N(c) \cap C_B \neq \emptyset \,\}$$

**CBDir（Cross-Boundary Direction Correctness）**：境界の細胞 $c \in C_{A \to B}$ について

$$\mathrm{CBDir}(c) = \frac{1}{\lvert C_B \cap N(c) \rvert} \sum_{c' \in C_B \cap N(c)} \cos\!\left(v_c,\; x_{c'} - x_c\right)$$

- $x_c$：埋め込み（UMAP）上の座標。$v_c$：同じ埋め込みに射影した velocity。
- 遷移ペア (A, B) の値は、$C_{A \to B}$ の細胞の平均。全体の値は、遷移ペアごとの値の平均（細胞数で重みを付けない）。

**ICVCoh（In-Cluster Coherence）**：クラスタ A の細胞 $c$ について（同じクラスタの近傍が無い細胞は除く）

$$\mathrm{ICVCoh}(c) = \frac{1}{\lvert C_A \cap N(c) \rvert} \sum_{c' \in C_A \cap N(c)} \cos\!\left(v_c,\; v_{c'}\right)$$

- $v_c$：高次元（遺伝子ごと）の velocity。
- クラスタの値は細胞の平均。全体の値は、クラスタごとの値の平均。

値の読み方
- どちらも -1〜1。
- CBDir は、1 なら既知の方向にそろっている、-1 なら逆向き、0 付近なら向きに関係が無い。
- ICVCoh は、1 ならクラスタ内で velocity の向きがそろっている。向きが正しいかどうかは示さない（論文も、逆向きでもそろっていれば高くなると注意している）。

### 1.3 どの空間で計算するか

| 指標 | 空間 | 使う値（AnnData） |
|---|---|---|
| CBDir | **埋め込み（低次元。原典は UMAP）** | 座標 `obsm["X_umap"]`、velocity `obsm["velocity_umap"]`（`scv.tl.velocity_embedding(basis="umap")` が作る） |
| ICVCoh | **高次元（遺伝子）** | `layers["velocity"]` のうち、`var["velocity_genes"]` が True で、全細胞で値が有限の遺伝子 |
| 近傍 $N(c)$（両方） | 前処理の kNN（PCA 空間） | `obsp["distances"]`（`scv.pp.moments` が作る） |

- CBDir の向きは、velocity そのものではなく、埋め込みに射影した velocity（`velocity_graph` の遷移確率から作られる）で評価する。そのため、埋め込みの作り方に左右される。報告には、使った埋め込みを書く。
- 近傍は、CBDir と ICVCoh の両方とも、埋め込みではなく前処理の kNN（PCA 空間）から取る（原典の実装と同じ）。

### 1.4 計算の前提（既定の値）

- 前処理：原典は scVelo の既定の手順を使っている。`scv.pp.filter_and_normalize(min_shared_counts=20, n_top_genes=2000)` → `scv.pp.moments(n_neighbors=30, n_pcs=30)`。
  - 本案件では、データごとの解析条件（チュートリアル・論文の値）に従う。近傍の数と PC の数は、結果と一緒に記録する。
  - scanpy / scVelo 0.3.x の `obsp["distances"]` は自分自身を含まないので、`n_neighbors=30` なら $\lvert N(c) \rvert = 29$。実際の数は出力の `n_neighbors_per_cell` に書かれる。
- 埋め込み
  - 膵臓（GSE132188）と歯状回（GSE95315）の h5ad には、配布元の `X_umap` が入っている。これを使う。
  - プラナリア（GSE103633）は、表皮系列に絞ってから UMAP を作る（PAGA のノートブックと同じ）。詳しい条件は解析の実装で決め、ここに追記する。
- 遷移ペアとラベル：`config/datasets.yaml` の `expected_transitions`（`label_column` と `pairs`）。

### 1.5 原典の実装との違い

| 項目 | 原典の実装（eval_util.py） | 本実装 | 理由 |
|---|---|---|---|
| 近傍の取り方 | `uns["neighbors"]["indices"]`（自分自身を含む） | `obsp["distances"]`（自分自身を含まない） | 式では $N(c)$ に自分自身を含めない。scVelo 0.3.4 では、近傍の計算方法によって `indices` が保存されないことがある |
| ICVCoh への影響 | 自分自身との類似度 1 が平均に入り、少し高めに出る | 入らない | 同上。原典の数値と比べるときは、この違いに注意する |
| 境界の細胞が無い遷移ペア | 値が nan になり、全体の平均も nan になる | 値を None にし、全体の平均から外す。`n_boundary_cells = 0` を出す | 遷移ペアごとに報告するため |
| 埋め込みのキー | `x_emb == "X_umap"` の比較が配列と文字列の比較になっていて、意図どおりに動かない（`else` 側で `velocity` で始まる最初の obsm が使われる） | `X_{basis}` と `velocity_{basis}` を明示する | 取り違えを防ぐ |

### 1.6 出力と報告

- 遷移ペアごとに、CBDir の値、起点の細胞数、境界の細胞数、終点の細胞数を出す（`evaluate_adata` の `cbdir.per_pair`）。
- クラスタごとに、ICVCoh の値と、計算に使った細胞数を出す（`icvcoh.per_cluster`）。
- 全体の平均だけで判断しない。遷移ペアごとの値と境界の細胞数を見る。境界の細胞が少ない遷移ペア（例：数個）の値はぶれやすい。
- 解釈に注意が要る遷移ペアは、`datasets.yaml` の notes に理由がある。報告では、その遷移ペアを慎重に解釈する。
  - 例：歯状回の OPC → OL（定常状態モデルで向きが変わる）、プラナリアの late 1 → late 2（PAGA の結合の強さと食い違う可能性）。

### 1.7 テスト

scvelo イメージで実行する（Mac には入れない）。

```sh
docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work -e PYTHONPATH=/work/src \
  rnavelocity/scvelo:scvelo0.3.4-4 python -m unittest discover -s tests -v
```

確かめていること
- CBDir：向きが完全にそろった合成データで 1、逆向きで -1、直交で 0、ランダムで 0 付近（|値| < 0.1）。
- ICVCoh：向きが同じで 1、近傍と逆向きで -1、高次元のランダムで 0 付近（|値| < 0.02）。
- 著者の実装と同じ計算（sklearn の `cosine_similarity`）との一致。
- 自分自身を近傍から除くこと。別のクラスタの近傍を使わないこと。境界の細胞が無い遷移ペアの扱い。長さ 0 の velocity。
- AnnData と scanpy の近傍から計算できること（nan の遺伝子と `velocity_genes` が False の遺伝子を除く）。
- 図の題名が ASCII だけであること。クラスタの色：uns の色を並べ替えの後もクラスタ名で対応づけること、色の数が合わないときや色の無いクラスタがあるときは使わないこと、`label_palette: scanpy` が色の列より優先されること。latent time の始点の印が `root_key` の列として渡り、`run_info.json` に記録されること（`tests/test_pipeline.py`）。
- B の STARsolo の出力の扱い（`tests/test_starsolo.py`）：mtx を分けて読んでも同じになること、列の絞り込みと列ごとの合計、整数でない値・要素の数の食い違いの検出。遺伝子名の一意化が anndata の `var_names_make_unique` と同じになること、GTF の順で遺伝子 ID を付けること（重複する名前を含む）。相関・割合の計算、コンテナの URI のレジストリの置き換え、clusters ごとの unspliced の割合と下に外れる細胞の数（velocity_input）。タスクのコマンドを通すテストは `tests/test_fastq_compare_synthetic.py`（Mac で Docker を使う。README の「B の STARsolo の出力 → h5ad と公開 h5ad との突き合わせ」）。
- 解析条件のファイル（版4）：`datasets.yaml` の練習の対象すべてで、`make_run_inputs.py` が書くファイルを `load_config` で読んだ結果が、版3の文字列（`write_lines` でファイルにしたもの）と同じであること。バイト列も同じこと。名前が中身の sha256 の先頭12桁になること。パラメータの値の長さの確認（版3の文字列は止まり、版4の URI は通る）。

## 2. A（下流の再現）の解析の流れ

実装は `src/rnavelocity/pipeline.py`（`python -m rnavelocity.pipeline <段階>`）、ワークフローは `workflows/velocity_downstream/main.wdl`。
データごとの条件は `config/datasets.yaml` の `analysis` と `expected_transitions` に書き、`scripts/make_run_inputs.py` が1行の JSON のファイルにして、`DatasetSpec.analysis_config`（File）で渡す（docs/architecture.md 8節の12）。

### 2.1 段階

| 段階（タスク） | 内容 | 主な出力 |
|---|---|---|
| データ確認（`inspect_input`） | 細胞数、遺伝子数、layers、obs の列、細胞型アノテーションの CSV との対応 | `<GEO_ID>.summary.json` |
| 整形（`prepare`） | spliced/unspliced の確認（無ければ止める）、細胞型アノテーションの CSV の対応づけ（対応できない細胞は除く）、`subset` の絞り込み、ラベルの列のカテゴリ化（遷移ペアに出てくる順）、埋め込みの用意、クラスタの色（`label_palette`。下の「クラスタの色」） | `<GEO_ID>.prepared.h5ad` |
| 前処理（`preprocess`） | 2.2 の手順。`embeddings` に `from: recompute` があれば UMAP を作り直す | `<GEO_ID>.preprocessed.h5ad` |
| velocity 推定（`velocity`、2回） | 定常状態モデル（`mode="stochastic"`）と動的モデル（`recover_dynamics` → `mode="dynamical"` → `latent_time`。始点は `latent_time_root`。下の「latent time の始点」）。どちらも `velocity_graph` と、埋め込みごとの `velocity_embedding` まで | `<GEO_ID>.<モデル>.h5ad` |
| 可視化・評価（`summarize`、モデルごと） | 埋め込みごとの流線（stream）と矢印（arrow）の図、動的モデルの latent time の図。CBDir と ICVCoh（1節） | 図（PNG）、`<GEO_ID>.<モデル>.metrics.json` |
| まとめ（`finalize`） | 2つのモデルの指標と、各段階の記録をまとめる | `<GEO_ID>.metrics.json`、`<GEO_ID>.run_info.json` |

- 歯状回では、モデルによって向きが変わる遷移ペアがある（OPC → OL。scVelo 論文 Fig. 2a）。そのため、すべてのデータで2つのモデルの結果を出す。
- 乱数を使う処理（PCA、近傍、UMAP）は `random_state=0` に固定する。
- 図の題名は ASCII だけにする（例：`GSE95315 stochastic / umap (primary)`、`GSE95315 latent time / umap (root: auto)`）。イメージに日本語のフォントが無く、全角文字が「□」になるため（scvelo0.3.4-4 から。docs/architecture.md 12節の1）。

**クラスタの色**（`analysis.label_palette`。scvelo0.3.4-4 から）
- `data`：`label_color_column`（細胞型アノテーションの CSV の色の列）があればそれを使う。無ければ、matrix（h5ad）の uns の色（`<ラベルの列>_colors`）を、整形でカテゴリを並べ替える前にクラスタ名で控え、並べ替えた後の順に付け直す。どちらも無いとき（または色の無いクラスタがあるとき）は scanpy の既定の色になる。
  - 版4までは、uns の色をカテゴリの位置のまま使っていたので、並べ替えで色がずれた（膵臓で Beta と Alpha の色が入れ替わって見えた。12節の2）。
- `scanpy`：データの色を使わず、scanpy の既定のパレット（クラスタが20以下なら `default_20`）にする。プラナリアの著者の色（`col_hex`）は表皮系列の5クラスタがすべて青の濃淡で見分けにくいため、プラナリアはこちらにした（12節の3）。
- 使った色と出どころは、`run_info.json` の `steps`（`prepare` の `label_colors`）に残る。

**latent time の始点**（`analysis.latent_time_root`。scvelo0.3.4-4 から）
- クラスタ名を書くと、そのクラスタの細胞に印（obs の `latent_time_root` 列に 1）を付け、`scv.tl.latent_time(root_key="latent_time_root")` に渡す。null なら、scVelo の自動推定（`terminal_states` の `root_cells`）のまま。
- 指定したかどうか（クラスタ名と細胞数）は、`run_info.json` の `steps`（動的モデルの `velocity` の `latent_time_root`）と、latent time の図の題名（`root: <クラスタ名>` か `root: auto`）に残る。
- scVelo は、始点の細胞を事前の情報として使うだけで、latent time は遺伝子ごとの当てはめの時間（`fit_t`）でほぼ決まる。合成データ（単体テスト）では、始点を変えても latent time の並びはほとんど変わらなかった（2026-11-17）。指定すれば並びが直るとは限らない。

### 2.2 前処理の手順（scVelo 0.3.4 での書き方）

チュートリアル（theislab/scvelo_notebooks、コミット 2425e7f、2021-08）は `scv.pp.filter_and_normalize(min_shared_counts, n_top_genes)` と `scv.pp.moments(n_pcs, n_neighbors)` を使っている。
scVelo 0.3.4 では、`filter_and_normalize` が遺伝子の絞り込み（`n_top_genes`）と log 変換をしなくなった（`n_top_genes` を渡しても無視される。2026-11-11 にソースで確認）。
`filter_genes_dispersion` と `log1p` も scVelo から無くなっている。そこで、チュートリアルの説明（`filter_and_normalize` は次の4つと同じ）に従って、同じ処理を明示的に書く。

1. `scv.pp.filter_genes(min_shared_counts=…)`
2. `scv.pp.normalize_per_cell()`
3. `sc.pp.log1p()`
4. `sc.pp.highly_variable_genes(n_top_genes=…, flavor="seurat", subset=True)`（旧 `filter_genes_dispersion` の既定の flavor）
5. `sc.pp.pca(n_comps=n_pcs)` → `sc.pp.neighbors(n_neighbors=…, n_pcs=n_pcs)` → `scv.pp.moments(n_pcs=None, n_neighbors=None)`
   - scVelo 0.3.4 の `moments` が近傍を自動で計算する機能は非推奨になったため、scanpy で先に計算する。
   - 近傍は `transformer="sklearn"`（総当たりの kNN、ユークリッド距離）に固定する（scvelo0.3.4-11 から）。scanpy 1.11.5 は指定が無いと、細胞が 8,192 以上で
     pynndescent（近似）に切り替わり、この環境では止まる（docs/architecture.md 12節の19）。8,192 未満では、指定が無いときと同じ計算になる。

- 旧版の `filter_genes_dispersion` と、scanpy の `highly_variable_genes`（flavor="seurat"）とで、選ばれる遺伝子が完全には一致しない可能性がある（未確認）。チュートリアルの図と比べるときは、この点に注意する。
- 各段階の遺伝子の数（`min_shared_counts` の後、HVG の後）は `run_info.json` の `steps` に残る。

### 2.3 データごとの条件（`config/datasets.yaml` の `analysis`）

| データ | min_shared_counts | n_top_genes | n_pcs | n_neighbors | 出典 | 絞り込み | 埋め込み |
|---|---|---|---|---|---|---|---|
| GSE132188（膵臓） | 20 | 2000 | 30 | 30 | scVelo チュートリアル（VelocityBasics・DynamicalModeling） | なし | h5ad の `X_umap`（primary） |
| GSE95315（歯状回） | 30 | 2000 | 30 | 30 | scVelo チュートリアル（DentateGyrus） | なし | h5ad の `X_umap`（primary） |
| GSE103633（プラナリア） | 20 | 2000 | 30 | 30 | 著者は velocyto.py で、scVelo の条件は無い。scVelo の試行として、チュートリアルの既定を使う | `final_Id` の表皮系列5クラスタ（3,514細胞） | 細胞型アノテーションの CSV の著者の tSNE（`tSNE1`・`tSNE2`、primary）と、表皮系列で作り直した UMAP（reference） |

- クラスタの色（`label_palette`）：膵臓・歯状回は `data`（h5ad の色＝チュートリアルの図と同じ色）、プラナリアは `scanpy`。latent time の始点（`latent_time_root`）は3件とも null（自動推定）。
- `role: primary` の埋め込みが、論文と比べる図と CBDir の主な値。`reference` は参考。どちらで計算したかは `metrics.json` の `embeddings` と、`models.<モデル>.cbdir.<basis>.role` に書かれる。
- プラナリアの tSNE は全細胞（約2万細胞）で作られたもので、表皮系列だけを見ると細胞が偏って並ぶ可能性がある。PAGA のノートブックは表皮系列の UMAP を使っている。
- **参考の UMAP（作り直したもの）は判断に使わない**。`random_state=0` に固定しても、作り直すたびに配置が変わる。プラナリアでは、計算機の違い（前処理のインスタンスが omics.m.large から omics.c.large に変わった）だけで、CBDir の符号まで変わった（dynamical の early → late 1：−0.222 → +0.236。2026-11-17 の流し直し）。同じ run で、高次元の指標（ICVCoh、velocity 遺伝子の数）と著者の tSNE 上の CBDir は変わらなかった。判断は primary の埋め込み（プラナリアは著者の tSNE）と高次元の指標で行う。
- プラナリアの「論文結果の再現」（velocyto.py）は、この流れとは別の出力にする（docs/architecture.md 8節の8）。

### 2.4 出力

`s3://<S3_BUCKET>/healthomics-runs/<run ID>/out/` の下に、出力の名前ごと（scatter の番号ごと）に置かれる。

| 出力 | 中身 |
|---|---|
| `velocity_h5ad` | `<GEO_ID>.stochastic.h5ad`、`<GEO_ID>.dynamical.h5ad`（velocity、velocity_graph、埋め込み上の velocity。動的モデルは fit のパラメータと latent_time も） |
| `figures` | `<GEO_ID>.<モデル>.<basis>.stream.png`、`….arrow.png`、`<GEO_ID>.dynamical.<primary の basis>.latent_time.png` |
| `metrics` | `<GEO_ID>.metrics.json`：埋め込みの一覧（basis、role、作り方）、遷移ペアの一覧、注意が要る遷移ペア、モデルごとの CBDir（埋め込みごと、遷移ペアごとの値と境界の細胞の数。注意が要る遷移ペアは `caution: true` と理由）、ICVCoh（クラスタごと） |
| `run_info` | `<GEO_ID>.run_info.json`：イメージの URI・ダイジェスト・revision（Git のコミット）、パッケージの版、解析条件、各段階の記録（細胞数、遺伝子数、パラメータ、所要時間） |

- イメージのダイジェストは、`scripts/start_run.sh` が ECR から引いて、入力の `container_scvelo_digest` に入れる。run manifest に残るダイジェストとも照らし合わせる（`collect_run.py`）。

## 3. プラナリア（GSE103633）の論文結果の再現（velocyto.py）

docs/architecture.md 8節の8。2節（scVelo での試行）とは別のワークフロー・イメージ・出力にする。
解析コードは `src/rnavelocity/velocyto_repro.py`、ワークフローは `workflows/velocyto_repro/`、イメージは `velocyto`（containers/velocyto/README.md）。

### 3.1 再現の対象

- 著者のノートブック：rajewsky-lab/planarian_lineages の `PlanariaVelocytoAnalysis.ipynb`、コミット f778d76887f557764cd16aae441550caa4a0f23b（2018-04-11、「Changed the annotation input to a single csv. Updated notebook」）。
  https://github.com/rajewsky-lab/planarian_lineages/blob/f778d76887f557764cd16aae441550caa4a0f23b/PlanariaVelocytoAnalysis.ipynb
- 論文の Fig. 3E–G（全細胞の tSNE 上の velocity、始点、終点）に当たる。
- 入力は、scVelo での試行と同じ loom（`all_sgete_4GU75.loom.gz`）と細胞型アノテーションの CSV（`Planaria_Seurat_annot.csv`）。著者と同じく、絞り込みはしない（全 19,141細胞）。
- 著者の velocyto.py の版は、ノートブックに書かれていない（3.3）。

### 3.2 段階（ノートブックのセルとの対応）

`fit`（タスク `velocyto_fit`）がノートブックのセルを同じ順で行う。引数は `config/datasets.yaml` の `repro_velocyto.params` に、セルの値をそのまま書いた（`tests/test_velocyto_repro.py` の `TestConfigFromDatasets` で照合）。

| セル | 処理 | 引数（著者の値） |
|---|---|---|
| 4–5 | `VelocytoLoom`、細胞ID の `x[16:29]` を細胞型アノテーションの CSV の `New_CBC` と対応づけ、`set_clusters`、`vlm.ts` に著者の tSNE | 色は著者と同じ作り方（`final_Id` と `col_hex` の `value_counts` の順で zip）。loom の全細胞が細胞型アノテーションの CSV に無ければ止める |
| 6 | tSNE の図 | |
| 9–11 | `normalize("S"/"U", size=True, log=False)`、`score_cv_vs_mean`、`score_detection_levels`、`filter_genes` | `N=4000, max_expr_avg=35`、`3, 3, 3, 3`（著者の出力：2,795 遺伝子） |
| 13–14 | `normalize_by_total`、`perform_PCA`、PC の数 | 寄与率が 0.002 を下回る最初の PC（著者の出力：75） |
| 15 | `knn_imputation` | `k=200, balanced=True, b_sight=1600, b_maxl=800`。`n_jobs` はタスクの cpu（著者は 16） |
| 17–18 | `normalize_median`、`fit_gammas(limit_gamma=True)`、`predict_U`、`calculate_velocity`、`calculate_shift("constant_velocity")`、`extrapolate_cell_at_t(delta_t=1)` | |
| 19 | `estimate_transition_prob` | `hidim="Sx_sz", embed="ts", transform="sqrt", n_neighbors=5000, knn_random=True, sampled_fraction=1`（`random_seed` は既定の 15071990）。2回目の run から `psc=1.0` を明示（3.3。ノートブックには無い） |
| 21 | `calculate_embedding_shift` | `sigma_corr=0.02` |
| 22 | 個々の矢印の図 | `quiver_scale=110` ほか、セルの値 |
| 24 | `calculate_grid_arrows`、`plot_grid_arrows` | `smooth=0.5, steps=(50, 50), n_neighbors=300`、`min_mass=15` |
| 26 | Markov 過程に使う細胞（200×200 の格子の点に最も近い細胞のうち、格子の対角の半分より近いもの） | |
| 27 | `prepare_markov(direction="forward")`、`run_markov(n_steps=2500)`：終点 | 図は下 3%・上 97% の百分位で 0〜1 に |
| 28 | `prepare_markov(direction="backwards")`、`run_markov(n_steps=3000)`：始点 | 下 3%・上 98% |

ノートブックとの違い（計算の中身は変えていない）
- 互換の修正 1 つ（`np.stack` に generator を渡す件）。どこで何を変えたかは containers/velocyto/README.md「互換の修正」。
- 乱数：解析の最初に `np.random.seed(0)` と numba の seed を固定する（著者は固定していない）。`estimate_transition_prob` は自身の `random_seed` で固定し直すので、遷移確率には効かない。それより前に乱数を使う処理と、cell 22 の図の抜き取りの順に効く。
- cell 28 のソースは `np.pe0rcentile`（誤字）になっている。出力の図があるので、実行の後に書き換わったと考え、`np.percentile` とする。
- matplotlib 3.8 は `edgecolor=""` を受け付けないので `"none"` にした（見た目は同じ）。図の題名を足した（ASCII）。

### 3.3 著者の版と現行版（0.17.17）の違い

- 著者の版は不明。ノートブックの実行は 2018-04-11（Python 3.6.3）。PyPI の公開日は 0.13.8 が 2018-02-07、0.17.1 が 2018-04-18 なので、0.13.x か GitHub の開発版だった可能性がある（推測）。
- `estimate_transition_prob` を、GitHub のタグ 0.13.8 と 0.17.17 の `velocyto/analysis.py` で比べた（2026-11-16）。

| 点 | 0.13.8 | 0.17.17 | 著者の設定での影響 |
|---|---|---|---|
| 近傍の抜き取り（`knn_random`） | `np.random.choice(n_neighbors + 1, size=int(sampled_fraction * (n_neighbors + 1)), replace=False, p=…)` を細胞ごとに | 同じコード。「I change it here since I am doing some breaking changes」というコメントが足されたが、自分自身（対角）が選ばれうる点を直す変更は入っていない | `sampled_fraction=1` なので、近傍（自分自身を含む 5,001 個）が全部選ばれる。抜き取りの違いは無いと考える |
| 移動先の発現量 `hi_dim_t` | 既定 `delta_kind="clipped"`：0 で切り捨てた `Sx_sz_t` | `Sx_sz + used_delta_t * delta_S`（切り捨てない） | 相関（遷移確率）の値が変わりうる |
| sqrt 変換の `psc` | 既定 1.0 | 既定 1e-10 | 同上 |
| 対照（velocity を並べ替えたもの） | 無い | `calculate_randomized=True` が既定で、`delta_embedding_random` も作る | 対照の計算で np.random を使うが、抜き取りは全部選ぶので影響は無いと考える。対照は評価（3.4）で使う |

- 著者の版が 0.13.8 だったとしても、`hi_dim_t` の切り捨ては 0.17.17 では引数で元に戻せない。古い版の環境は作らない（docs/architecture.md 8節の8）。
- 1回目の run は 0.17.17 の既定のまま（`psc` を指定しない）で行った。2回目の run は `psc=1.0` を明示した（0.13.8 の既定に合わせる。2026-11-16 受託者判断）。
- `hi_dim_t` の切り捨ては、解析コードの変更（velocyto.py の関数の中身をなぞる書き換え）が要るので見送った（docs/reports/GSE103633/summary.md 9.7）。

### 3.4 評価（著者のノートブックには無い）

scVelo での試行（2節）と比べるため、同じ指標を出す（`evaluate`。numpy・scipy と `rnavelocity.metrics` だけを使い、velocyto イメージで動かす）。

- CBDir：著者の tSNE（`vlm.embedding`）と、埋め込み上の velocity（`delta_embedding`）。`expected_transitions` の遷移ペアごと。
  - 対照として、velocyto の `delta_embedding_random` でも出す（`cbdir.tsne_random_control`）。0 付近になるはずの値。
- ICVCoh：高次元の velocity（`vlm.velocity`、`fit_gammas` の後の全遺伝子）。遷移ペアに出てくるクラスタごと。
- 近傍：velocyto の PCA（3.2 の PC の数）での kNN、30近傍（scVelo での試行の `n_neighbors` に合わせた）。全細胞で作り、自分自身は含めない。
  - scVelo での試行は、表皮系列の 3,514細胞だけで作った kNN（30近傍）を使っている。近傍の作り方が違うので、値をそのまま比べるときは注意する。
- Markov 過程：始点（backwards）・終点（forward）の密度を、図と同じ正規化（0〜1）にして、クラスタごとの平均・中央値と、平均の大きい順の並びを出す。論文の「始点は幹細胞の領域、終点は最終分化した細胞の領域」と照らし合わせる。

### 3.5 論文との比較

- 論文の PDF ではなく、著者のノートブック（f778d76）に埋め込まれている出力の図と並べる。図は `scripts/extract_notebook_figures.py` で取り出す（`local/` の下。著者の図はコミットしない）。

| 著者のセル | 内容 | run の図 |
|---|---|---|
| 6 | tSNE（クラスタの色） | `<GEO_ID>.velocyto.tsne.clusters.png` |
| 22 | 個々の矢印（Fig. 3E 相当） | `<GEO_ID>.velocyto.tsne.arrows.png` |
| 24 | 格子の矢印（Fig. 3E 相当） | `<GEO_ID>.velocyto.tsne.grid.png` |
| 28 | 始点（backwards、Fig. 3F 相当） | `<GEO_ID>.velocyto.tsne.markov_start.png` |
| 27 | 終点（forward、Fig. 3G 相当） | `<GEO_ID>.velocyto.tsne.markov_end.png` |

- ノートブックの出力の数（使う遺伝子 2,795、PC 75）とも照らし合わせる（`<GEO_ID>.velocyto_fit.info.json`）。

### 3.6 出力とテスト

| 出力 | 中身 |
|---|---|
| `figures` | 3.5 の5つの図 |
| `fit_npz` | `<GEO_ID>.velocyto.npz`：細胞ID、ラベル、tSNE、`delta_embedding`（と対照）、PCA の kNN、遷移ペアのクラスタの細胞の velocity、Markov 過程の細胞と密度 |
| `fit_info` | `<GEO_ID>.velocyto_fit.info.json`：細胞数、遺伝子の数（段階ごと）、PC の数、色の対応のずれ、互換の修正、乱数、所要時間、パッケージの版 |
| `metrics` | `<GEO_ID>.velocyto.metrics.json`：3.4 の指標 |
| `run_info` | `<GEO_ID>.velocyto.run_info.json`：イメージの URI・ダイジェスト・revision、パッケージの版、解析条件、各段階の記録 |

テスト（velocyto イメージで。PyYAML が要る `TestConfigFromDatasets` は scvelo イメージで実行する。どちらも、そのイメージで動かないテストは飛ばす）

```sh
docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work -e PYTHONPATH=/work/src \
  rnavelocity/velocyto:velocyto0.17.17-1 python -m unittest tests.test_velocyto_repro tests.test_metrics tests.test_wdl_resources -v
docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work -e PYTHONPATH=/work/src \
  rnavelocity/scvelo:scvelo0.3.4-11 python -m unittest tests.test_velocyto_repro -v
```

- 合成データ（600細胞 × 400遺伝子、パラメータは小さくした）で `fit` → `evaluate` を通し、出力の形を確かめる。数値の妥当性は見ない。
- 互換の修正：numpy 本体の `np.stack` が generator を受け付けないこと、修正は `velocyto.analysis` の中だけに効くこと、同じ seed で同じ抜き取りになること。
- `datasets.yaml` から作る条件が、ノートブックのセルの値と同じこと。
