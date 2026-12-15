# GSE103633（プラナリア全身の細胞アトラス）：練習 A の結果（scVelo での試行）

- 分類：④その他の生物種／複雑（練習。原著で RNA Velocity（velocyto）が実施済み）
- 比べる相手：原著 Plass et al. 2018, *Science* 360: eaaq1723 の Fig. 3E–G（velocyto）と本文
- 作成：2026-11-13

> **これは「論文結果の再現」ではない。** 原著は velocyto（velocyto.py の古い版）で解析しており、scVelo の条件は無い。
> ここに書くのは、同じ loom を scVelo（チュートリアルの既定の条件）で解析した「scVelo での試行」である。
> 論文結果の再現（現行の velocyto.py で著者のノートブックのパラメータをなぞる）は別の段階で行う（docs/architecture.md 8節の8）。結果は9節（2026-11-16 に run を1回行った）。
> 再現の対象は、rajewsky-lab/planarian_lineages の `PlanariaVelocytoAnalysis.ipynb`（論文 Fig. 3E–G。全 19,141細胞、著者の tSNE）とする。
> PAGA のリポジトリ（theislab/paga の `planaria/velocyto_analysis/planaria_velocyto_epidermis.ipynb`）にある表皮系列の velocyto の解析は、埋め込み（PAGA の前処理で作った UMAP の h5ad）が公開されていないため行わない。

## 1. 使ったデータと使用範囲

| 項目 | 内容 |
|---|---|
| ファイル | 著者のポータル（PSCA）の velocyto loom `all_sgete_4GU75.loom.gz` と、細胞型アノテーション `Planaria_Seurat_annot.csv`（取得元は docs/survey/practice_candidates.md） |
| loom 全体 | 19,141細胞 × 23,663遺伝子（`dd_Smed_v6_*`。染色体の列は 8,375 種類の scaffold 等）。細胞型アノテーションの CSV は 21,612行で、loom の全細胞が対応した（2,471行は loom に無い） |
| 範囲 | `final_Id` の表皮系列5クラスタに絞った **3,514細胞**：epidermal neoblasts 267、early epidermal progenitors 2,309、late epidermal progenitors 1 389、late epidermal progenitors 2 273、epidermis 276 |
| spliced / unspliced（loom 全体） | unspliced の割合 0.180（細胞ごとの中央値 0.179）。1細胞あたりの spliced＋unspliced は平均 **約440**（spliced 約360、unspliced 約79） |
| 埋め込み | primary：細胞型アノテーションの CSV の著者の tSNE（`tSNE1`・`tSNE2`。**全細胞で作られたもの**）。reference：表皮系列の 3,514細胞で作り直した UMAP |
| クラスタの色 | scanpy の既定のパレット（`label_palette: scanpy`。2026-11-17 から。版4の図は細胞型アノテーションの CSV の `col_hex`） |

- 絞り込んだ後の細胞での unspliced の割合と深さは計算していない（`summary.json` は loom 全体の値）。

## 2. パラメータとバージョン

- 前処理：`min_shared_counts=20`、`n_top_genes=2000`、`n_pcs=30`、`n_neighbors=30`（膵臓のチュートリアルと同じ既定値。著者の条件ではない）。手順は docs/methods.md 2.2。
- velocity：定常状態モデル（stochastic）と動的モデル（dynamical、latent time まで）。
- ソフト：scvelo 0.3.4、scanpy 1.11.5、anndata 0.12.10、numpy 2.3.5、loompy 3.0.8、Python 3.12.16。
- 実行環境：コンテナ `rnavelocity/scvelo:scvelo0.3.4-4`（ダイジェスト `sha256:fbb88254442b…`）、コードの revision `0384fb0`、ワークフロー `velocity_batch` 版7（2026-11-17 に流し直した。版4〔scvelo0.3.4-3〕の結果と、primary の埋め込みの CBDir・ICVCoh・velocity 遺伝子の数は同じ）。詳細は `GSE103633.run_info.json`。
- 著者の velocyto の条件（参考。docs/survey/practice_candidates.md）：`score_cv_vs_mean(4000)`、75 PC、`knn_imputation(k=200)`、`estimate_transition_prob(n_neighbors=5000)`。本解析（30近傍、2,000遺伝子以下）とは大きく違う。

## 3. 図

| 図 | ファイル |
|---|---|
| 流線・tSNE（定常状態モデル） | [GSE103633.stochastic.tsne.stream.png](GSE103633.stochastic.tsne.stream.png) |
| 流線・tSNE（動的モデル） | [GSE103633.dynamical.tsne.stream.png](GSE103633.dynamical.tsne.stream.png) |
| latent time・tSNE（動的モデル） | [GSE103633.dynamical.tsne.latent_time.png](GSE103633.dynamical.tsne.latent_time.png) |
| 矢印・tSNE | [GSE103633.stochastic.tsne.arrow.png](GSE103633.stochastic.tsne.arrow.png)、[GSE103633.dynamical.tsne.arrow.png](GSE103633.dynamical.tsne.arrow.png) |
| 流線・UMAP（参考） | [GSE103633.stochastic.umap.stream.png](GSE103633.stochastic.umap.stream.png)、[GSE103633.dynamical.umap.stream.png](GSE103633.dynamical.umap.stream.png) |
| 矢印・UMAP（参考） | [GSE103633.stochastic.umap.arrow.png](GSE103633.stochastic.umap.arrow.png)、[GSE103633.dynamical.umap.arrow.png](GSE103633.dynamical.umap.arrow.png) |

図の表示（2026-11-17 に直した。docs/architecture.md 12節の1・3）
- クラスタの色は scanpy の既定のパレットで、5クラスタを見分けられる。版4の図は著者の色（`col_hex`）で、5クラスタとも青の濃淡だった。
- 題名は ASCII（例：`GSE103633 dynamical / tsne (primary)`）。版4の図では全角の括弧が「□」になっていた。

## 4. 評価指標（docs/methods.md 1節）

CBDir は埋め込み上（primary の tSNE と、参考の UMAP）、ICVCoh は高次元で計算。近傍は前処理の kNN（1細胞あたり29）。

### 4.1 CBDir（遷移ペアごと）

| 遷移ペア（起点 → 終点） | 境界 / 起点 | stochastic tSNE | dynamical tSNE | stochastic UMAP（参考） | dynamical UMAP（参考） |
|---|---|---|---|---|---|
| epidermal neoblasts → early | 266 / 267 | 0.237 | **0.793** | 0.129 | 0.013 |
| early → late 1 | 493 / 2,309 | −0.198 | 0.061 | 0.015 | 0.236 |
| late 1 → late 2 **（caution）** | 280 / 389 | 0.363 | −0.180 | 0.143 | −0.329 |
| late 2 → epidermis **（caution）** | 21 / 273 | 0.298 | 0.234 | −0.253 | 0.295 |
| **平均（遷移ペアの単純平均）** | | **0.175** | **0.227** | 0.008 | 0.054 |

- **caution**（`datasets.yaml` の notes）
  - late 1 → late 2：順序は著者のノートブックの経路に合わせたが、PAGA の結合の強さ（late 1 と epidermis の方が強い）と食い違う可能性がある。
  - late 2 → epidermis：同上。著者のノートブックも、epidermis への移行は離れているように見えるとしている。原著も「The epidermis cluster itself is disconnected from epidermal lineage」と書いている（本文 p.4、PAGA の系統樹の説明）。境界の細胞も 21 と少ない。
- caution の2ペアを除くと（neoblasts → early、early → late 1）、tSNE で stochastic 0.020、dynamical 0.427。
- **参考の UMAP は判断に使わない**。作り直すたびに配置が変わり、計算機の違い（前処理のインスタンスが omics.m.large から omics.c.large に変わった）だけで、CBDir の符号まで変わった（dynamical の early → late 1：−0.222 → +0.236。2026-11-17 の流し直し）。同じ条件で、高次元の指標（ICVCoh、velocity 遺伝子の数）と著者の tSNE 上の CBDir は変わらなかった。判断は primary の埋め込み（著者の tSNE）と高次元の指標で行う（docs/methods.md 2.3）。

### 4.2 ICVCoh（クラスタごと）

| クラスタ | stochastic | dynamical |
|---|---|---|
| epidermal neoblasts | 0.288 | 0.868 |
| early epidermal progenitors | 0.363 | 0.791 |
| late epidermal progenitors 1 | 0.557 | 0.715 |
| late epidermal progenitors 2 | 0.829 | 0.769 |
| epidermis | 0.820 | 0.619 |
| **平均** | **0.571** | **0.753** |

- velocity 遺伝子の数：**stochastic 82、dynamical 143**（前処理後の 837遺伝子のうち）。膵臓（1,036／1,023）、歯状回（519／790）と比べてかなり少ない（6節）。
- 定常状態モデルの ICVCoh は、neoblasts と early で 0.3 前後と低い（向きがクラスタ内でそろっていない）。
- 動的モデルの終点・始点の推定：始点4領域・終点1領域。

## 5. 前処理の記録

| 段階 | 遺伝子の数 |
|---|---|
| 入力（loom） | 23,663 |
| `min_shared_counts=20` の後 | **837**（22,826 を除外） |
| HVG（`n_top_genes=2000`） | 837（候補が 2,000 より少ないので、全部残る。HVG の選択は実質的に働いていない） |
| velocity 遺伝子 | stochastic 82、dynamical 143 |

- チュートリアルの出力と照合する対象は無い（scVelo のチュートリアルにプラナリアは無い）。
- log の前に遺伝子を選ぶか後に選ぶか（元の `filter_and_normalize` との順序の違い）は、HVG の選択が実質的に働いていないので、このデータでは影響しない。

## 6. velocity 遺伝子が 82〜143 と少ない理由の候補（断定しない）

1. **細胞あたりの深さが浅い**（最も効いていると考える）。loom の spliced＋unspliced は1細胞あたり平均 約440（膵臓 約7,970、歯状回 約3,210）で、膵臓の約 1/18 である。Drop-seq で、さらに一部のサンプルは固定・凍結されている。
2. **`min_shared_counts=20` の基準と細胞数**。scVelo の「shared counts」は、**spliced と unspliced の両方が 0 でない細胞**での spliced＋unspliced の合計である（scvelo 0.3.4 の `filter_genes`：https://github.com/theislab/scvelo/blob/v0.3.4/scvelo/preprocessing/utils.py 128〜129行）。浅いデータでは「両方が検出される細胞」自体が少なく、3,514細胞では合計が 20 に届かない遺伝子が多い。その結果、837遺伝子しか残らない（膵臓 7,197、歯状回 2,894）。値 20 は、10x のマウスのデータ（膵臓）のチュートリアルの値で、このデータに合わせたものではない。
3. **unspliced の割合そのものは低くない**。unspliced の割合は 0.18 で、膵臓（0.16）、歯状回（0.10）より高い。チュートリアルの目安（「typically have between 10%-25% of unspliced molecules」、VelocityBasics のセル [10] の説明）の範囲内である。少ないのは割合ではなく、絶対数（1細胞あたり約79）と考えられる。ただし、これは loom 全体の値で、表皮系列だけの値は確かめていない。
4. **velocity 遺伝子の基準に届きにくい**。定常状態モデルの velocity 遺伝子は、unspliced と spliced の当てはめの r² > 0.01 かつ比 γ > 0.01 などで選ばれる（scvelo 0.3.4 の `tools/velocity.py` 98〜103行）。浅いデータでは近傍で平均した値（Ms、Mu）も粗く、当てはめが弱くなりやすい。動的モデルは基準が違う（`fit_likelihood` と `fit_r2`）ので、数が違う（143）。
5. **loom の性質**。
   - loom の遺伝子は、トランスクリプトーム（dd_Smed_v6）の配列をゲノムの scaffold（8,375 種類）に対応づけたものである。断片的なアセンブリと、トランスクリプトーム由来の遺伝子モデルでは、イントロンの位置の情報が不完全で、unspliced として数えられるリードが減っている可能性がある（推測。GTF は確かめていない）。
   - 細胞型アノテーションの CSV の `nUMI`（DGE。トランスクリプトームへの対応づけ）は、先頭の数行で 5,490〜8,188 である。loom の平均 約440 よりかなり大きい。サンプルによる違いもありうるので断定はできないが、ゲノムへの対応づけ（loom）で数えられるリードが少ない可能性がある（推測。全行での比較はしていない）。
6. **著者の条件との違い**。著者は `knn_imputation(k=200)`（200近傍で平滑化）を使っており、浅さを強い平滑化で補っている。本解析は 30近傍である。

確かめる方法の案（追加の計算が要る。今回はしていない）
- `min_shared_counts` を下げる（例：5、10）か、`min_shared_cells` 等の別の基準にして、遺伝子の数と指標がどう変わるかを見る（感度分析）。
- 表皮系列の細胞だけで、深さと unspliced の割合を出す（`inspect_input` を絞り込みの後にも行う）。
- 近傍の数を増やす（例：100〜200）。

## 7. 論文の図（Fig. 3E–G）との比較

論文の記述（Plass et al. 2018、本文 p.4〜5「RNA velocity confirms lineage relationships predicted by PAGA」と Fig. 3 の説明。著者のポータルからの PDF：https://push-zb.helmholtz-munich.de/deliver.php?id=21852 ）
- 全細胞の tSNE に velocity を射影した（Fig. 3E、fig. S12A）。「These paths show a highly homogeneous stem cell population that moves slowly to progenitors, which will differentiate to mature cell types.」
- 始点（Fig. 3F）と終点（Fig. 3G）は、幹細胞の領域と最終分化した細胞の領域に対応した。
- 「Velocyto cannot provide information from disconnected clusters.」離れたクラスタには、それぞれ独立した始点と終点がある。
- 表皮の系列では、epidermis のマーカー遺伝子が epidermal progenitors で誘導され、成熟した epidermis で抑制されている（fig. S12B）ことを、late epidermal progenitors → epidermis の移行の支持としている。
- 注：Fig. 3E–G の図そのものは、PDF を画像として表示できる環境が無く、本作業では見ていない。比較は本文と図の説明の記述に基づく。

整合する点
- tSNE 上で、epidermal neoblasts（左）から early epidermal progenitors（右の大きな集団）へ向かう流れが、両モデルで見える。動的モデルでは CBDir 0.79 と強い。論文の「stem cell population that moves slowly to progenitors」とおおむね合う。
- tSNE で late progenitors と epidermis は early の集団から離れた島になっていて、論文の「disconnected clusters」の注意と同じ状況である。

整合しない・弱い点
- early → late 1 は tSNE で −0.20（stochastic）、0.06（dynamical）と、向きが出ていない。
- late 1 → late 2、late 2 → epidermis（いずれも caution）は、モデルによって符号が変わる（late 1 → late 2：0.36／−0.18）。境界の細胞も late 2 → epidermis は 21 と少ない。
- 動的モデルの latent time は、early の集団がほぼ一様に中程度（0.5〜0.6）で、late progenitors の島に 0 付近の細胞がある（early より前と推定されている）。epidermis は 1 付近。既知の順（neoblasts → early → late → epidermis）とは一部合わない。
- 表皮系列で作り直した UMAP（参考）では、CBDir の平均が 0 前後（stochastic 0.008、dynamical 0.054）。ただし配置が作り直すたびに変わり、版4の run では平均が負で、early の集団の中の流れの向きも今回と違った（4.1 の注）。判断には使わない。
- 定常状態モデルの ICVCoh が neoblasts・early で 0.3 前後と低く、向きがクラスタ内でそろっていない。

判断できない点
- 論文は表皮系列の遷移ペアごとの数値を出していないので、数値では照合できない。
- tSNE は全細胞（約2万細胞）で作られたもので、表皮系列の 3,514細胞だけを射影すると、近傍の細胞が埋め込み上で離れている場合がある。流線と CBDir がどこまでこの影響を受けているかは切り分けていない。
- 著者の velocyto の結果（論文結果の再現）とは、まだ比べていない。

考えられる理由（断定しない）
- velocity 遺伝子が 82〜143 と少なく、velocity の推定そのものが不安定な可能性（6節）。動的モデルの方が遺伝子が多く、neoblasts → early の向きも強い。
- **early と late が tSNE 上で離れていて、間の細胞が少ない**。CBDir は、境界の細胞から隣のクラスタの細胞への方向（埋め込み上）との一致を見る。2つの集団が埋め込み上で離れ、kNN（PCA 空間）では隣どうしでも tSNE 上では遠い位置にあると、その方向は velocity の向きと関係なく決まりやすい。そのため、埋め込み上の CBDir では、early → late の向きを測りにくい可能性がある。
- early epidermal progenitors（2,309細胞）が大きく、late 1・2 との境目で状態が連続している可能性。
- late 1 と late 2 の順序が出典によって違う（caution）。
- 生物種の違いだけで説明できるとは考えない。深さ・前処理の条件・埋め込みの作り方の影響が大きいと考えられる。

## 8. まとめ（判定：2026-11-13 受託者）

**基準をそろえた（2026-12-09）**：報告書（docs/report/report.md）3.4 節の基準を当てはめた。判断に使う遷移ペアは、論文の本文・図に向きの根拠があり、caution が無く、境界の細胞が 20 以上の遷移ペア。下の判定の日付と、判定のときの文面は変えない。
- 判断に使う遷移ペア：epidermal neoblasts → early（境界 266、両モデルで正）と early → late 1（境界 493、モデルで符号が分かれる）。late 1 → late 2 と late 2 → epidermis は caution。
- 整合の判定：**部分的に整合**（下の「一部だけ整合」を言い直した。意味は同じ）。
- 9.8 の velocyto.py による論文結果の再現は「論文結果の再現」の軸なので、この基準は当てはめず「部分的に再現」のまま。

- 状態：**scVelo での試行として解析完了**。velocyto.py での論文結果の再現は別の段階で行い、「部分的に再現」と判定した（9節、9.8）。
- 6節・7節の「確かめる方法の案」の追加の計算は、今は行わない。図の色と題名は、本番前の修正（docs/architecture.md 12節）で直した（2026-11-17）。
- 判定：**一部だけ整合**。epidermal neoblasts → early epidermal progenitors は、論文の「幹細胞から前駆細胞へ」と合う（tSNE の CBDir：dynamical 0.79、stochastic 0.24）。early → late → epidermis は向きが出ないか、モデルによって符号が変わる。velocity 遺伝子が 82〜143 と少なく、浅いデータ（1細胞あたり約440カウント）と `min_shared_counts=20` の組み合わせが効いている可能性がある。

## 9. 論文結果の再現（velocyto.py）（2026-11-16）

- 状態：**解析完了。判定は「部分的に再現」（2026-11-17 受託者。9.8）**。ワークフロー `velocyto_repro`（版1）、解析コード `src/rnavelocity/velocyto_repro.py`、velocyto イメージ（`velocyto0.17.17-1`）で run を2回行い、どちらも完了した（1回目：既定の `psc`、9.1〜9.5。2回目：`psc: 1.0` を明示、9.7）。run ID・所要時間は作業記録に残す。
- 方法：docs/methods.md 3節。著者のノートブック（rajewsky-lab/planarian_lineages の `PlanariaVelocytoAnalysis.ipynb`、コミット f778d76、2018-04-11 実行）の関数とパラメータを、全 19,141細胞・著者の tSNE で、現行の velocyto.py 0.17.17 でなぞる。条件は `config/datasets.yaml` の `repro_velocyto`。

著者の版について
- **著者が使った velocyto.py の版は不明**。ノートブックに書かれていない（Python 3.6.3 で実行）。PyPI の公開日は 0.13.8 が 2018-02-07、0.17.1 が 2018-04-18 で、実行日（2018-04-11）はその間にある。0.13.x か GitHub の開発版だった可能性がある（推測）。
- 0.13.8 と 0.17.17 の `estimate_transition_prob` を、GitHub のタグのソースで比べた（docs/methods.md 3.3）。
  - **近傍の抜き取り（`knn_random`）**：0.17 系で「I change it here since I am doing some breaking changes」というコメントが足されたが、抜き取りのコード（細胞ごとの `np.random.choice` と `np.stack`）は 0.13.8 と同じだった。コメントが指す「自分自身（対角）が選ばれうる」点を直す変更も入っていない。著者の設定 `sampled_fraction=1` では近傍（自分自身を含む 5,001 個）が全部選ばれるので、抜き取りの違いは結果に効かないと考える。
  - **抜き取り以外で変わった点**：移動先の発現量 `hi_dim_t` の作り方（0.13.8 の既定は 0 で切り捨てた `Sx_sz_t`、0.17.17 は切り捨てない）と、sqrt 変換の `psc` の既定（0.13.8 は 1.0、0.17.17 は 1e-10）。どちらも遷移確率の値に効きうる。著者の版が 0.13.x なら、ここが著者の結果との違いの候補になる。古い版の環境は作らず、違いとして記録する（docs/architecture.md 8節の8）。
- 現行の numpy（1.26.4）で `estimate_transition_prob` が止まる件（`np.stack` に generator）は、解析コードの側の互換の修正で対応した。計算の中身は変えていない（containers/velocyto/README.md「互換の修正」）。

論文との比べ方
- PDF ではなく、著者のノートブック（f778d76）に埋め込まれている出力の図と並べる：cell 6（tSNE）、cell 22・24（Fig. 3E 相当：個々の矢印、格子の矢印）、cell 28（Fig. 3F 相当：始点）、cell 27（Fig. 3G 相当：終点）。著者の図は `scripts/extract_notebook_figures.py` で取り出し、リポジトリにはコミットしない。
- ノートブックの出力の数（使う遺伝子 2,795、PC 75）とも照らし合わせる。
- あわせて、scVelo での試行と同じ指標（CBDir・ICVCoh）と、始点・終点のクラスタごとの値を出す（docs/methods.md 3.4）。近傍の作り方が scVelo での試行と違う（全細胞の velocyto の PCA で 30近傍）ので、値の比較は注意して行う。

### 9.1 使ったデータと実行環境

| 項目 | 内容 |
|---|---|
| 細胞 | loom の全 19,141細胞（細胞型アノテーションの CSV の 21,612行のうち、loom の全細胞が対応した）。絞り込みなし（著者と同じ） |
| 埋め込み | 細胞型アノテーションの CSV の著者の tSNE（`tSNE1`・`tSNE2`） |
| ソフト | velocyto.py 0.17.17、numpy 1.26.4、scipy 1.13.1、scikit-learn 1.6.1、matplotlib 3.8.4、Python 3.12.16 |
| 実行環境 | コンテナ `rnavelocity/velocyto:velocyto0.17.17-1`（ダイジェスト `sha256:08d7ec0cf779…`）、コードの revision `5a91b0a`、ワークフロー `velocyto_repro` 版1。詳細は `GSE103633.velocyto_repro.run_info.json` |
| 互換の修正 | `np.stack` に generator を渡す件だけ（containers/velocyto/README.md）。計算の中身は変えていない |

### 9.2 ノートブックの出力との数の照合

| 項目 | 著者（ノートブックの出力） | 今回 |
|---|---|---|
| `score_cv_vs_mean` で選んだ遺伝子 | 4,003（cell 10 の `print`） | 4,001 |
| 使う遺伝子（検出の基準の後） | 2,795 | 2,794 |
| PC の数 | 75 | 75 |
| クラスタの色の対応のずれ（著者の作り方と細胞型アノテーションの CSV の `col_hex`） | − | 0 クラスタ |

- 遺伝子の数が 1〜2 違う理由は確かめていない（`score_cv_vs_mean` の当てはめ〔SVR〕の版の違いなどが候補。推測）。

### 9.3 図（著者のノートブックの出力と並べる）

| 内容 | 著者のセル | 今回の図 |
|---|---|---|
| tSNE（クラスタの色） | 6 | [GSE103633.velocyto_repro.tsne.clusters.png](GSE103633.velocyto_repro.tsne.clusters.png) |
| 個々の矢印（Fig. 3E 相当） | 22 | [GSE103633.velocyto_repro.tsne.arrows.png](GSE103633.velocyto_repro.tsne.arrows.png) |
| 格子の矢印（Fig. 3E 相当） | 24 | [GSE103633.velocyto_repro.tsne.grid.png](GSE103633.velocyto_repro.tsne.grid.png) |
| 始点（backwards、Fig. 3F 相当） | 28 | [GSE103633.velocyto_repro.tsne.markov_start.png](GSE103633.velocyto_repro.tsne.markov_start.png) |
| 終点（forward、Fig. 3G 相当） | 27 | [GSE103633.velocyto_repro.tsne.markov_end.png](GSE103633.velocyto_repro.tsne.markov_end.png) |

- 著者の図は `scripts/extract_notebook_figures.py` で取り出して見比べた（リポジトリには入れていない）。比べ方は目視。

### 9.4 指標（`GSE103633.velocyto_repro.metrics.json`。docs/methods.md 3.4）

CBDir（著者の tSNE 上。近傍は velocyto の PCA 75 成分での 30近傍、全細胞で作成）

| 遷移ペア（起点 → 終点） | 境界 / 起点 | velocyto | 対照（`delta_embedding_random`） | 参考：scVelo での試行 tSNE（stochastic / dynamical） |
|---|---|---|---|---|
| epidermal neoblasts → early | 194 / 267 | **0.316** | 0.097 | 0.237 / 0.793 |
| early → late 1 | 220 / 2,309 | −0.124 | −0.054 | −0.198 / 0.061 |
| late 1 → late 2 **（caution）** | 285 / 389 | 0.160 | 0.008 | 0.363 / −0.180 |
| late 2 → epidermis **（caution）** | 19 / 273 | 0.195 | −0.032 | 0.298 / 0.234 |
| **平均** | | **0.137** | 0.005 | 0.175 / 0.227 |

- scVelo での試行とは近傍の作り方（細胞の範囲・空間）が違うので、値の大小は参考にとどめる。
- 対照の平均は 0.005 で、velocyto の値（0.137）は対照より大きい。early → late 1 は対照（−0.054）よりも負に寄っている。

ICVCoh（高次元、全 2,794遺伝子）：epidermal neoblasts 0.692、early 0.756、late 1 0.773、late 2 0.905、epidermis 0.828（平均 0.791）。

Markov 過程（図と同じ 0〜1 の正規化で、クラスタごとの平均。Markov 過程に使った 8,301細胞。51クラスタ中の順位）
- 始点（backwards）：上位8つがすべて neoblast のクラスタ（neoblast 3：0.65、5：0.60、2：0.53、6：0.52、4：0.51、11：0.48、8・12：0.44）。表皮系列は epidermal neoblasts 0.31（13位）、early 0.20（25位）、late 1 0.25、late 2 0.29、epidermis 0.05（40位）。
- 終点（forward）：上位は GABA neurons 0.57、goblet cells 0.53、pharynx cell type 0.50、protonephridia 0.49、secretory 1 0.47、muscle pharynx 0.36、cav-1+ neurons 0.35、ChAT neurons 2 0.30。neoblast のクラスタは 0.08 以下。表皮系列は epidermis 0.22（14位）、early 0.21（15位）、late 1 0.12、epidermal neoblasts 0.06、late 2 0.03（46位）。

### 9.5 論文結果（著者のノートブックの出力）との比較

再現できた点
- **始点（Fig. 3F 相当）**：中央の neoblast の集団が始点になる。著者の図（cell 28）と同じ形で、始点の上位8クラスタはすべて neoblast だった。論文の「始点は幹細胞の領域」と合う。
- **終点（Fig. 3G 相当）**：終点が各系列の先端（muscle body の上端、神経の右端、early epidermal progenitors の右下の端、腸・咽頭の系列の下端など）に出る。著者の図（cell 27）と位置がおおむね同じ。neoblast は終点にならない。論文の「終点は最終分化した細胞の領域」と合う。
- **格子の矢印（Fig. 3E 相当）**：多くの系列で向きが著者の図（cell 24）と同じ。muscle は上向き、神経は右向き、腸・咽頭・parenchymal の系列は外向き、late epidermal progenitors は下向き。
- 遺伝子の数（2,794／2,795）と PC の数（75／75）が、ノートブックの出力とほぼ一致した。

違う点
- **個々の矢印の大きさ（cell 22）**：著者の図では矢印が細胞ごとにはっきり見えるが、今回は同じ `quiver_scale=110` で、矢印がほとんど見えないほど短い。埋め込み上の velocity（`delta_embedding`）の大きさが、著者より小さい可能性がある（大きさの数値は計算していない）。格子の矢印（cell 24）は長さを相対的にそろえて描くので、この違いは見えにくい。
- **early epidermal progenitors の領域の格子の矢印**：著者の図では右下（外向き）にそろっているが、今回は短く、向きもそろっていない（一部は中央の方へ向く）。CBDir の early → late 1 も負（−0.124）だった。
- **epidermis（濃い青の弧）の矢印**：著者の図では弧に沿って下向きだが、今回は左上（中央の方）を向いている。

判断できない点
- 著者の velocyto.py の版が不明なので、違いがどの変更によるものかは切り分けていない。
- 著者のノートブックには数値の指標（CBDir など）が無く、図の目視でしか比べられない。図は解像度も違う（著者はノートブックの表示用の大きさ）。
- 論文の Fig. 3E〜G そのもの（PDF）とは比べていない（方針どおり、ノートブックの出力と比べた）。

違いの理由の候補（断定しない）
1. **版の違い：移動先の発現量 `hi_dim_t` の切り捨て**。0.13.8 の既定は 0 で切り捨てた値、0.17.17 は切り捨てない（9節の上、docs/methods.md 3.3）。浅いデータ（1細胞あたり約440カウント）では、発現 0 に近い遺伝子が多く、切り捨ての有無で移動の向きの成分が変わりうる。
2. **版の違い：sqrt 変換の `psc` の既定**（0.13.8 は 1.0、0.17.17 は 1e-10）。`psc` は相関の計算で差分の平方根に足されるので、小さな差分の扱いが変わり、遷移確率が一様に近づくか偏るかに効きうる。遷移確率が一様に近いと、`delta_embedding` は小さくなる。
3. 乱数（`knn_imputation` の内部、図の抜き取り）と、依存パッケージ（scikit-learn の近傍探索・SVR、numba）の版の違い。遺伝子の数の 1〜2 の違いもここから来ている可能性がある。
4. 著者の版が 0.13.x ではなく開発版だった場合、上の 1・2 も当てはまらないことがある。

### 9.6 判断と次の案（2026-11-16。`psc: 1.0` の追加の run は受託者が承認し、実施した → 9.7）

- 全体の向き（始点＝neoblast、終点＝各系列の先端）は再現できた。一方で、個々の矢印の大きさ（cell 22）が大きく違い、表皮系列の一部（early epidermal progenitors、epidermis）で向きが著者の図と違う。
- 追加の run の案（まだ行っていない）：`estimate_transition_prob` に **`psc: 1.0` を明示**する（0.13.8 の既定に合わせる）。
  - 変えるのは `config/datasets.yaml` の `repro_velocyto.params.estimate_transition_prob` だけ。ワークフロー・イメージは変えない（解析条件のファイルの名前が変わるので、`velocyto_fit` はキャッシュに当たらず、全部計算し直す）。
  - `hi_dim_t` の切り捨て（もう1つの版の違い）は、0.17.17 では引数で戻せない。試すには解析コードの変更が要るので、この案には含めない。
  - 出力は今回と区別する（例：`GSE103633.velocyto_repro_psc1.*`）。
  - 費用の見込み：今回と同じ規模（omics.m.4xlarge で約40分、東京 1.271 USD/時）で **約 0.9 USD**。長くかかった場合でも 2 USD 前後、打ち切り（3時間）まで動いた場合の上限は約 3.9 USD。

### 9.7 `psc: 1.0` を明示した追加の run（2026-11-16）

- 変えたのは `config/datasets.yaml` の `repro_velocyto.params.estimate_transition_prob` に `psc: 1.0` を足したことだけ（0.13.8 の既定に合わせる）。ワークフロー（版1）・イメージ（`velocyto0.17.17-1`、同じダイジェスト）・インスタンス（omics.m.4xlarge）は1回目と同じ。
- 出力は1回目と区別して `GSE103633.velocyto_repro_psc1.*` とした（図5枚、`metrics.json`、`run_info.json`）。
- 遺伝子の数（2,794）、PC の数（75）、Markov 過程に使った細胞（8,301）は1回目と同じ。ICVCoh は高次元の velocity（`psc` が効かない）で計算するので、1回目と同じ値になった（平均 0.791）。

| 内容 | 著者のセル | 1回目（既定の `psc`＝1e-10） | 2回目（`psc: 1.0`） |
|---|---|---|---|
| tSNE（クラスタの色） | 6 | [velocyto_repro](GSE103633.velocyto_repro.tsne.clusters.png) | [velocyto_repro_psc1](GSE103633.velocyto_repro_psc1.tsne.clusters.png) |
| 個々の矢印 | 22 | [velocyto_repro](GSE103633.velocyto_repro.tsne.arrows.png) | [velocyto_repro_psc1](GSE103633.velocyto_repro_psc1.tsne.arrows.png) |
| 格子の矢印 | 24 | [velocyto_repro](GSE103633.velocyto_repro.tsne.grid.png) | [velocyto_repro_psc1](GSE103633.velocyto_repro_psc1.tsne.grid.png) |
| 始点（backwards） | 28 | [velocyto_repro](GSE103633.velocyto_repro.tsne.markov_start.png) | [velocyto_repro_psc1](GSE103633.velocyto_repro_psc1.tsne.markov_start.png) |
| 終点（forward） | 27 | [velocyto_repro](GSE103633.velocyto_repro.tsne.markov_end.png) | [velocyto_repro_psc1](GSE103633.velocyto_repro_psc1.tsne.markov_end.png) |

**個々の矢印（cell 22）**
- 2回目も、矢印はほとんど見えない。著者の図には近づかなかった。
- 埋め込み上の velocity（`delta_embedding`）の長さを2回の出力（npz）で比べた（図の描き方とは別に、長さそのものを見るため）。
  - 長さの中央値：1回目 0.0109、2回目 0.00062（約 1/18）。90パーセント点：0.033 → 0.014。
  - 長さがちょうど 0 の細胞：1回目 1,178（6%）、2回目 7,848（41%）。表皮系列では early epidermal progenitors の中央値が 0 になった。
  - 0.17.17 で、相関がすべて NaN になった細胞は相関を 1 に置き換える（`analysis.py`）。この場合、遷移確率が一様になり、`delta_embedding` が 0 になる。2回目で 0 の細胞が増えたのはこれが原因の候補だが、確かめていない（相関の計算はコンパイル済みのモジュールの中にあり、ソースを見ていない）。
  - 0.17.17 の sqrt 変換は `sqrt(|Δ| + psc) * sign(Δ)` で、`psc: 1.0` だと小さな差分がほぼ ±1 になり、符号だけを比べる形に近くなる。0.13.8 で `psc` がどう使われたかは、今回は確かめていない。

**格子の矢印（cell 24）**
- 格子の矢印は長さを相対的にそろえて描くので、2回目も矢印は見える。ただし、外れの細胞の矢印が長く、図全体は1回目より荒れている。
- 1回目と同じ向き：muscle（上向き）、神経（右上向き）、腸・咽頭・parenchymal の系列（外向き）、epidermis の縦の弧の下端（下向き）。
- 1回目と違う向き：early epidermal progenitors の領域（右下の大きな集団）の下半分で、右向きにそろった（1回目は短く、向きがそろっていなかった）。著者の図（右から右下へ外向き）に、1回目より近い。上半分は2回目もそろっていない。
- epidermis 付近の濃い青の部分は、2回目では左向きの長い矢印になり、著者の図（弧に沿って下向き）とは2回とも違う。

**表皮系列の CBDir**（著者の tSNE 上。近傍の作り方は1回目と同じ）

| 遷移ペア（起点 → 終点） | 1回目 velocyto | 1回目 対照 | 2回目 velocyto | 2回目 対照 |
|---|---|---|---|---|
| epidermal neoblasts → early | 0.316 | 0.097 | 0.211 | 0.037 |
| early → late 1 | −0.124 | −0.054 | −0.123 | −0.080 |
| late 1 → late 2 **（caution）** | 0.160 | 0.008 | 0.256 | −0.057 |
| late 2 → epidermis **（caution）** | 0.195 | −0.032 | 0.240 | −0.027 |
| **平均** | **0.137** | 0.005 | **0.146** | −0.032 |

- 平均は 0.137 → 0.146 でほぼ同じ。late 1 → late 2 と late 2 → epidermis は上がり、neoblasts → early は下がった。early → late 1 は2回とも負（−0.12）で変わらない。
- CBDir は向きだけを見る（長さに依らない）ので、長さが 0 の細胞が増えたことの影響は、値からは読み取りにくい（長さ 0 の細胞は 0 として平均に入る）。

**始点・終点（cell 28・27）**
- 始点：上位はほぼ neoblast のクラスタ（上位8つのうち7つ。もう1つは gut progenitors 0.56）。著者の図と同じ形は2回目も保たれた。
- 終点：上位は protonephridia 0.53、pharynx cell type 0.50、phagocytes 0.49、ldlrr-1+ parenchymal cells 0.44、GABA neurons 0.43 などで、各系列の先端に出る。neoblast は 0.10 以下。表皮系列では epidermis 0.26（11位）、early 0.24（12位）と、1回目（14位・15位）より少し上がった。

**判断（論文結果の再現の締め）**
- `psc: 1.0` で、格子の矢印の early epidermal progenitors の下半分が著者の図に近づいたが、個々の矢印の大きさ（cell 22）と epidermis の向きは再現できなかった。全体の向き（始点＝neoblast、終点＝各系列の先端）は2回とも再現できた。
- 1回目と2回目のどちらが著者の結果に近いかは、図の一部で違い、決められない。`psc` だけで著者との違いを説明できるとは言えない。
- **`hi_dim_t` の切り捨て（もう1つの版の違い）は見送る**。理由：0.17.17 には切り捨てを選ぶ引数が無く、試すには `estimate_transition_prob` の中身（velocyto の内部の処理）を解析コードの側で書き直す必要がある。これは「古いソフトの修理」にあたり工数がかかるうえ、著者の版が不明なので、合わせても再現の根拠にならない（CLAUDE.md の進め方のルール、docs/architecture.md 8節の8）。
- 著者の版の環境（0.13.x）を作ることもしない（同上）。違いは版の違いの候補として記録するにとどめる。
- 実行の記録：2回目の `velocyto_fit` は1回目の約1.9倍の時間がかかった。`psc` と関係のない処理（loom の読み込み、PCA、Markov 過程など）も 1.3〜3倍遅くなっていたので、割り当てられた計算機の速さの違いが候補（確かめていない）。最大メモリは1回目とほぼ同じ（約31 GiB）。

### 9.8 判定（2026-11-17 受託者）

- 判定：**部分的に再現**（velocyto.py 0.17.17 で著者のノートブックをなぞった結果）。
  - 再現した点：始点（neoblast の集団）・終点（各系列の先端）と、格子の矢印で見た全体の向き（9.5、9.7）。
  - 一致しなかった点：個々の矢印の大きさ（cell 22。今回はほとんど見えないほど短い）と、表皮系列の細部（early → late 1 の向き〔CBDir は2回とも約 −0.12〕、epidermis 付近の矢印の向き）。
- 違いの理由は、版の違い（`hi_dim_t` の切り捨て、`psc` の既定）・乱数・依存パッケージの版などの**候補にとどめ、断定しない**（9.5）。著者が使った velocyto.py の版は不明。
- `psc: 1.0` を明示した2回目（9.7）でも、著者の結果には全体として近づかなかった。1回目（`GSE103633.velocyto_repro.*`）と2回目（`GSE103633.velocyto_repro_psc1.*`）の出力は、どちらも記録として残す。
