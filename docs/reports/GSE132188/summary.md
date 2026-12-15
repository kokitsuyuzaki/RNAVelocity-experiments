# GSE132188（マウス膵臓の内分泌分化）：練習 A の結果

- 分類：①ヒト・マウス／単純（練習。論文・チュートリアルで RNA Velocity が実施済み）
- 比べる相手：scVelo の公式チュートリアル（RNA velocity basics、Dynamical Modeling）
- 作成：2026-11-13

## 1. 使ったデータと使用範囲

| 項目 | 内容 |
|---|---|
| ファイル | scVelo 版 `endocrinogenesis_day15.h5ad`（`scv.datasets.pancreas()` と同じもの。取得元は docs/survey/practice_candidates.md） |
| 範囲 | E15.5 の1時点のみ（GSE132188 の4時点のうち1つ）。3,696細胞 × 27,998遺伝子。絞り込みなし |
| spliced / unspliced | あり。unspliced の割合 0.163（細胞ごとの中央値 0.166）。1細胞あたりの spliced＋unspliced は平均 約7,970 |
| ラベル | `obs["clusters"]`（8種）。Ductal 916、Ngn3 low EP 262、Ngn3 high EP 642、Pre-endocrine 592、Beta 591、Alpha 481、Epsilon 142、Delta 70 |
| 埋め込み | h5ad に入っている `X_umap`（チュートリアルの図と同じ座標） |
| 時点の情報 | 無い（全細胞 E15.5）。整合は細胞型と既知の分化関係で見る |

## 2. パラメータとバージョン

- 前処理：`min_shared_counts=20`、`n_top_genes=2000`、`n_pcs=30`、`n_neighbors=30`（チュートリアルと同じ値）。手順は docs/methods.md 2.2。
- velocity：定常状態モデル（`mode="stochastic"`）と動的モデル（`recover_dynamics` → `mode="dynamical"` → `latent_time`）。
- ソフト：scvelo 0.3.4、scanpy 1.11.5、anndata 0.12.10、numpy 2.3.5、Python 3.12.16。
- 実行環境：コンテナ `rnavelocity/scvelo:scvelo0.3.4-4`（ダイジェスト `sha256:fbb88254442b…`）、コードの revision `0384fb0`、ワークフロー `velocity_batch` 版7（2026-11-17 に流し直した。版4〔scvelo0.3.4-3〕の結果と、primary の埋め込みの CBDir・ICVCoh・velocity 遺伝子の数は同じ）。詳細は `GSE132188.run_info.json`。
- チュートリアルは scvelo 0.2.0（2020-05）で実行されている。版の違いがある。

## 3. 図

| 図 | ファイル |
|---|---|
| 流線（定常状態モデル） | [GSE132188.stochastic.umap.stream.png](GSE132188.stochastic.umap.stream.png) |
| 流線（動的モデル） | [GSE132188.dynamical.umap.stream.png](GSE132188.dynamical.umap.stream.png) |
| latent time（動的モデル） | [GSE132188.dynamical.umap.latent_time.png](GSE132188.dynamical.umap.latent_time.png) |
| 矢印（細胞ごと） | [GSE132188.stochastic.umap.arrow.png](GSE132188.stochastic.umap.arrow.png)、[GSE132188.dynamical.umap.arrow.png](GSE132188.dynamical.umap.arrow.png) |

図の表示（2026-11-17 に直した。docs/architecture.md 12節の1・2）
- 題名は ASCII（例：`GSE132188 stochastic / umap (primary)`）。版4の図では全角の括弧が「□」になっていた。
- クラスタの色はチュートリアルどおり（Beta が黄緑・Alpha が青）。h5ad の色をクラスタ名で対応づけて使う（`label_palette: data`）。版4の図では色の対応がずれていた。

## 4. 評価指標（docs/methods.md 1節）

CBDir は UMAP 上、ICVCoh は高次元（velocity 遺伝子）で計算。近傍は前処理の kNN（1細胞あたり29）。注意が要る遷移ペア（caution）は無い。

### 4.1 CBDir（遷移ペアごと）

| 遷移ペア（起点 → 終点） | 境界の細胞 / 起点の細胞 | stochastic | dynamical |
|---|---|---|---|
| Ductal → Ngn3 low EP | 765 / 916 | 0.047 | 0.109 |
| Ngn3 low EP → Ngn3 high EP | 68 / 262 | 0.896 | 0.848 |
| Ngn3 high EP → Pre-endocrine | 119 / 642 | 0.712 | 0.644 |
| Pre-endocrine → Alpha | 88 / 592 | 0.758 | 0.587 |
| Pre-endocrine → Beta | 171 / 592 | 0.808 | 0.812 |
| Pre-endocrine → Delta | 22 / 592 | 0.513 | 0.192 |
| Pre-endocrine → Epsilon | 37 / 592 | −0.105 | 0.170 |
| **平均（遷移ペアの単純平均）** | | **0.519** | **0.480** |

### 4.2 ICVCoh（クラスタごと）

| クラスタ | stochastic | dynamical |
|---|---|---|
| Ductal | 0.782 | 0.815 |
| Ngn3 low EP | 0.763 | 0.801 |
| Ngn3 high EP | 0.898 | 0.878 |
| Pre-endocrine | 0.830 | 0.916 |
| Alpha | 0.751 | 0.770 |
| Beta | 0.730 | 0.916 |
| Delta | 0.776 | 0.942 |
| Epsilon | 0.809 | 0.835 |
| **平均** | **0.792** | **0.859** |

- velocity 遺伝子の数：stochastic 1,036、dynamical 1,023（HVG 2,000 のうち）。
- 動的モデルの終点・始点の推定（`latent_time` の中の `terminal_states`）：始点1領域・終点1領域（チュートリアルは始点2領域・終点1領域）。

## 5. 前処理の照合（チュートリアルの出力との比較）

| 段階 | チュートリアル | 本解析 | 一致 |
|---|---|---|---|
| 入力 | 3,696 × 27,998 | 3,696 × 27,998 | 一致 |
| `min_shared_counts=20` で除いた遺伝子 | 「Filtered out 20801 genes that are detected in less than 20 counts (shared).」 | 20,801（残り 7,197）。ログにも同じ文が出ている | 一致 |
| HVG（`n_top_genes=2000`） | 遺伝子数の表示なし（下記） | 2,000 | 確かめられない |
| log 変換 | 「Logarithmized X.」 | `sc.pp.log1p`（HVG の前） | 順序が違う（下記） |
| 近傍 | `n_pcs=30`、`n_neighbors=30` | 同じ | 一致 |
| velocity 遺伝子の数 | 表示なし | stochastic 1,036、dynamical 1,023 | 確かめられない |

出典
- VelocityBasics.ipynb（theislab/scvelo_notebooks、コミット 2425e7f）の「Preprocess the Data」のセル（[13]）の出力：https://github.com/theislab/scvelo_notebooks/blob/2425e7f/VelocityBasics.ipynb 。readthedocs の同じページ（https://scvelo.readthedocs.io/en/stable/VelocityBasics.html 「Preprocess the Data」）も同じ出力。
- DynamicalModeling.ipynb（同コミット）の前処理のセル（[6]）も同じ出力。latent time のセル（[17]）は「identified 2 regions of root cells and 1 region of end points」：https://github.com/theislab/scvelo_notebooks/blob/2425e7f/DynamicalModeling.ipynb

「Extracted 2000 highly variable genes」について
- 版を固定したノートブック（2425e7f）にも readthedocs のページにも、この行は出ていない（2026-11-13 に確認）。
- チュートリアルが使った scvelo 0.2.0 の `filter_and_normalize` は、HVG の選択を scanpy の旧関数 `filter_genes_dispersion` に任せており、選んだ遺伝子の数を表示しない（https://github.com/theislab/scvelo/blob/v0.2.0/scvelo/preprocessing/utils.py の `filter_genes_dispersion`、211〜274行）。
- そのため、HVG の数と velocity 遺伝子の数は、チュートリアルの出力と照合できない。`n_top_genes=2000` で、残りが 7,197 > 2,000 なので、チュートリアルでも 2,000 個が選ばれたと考えられる（推測）。

元の `filter_and_normalize`（log 変換の前に遺伝子を選ぶ）との順序の違い
- 元（scvelo 0.2.0）：正規化 → HVG（scanpy 旧 `filter_genes_dispersion`、flavor="seurat"）→ log。旧関数は、log していない正規化値でそのまま平均と分散を計算する（scanpy 1.5.1 の `_deprecated/highly_variable_genes.py`：https://github.com/scverse/scanpy/blob/1.5.1/scanpy/preprocessing/_deprecated/highly_variable_genes.py ）。
- 本解析：正規化 → log → HVG（`sc.pp.highly_variable_genes`、flavor="seurat"）。現行の scanpy は flavor="seurat" のとき、入力を `expm1` で戻してから平均と分散を計算する（scanpy 1.11.5 の `_highly_variable_genes.py` の `if flavor == "seurat": … np.expm1(x)`：https://github.com/scverse/scanpy/blob/1.11.5/src/scanpy/preprocessing/_highly_variable_genes.py ）。
- つまり、どちらも「正規化した値（log なし）」の平均と分散から dispersion を求めるので、順序の違いそのものは効かないと考えられる。残る違いは、float32 での log1p → expm1 の丸めと、上位 n 個の切り方（旧関数は閾値以上をすべて残す、現行は順位で n 個）で、境目の数個の遺伝子が入れ替わる程度と見込む（推測。遺伝子の一覧での照合はしていない）。
- 図と指標がチュートリアルとよく合っていること（6節）も、前処理の違いが大きくないことと矛盾しない。

## 6. チュートリアルの図との比較

チュートリアルの図：VelocityBasics の `velocity_embedding_stream`（セル [23]）、DynamicalModeling の流線（セル [12]）と latent time（セル [17]）。

再現できた点
- Ductal の中の回る流れ（細胞周期）。チュートリアルの「cycling population of ductal cells」と同じ。両モデルとも見える。
- Ngn3 high EP → Pre-endocrine → 内分泌細胞への太い流れ。CBDir も 0.64〜0.90 で、方向がそろっている。
- Pre-endocrine から Beta への流れ（CBDir 0.81、両モデル）。
- latent time：Ductal が 0 付近、Ngn3 high EP から Pre-endocrine にかけて中間、Beta の先端が 1 付近、Alpha が高めという並びが、チュートリアルの図とほぼ同じ。
- 動的モデルの方がクラスタ内の向きがそろう（ICVCoh 0.79 → 0.86）。scVelo 論文の「dynamical model yields a more coherent velocity vector field」（bioRxiv 版 Fig. 2a の説明。歯状回の記述）と同じ傾向。

不一致・弱い点
- Ductal → Ngn3 low EP の CBDir が 0.05（stochastic）、0.11（dynamical）と弱い（7節）。
- Pre-endocrine → Epsilon は stochastic で −0.10、Pre-endocrine → Delta は dynamical で 0.19 と弱い。境界の細胞はそれぞれ 37、22 と少なく、値はぶれやすい。チュートリアルは「Epsilon は早い時期と遅い時期の Pre-endocrine の2か所から作られる」と書いており（VelocityBasics、セル [47] の説明）、遷移ペアを1方向で評価すると低く出やすい可能性がある。
- 終点・始点の領域の数：始点1領域（チュートリアルは2領域）。版の違いか、乱数か、前処理の違いかは切り分けていない。

判断できない点
- チュートリアルは数値（CBDir など）を出していないので、数値での照合はできない。図の見た目の比較だけである。
- HVG と velocity 遺伝子の一覧の照合（チュートリアルが出力していない）。

## 7. Ductal → Ngn3 low EP が 0.1 前後と弱い理由の候補（断定しない）

1. **Ngn3 low EP が UMAP 上で Ductal の中に混ざっている**。図では Ngn3 low EP の細胞（橙）が Ductal の領域に点在しており、Ductal 916細胞のうち 765細胞（84%）が境界の細胞になっている。CBDir は「隣の Ngn3 low EP の細胞の方向」との一致を見るので、2つのクラスタが分かれて並んでいないと、方向の評価があいまいになる（隣の細胞が上下左右に散らばる）。
2. **Ductal の velocity は細胞周期が大きく占める**。流線は Ductal の中で回っており、分化の方向よりも周期の方向が強く出ていると考えられる。チュートリアルも、*Hells*、*Top2a* などの周期の遺伝子が Ductal の流れを説明するとしている（VelocityBasics、セル [41]）。
3. **この移行は遅い**。チュートリアルは「differentiation substantially speeds up after cell cycle exit (Ngn3 low EP)」と書いている（VelocityBasics、セル [45]）。Ductal → Ngn3 low EP の段階は velocity が小さく、埋め込みに射影した向きがノイズの影響を受けやすい可能性がある。
4. **ラベルの境目自体があいまい**。Ngn3 low EP は 262細胞と少なく、Ductal と発現が連続していると考えられる。
- 一方で、チュートリアルの PAGA（velocity で向きを付けたもの）は「assigning a confident transition from Ductal to Ngn3 low EP」としている（VelocityBasics、セル [56]）。クラスタ全体の遷移では向きが出ても、境界の細胞の向きの平均（CBDir）では弱く出る、という指標の違いの可能性がある。
- 原典（VeloAE の論文）が、この遷移ペアの scVelo の値を示しているかは未確認（取得が拒否された）。

確かめる方法の案（追加の計算が要る。今回はしていない）
- 境界の細胞の細胞周期スコア（`S_score`、`G2M_score` は h5ad に入っている）と CBDir の関係を見る。
- PCA 空間でも CBDir を計算し、UMAP の配置の影響を見る。

- 上の追加の計算は、今は行わない（2026-11-13 受託者判断）。

## 8. まとめ（判定：2026-11-13 受託者）

**基準をそろえた（2026-12-09）**：報告書（docs/report/report.md）3.4 節の基準を当てはめた。判断に使う遷移ペアは、論文の本文・図に向きの根拠があり、caution が無く、境界の細胞が 20 以上の遷移ペア。下の判定の日付と、判定のときの文面は変えない。
- 判断に使う遷移ペア：7ペアすべて。6ペアは両モデルで正、Pre-endocrine → Epsilon（境界 37）はモデルで符号が分かれる（−0.105／0.170）。
- 整合の判定：**部分的に整合**（下の「既知の分化方向とおおむね整合する」から変えた）。図の再現の評価（チュートリアルの図をおおむね再現）は変えない。

- 状態：**解析完了**
- 判定：**チュートリアルの図をおおむね再現できた**。Ductal の周期、Ngn3 high EP → Pre-endocrine → Beta/Alpha の流れ、latent time の並びが一致し、既知の分化方向とおおむね整合する（CBDir 平均 0.52／0.48）。Ductal → Ngn3 low EP は弱く（0.05／0.11）、Epsilon・Delta への遷移ペアは境界の細胞が少なく判断しにくい。

## 9. 再実行の確かめ（2026-12-09。README の 7.1 節の手順、run キャッシュなし）

検収で代表例を再現できるかを確かめるため、公開 h5ad から velocity_batch（版7）を流し直し、前回（2026-11-17 の velocity_batch 版7）と比べた。run ID と所要時間は作業記録にある。

- `scripts/compare_metrics.py` の 52 項目（細胞の数、velocity 遺伝子の数、遷移ペアごとの CBDir と境界の細胞の数、クラスタごとの ICVCoh と平均）が、すべて差 0（許す差 1e-6）。
- 図は5枚のうち4枚がバイト列まで同じ。dynamical の流線の図だけ、61 万画素のうち 4 画素が違った（色の差は最大 0.06）。原因は確かめていない。
- 計算料（Run Analyzer の概算）：0.051 USD。
