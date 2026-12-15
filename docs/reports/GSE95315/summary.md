# GSE95315（マウス海馬歯状回）：練習 A の結果

- 分類：①ヒト・マウス／単純（練習。チュートリアル・論文で RNA Velocity が実施済み）
- 比べる相手：scVelo の公式チュートリアル（Dentate Gyrus。定常状態モデルのみ）と、scVelo 論文（Bergen et al. 2020、bioRxiv 版 Fig. 2a。動的モデルとの比較。2026-11-13 に確認）
- 作成：2026-11-13

## 1. 使ったデータと使用範囲

| 項目 | 内容 |
|---|---|
| ファイル | scVelo 版 `10X43_1.h5ad`（`scv.datasets.dentategyrus()` と同じもの。取得元は docs/survey/practice_candidates.md） |
| 範囲 | GSE95315 のうち 10X43_1 のラン（P12・P35）のみ。10X46_1（P16・P24）は使っていない。2,930細胞 × 13,913遺伝子。絞り込みなし |
| spliced / unspliced | あり（ambiguous も）。unspliced の割合 0.104（細胞ごとの中央値 0.113）。1細胞あたりの spliced＋unspliced は平均 約3,210 |
| ラベル | `obs["clusters"]`（14種）。Granule mature 1,070、Granule immature 785、Neuroblast 417、Astrocytes 120、Endothelial 87、Microglia 81、Mossy 75、GABA 61、OPC 53、Radial Glia-like 51、OL 50、Cajal Retzius 34、Cck-Tox 27、nIPC 19 |
| 埋め込み | h5ad に入っている `X_umap`（チュートリアルの図と同じ座標） |
| 時点 | `obs["age(days)"]`（12／35）。今回の指標には使っていない |

## 2. パラメータとバージョン

- 前処理：`min_shared_counts=30`、`n_top_genes=2000`、`n_pcs=30`、`n_neighbors=30`（チュートリアルと同じ値）。手順は docs/methods.md 2.2。
  - scVelo 論文の Methods は「top 2,000 highly variable genes … pass a minimum threshold of 20 expressed counts」と書いており、チュートリアル（30）と違う。本解析はチュートリアルに合わせた。
- velocity：定常状態モデル（stochastic）と動的モデル（dynamical、latent time まで）。
- ソフト：scvelo 0.3.4、scanpy 1.11.5、anndata 0.12.10、numpy 2.3.5、Python 3.12.16。
- 実行環境：コンテナ `rnavelocity/scvelo:scvelo0.3.4-4`（ダイジェスト `sha256:fbb88254442b…`）、コードの revision `0384fb0`、ワークフロー `velocity_batch` 版7（2026-11-17 に流し直した。版4〔scvelo0.3.4-3〕の結果と、primary の埋め込みの CBDir・ICVCoh・velocity 遺伝子の数は同じ）。詳細は `GSE95315.run_info.json`。
- チュートリアルは scvelo 0.2.4.dev28（2021-05）で実行されている。

## 3. 図

| 図 | ファイル |
|---|---|
| 流線（定常状態モデル） | [GSE95315.stochastic.umap.stream.png](GSE95315.stochastic.umap.stream.png) |
| 流線（動的モデル） | [GSE95315.dynamical.umap.stream.png](GSE95315.dynamical.umap.stream.png) |
| 矢印（細胞ごと） | [GSE95315.stochastic.umap.arrow.png](GSE95315.stochastic.umap.arrow.png)、[GSE95315.dynamical.umap.arrow.png](GSE95315.dynamical.umap.arrow.png) |
| latent time（動的モデル） | [GSE95315.dynamical.umap.latent_time.png](GSE95315.dynamical.umap.latent_time.png) |

- 題名は ASCII（例：`GSE95315 stochastic / umap (primary)`）。版4の図では全角の括弧が「□」になっていた（2026-11-17 に直した。docs/architecture.md 12節の1）。

## 4. 評価指標（docs/methods.md 1節）

CBDir は UMAP 上、ICVCoh は高次元で計算。近傍は前処理の kNN（1細胞あたり29）。

### 4.1 CBDir（遷移ペアごと）

| 遷移ペア（起点 → 終点） | 境界の細胞 / 起点の細胞 | stochastic | dynamical |
|---|---|---|---|
| nIPC → Neuroblast | 18 / 19 | 0.814 | 0.902 |
| Neuroblast → Granule immature | 97 / 417 | 0.626 | −0.024 |
| Granule immature → Granule mature | 624 / 785 | 0.080 | −0.154 |
| OPC → OL **（caution）** | 8 / 53 | −0.886 | −0.023 |
| **平均（遷移ペアの単純平均）** | | **0.159** | **0.175** |

- **caution**：OPC → OL は、定常状態モデルでは OPC が OL から離れる向きになると報告されている（scVelo 論文 Fig. 2a）。動的モデルと比べて解釈する遷移ペアとして、`datasets.yaml` に印を付けている。境界の細胞も 8 と少ない。
- 平均は caution の遷移ペアを含む値。caution の遷移ペアを除いた3ペアの平均は、stochastic 0.507、dynamical 0.241。

### 4.2 ICVCoh（クラスタごと）

| クラスタ | stochastic | dynamical |
|---|---|---|
| nIPC | 0.818 | 0.917 |
| Neuroblast | 0.880 | 0.735 |
| Granule immature | 0.848 | 0.765 |
| Granule mature | 0.809 | 0.738 |
| OPC | 0.934 | 0.953 |
| OL | 0.951 | 0.931 |
| Radial Glia-like | 0.909 | 0.920 |
| Astrocytes | 0.897 | 0.731 |
| Cajal Retzius | 0.987 | 0.936 |
| Mossy | 0.881 | 0.811 |
| GABA | 0.881 | 0.862 |
| Cck-Tox | 0.943 | 0.815 |
| Endothelial | 0.877 | 0.926 |
| Microglia | 0.883 | 0.746 |
| **平均** | **0.893** | **0.842** |

- velocity 遺伝子の数：stochastic 519、dynamical 790（HVG 2,000 のうち）。
- 動的モデルの終点・始点の推定：始点4領域・終点4領域（互いにつながっていないクラスタが多いため、と考えられる）。
- 膵臓と違い、動的モデルで ICVCoh が下がっている（0.89 → 0.84）。顆粒細胞の系列（Neuroblast、Granule immature/mature）で下がり幅が大きい。

## 5. 前処理の照合（チュートリアルの出力との比較）

| 段階 | チュートリアル | 本解析 | 一致 |
|---|---|---|---|
| 入力 | 2,930 × 13,913 | 2,930 × 13,913 | 一致 |
| `min_shared_counts=30` で除いた遺伝子 | 「Filtered out 11019 genes that are detected in less than 30 counts (shared).」 | 11,019（残り 2,894）。ログにも同じ文が出ている | 一致 |
| HVG（`n_top_genes=2000`） | 遺伝子数の表示なし | 2,000 | 確かめられない |
| log 変換 | 「Logarithmized X.」 | `sc.pp.log1p`（HVG の前） | 順序が違う（下記） |
| 近傍 | `n_pcs=30`、`n_neighbors=30` | 同じ | 一致 |
| velocity 遺伝子の数 | 表示なし | stochastic 519、dynamical 790 | 確かめられない |

出典
- DentateGyrus.ipynb（theislab/scvelo_notebooks、コミット 2425e7f）の「Preprocess the data」のセル（[9]）の出力：https://github.com/theislab/scvelo_notebooks/blob/2425e7f/DentateGyrus.ipynb
- spliced と unspliced の割合はセル [6] の出力「Abundance of ['spliced', 'unspliced']: [0.9 0.1]」。本解析の 0.896 : 0.104 と一致。

順序の違い（log の前に選ぶか後に選ぶか）
- 膵臓（docs/reports/GSE132188/summary.md 5節）と同じ。元の手順も本解析も、flavor="seurat" では log していない正規化値の平均と分散から dispersion を計算するので、順序の違いはほぼ効かないと考えられる（境目の数個の遺伝子が入れ替わる程度。推測）。
- 定常状態モデルの図がチュートリアルとよく合っていること（6節）も、これと矛盾しない。

## 6. チュートリアル・論文の図との比較

### 6.1 定常状態モデル（チュートリアルの `velocity_embedding_stream`、セル [16]）

再現できた点
- 顆粒細胞の系列で、nIPC → Neuroblast → Granule immature → Granule mature の方向（図の上から下）に流れる。CBDir も nIPC → Neuroblast 0.81、Neuroblast → Granule immature 0.63。
- Granule mature の中にも流れがある。scVelo 論文も「Both the steady-state and the dynamical model yield additional dynamic flow within the mature compartment of granule cells」と書いている（bioRxiv 版の Results、Fig. 2a）。
- OPC → OL が −0.89 で、OPC が OL から離れる向き。論文の「the steady-state model … points OPCs away from OLs」（Fig. 2a の説明）と同じ。**論文が指摘する定常状態モデルの誤りを再現した**ことになる（正しい方向の再現ではない）。

不一致・弱い点
- Granule immature → Granule mature は 0.08 と弱い（6.3）。

### 6.2 動的モデル（比べる相手は論文の記述。チュートリアルに歯状回の動的モデルは無い）

論文の記述（bioRxiv 版 https://www.biorxiv.org/content/10.1101/820936v1.full 、Fig. 2a の説明と Results。2026-11-13 に確認）
- 「Only the dynamical model identifies CR cells to be terminal by assigning no velocity」
- OPC について、動的モデルは「indicates that OPCs indeed differentiate into OLs」
- 「Overall, the dynamical models yields a more coherent velocity vector field」
- 歯状回の latent time は論文に示されていない（latent time の図は膵臓 Fig. 3d とシミュレーション）。

照合の結果
| 論文の記述 | 本解析 | 判定 |
|---|---|---|
| 動的モデルで OPC → OL の向きになる | CBDir −0.02（境界の細胞 8）。矢印の図でも OL へ向かう流れは見えない | **再現できなかった**（0 前後で、逆向きでもない） |
| 定常状態モデルでは OPC が OL から離れる | −0.89 | 再現できた |
| 動的モデルで Cajal Retzius の velocity がほぼ 0 | 矢印の図で Cajal Retzius の矢印は両モデルとも短く、図だけでは差を判断しにくい | 判断できない（velocity の長さを数値で出していない） |
| 動的モデルの方が向きがそろう | ICVCoh は動的モデルの方が低い（0.89 → 0.84） | 一致しない |

動的モデルの顆粒細胞の系列（Neuroblast → Granule）は、見るものによって結果が違うので、分けて書く。

| 見たもの | 結果 | 既知の方向との関係 |
|---|---|---|
| 流線（stream）の図 | Neuroblast から Granule immature・mature へ、下向き（成熟の方向）に流れる | **向きが合う** |
| CBDir（境界の細胞） | Neuroblast → Granule immature −0.02、Granule immature → mature −0.15 | **0 前後**（向きがはっきりしない） |
| latent time | Granule mature が低く（0.2 前後）、Neuroblast から上（nIPC、Radial Glia-like、Astrocytes）が高い | **逆**。始点の選び方による可能性がある（未切り分け。下記） |

latent time が逆になった理由の候補（推測。未切り分け）
- latent time の始点は自動で推定され、始点4領域・終点4領域が見つかっている。このデータは、顆粒細胞の系列のほかに、アストロサイト、OPC/OL、内皮、ミクログリアなど、いくつもの系列とつながっていないクラスタを含む。始点が Granule mature 側に選ばれた可能性がある。
- 流線の図では成熟の方向に流れているので、velocity そのものよりも、latent time を作る段階（始点の選び方）の問題である可能性がある。
- 遺伝子ごとの当てはめが一部で逆になっている可能性（6.3 の 3）も残る。どちらかは、始点を nIPC などに指定して計算し直すまで切り分けられない。

### 6.3 Neuroblast より後の遷移ペアの CBDir が動的モデルで 0 前後になる理由の候補（断定しない）

1. **Granule immature と Granule mature が UMAP 上で重なっている**。Granule immature 785細胞のうち 624細胞（79%）が境界の細胞で、境界が面ではなく混ざり合いになっている。この場合、隣の Granule mature の細胞の方向は上下左右に散らばり、CBDir は 0 に近づきやすい。定常状態モデルでも 0.08 で、モデルに関係なく弱い。
2. **成熟した顆粒細胞は定常状態に近い**。チュートリアルの図（セル [16] の右、`age(days)` で色分け）では Granule mature の領域の多くが P35 の細胞で、unspliced の割合も 0.10 と低い（膵臓 0.16）。転写の変化が小さい細胞では、動的モデルが誘導と抑制のどちらの局面かを決めにくく、向きが反転・相殺しやすい可能性がある。
3. **遺伝子ごとの当てはめ**。顆粒細胞の系列の主要な遺伝子の一部で、動的モデルの当てはめ（誘導／抑制、時間の向き）が逆になっている可能性がある。Neuroblast → Granule immature が定常状態モデルの 0.63 から動的モデルの −0.02 に落ちていることとは合う。ただし流線の図は成熟の方向に流れており、latent time の逆転は始点の選び方でも説明できる（6.2）ので、この候補の確からしさは分からない。論文が「*Tmsb10* is the major contributor to the gene-averaged flow」としているように、少数の遺伝子が流れを支配するデータでは、その遺伝子の当てはめで結果が大きく変わりうる。
4. **版の違い**。論文は scVelo の初期の版、本解析は 0.3.4。`recover_dynamics` と `velocity(mode="dynamical")` の既定の挙動や velocity 遺伝子の選び方（0.3.4 では `fit_likelihood > 0.001` かつ `fit_r2 > 0.01` など：https://github.com/theislab/scvelo/blob/v0.3.4/scvelo/tools/velocity.py 373〜396行）が変わっている可能性がある。論文の版での再実行はしていない。
5. **前処理の違い**。論文の Methods は 20 counts、本解析はチュートリアルの 30 counts。velocity 遺伝子の顔ぶれが変わる。
6. **図と指標の見え方の違い**。流線は格子に平均した向きで、境界の細胞だけを見る CBDir とは別のものを見ている。図の流線が下向きでも、境界の細胞では相殺している可能性がある。

OPC → OL について（論文の記述と合わせて）
- 論文は、定常状態モデルで逆向き、動的モデルで正しい向きになる例として OPC → OL を示している。本解析では、前半（定常状態モデルで逆向き）は再現したが、後半（動的モデルで正しい向き）は再現しなかった（0 前後）。
- OPC と OL は UMAP 上で離れた2つの島で、kNN でつながる境界の細胞は OPC 53細胞のうち 8 だけである。埋め込みへの射影は近傍の細胞への遷移確率から作られるので、つながりが少ないと、OL の方向の成分が出にくい。境界の細胞が 8 なので、値自体もぶれやすい。
- 細胞数も OPC 53、OL 50 と少なく、上の 3〜5 の影響（当てはめ、版、遺伝子の選び方）を受けやすいと考えられる。

確かめる方法の案（追加の計算が要る。今回はしていない）
- 動的モデルの尤度が高い遺伝子（`fit_likelihood` の上位）の位相図と、*Tmsb10* の位相図を出して、誘導／抑制の当てはめを見る。
- latent time の始点を nIPC（または Radial Glia-like）に指定して計算し直す（`root_key`）。
- `min_shared_counts=20`（論文の Methods の値）での再実行。

- 上の追加の計算は、今は行わない（2026-11-13 受託者判断）。latent time の始点の指定は、本番前の修正の候補として docs/architecture.md 12節に書いた。

## 7. まとめ（判定：2026-11-13 受託者）

**基準をそろえた（2026-12-09）**：報告書（docs/report/report.md）3.4 節の基準を当てはめた。判断に使う遷移ペアは、論文の本文・図に向きの根拠があり、caution が無く、境界の細胞が 20 以上の遷移ペア。下の判定の日付と、判定のときの文面は変えない。
- 判断に使う遷移ペア：Neuroblast → Granule immature（境界 97）と Granule immature → Granule mature（境界 624）。どちらもモデルで符号が分かれる。nIPC → Neuroblast は両モデルで正だが境界 18 で使えない。OPC → OL は caution（境界 8）。
- 整合の判定：**部分的に整合**（判定のときは整合の判定の言葉を書いていなかった）。図の再現の評価は変えない。

- 状態：**解析完了**
- 定常状態モデル：**チュートリアルの図を再現できた**（顆粒細胞の系列が nIPC → Neuroblast → Granule の方向。論文が指摘する OPC → OL の逆向き −0.89 も再現）。
- 動的モデル（見るものごとに分けて書く）
  - 流線（stream）：Neuroblast → Granule の**向きは合う**。
  - CBDir：Neuroblast → Granule immature −0.02、Granule immature → mature −0.15 で **0 前後**。
  - latent time：系列と**逆**。いくつもの系列を含むデータで、始点が自動で Granule mature 側に選ばれた可能性がある（推測。未切り分け）。
  - OPC → OL：CBDir −0.02（境界の細胞 8）で、論文の「動的モデルでは OL へ向かう」は確認できなかった。
- Granule immature → mature の CBDir は、モデルに関係なく弱い（2つのクラスタが混ざり合っているため、と考えられる）。
