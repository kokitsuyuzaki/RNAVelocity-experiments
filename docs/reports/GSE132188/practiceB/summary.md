# GSE132188 練習 B：STARsolo のカウントと公開 h5ad の突き合わせ・自分のカウントでの velocity

- 作成日：2026-11-21
- 状態：練習 B は完了（2026-11-21 受託者判定）。突き合わせと、自分のカウントでの velocity と A との比較まで行った。velocity の結果は「V」の節（後半）
- 対象：E15.5 の SRR9201794（10x 3' v2）。STARsolo（STAR 2.7.11b、Velocyto モード）の出力（fastq_counts 版1）と、
  scVelo 版 `endocrinogenesis_day15.h5ad`（3,696細胞 × 27,998遺伝子）
- ワークフロー：`fastq_compare` 版1（to_anndata → qc → compare_published）、scvelo イメージ `scvelo0.3.4-5`
  （ダイジェスト `sha256:91f577e66d2842820fb7993fbc7b84a618bf5ae11c998bdbe5f2aaf156769250`、revision a0dbc4e）。run ID・所要時間は作業記録を参照
- h5ad（`SRR9201794.starsolo.expected_3000.h5ad`、`…expected_10000.h5ad`）、raw の表、細胞ごと・遺伝子ごとの表（tsv.gz）は S3 の run の出力に置いていたが、
  練習 B の完了の判定の後に削除した（2026-11-21。「片付け」の節。作り直しは fastq_compare、約 0.03 USD）

## 判定：突き合わせ（2026-11-21）

- FASTQ からの処理（sra_to_fastq → STARsolo → cell_filter → h5ad）は、おおむね正しい（合格）とする。
  公開 h5ad の 3,696細胞・27,998遺伝子がすべて対応し、細胞ごとの spliced・unspliced の合計の相関は 0.97〜1.0。
- 残る違いとして、次の2点を記録する。
  - unspliced が系統的に約2割少ない（u / (s + u) が STARsolo 0.133、公開 0.163。細胞ごとの unspliced の合計の比の中央値 0.84）。
  - 遺伝子ごとの unspliced の差は少数の遺伝子に集中する（Malat1、Ins2、Meg3、Rps3 など。上位10遺伝子で差の61%）。
- この違いが velocity の推定に与える影響は、次の段階（自分のカウントでの下流解析と、A との比較）で確かめる。

## 判定：velocity（2026-11-21）

**基準をそろえた（2026-12-09）**：報告書（docs/report/report.md）3.4 節の基準を当てはめた。判断に使う遷移ペアは、論文の本文・図に向きの根拠があり、caution が無く、境界の細胞が 20 以上の遷移ペア。下の判定の日付と、判定のときの文面は変えない。
- 判断に使う遷移ペア：A と同じ7ペア。6ペアは両モデルで正、Pre-endocrine → Epsilon（境界 35）はモデルで符号が分かれる（0.039／−0.107）。
- 整合の判定：**部分的に整合**（A と同じ）。下の「A とほぼ同じ」は変えない。

- 練習 B は完了とする。自分のカウント（STARsolo）で A と同じ下流解析を行い、全体の流れと CBDir・ICVCoh の平均は A とほぼ同じだった。
  Beta の先端の向き、latent time の終点、dynamical の Pre-endocrine → Epsilon は A と異なり、その理由の候補（unspliced の減り方が Beta に集中すること など）は断定せずに記録した（「V」の節）。
- status.tsv の GSE132188 の行は、V-5 の案のとおり更新した（status は「解析完了」のまま）。

## 比べ方

| 項目 | 内容 |
|---|---|
| 細胞セット | `expected_3000`：STARsolo の filtered（`CellRanger2.2 3000 0.99 10`）11,308細胞／`expected_10000`：cell_filter の判定（`CellRanger2.2 10000 0.99 10`）11,436細胞。どちらも raw の行列から切り出した |
| h5ad | X = Gene の raw、layers = Velocyto の spliced・unspliced・ambiguous（すべて整数）。細胞名はバーコードの先頭16文字、var_names は遺伝子 ID、遺伝子名は var の gene_symbols |
| 細胞の照合 | 16文字のバーコード |
| 遺伝子の照合 | 遺伝子 ID。公開 h5ad には遺伝子 ID が無いので、GTF（Ensembl 84）を3つの biotype で絞った遺伝子名を GTF の順に一意にして（`var_names_make_unique` と同じ方法）、ID を付けた |
| unspliced の割合 | u / (s + u)（A のデータ確認と同じ定義）。STARsolo の ambiguous は含めない |
| 相関 | 共通の細胞 × 共通の遺伝子の合計で、Pearson と Spearman（参考に log1p の Pearson） |

## 結果

### 前回未確認だった3点（qc）

| 項目 | 結果 |
|---|---|
| 想定3,000 の判定に入った公開 h5ad の細胞 | **3,629 / 3,696（98.2%）**。入らなかった67細胞は Gene の UMI が 4,090〜4,607（中央値 4,393）で、想定3,000 の判定の最小値 4,621 のすぐ下 |
| raw で UMI が1以上の公開 h5ad の細胞 | **3,696 / 3,696**（Velocyto の数が1以上も 3,696）。公開の細胞の Gene の UMI は 4,090〜23,018（中央値 7,783） |
| spliced・unspliced・ambiguous の合計と割合 | 下の表 |

| 範囲 | バーコード | spliced | unspliced | ambiguous | 割合（s : u : a） | u / (s + u) | 細胞ごとの中央値 |
|---|---|---|---|---|---|---|---|
| raw の全バーコード（数のあるもの） | 692,034 | 167,123,731 | 13,007,289 | 5,467,287 | 0.900 : 0.070 : 0.029 | 0.072 | − |
| expected_3000 | 11,308 | 154,920,259 | 11,910,697 | 5,034,017 | 0.901 : 0.069 : 0.029 | 0.071 | 0.067 |
| expected_10000 | 11,436 | 155,385,733 | 11,993,751 | 5,057,429 | 0.901 : 0.070 : 0.029 | 0.072 | 0.068 |
| 公開 h5ad の 3,696細胞 | 3,696 | 25,930,736 | 3,977,187 | 1,361,631 | 0.829 : 0.127 : 0.044 | 0.133 | 0.136 |

- 参考（STAR の集計）：リード 556,154,708、一意にマップ 81.15%、複数箇所 11.62%、有効なバーコードのリード 98.3%。
- STARsolo の判定の細胞の中で、公開の 3,696細胞は UMI が少ない側にある（判定全体の Gene の UMI の中央値 15,614 に対し 7,783）。
  公開の細胞の unspliced の割合（0.133）は、判定全体（0.072）の約2倍。

### 公開 h5ad との突き合わせ（compare_published）

| 指標 | expected_3000 | expected_10000 | 公開 h5ad |
|---|---|---|---|
| 細胞：共通 / 公開 | 3,629 / 3,696（98.2%） | **3,696 / 3,696（100%）** | 3,696 |
| 遺伝子：共通（遺伝子 ID） | 27,998 | 27,998 | 27,998（片方にだけある遺伝子は無し） |
| unspliced の割合（全体） | 0.133（共通の細胞） | 0.133（共通の細胞） | 0.163 |
| unspliced の割合（細胞ごとの中央値） | 0.135 | 0.136 | 0.166 |
| 細胞ごとの割合の差（STARsolo − 公開）の中央値 | −0.027 | −0.028 | − |
| 細胞ごとの spliced 合計：Pearson / Spearman | 0.996 / 0.997 | 0.996 / 0.997 | − |
| 細胞ごとの unspliced 合計：Pearson / Spearman | 0.964 / 0.986 | 0.965 / 0.987 | − |
| 遺伝子ごとの spliced 合計：Pearson / Spearman | 0.933 / 0.991 | 0.933 / 0.991 | − |
| 遺伝子ごとの unspliced 合計：Pearson / Spearman | 0.337 / 0.979 | 0.337 / 0.979 | − |
| 細胞ごとの合計の比（STARsolo / 公開）の中央値 | spliced 1.046、unspliced 0.836 | spliced 1.046、unspliced 0.837 | − |
| 遺伝子ごとの合計の比の中央値 | spliced 1.00、unspliced 1.00 | 同左 | − |

図：`SRR9201794.compare.expected_10000.scatter.png`（細胞ごと・遺伝子ごとの合計の散布図、log1p の軸）、
`SRR9201794.compare.expected_10000.unspliced_fraction.png`（細胞ごとの unspliced の割合）。expected_3000 も同じ形。

- 細胞ごとの合計はよく一致する（Pearson 0.96〜1.00）。unspliced は STARsolo の方が少なく（中央値で約0.84倍）、細胞ごとの割合も全体に約0.03低い。
  割合の散布図では、多くの細胞が対角線の少し下に並び、それより下に外れる細胞の群がある（どの細胞型かは未確認）。
- 遺伝子ごとでは、Spearman は 0.98〜0.99 と高く、比の中央値も 1.00。unspliced の Pearson が 0.34 と低いのは、少数の遺伝子の大きな差による。
  - 公開の unspliced から STARsolo の unspliced を引いた差（計 824,009）のうち、上位10遺伝子で61%、上位100遺伝子で81%。
  - 例（expected_10000、共通の細胞の合計。公開 u → STARsolo u／STARsolo ambiguous）：Malat1 258,461 → 0／122,001、Ins2 89,729 → 1,405／6,334、
    Meg3 57,715 → 7,068／129,101、Rps3 44,204 → 2／16,010、Park7 13,935 → 83／18、Nedd8 12,522 → 619／0。
    これらの遺伝子では、STARsolo の spliced が公開より多い（例：Ins2 21,399 → 175,450、Rps3 13,995 → 93,963）。
- ミトコンドリアの13遺伝子は、公開 spliced 174,452 に対し STARsolo 284,898（どちらも unspliced は 0）。spliced の差（約5%）のうち、これで説明できるのは一部で、除いても約1.04倍。

### 遺伝子 ID の付け方の確認

- 公開 h5ad の 27,998 の名前は、すべて GTF から作った名前に対応した（重複する名前は GTF で65件）。
- ただし、公開 h5ad の遺伝子の並びは GTF に現れる順と完全には一致しなかった（`published_names_equal_gtf_order: false`。理由は未確認）。
  重複する名前のグループ（57 個）のうち数のある 29 個で、合計の大きさから ID が入れ替わっている兆候は見られなかった（手元で出力の表から確認）。

## 違いの理由の候補（断定しない）

1. **細胞数（STARsolo 11,308〜11,436 と公開 3,696）**：公開の scVelo 版は、E15.5 の細胞のうち一部を取り出したものと考えられる
   （著者の QC 後の E15.5 は 11,422細胞で、STARsolo の判定の数に近い。docs/survey/practice_candidates.md 6.1）。
   公開の細胞が UMI の少ない側に偏っていることから、内分泌系列などの特定の集団に絞った可能性がある（推測。未確認）。
2. **想定3,000 で落ちた67細胞**：UMI が判定の下限のすぐ下にあり、Cell Ranger 2.1（著者）と STARsolo の CellRanger2.2 の判定の
   想定細胞数や細かい実装の違いで、境界の細胞の扱いが変わったと考えられる。想定10,000 ではすべて入った。
3. **unspliced の割合が低い（0.133 と 0.163）**：差が少数の遺伝子（Malat1、Ins2、Meg3、Rps3 など）に集中しており、
   リードの分類の規則の違いが候補になる。
   - velocyto.py（著者は Cell Ranger の BAM を velocyto run10x で数えた）は、イントロンに重なるリードや、別の転写産物のイントロンに当たるリードを
     unspliced に数えることがある。STARsolo の Velocyto モードと velocyto.py の具体的な差は、公式に文書化されていない（docs/architecture.md 3節）。
   - アラインメントの違い（Cell Ranger 2.1 の STAR と STAR 2.7.11b、複数箇所にマップしたリードの扱い）。
   - velocyto.py のリピートのマスク（rmsk）の有無。著者が使ったかは未確認。
   - 参照の違い（著者は mm10-1.2.0 相当と推測、こちらは Ensembl 84 を3つの biotype で絞って作り直したもの）。
   - 公開 h5ad が作られた後に、値が加工されている可能性（数はすべて整数で、正規化の形跡は無い）。
4. **spliced が約5%多い**：上の遺伝子で、公開の unspliced に当たるリードの一部を STARsolo が spliced に数えていることが主な候補。
   ミトコンドリアの遺伝子の差は一部しか説明しない。

## 未確認の点・次に確かめること

- 割合の散布図で対角線から外れる細胞群の細胞型 → V の節で確かめた（ほぼすべて Beta。後半の「V-4」）。
- 公開 h5ad の遺伝子の並びが GTF の順と違う理由。
- 差の大きい遺伝子で、velocyto.py と STARsolo のどちらの規則がどう分類したか（BAM が無いので、今の出力だけでは確かめられない）。
- この違いが velocity の推定（向き）にどれだけ影響するか → V の節で確かめた（後半）。

## 費用

- run の計算：omics.r.xlarge 3.3分、omics.r.large 0.7分、omics.m.large 0.3分（タスクごとに最低1分）。概算 0.05 USD 未満
  （単価は docs/architecture.md 7節の東京の例からの推測）。開始前の見込みは 0.1〜0.3 USD（最悪 0.6 USD 前後）。
- 資源の使用量：to_anndata は 4 vCPU・32 GiB の予約に対し、CPU 最大 1.0、メモリ最大 4.1 GiB。qc は最大 0.7 GiB、compare_published は最大 1.5 GiB。
  本番で使い回すときは、to_anndata を 2 vCPU・16 GiB に下げられる見込み（run manifest の最大メモリは抜き取りの値なので、余裕を見る）。

---

## V：自分のカウントでの velocity と、A（公開 h5ad）との比較

### V-1 入力（GSE132188_B）

| 項目 | 内容 |
|---|---|
| 作り方 | `fastq_velocity_input` 版2（scvelo イメージ `scvelo0.3.4-7`）。fastq_compare の `expected_10000` の h5ad（11,436細胞）から、公開 h5ad と同じ 3,696細胞・27,998遺伝子を公開 h5ad の並びで取り出した（細胞は先頭16文字、遺伝子は突き合わせと同じ方法で付けた遺伝子 ID で対応。欠けは無し） |
| X・layers | X = STARsolo の spliced、layers = STARsolo の spliced・unspliced・ambiguous と gene（Gene）。値は STARsolo のまま |
| 公開 h5ad から写したもの | obs（clusters、clusters_coarse、S_score、G2M_score）、obsm の X_umap、uns の clusters_colors・clusters_coarse_colors |
| 置き場所 | `s3://<S3_BUCKET>/inputs/GSE132188_B/GSE132188_B.h5ad`（140,380,498 bytes。sha256 などは config/datasets.yaml の practice_b_input） |
| 解析条件 | A と同じ（datasets.yaml の analysis・expected_transitions。前処理 min_shared_counts 20、n_top_genes 2000、n_pcs 30、n_neighbors 30。埋め込みは X_umap） |
| 解析 | `velocity_batch` 版7（`make_run_inputs.py velocity_batch --practice-b`）、scvelo イメージ `scvelo0.3.4-7`（pipeline.py は A の run の `scvelo0.3.4-4` と同じ。scvelo 0.3.4 など、パッケージの版も同じ） |

- **X を spliced にした理由**：公開 h5ad の X は spliced と完全に一致していた（`GSE132188_B.velocity_input.json` の `published.x_equals_spliced: true`）。
  前処理（遺伝子の選択・正規化）は X を使うので、A と条件をそろえた。最初の版（版1）は X = Gene で作ったが、velocity には使っていない。
- 記録：`GSE132188_B.velocity_input.json`（入力の記録）、`GSE132188_B.metrics.json`、`GSE132188_B.run_info.json`（velocity_batch の記録）。

### V-3 A と B の比較

**前処理と velocity 遺伝子**

| 項目 | A（公開 h5ad） | B（STARsolo） |
|---|---|---|
| 細胞 | 3,696 | 3,696（同じ細胞・同じラベル・同じ UMAP） |
| min_shared_counts=20 の後の遺伝子 | 7,197 | 6,965 |
| HVG | 2,000 | 2,000 |
| velocity 遺伝子（stochastic） | 1,036 | 990 |
| velocity 遺伝子（dynamical） | 1,023 | 1,014 |

- velocity 遺伝子の一覧は run の出力に無いので、A と B で共通の遺伝子の数は確かめていない。

**CBDir（UMAP 上。カッコ内は境界の細胞の数）**

| 遷移ペア（起点 → 終点） | stochastic A | stochastic B | dynamical A | dynamical B |
|---|---|---|---|---|
| Ductal → Ngn3 low EP | 0.047（765） | 0.061（762） | 0.109 | 0.075 |
| Ngn3 low EP → Ngn3 high EP | 0.896（68） | 0.901（65） | 0.848 | 0.891 |
| Ngn3 high EP → Pre-endocrine | 0.712（119） | 0.739（121） | 0.644 | 0.686 |
| Pre-endocrine → Alpha | 0.758（88） | 0.736（106） | 0.587 | 0.597 |
| Pre-endocrine → Beta | 0.808（171） | 0.782（170） | 0.812 | 0.816 |
| Pre-endocrine → Delta | 0.513（22） | 0.495（22） | 0.192 | 0.257 |
| Pre-endocrine → Epsilon | −0.105（37） | 0.039（35） | 0.170 | **−0.107** |
| **平均** | **0.519** | **0.536** | **0.480** | **0.459** |

- 境界の細胞の数が少し違うのは、近傍のグラフを B のカウントの前処理から作り直したため（UMAP の座標は同じ）。

**ICVCoh（高次元。クラスタごと）**

| クラスタ | stochastic A | stochastic B | dynamical A | dynamical B |
|---|---|---|---|---|
| Ductal | 0.782 | 0.775 | 0.815 | 0.822 |
| Ngn3 low EP | 0.763 | 0.763 | 0.801 | 0.842 |
| Ngn3 high EP | 0.898 | 0.905 | 0.878 | 0.813 |
| Pre-endocrine | 0.830 | 0.839 | 0.916 | 0.860 |
| Alpha | 0.751 | 0.738 | 0.770 | 0.799 |
| Beta | 0.730 | 0.765 | 0.916 | 0.901 |
| Delta | 0.776 | 0.743 | 0.942 | 0.887 |
| Epsilon | 0.809 | 0.813 | 0.835 | 0.829 |
| **平均** | **0.792** | **0.793** | **0.859** | **0.844** |

**図**（A の図は `docs/reports/GSE132188/` の同じ名前の図。UMAP の座標・色は同じ）

| 図 | A | B |
|---|---|---|
| 流線（stochastic） | `../GSE132188.stochastic.umap.stream.png` | `GSE132188_B.stochastic.umap.stream.png` |
| 流線（dynamical） | `../GSE132188.dynamical.umap.stream.png` | `GSE132188_B.dynamical.umap.stream.png` |
| latent time | `../GSE132188.dynamical.umap.latent_time.png` | `GSE132188_B.dynamical.umap.latent_time.png` |
| 矢印 | `../GSE132188.*.umap.arrow.png` | `GSE132188_B.*.umap.arrow.png` |

**見たこと**
- 全体の流れは同じ：Ductal の細胞周期のループ、Ngn3 low EP → Ngn3 high EP → Pre-endocrine → Alpha・Beta の流れが、両モデルとも B でも見える。
  CBDir の平均の差は 0.02 程度（stochastic は B が高く、dynamical は B が低い）、ICVCoh の平均の差は 0.015 以下。
- 違い1（Beta の先端）：B では、Beta の上端の流線が下向き（Pre-endocrine 側へ戻る向き）になる。A では上端に向かう（両モデル）。
  ただし、境界での Pre-endocrine → Beta の CBDir はほぼ同じ（0.78〜0.82）。
- 違い2（latent time の終点）：A では Beta の上端が最も遅い（終点）。B では Alpha が最も遅く、Beta の上端は Alpha より早い。始点は、A は Ductal の左端、B は Ductal の上の小さな領域。
- 違い3（Epsilon）：dynamical の Pre-endocrine → Epsilon が、A 0.170 から B −0.107 に下がった（境界の細胞 35〜37 個と少なく、A でも stochastic は −0.105 で、もともと不安定な遷移ペア）。B の dynamical の流線では Epsilon の中に渦がある。

**違いの理由の候補（断定しない）**
1. **unspliced の数え方の違い（Beta に集中）**：突き合わせで、STARsolo の unspliced が少ない差は少数の遺伝子（Ins2、Malat1、Meg3 など）に集中し、
   下の V-4 のとおり、割合が大きく下がった細胞はほぼすべて Beta だった。Ins2 は Beta で多く発現する遺伝子で、公開 h5ad の unspliced 89,729 に対し
   STARsolo は 1,405。Beta の先端の向きと latent time の終点の違いは、Beta での unspliced の減り方と同じ場所に出ており、これが原因の候補
   （velocity 遺伝子ごとの寄与は確かめていない）。
2. **velocity 遺伝子の入れ替わり**：min_shared_counts の後の遺伝子が 7,197 → 6,965 に減り、velocity 遺伝子も 1,036 → 990（stochastic）。
   使う遺伝子が少し変わったことで、細胞の少ない遷移ペア（Epsilon・Delta）の値が動いた可能性。
3. **近傍のグラフの違い**：B のカウントから PCA・近傍を作り直したので、境界の細胞と平滑化（moments）が A と少し違う。
4. **動的モデルの当てはめのばらつき**：Epsilon の値は A の中でもモデルによって符号が変わる（−0.105 と 0.170）。小さい集団の値は当てはめの違いで動きやすい。

**この比較で確かめていないこと**
- 細胞ごとの velocity の向き（埋め込み上のベクトル）の、A と B のコサイン類似度（docs/architecture.md 2.3節）。
  〔2026-11-21 訂正〕当初「velocity_batch が velocity の h5ad を出力にしていないため」と書いたが誤り。A・B どちらの run も velocity の h5ad（`velocity_h5ad`）を S3 に出力しており、計算はできる。比べる計算はしていない。
- velocity 遺伝子の一覧の重なりと、Ins2 などの遺伝子ごとの寄与。
- Ins2 などを除いた入力で Beta の向きが A に近づくか（試していない。今回の範囲外）。

### V-4 突き合わせの散布図で下に外れる細胞の細胞型

`GSE132188_B.unspliced_fraction_by_clusters.png`・`.tsv`（細胞ごとの u / (s + u)。全遺伝子の合計）。
「下に外れる」は、細胞ごとの割合の差（STARsolo − 公開）が、全細胞の差の Q1 − 1.5 × IQR（−0.0455）より小さい細胞とした。

| clusters | 細胞 | 公開 | STARsolo | 差の中央値 | 下に外れる細胞 |
|---|---|---|---|---|---|
| Ductal | 916 | 0.123 | 0.100 | −0.023 | 0 |
| Ngn3 low EP | 262 | 0.124 | 0.100 | −0.024 | 0 |
| Ngn3 high EP | 642 | 0.150 | 0.123 | −0.027 | 0 |
| Pre-endocrine | 592 | 0.205 | 0.173 | −0.033 | 3 |
| Alpha | 481 | 0.195 | 0.167 | −0.027 | 0 |
| **Beta** | 591 | 0.207 | 0.159 | −0.035 | **167（Beta の 28%）** |
| Delta | 70 | 0.193 | 0.161 | −0.032 | 0 |
| Epsilon | 142 | 0.178 | 0.150 | −0.029 | 0 |

（公開・STARsolo はクラスタの合計での u / (s + u)）

- 下に外れる 170細胞のうち 167 が Beta、3 が Pre-endocrine（clusters_coarse では Endocrine 167、Pre-endocrine 3）。
- これらの細胞は UMI がやや多い（Gene の UMI の中央値 9,718。他の細胞は 7,699）。
- 他のクラスタは、どれも対角線の少し下（差 −0.02〜−0.03）にまとまっている。Beta だけが、大きく下に外れる細胞を多く含む。
  Ins2 の unspliced の差（突き合わせ）と合わせると、Beta で多い遺伝子のリードの分け方の違いが候補（断定しない）。

### V-5 status.tsv の GSE132188 の行（B の部分）の案（2026-11-21 の判定で、この案のとおり更新した）

- status：解析完了（変えない）
- summary の末尾に足す案：
  「B：E15.5 の SRR9201794 を STARsolo（2.7.11b、Velocyto）で集計し、公開 h5ad の 3,696細胞・27,998遺伝子すべてと対応（細胞ごとの spliced・unspliced の合計の相関 0.97〜1.0）。unspliced は約2割少ない（u/(s+u) 0.133 と 0.163。差は Ins2・Malat1 などの少数の遺伝子と Beta 細胞に集中）。公開の細胞・ラベル・UMAP を借りて A と同じ下流解析を行い、全体の流れと CBDir 平均はほぼ同じ（stochastic 0.54／A 0.52、dynamical 0.46／A 0.48）。Beta の先端の向き、latent time の終点（B は Alpha）、dynamical の Pre-endocrine → Epsilon（−0.11／A 0.17）が A と異なる。詳細は docs/reports/GSE132188/practiceB/summary.md」
- reason：「B（FASTQからの処理）は未着手。解析完了は A の範囲」を消す（空にする）案。

---

## 振り返り：練習 B 全体の run の時間と費用

費用は概算（インスタンスの単価は docs/architecture.md 7節の東京の例〔omics.c.large $0.1384/h、omics.r.2xlarge $0.7967/h〕から vCPU 数に比例させた推測。
omics.m の単価は未確認で、c と r の間とした）。タスクごとに最低1分。ストレージは DYNAMIC の平均の使用量 × 時間 × $0.000493/GB 時。

| 段階 | ワークフロー（版） | run の数 | 全体の時間 | 主なタスク（インスタンス・実行時間） | 計算の費用 | ストレージ | 計 |
|---|---|---|---|---|---|---|---|
| SRA の写し | `copy_sra.sh`（run の外） | − | 数分 | S3→S3（us-east-1 → 東京、50 GB） | − | − | 0〜1.0（転送料。コピー元の所有者が払う見込み） |
| 参照の準備 | star_index（1・2） | 2（1回目はログの写しで失敗。インデックスの作成自体は成功） | 各 47分 | genome_generate：omics.r.2xlarge 38分 | 各 0.51 | 各 0.01 | **1.04** |
| SRA → FASTQ | sra_to_fastq（1） | 1 | 81分 | fasterq_dump：omics.c.4xlarge 68分 | 1.26 | 0.16（平均 249 GiB） | **1.42** |
| FASTQ → カウント | fastq_counts（1） | 1 | 103分 | starsolo：omics.r.4xlarge 86分、cell_filter：omics.r.large 2分 | 2.30 | 0.12（平均 152 GiB） | **2.43** |
| h5ad・突き合わせ | fastq_compare（1） | 1 | 15分 | to_anndata：omics.r.xlarge 3分 ほか2タスク | 0.03 | 0.00 | **0.03** |
| velocity の入力 | fastq_velocity_input（1・2） | 2（版1は X = Gene で作り直し） | 各 8〜9分 | velocity_input：omics.r.large 1分 | 各 0.003 | 0.00 | **0.01** |
| velocity | velocity_batch（7） | 1 | 22分 | velocity_dynamical：omics.c.4xlarge 2分 ほか7タスク | 0.06 | 0.00 | **0.06** |
| **計（run の計算とストレージ）** | | 8 | 約 5時間30分（直列に並べた場合） | | | | **約 5.0 USD**（SRA の転送料を除く） |

- S3 の保存料（東京の S3 標準、約 0.025 USD/GB 月と推測）：FASTQ 73 GB で約 1.8 USD/月、STAR のインデックス 27 GB で約 0.7 USD/月。
- 失敗・作り直しの分：star_index の1回目（0.52 USD）と fastq_velocity_input 版1（0.003 USD）。

### 本番で1件を FASTQ から処理するときの見込み

前提：SRR9201794 と同じ規模（リード 5.6 億、98 Gb、10x 3' v2）、参照はマウスの Ensembl 84（既存のインデックスを使い回す）。

| 段階 | 時間（run 全体） | 費用 |
|---|---|---|
| SRA の写し（copy_sra.sh） | 数分〜十数分 | 0〜1 USD（転送料） |
| sra_to_fastq | 約 80分 | 約 1.4 USD |
| fastq_counts | 約 100分（STARsolo はリードの数にほぼ比例） | 約 2.4 USD（資源を見直せば下げられる。下の1） |
| to_anndata（fastq_compare の一部） | 約 15分 | 約 0.03 USD |
| velocity（velocity_batch） | 約 20分 | 約 0.06 USD |
| **計** | **約 3.5〜4時間（待ち時間を含む。手作業は入力の確認と記録で 1〜2 時間）** | **約 4 USD（S3 の保存料と転送料を除く）** |

- 別の生物種・別の参照なら、star_index（約 45分、約 0.5 USD。ゲノムの大きさで変わる）が加わる。10x v3 などはケミストリの設定（chemistries.yaml）を足す。
- 手順：datasets.yaml に fastq_input を書く → copy_sra.sh → sra_to_fastq → FASTQ を raw/fastq/ に写して記録 → fastq_counts →
  to_anndata → 細胞型ラベル・埋め込みを付けた入力 → velocity_batch → 図と指標の確認。
- **本番では公開 h5ad が無い**ので、細胞型ラベルと埋め込みを別に用意する必要がある（著者の細胞型アノテーションの CSV があればそれを使う。無ければ自分でクラスタリングと UMAP を作るが、ラベルの付け方で工数がかかる）。練習 B の fastq_velocity_input は公開 h5ad を前提にしているので、そのままでは使えない。

### 本番前に直すとよい点

1. **starsolo の資源**：予約 16 vCPU・128 GiB に対し、メモリ最大 36.9 GiB・CPU 平均 10.5。64 GiB（omics.m.4xlarge 相当）に下げられる見込み（m の単価は未確認）。
2. **to_anndata の資源**：予約 4 vCPU・32 GiB に対し、メモリ最大 4.1 GiB・CPU 最大 1.0。2 vCPU・16 GiB に下げられる。
3. **本番の velocity の入力**：to_anndata の h5ad（X = Gene）に、細胞型アノテーションの CSV（細胞型ラベル・埋め込み）を付けて velocity_batch に渡せる形にする。
   X を spliced にするか Gene にするかを決める（練習 B では A に合わせて spliced にした）。velocity_batch には細胞型アノテーションの CSV を読む仕組みが既にある。
4. **velocity の h5ad を出力に**：細胞ごとの velocity の向きの比較（コサイン類似度）や、遺伝子ごとの寄与を後から確かめられるように、velocity_batch の出力に velocity の h5ad（または velocity 遺伝子の一覧）を足す。
   〔2026-11-21 訂正〕誤り。velocity_batch は既に velocity の h5ad を S3 に出力していた（docs/architecture.md 12節の12）。
5. **FASTQ の置き場所**：FASTQ（73 GB）を raw/fastq/ に写して残すと保存料がかかる。fastq_counts の後に消す決まりにするか、run の出力のまま期限を決めて消す。
6. **大きな run の前の合成データのテスト**：star_index の1回目の失敗（後片付けのコマンドで止まった）は、合成データのテストを作ってから無くなった。本番用に足すワークフローも、同じように合成データで WDL のコマンドを通してから流す。
7. **unspliced の数え方の違いを記録する**：STARsolo の Velocyto モードは、velocyto.py に比べて unspliced が約2割少なく、特定の遺伝子（Ins2 など）で差が大きかった。本番の結果を論文と比べるときは、この違いを前提として書く。

## 片付け（2026-11-21 実行）

練習 B の完了の判定（2026-11-21）の後、受託者の判断で次を S3 から削除した。消す前に一覧（名前・大きさ）を出し、消した後に0件になったことを確かめた。

| 削除したもの | 大きさ |
|---|---|
| `raw/fastq/SRR9201794/`（SRR9201794_1.fastq.gz 12.64 GB、SRR9201794_2.fastq.gz 60.32 GB） | 72.96 GB |
| fastq_compare の run の出力（h5ad 2つ、表、図など 19件） | 0.71 GB |
| fastq_velocity_input 版1の run の出力（7件） | 0.11 GB |
| fastq_velocity_input 版2の run の出力（7件。同じ h5ad を `inputs/GSE132188_B/` に写してある） | 0.14 GB |
| star_index の run の出力（絞った GTF など 6件） | 0.86 GB |
| `run-cache/` の star_index（1回目、失敗）の分（絞った GTF など 3件） | 0.86 GB |

- 残したもの：STAR のインデックス（`references/star/`、26.94 GB）、`inputs/GSE132188_B/`（0.14 GB）、fastq_counts の run の出力（Solo.out の tar.gz 1.47 GB など、計 1.59 GB）、velocity_batch の run の出力（0.34 GB）。
- FASTQ の削除は datasets.yaml に `s3_deleted: "2026-11-21"` として書いた。必要なら sra_to_fastq で作り直せる（SRA の写しも削除済みなので、先に scripts/copy_sra.sh で写し直す）。
- HealthOmics のワークフロー（fastq_velocity_input 版1）と ECR のイメージ（scvelo0.3.4-5・-6）は消していない。

### 片付けの案（判定の前に書いたもの）

| 対象 | 大きさ | 案 | 理由・作り直し |
|---|---|---|---|
| `raw/fastq/SRR9201794/`（FASTQ 2本） | 73 GB | 練習 B の判定が済んだら消す | 約 1.8 USD/月。作り直しは copy_sra.sh → sra_to_fastq（約 80分、約 1.4 USD ＋転送料） |
| `references/star/ensembl84_sjdb150/`（STAR のインデックス） | 27 GB | 本番でマウス（Ensembl 84）を使うなら残す。使わないなら消す | 約 0.7 USD/月。作り直しは star_index（約 45分、約 0.5 USD） |
| fastq_counts の run の出力（Solo.out の tar.gz など） | 1.6 GB | 当面残す | 作り直しは約 2.4 USD。小さい |
| fastq_compare の run の出力（h5ad 2つなど） | 0.7 GB | 練習 B の判定が済んだら消す | 作り直しは約 0.03 USD |
| fastq_velocity_input 版1の run の出力（X = Gene） | 0.1 GB | 消す | 版2で作り直した。使っていない |
| fastq_velocity_input 版2の run の出力 | 0.14 GB | 消す | 同じものを `inputs/GSE132188_B/` に写した |
| star_index の run の出力（絞った GTF）と `run-cache/` の同じファイル | 0.86 GB × 2 | 消す | 作り直せる（filter_gtf） |
| `inputs/GSE132188_B/GSE132188_B.h5ad` | 0.14 GB | 残す | 練習 B の velocity の入力（datasets.yaml に記録） |
| HealthOmics の fastq_velocity_input 版1 | − | 消してよい（料金はかからない） | 版2に置き換えた |
| ECR の scvelo0.3.4-5・-6 | 各約 0.6 GB | -6 は消してよい。-5 は fastq_compare の run で使ったので、記録のため残す案 | ECR の保存料は小さい（約 0.06 USD/月/イメージと推測） |

---

## V の費用

- fastq_velocity_input：2 run（版1・版2）、それぞれ omics.r.large 約1分。計 0.01 USD 未満。
- velocity_batch：1 run、omics.c.4xlarge 2.3分・omics.c.large 2.6分・omics.r.large 0.8分（タスクごとに最低1分）。約 0.06 USD。
- S3→S3 の写し（0.14 GB）：同じリージョンの中で、転送料はかからない見込み。
- 開始前の見込み：fastq_velocity_input 0.05 USD 未満、velocity_batch 0.1 USD 未満。
