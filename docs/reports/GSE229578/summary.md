# GSE229578（ヒト胚モデル SEM、10x 3' v3.1、②）本番：run の前の準備・run の結果・velocity の評価

- 状態：**解析完了・部分的に整合**（2026-11-28 受託者判定。12節）。2026-11-26 は velocity_batch が前処理の近傍の計算で止まった
  （ライブラリの組み合わせの不具合。細胞が 8,192 以上のときだけ通る経路。9.6節）。近傍を sklearn に固定して（scvelo0.3.4-11）2026-11-28 に流し直し、通った（10節）。
- 論文：Oldak B ほか、Nature 2023（doi:10.1038/s41586-023-06604-5、https://pmc.ncbi.nlm.nih.gov/articles/PMC10584686/ ）。
  論文では RNA velocity をしていない（monocle3 1.3.1 の擬似時間）。解析のコード：https://github.com/hannalab/Human_SEM_scAnalysis 。
- 設定：`config/datasets.yaml` の GSE229578（`selected_main: true`）、参照は `config/references.yaml` の `gencode_v32_grch38_10x2020a`、
  ケミストリは `config/chemistries.yaml` の `10x_v3`。
- run ID・所要時間の細部は作業記録を参照（リポジトリには書かない）。

**要点**
- 対象は 3時点（Day4・6・8）× 2 レーンの 6 run（spot 3.24 億、FASTQ 約 17.9 GB、SRA 12.6 GB）と、GEO のアノテーションの著者の細胞 12,190。
- リードは R1 28 bp（CB 16 ＋ UMI 12）・R2 90 bp。R1 の先頭16塩基は 10x v3 のホワイトリスト（許可リスト）と 91.5〜93.0% 一致（1塩基違いまで 96.6〜97.7%）。
- 参照は GENCODE v32 の GTF を 10x の GRCh38-2020-A と同じ考え方で絞ったもの。絞った 36,601 遺伝子は、著者の行列の 36,601 遺伝子と ID まで一致した。
- UMAP は公開されていないので作り直す。作り直した埋め込みの上の CBDir は判断に使いにくいので、ICVCoh と図の目視を合わせて判断する（4節）。
- 3時点の試料は、③（GSE288441）で作ったまとめる段（fastq_annotated_input 版3）でまとめる。埋め込みの列を省けるように、scvelo イメージを 0.3.4-10 にした。
- 残りの run の見積もり：約 2.5〜3.5 時間、約 2.5〜3.9 USD（6節。転送料・保存料を除く）。実際は 9 run・約 1.41 USD（9.7節）。
- 結果（2026-11-26）：著者の細胞 12,190 は全て対応し、unspliced の割合は 0.222。velocity_batch は前処理の近傍の計算で止まった（9.6節）。
- 結果（2026-11-28、scvelo0.3.4-11）：velocity 遺伝子 862（stochastic）・485（dynamical）、ICVCoh の平均 0.91・0.82。
  YS_1 → SYS（0.35・0.52）と Early_ExEM_2 → ExEM_1（0.61・0.58）は正、胚盤葉上層の2ペアは負か弱い（−0.31〜0.20）。CBDir は作り直した UMAP（3時点を統合していない）上の値なので参考扱いとし、判断は ICVCoh と図を合わせた（10・12節）。

## 1. 対象の範囲（2026-11-25）

| 試料（sample_id） | GEO | run（レーン） | spot | 著者の細胞 | 細胞 ID の接尾辞 |
|---|---|---|---|---|---|
| SEM_Day4 | GSM7165773 | SRR24152059・SRR24152058 | 109,194,123 | 2,957 | -1 |
| SEM_Day6 | GSM7165774 | SRR24152057・SRR24152056 | 102,168,129 | 5,991 | -2 |
| SEM_Day8 | GSM7165775 | SRR24152054・SRR24152055 | 112,487,858 | 3,242 | -3 |
| 計 | | 6 | 323,850,110 | 12,190 | |

- 3時点すべてを使う（受託者の指定）。spot の数は ENA の read_count（2026-11-25）。FASTQ は ENA の fastq_bytes の合計で約 17.9 GB。
- GEO の data_processing：cellranger 7.1.0 count → cellranger aggr（「1 - W3_SEM_Day4, 2 - W3_SEM_Day6, 3 - W3_SEM_Day8」）。
  遺伝子 1,000 未満・8,000 超・ミトコンドリア 15% 超の細胞を除いた 12,190 細胞がアノテーションにある（GEO の filtered 行列は 16,626 バーコード）。
- 細胞 ID（`AAACCCAAGGTGCCTC-3` の形）の接尾辞とアノテーションの sample 列（W3_SEM_Day4/6/8）は全ての細胞で合う（`scripts/gse229578_annotation.py` で確かめた）。
- 1 時点 = 1 GEM のウェル（Day4 は約 80 個、Day6・8 は約 50 個の SEM をまとめて1レーン。論文の Methods）。時点ごとに STARsolo を流す（試料 3）。
  時点の間で同じバーコードは別の細胞になるので、細胞 ID の表（`GSE229578_SEM.cell_id_map.tsv`：試料・バーコード → `<バーコード>-<1|2|3>`）でまとめる。

## 2. リードの構成と細胞バーコード（2026-11-25）

fastq イメージ（sra-tools 3.4.1）を Mac で `docker run` し、NCBI から 6 run の先頭だけを読んだ（`vdb-dump -R 1 -C READ_TYPE,READ_LEN,SPOT_LEN`、
`fastq-dump -X 5000 --split-files`）。保存した FASTQ は作業用の一時ディレクトリだけ。照合は Mac で行った（5,000 本 × 6 run の文字列の照合。
解析の計算ではない確認として。GSE146736・GSE288441 と同じ扱い）。

| run | 時点 | リードの種類 | 長さ（先頭 5,000 spot） | v3 と完全一致 | v3 と1塩基違いまで | v2 と完全一致 | N を含む |
|---|---|---|---|---|---|---|---|
| SRR24152059 | Day4 | BIOLOGICAL ×2 | 全て 28・90 | 93.0% | 97.7% | 1.3% | 148 |
| SRR24152058 | Day4 | 同上 | 同上 | 92.0% | 97.5% | 1.1% | 200 |
| SRR24152057 | Day6 | 同上 | 同上 | 91.5% | 96.6% | 1.6% | 174 |
| SRR24152056 | Day6 | 同上 | 同上 | 92.5% | 96.9% | 1.6% | 163 |
| SRR24152054 | Day8 | 同上 | 同上 | 92.1% | 97.7% | 1.6% | 209 |
| SRR24152055 | Day8 | 同上 | 同上 | 91.9% | 97.4% | 1.5% | 213 |

- R1 28 bp（CB 16 ＋ UMI 12）・R2 90 bp（cDNA）。ENA の base_count / read_count = 118 = 28 + 90 とも合う。I1 は SRA に無い。
- ホワイトリストは Cell Ranger 10.1.0 の `3M-february-2018_TRU.txt`（`references.yaml` の `10x_v3_whitelist`。S3 に置き済み）。v2 のリスト（737K-august-2016）とはほとんど一致しない。
- 著者の細胞 12,190 のバーコードは、全て v3 のホワイトリストにある。
- ケミストリ `10x_v3`（`chemistries.yaml` に足した）：`--soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 12`。照合と UMI の扱いは STAR の既定
  （10x_v2・10x_v3_r1_26 と同じ。Cell Ranger に合わせた `1MM_multi_Nbase_pseudocounts`・`1MM_CR` などは使わない）。

## 3. 参照（GENCODE v32 を 10x の GRCh38-2020-A と同じ考え方で絞る）

- 著者は cellranger 7.1.0・hg38（GEO）。参照の版は論文・コード・GEO に書かれていない。
- **著者の行列の遺伝子で確かめた**：GEO の `GSE229578_filetered_feature_bc_matrix.tar.gz`（169 MB）の features.tsv は 36,601 遺伝子（版の番号の無い ENSG）。
  GENCODE v32 の primary_assembly の GTF（60,668 遺伝子）を、下の2020-A の絞り方で絞った遺伝子と **ID まで一致した（差 0）**。2020-A を使ったと推測する。
- 2020-A の絞り方（10x の build notes。10x のページは 2026-11-25 に取得できず〔403・429〕、記憶による手順を、上の遺伝子の一致で確かめた）：
  - transcript の行のうち、`gene_type` と `transcript_type` の両方が16種（protein_coding、lncRNA、IG_C/D/J/LV/V_gene、IG_V/J/C_pseudogene、TR_C/D/J/V_gene、TR_V/J_pseudogene）
    にあり、`tag "readthrough_transcript"`・`tag "PAR"` の無いものを選び、その遺伝子の全ての行を残す。
  - gene_id・transcript_id・exon_id の版の番号（末尾の .数字）を除く。
  - star_index 版4に `filter_method = "10x_2020"` として足した（合成の GENCODE の形の GTF のテストで確かめた）。
- FASTA：2020-A は Ensembl 98 の primary_assembly の見出しを GENCODE の名前に直したもの。ここでは GENCODE v32 の `GRCh38.primary_assembly.genome.fa`
  をそのまま使う（同じ配列で名前だけ違うと推測。未確認。chrY の PAR の扱いが同じかも確かめていない。PAR の遺伝子は GTF から除かれる）。
  配列 194 本、計 3,099,750,718 bp。
- 取得：FASTA・GTF とも GENCODE の MD5SUMS と一致。S3 の `references/gencode_v32_grch38/` に置き、大きさと x-amz-meta-sha256 を照合した。
- STAR：`--sjdbOverhang 89`（R2 90 bp − 1）、`--genomeSAindexNbases 14`（既定）。
- **star_index の run（版4）**：見積もり 約 0.6〜0.9 USD（マウスの ensembl84 の genome_generate が omics.r.2xlarge で 38分・約 0.5 USD。ヒトは少し大きい）で
  2 USD 未満なので、2026-11-25 に始めた。結果は 7節（約 1.13 USD。見込みより高かった）。

## 4. ラベルと埋め込み

- ラベル：GEO のアノテーションの `cell curated annotation`（16種）を `cell_type` の列にした細胞型アノテーションの CSV（`GSE229578_SEM.annotation.csv`。`scripts/gse229578_annotation.py`）。
  Seurat のクラスタ（13）と、その名前（`seurat_cluster_annotation`）も残す。
- 細胞型と時点（Day4・Day6・Day8）の細胞数：

| cell_type | 計 | Day4 | Day6 | Day8 | Seurat のクラスタ |
|---|---|---|---|---|---|
| ExEM_1 | 1,963 | 175 | 835 | 953 | 0 |
| Epiblast_1 | 1,483 | 670 | 670 | 143 | 1 |
| Early_ExEM_2 | 1,431 | 159 | 636 | 636 | 2 |
| YS_1 | 1,344 | 392 | 729 | 223 | 3 |
| Posterior_Epiblast_2 | 1,265 | 454 | 651 | 160 | 4 |
| YS_2 | 957 | 139 | 747 | 71 | 5 |
| ExEM_3 | 905 | 77 | 420 | 408 | 6 |
| Commited_Epiblast_3 | 898 | 387 | 234 | 277 | 7 |
| ExEM_4 | 662 | 50 | 530 | 82 | 8 |
| SYS | 448 | 67 | 241 | 140 | 9 |
| Amnion | 381 | 94 | 157 | 130 | 10 |
| Epiblast_4 | 265 | 119 | 131 | 15 | 11 |
| STB_like | 100 | 100 | 0 | 0 | 12 |
| ExEM_like | 37 | 27 | 10 | 0 | 10 |
| CTB_like | 31 | 31 | 0 | 0 | 10 |
| Trophoblast | 20 | 16 | 0 | 4 | 10・12 |

- **埋め込み：UMAP は公開されていないので作り直す**（GEO のアノテーションに埋め込みの列が無く、解析のコードが読む `sem.rds` も公開されていない）。
  velocity_batch の前処理の近傍のグラフ（PCA 30・近傍 30）から UMAP を作る（`analysis.embeddings` の `from: recompute`）。
  - 著者の UMAP は、Seurat の統合（`FindIntegrationAnchors`・`IntegrateData`、dims 1:10）→ PCA 30 → `RunUMAP(dims = 1:10)`（コードと Methods）。作り直す UMAP とは別のもので、
    論文の Fig. 6a の図と同じ形になるとは限らない。
  - **作り直した埋め込みの CBDir は判断に使いにくい**：velocity の向きを埋め込みに写すときに使う近傍のグラフと、埋め込みそのものを、同じ前処理から作るため、
    著者の埋め込みでの値（GSE288441・GSE146736）と比べにくく、向きが合いやすい（または合いにくい）方へずれる可能性がある（推測）。
    判断は、CBDir に加えて ICVCoh（クラスタの中の向きのそろい方。埋め込みに写す前の velocity で測る）と、流線と latent time の図の目視を合わせて行う。
  - 3時点を統合（バッチの補正）せずにまとめるので、時点で細胞が分かれる可能性がある（著者は Seurat の統合をしている）。図で確かめる。
- まとめる段：③で作った fastq_annotated_input 版3をそのまま使う（3試料の h5ad と細胞 ID の表）。埋め込みの列が無いデータのために、
  `annotated_input` が `--embedding-columns ""` を受け付けるようにした（obsm に入れない。scvelo0.3.4-10。WDL は版3のまま）。
  合成データのテスト（同じ h5ad を Day4・Day6・Day8 として渡し、細胞 ID を `<バーコード>-<1|2|3>` にする）で通した。

## 5. 既知の分化方向（expected_transitions）

| 遷移ペア | 出典 | 印 |
|---|---|---|
| Epiblast_1 → Posterior_Epiblast_2 | ED Fig. 11b–d：胚盤葉上層の擬似時間は「epiblast-like（E＋A）から始まり、committed epiblast-like（B）か posterior epiblast-like（D）の2つの道筋に進む」。本文（Fig. 6 の節）も「パターンの無い epiblast-like から」 | |
| Epiblast_1 → Commited_Epiblast_3 | 同上 | |
| YS_1 → SYS | ED Fig. 13c：YS の擬似時間は「YS-like から始まり SYS-like の区画で終わる」。本文も「YS から SYS-like の状態へ」 | |
| YS_2 → SYS | 同上 | caution（本文は YS-like を cluster 3・5・9、ED Fig. 13b の凡例は「2つの YS-like のクラスタ（3 と 9）」で食い違う。cluster 5 が擬似時間に入っているか分からない） |
| Early_ExEM_2 → ExEM_1 | 論文に ExEM の擬似時間は無い。コードの `Early_vs_Late_ExEM_markers.csv`（cluster 2・8 を早い ExEM、6・0 を遅い ExEM として比べた差の表）とクラスタ名からの推測 | caution |
| CTB_like → STB_like | 論文に栄養膜の擬似時間は無い。CTB が融合して STB になる一般の知見による。細胞が少ない（31・100。どちらも Day4 だけ） | caution（細胞が少ない） |

- 起点（latent time の root）：`Epiblast_1`（胚盤葉上層の擬似時間の始まりとみなした。ED Fig. 11c の「E＋A」と、コードの `order_cells` の root〔monocle3 の別のクラスタ 6〕が
  Seurat のどのクラスタかは分からない。推測）。
- **系列をまたいだ latent time は比べられない**：SEM は胚盤葉上層・栄養膜・原始内胚葉（YS・ExEM の元）を別々に誘導した細胞を合わせて作るので、
  系列の間に分化の関係は無い（論文の SEM の作り方）。latent time は系列の中の順だけを見る。
- 入れない遷移ペア：Epiblast_4（cluster 11。ED Fig. 11 の再クラスタ A〜E との対応が分からない）、胚盤葉上層 → 羊膜（論文に擬似時間が無い）。
- 時点の並び（Day4 → 6 → 8）は、論文に scRNA-seq での時点の傾向の解析が無いので、遷移ペアの出典にはしない（参考として、Epiblast_1 は Day8 で少なく、ExEM_1 は Day6・8 で多い）。

## 6. 残りの run の見積もり（止めている）

単価は練習 B の計算（omics.c.4xlarge 約 1.1 USD/時、omics.r.4xlarge 約 1.6 USD/時、omics.r.2xlarge 約 0.8 USD/時）からの推測。

| 段階 | 内容 | 時間の見込み | 費用の見込み |
|---|---|---|---|
| SRA の写し（copy_sra.sh） | 6 run、12.6 GB（S3→S3、us-east-1 → 東京） | 約 5〜10分 | 転送料 0〜0.25 USD（コピー元の所有者が払う見込み）、保存料 約 0.31 USD/月 |
| sra_to_fastq（版3） | 6 run を並行。spot 5,075〜5,656 万なので各 8 vCPU・16 GiB（omics.c.2xlarge） | run 全体 約 25〜40分 | 約 0.5〜0.9 USD（GSE146736 の 4 run・4.4 億 spot が 16 vCPU で 約 1.0 USD） |
| fastq_counts（版5）× 3 | 時点ごと 1.0〜1.1 億 リード（R2 90 bp）、ヒトのインデックス（tar 29.7 GB）。starsolo は 16 vCPU・64 GiB（既定） | 各 40〜60分（並行） | 計 約 1.8〜2.4 USD |
| fastq_compare（版5）× 3 | to_anndata・qc（細胞セットは著者の細胞） | 各 約 10〜15分（並行） | 計 約 0.05 USD |
| fastq_annotated_input（版3） | 3時点をまとめる（12,190 細胞・36,601 遺伝子） | 約 8分 | 0.01 USD 未満 |
| velocity_batch（版7） | 12,190 細胞。動的モデル | 約 20〜30分 | 約 0.1〜0.3 USD |
| **計** | | **約 2.5〜3.5 時間**（待ち時間を含む） | **約 2.5〜3.9 USD**（転送料・保存料を除く） |

- star_index（済。7節。約 1.13 USD）を足すと、約 3.6〜5.0 USD の見込み。
- 保存料：SRA 12.6 GB、FASTQ 約 17.9 GB（raw/fastq/）＋ 同じ大きさ（sra_to_fastq の run の出力）、STAR のインデックス（29.7 GB、約 0.74 USD/月）。
  FASTQ と SRA は判定の後に消す（docs/architecture.md 11節）。

## 7. star_index の結果（2026-11-25、版4）

| 項目 | 値 |
|---|---|
| 状態 | COMPLETED（run 全体 93分。22:43〜00:17） |
| filter_gtf | 0.7分（omics.c.large、メモリ最大 0.6 GiB）。遺伝子 60,668 → **36,601**（gene の行・exon の行の gene_id とも。expected_genes と一致）、行 2,765,969 |
| genome_generate | 84分（omics.r.2xlarge、CPU 平均 5.2・最大 7.9、メモリ平均 39.1・**最大 56.4 GiB**） |
| 作業領域 | 平均 17.0 GiB、最大 34.9 GiB |
| インデックス | tar 29,737,953,280 B（29.7 GB）。`references/star/gencode_v32_grch38_10x2020a_sjdb89/` に S3→S3 で写し、大きさと CRC64NVME（FULL_OBJECT）の一致を確かめた |
| 費用 | Run Analyzer（aws-healthomics-tools 0.15.0）の概算 **約 1.13 USD**（genome_generate 1.11、filter_gtf 0.002、run のストレージ 0.013） |

- 見積もり（0.6〜0.9 USD）より高かった。genome_generate がマウス（38分）の約 2.2 倍かかった（ヒトのゲノムと GTF が大きい）。
- メモリの最大（56.4 GiB）が `--limitGenomeGenerateRAM`（56 GiB）と予約（64 GiB）に近い。今回は通ったが、もっと大きい参照では足りない可能性がある（推測）。
- STAR の条件（Log.out）：`--sjdbOverhang 89 --genomeSAindexNbases 14 --runThreadN 8 --limitGenomeGenerateRAM 60129542144`、STAR 2.7.11b。
- run の出力の tar（29.7 GB、約 0.74 USD/月）と絞った GTF（1.26 GB）は、写しの大きさと CRC64NVME の一致を確かめ直してから消した（2026-11-26、受託者の判断）。
  run の出力に残るのは logs/・filter_summary/・star_log/ だけ。

## 8. 残っていること

- 無し（判定・docs/status.tsv の更新・片付けは 2026-11-28 に済んだ。12・13節）。見直す余地は12節。

## 9. run の結果（2026-11-26）

### 9.1 段階ごとの結果

| 段階 | 中身 | 結果 |
|---|---|---|
| SRA の写し（copy_sra.sh） | 6 run、12.6 GB | 6 件とも大きさが一致（コピー元に CRC64NVME が無いので大きさだけ）。size と写しの CRC64NVME を datasets.yaml に記録 |
| sra_to_fastq（版3） | 6 run を並行。spot 5,075〜5,656 万なので各 8 vCPU・16 GiB（omics.c.2xlarge。版3の式どおり） | 6 run ともリードの数 = spot 数、長さ 28・90。FASTQ 12 本（25.1 GB）を raw/fastq/ に写し、sha256・size・CRC64NVME を記録 |
| fastq_counts（版5）× 3 | 時点ごと（2 レーン）。starsolo 16 vCPU・64 GiB | 3つとも COMPLETED（9.2節） |
| fastq_compare（版5）× 3 | 細胞セットは著者の細胞（author_cells） | Day4 2,957・Day6 5,991・Day8 3,242（計 12,190）。**全て raw の行列にあった**（9.3節） |
| fastq_annotated_input（版3） | 3試料をまとめ、細胞 ID を `<バーコード>-<1|2|3>` に | 12,190 細胞・36,601 遺伝子。アノテーションの細胞の欠け 0。h5ad（503 MB）を `inputs/GSE229578_SEM/` に写して sha256 を記録 |
| velocity_batch（版7） | 作り直す UMAP、起点 Epiblast_1 | **FAILED**：preprocess（前処理）で止まった（9.6節）。inspect_input・prepare は通った |

- sra_to_fastq の版3（spot 数で vCPU を変える）は、式どおり 8 vCPU が選ばれた（docs/architecture.md 12節の18 の動作の確認）。メモリの最大は 1.9〜2.2 GiB。
- FASTQ は gz で 25.1 GB（R1 8.3 GB・R2 16.8 GB）。事前の見込み（ENA の fastq_bytes で約 17.9 GB）より大きい（推測：圧縮の度合いの違い。ENA の値は ENA が配る FASTQ の大きさ）。

### 9.2 STARsolo（時点ごと）

| 項目 | SEM_Day4 | SEM_Day6 | SEM_Day8 |
|---|---|---|---|
| リード（spot） | 109,194,123 | 102,168,129 | 112,487,858 |
| 正しいバーコードのリード（Gene） | 97.4% | 96.7% | 97.3% |
| ゲノムに1か所でマップ | 82.3% | 85.7% | 86.9% |
| 複数か所にマップ | 12.3% | 10.1% | 9.1% |
| 短すぎてマップされない | 5.1% | 3.9% | 3.7% |
| 遺伝子に1つだけ入ったリード（Gene） | 62.1% | 62.4% | 60.0% |
| 飽和度（Sequencing Saturation） | 0.155 | 0.128 | 0.179 |
| 著者の細胞 | 2,957 | 5,991 | 3,242 |
| 著者の細胞の Gene の UMI（中央値・最小） | 11,598・550 | 6,823・420 | 11,913・744 |
| STARsolo の判定（CellRanger2.2、想定は著者の細胞の数。参考） | 2,543 | 5,840 | 2,988 |
| 判定と著者の細胞の重なり | 2,511（著者の 84.9%） | 5,770（96.3%） | 2,970（91.6%） |

- マップの割合（82〜87%）は、練習・GSE288441（36〜43%）より高く、ヒトの 10x のデータとして普通の値（推測。著者の値は論文に無い）。
- starsolo のメモリの最大は 33.6〜34.0 GiB（予約 64 GiB）。12〜19分（omics.m.4xlarge）。
- 判定と著者の細胞の違いは、主に UMI の少ない細胞（著者の細胞の最小 420〜744 UMI に対し、判定の下限は 2,502〜5,845）。細胞セットは著者の細胞を使う（docs/architecture.md 8節の13）。

### 9.3 著者の細胞の対応（時点ごと）

| 時点 | 著者の細胞 | raw の行列にあった | STARsolo の細胞セット（author_cells）の細胞 | まとめた後 |
|---|---|---|---|---|
| Day4 | 2,957 | 2,957 | 2,957 | 2,957 |
| Day6 | 5,991 | 5,991 | 5,991 | 5,991 |
| Day8 | 3,242 | 3,242 | 3,242 | 3,242 |
| 計 | 12,190 | 12,190 | 12,190 | 12,190（欠け 0） |

- 細胞ごとの UMI が 0 の細胞・Velocyto の数が 0 の細胞は無い。

### 9.4 unspliced の割合（著者の細胞 12,190、STARsolo Velocyto）

- 全体：spliced 107,283,743、unspliced 30,553,672、ambiguous 13,494,192。**unspliced / (spliced + unspliced) = 0.222**。細胞ごとの中央値 0.209（四分位 0.153〜0.272）。
- 時点ごと：Day4 0.198、Day6 0.206、Day8 0.255（細胞ごとの中央値 0.187・0.199・0.248）。
- 練習のデータ（0.10〜0.18）・GSE146736（0.080）・GSE288441（0.050）より高い。

| cell_type | 細胞 | unspliced の割合 | 細胞ごとの中央値 |
|---|---|---|---|
| ExEM_1 | 1,963 | 0.280 | 0.264 |
| Epiblast_1 | 1,483 | 0.214 | 0.206 |
| Early_ExEM_2 | 1,431 | 0.250 | 0.236 |
| YS_1 | 1,344 | 0.210 | 0.208 |
| Posterior_Epiblast_2 | 1,265 | 0.153 | 0.144 |
| YS_2 | 957 | 0.155 | 0.164 |
| ExEM_3 | 905 | 0.269 | 0.248 |
| Commited_Epiblast_3 | 898 | 0.203 | 0.184 |
| ExEM_4 | 662 | 0.244 | 0.235 |
| SYS | 448 | 0.197 | 0.195 |
| Amnion | 381 | 0.237 | 0.211 |
| Epiblast_4 | 265 | **0.042** | 0.033 |
| STB_like | 100 | **0.778** | 0.790 |
| ExEM_like | 37 | 0.330 | 0.314 |
| CTB_like | 31 | 0.134 | 0.109 |
| Trophoblast | 20 | 0.391 | 0.706 |

- 外れた値：STB_like（0.78。spliced が細胞あたり約 890 と少なく、unspliced が多い）と Epiblast_4（0.04）。理由は確かめていない。
  候補：STB_like は合胞体（核が多く、細胞の質が他と違う）や壊れかけの細胞で核の RNA が多い可能性、Epiblast_4 は細胞あたりの数が少ない（spliced 約 3,200）小さなクラスタ（推測）。
- ExEM 系（0.24〜0.28）が高く、Posterior_Epiblast_2・YS_2（0.15）が低い。

### 9.5 velocity_batch の前処理まで（ログから）

- prepare：12,190 細胞・36,601 遺伝子。
- preprocess：min_shared_counts 20 で 25,215 遺伝子を除いた（残り 11,386 遺伝子。HVG の 2,000 に絞る前）。正規化までは通った。

### 9.6 velocity_batch の失敗の原因（2026-11-26）

- 止まった場所：preprocess の `sc.pp.neighbors(adata, n_neighbors=30, n_pcs=30, random_state=0)`（`src/rnavelocity/pipeline.py`）。
  `AttributeError: 'csr_array' object has no attribute 'getnnz'`（scanpy の `neighbors/_common.py` の `_ind_dist_shortcut`）。
- 原因（イメージの中のソースを読んで確かめた。計算はしていない）：
  - scanpy 1.11.5 は、細胞が **8,192 未満**（距離が euclidean のとき）なら sklearn の総当たりの近傍（`KNeighborsTransformer`、`csr_matrix` を返す）を使い、
    **8,192 以上**なら pynndescent の近似の近傍（`PyNNDescentTransformer`）を使う。
  - イメージの pynndescent 0.7.0（env.yaml では固定しておらず、env.lock で決まった間接の依存）は、結果を `coo_array` → `csr_array`（scipy の新しい疎の配列）で返す。
  - scanpy 1.11.5 はその結果に `getnnz(axis=1)` を呼ぶが、scipy 1.16.3 の `csr_array` には `getnnz` が無い（`csr_matrix` にはある）。
  - これまでのデータは全て 8,192 細胞未満（最大は GSE146736 の 7,037）で、sklearn の経路だったため出なかった。12,190 細胞の今回が初めて pynndescent の経路を通った。
- 生物種やデータの中身とは関係が無い（ライブラリの組み合わせの不具合）。

**直し方の案**（2026-11-28 受託者判断で A にした。10.1節）

| 案 | 中身 | 良い点 | 気になる点 |
|---|---|---|---|
| A（推し） | `pipeline.py` の preprocess で `sc.pp.neighbors(..., transformer="sklearn")` を明示する（総当たりの近傍）。scvelo0.3.4-11 | これまでの全データ（8,192 未満）と同じ計算の経路になり、結果も変わらない（同じ `KNeighborsTransformer`。版を上げても前の結果と同じになることを単体テストで確かめる）。conda 環境は変えない | 細胞が多いと遅くなるが、12,190 細胞・30 次元なら数秒〜数十秒の見込み |
| B | env.yaml で pynndescent を 0.5.13（`coo_matrix` を返す版）に固定してイメージを作り直す | コードを変えない | conda 環境が変わり、これまでの結果を出した環境と別のものになる。今回だけ近似の近傍になり、他のデータと条件がそろわない |
| C | 細胞を 8,192 未満に減らす（例：時点を2つに絞る） | イメージを変えない | 3時点を使う指定から外れる |

- A の費用の見込み：velocity_batch のやり直し 約 0.1〜0.3 USD、20〜30分（run キャッシュは CACHE_ON_FAILURE で、inspect_input・prepare はキャッシュから使える見込み。イメージが変わると当たらない可能性が高い）。
- 他に scanpy の `getnnz` を呼ぶ箇所が無いか、`sc.tl.umap`・scVelo の `velocity_graph` が `csr_array` で困らないかは、A の後の run で確かめる。

### 9.7 時間と費用（2026-11-26。Run Analyzer〔aws-healthomics-tools 0.15.0〕の概算）

| run | 時間（run の実行） | 主なタスク | 費用 |
|---|---|---|---|
| sra_to_fastq（版3） | 17分 | fasterq_dump 6 タスク 計 51分（omics.c.2xlarge、最大 2.2 GiB） | 0.47 USD |
| fastq_counts（版5）× 3 | 22〜33分 | starsolo 10〜19分（omics.m.4xlarge、最大 34 GiB） | 計 0.90 USD |
| fastq_compare（版5）× 3 | 10〜12分 | to_anndata・qc | 計 0.02 USD |
| fastq_annotated_input（版3） | 6分 | 1分（omics.m.large、最大 3.9 GiB） | 0.003 USD |
| velocity_batch（版7、FAILED） | 13分 | preprocess で止まった | 0.01 USD |
| **計（9 run）** | 11:28〜13:08（並行あり） | | **約 1.41 USD** |

- 見込み（2.5〜3.9 USD）より安かった。sra_to_fastq（見込み 0.5〜0.9）と fastq_counts（見込み 1.8〜2.4）が短く済んだ。
- 前日の star_index（約 1.13 USD）を足すと約 2.5 USD。
- 保存料：SRA 12.6 GB、FASTQ 25.1 GB（raw/fastq/）＋ 25.1 GB（sra_to_fastq の run の出力）、STAR のインデックス 29.7 GB、まとめた h5ad 0.5 GB、
  fastq_counts・fastq_compare の出力。計 約 93 GB（約 2.3 USD/月）。

### 9.8 片付けの案（2026-11-26 の案。FASTQ の分は 2026-11-28 に実施）

| もの | 大きさ | 案 | 理由 |
|---|---|---|---|
| sra_to_fastq の run の出力の FASTQ（12 本） | 25.1 GB | **消した**（2026-11-28。12 本とも raw/fastq/ の写しと大きさ・CRC64NVME の一致を確かめ直してから。logs/・read_stats/ は残した） | raw/fastq/ に同じ大きさ・CRC64NVME の写しがある |
| SRA の写し（raw/sra/ の 6 件）と FASTQ（raw/fastq/ の 12 本） | 12.6 GB・25.1 GB | 判定の後に消す（docs/architecture.md 11節） | velocity_batch のやり直しには要らない（まとめた h5ad から始める）が、決まりどおり判定を待つ |
| STAR のインデックス（references/star/） | 29.7 GB、約 0.74 USD/月 | 判定の後に、残すか消すかを決める | fastq_counts をやり直すときだけ要る。star_index で作り直すと約 1.1 USD・約 1.5 時間 |
| fastq_counts・fastq_compare・まとめた h5ad | 小さい（h5ad 0.5 GB） | 残す | velocity_batch のやり直しの元 |

## 10. velocity（velocity_batch 版7、scvelo0.3.4-11、2026-11-28）

### 10.1 直したことと、前の結果が変わらないことの確かめ

- 9.6節の案 A：`pipeline.py` の preprocess の `sc.pp.neighbors` に `transformer="sklearn"` を明示した（docs/architecture.md 12節の19）。
  scanpy 1.11.5 のソースでは、`transformer="sklearn"` は 8,192 未満のときの既定と同じ `KNeighborsTransformer(algorithm="brute")` の経路になる。
- 単体テスト：8,300 細胞の合成データで preprocess が通り、近傍までの距離が総当たりの kNN と一致する（直す前のコードでは run と同じ `getnnz` のエラー）。
  240 細胞では、指定が無いときと `distances`・`connectivities` が一致する。
- 練習 A（GSE132188、3,696 細胞）を scvelo0.3.4-11 で流し直し、`docs/reports/GSE132188/GSE132188.metrics.json`（scvelo0.3.4-4）と比べた：
  - stochastic：velocity 遺伝子 1,036、CBDir 7ペア・ICVCoh の全ての値が**完全に一致**。
  - dynamical：velocity 遺伝子 1,023 で一致。CBDir・ICVCoh の差は最大 1.6×10⁻⁹（Pre-endocrine → Delta）。浮動小数点の計算順による誤差の大きさで、表の桁では変わらない。
  - 費用 約 0.05 USD、run の実行 15分。

### 10.2 結果

前処理：min_shared_counts 20 で 36,601 → 11,386 遺伝子 → HVG 2,000 → PCA 30・近傍 30（sklearn の総当たり）→ UMAP を作り直した。
latent time の起点は Epiblast_1（指定、1,483 細胞）。

| 項目 | stochastic | dynamical |
|---|---|---|
| velocity 遺伝子 | 862 | 485 |
| CBDir の平均（6ペア） | 0.291 | 0.415 |
| CBDir の平均（境界 20 以上の4ペア） | 0.210 | 0.191 |
| ICVCoh の平均（全16クラスタ） | 0.908 | 0.817 |

**CBDir（作り直した UMAP 上。参考扱い：velocity を写す近傍のグラフと埋め込みが同じ前処理から作られるため、著者の埋め込みでの値とは比べにくい。4節）**

| 遷移ペア（起点 → 終点） | stochastic | dynamical | 境界の細胞 | 印 |
|---|---|---|---|---|
| Epiblast_1 → Posterior_Epiblast_2 | −0.314 | −0.216 | 1,169 | |
| Epiblast_1 → Commited_Epiblast_3 | 0.196 | −0.112 | 562 | |
| YS_1 → SYS | 0.349 | 0.517 | 406 | |
| YS_2 → SYS | −0.087 | 0.774 | 4 | caution・境界が少ない |
| Early_ExEM_2 → ExEM_1 | 0.608 | 0.576 | 567 | caution |
| CTB_like → STB_like | 0.993 | 0.949 | 1 | caution・境界が少ない |

- YS_2 → SYS（境界 4）と CTB_like → STB_like（境界 1）は、値が数個の細胞で決まるので判断に使わない。

**ICVCoh（高次元。埋め込みに写す前の velocity で測るので、作り直した UMAP の影響を受けない）**

| クラスタ | stochastic | dynamical | クラスタ | stochastic | dynamical |
|---|---|---|---|---|---|
| ExEM_1 | 0.923 | 0.830 | ExEM_4 | 0.925 | 0.797 |
| Epiblast_1 | 0.913 | 0.721 | SYS | 0.911 | 0.751 |
| Early_ExEM_2 | 0.928 | 0.821 | Amnion | 0.910 | 0.806 |
| YS_1 | 0.916 | 0.880 | Epiblast_4 | **0.704** | 0.725 |
| Posterior_Epiblast_2 | 0.886 | 0.761 | STB_like | 0.967 | 0.936 |
| YS_2 | 0.919 | 0.941 | ExEM_like | 0.932 | 0.900 |
| ExEM_3 | 0.898 | 0.809 | CTB_like | 0.970 | 0.721 |
| Commited_Epiblast_3 | 0.890 | 0.777 | Trophoblast | 0.944 | 0.889 |

- ICVCoh は練習 A の膵臓（0.79〜0.86）・GSE146736（0.80）と同じか高い。GSE288441（0.56〜0.70）より高い。Epiblast_4 だけ低め（0.70〜0.73）。

**図**（作り直した UMAP 上。色は scanpy の既定）

| 図 | ファイル |
|---|---|
| 流線（stochastic／dynamical） | `GSE229578_SEM.stochastic.umap.stream.png`／`GSE229578_SEM.dynamical.umap.stream.png` |
| 矢印（stochastic／dynamical） | `GSE229578_SEM.stochastic.umap.arrow.png`／`GSE229578_SEM.dynamical.umap.arrow.png` |
| latent time（dynamical、起点 Epiblast_1） | `GSE229578_SEM.dynamical.umap.latent_time.png` |
| 指標（JSON） | `GSE229578_SEM.metrics.json` |

**見たこと**（図を目で見たもの。数値で確かめていない）
- UMAP 上の位置：ExEM の系（ExEM_1・ExEM_3・Early_ExEM_2・ExEM_4）が左、胚盤葉上層の系（Epiblast_1・Posterior_Epiblast_2・Commited_Epiblast_3・Epiblast_4）が右上、
  YS の系（YS_1・YS_2・SYS）が下、栄養膜（CTB_like・STB_like・Trophoblast）が右下の小さな島。系列ごとに分かれている（5節の「系列の間に分化の関係は無い」と合う）。
- Posterior_Epiblast_2 は上の端と右の端の2か所に分かれている。時点で分かれた可能性がある（3時点を統合せずにまとめたため。時点で色分けした図は作っていない）。
- 流線：ExEM の系は、上（ExEM_4・Early_ExEM_2）から左下（ExEM_1・ExEM_3）へ向かう流れがそろっている（両モデル）。YS の系は YS_1 から左下の SYS へ向かう（両モデル）。
  胚盤葉上層の系は、stochastic では右の Epiblast_1・Posterior_Epiblast_2 から下の Commited_Epiblast_3 へ向かう流れ。dynamical では胚盤葉上層の中の流れが弱く、向きがそろわない。
- latent time：起点に指定した Epiblast_1 は早い側（紫）だが、最も早い（0 付近）のは中央の YS_2 の付近。最も遅い（1 付近）のは右下の STB_like の島。
  ExEM の系は、上（ExEM_4・Early_ExEM_2）が早く、左の端（ExEM_3・ExEM_1）が遅い。
  系列をまたいだ latent time は比べられない（5節）。

### 10.3 unspliced の外れ値（9.4節）の理由の候補（どれも確かめていない）

- **STB_like（0.78）**
  1. 合胞体栄養膜は多くの核を持つ大きな細胞（合胞体）で、そのままの形では液滴に入りにくい。入ったのが核の多い断片なら、核の中の未スプライスの RNA の割合が高くなる。
  2. 細胞あたりの spliced が約 890 と少なく、細胞質の mRNA が抜けた（壊れかけの）細胞の可能性。細胞質の mRNA が失われると、核の RNA の割合が上がる。
  3. 合胞体への融合の後に転写が盛んな状態（新しく作られた RNA が多い）である可能性。
  - velocity では STB_like の ICVCoh が高く（0.94〜0.97）、latent time が最も遅い。unspliced の多さが、向きのそろいと「遅い」時間に効いている可能性がある（推測）。
- **Epiblast_4（0.04）**
  1. 細胞あたりの数が少ない（spliced 約 3,200。9.4節）。核が抜けた断片（細胞質だけ）を含むと、unspliced が少なくなる。
  2. 論文は cluster 11 を説明していない（ED Fig. 11 の再クラスタとの対応も分からない。5節）。品質の低い細胞やストレスを受けた細胞の集まりの可能性
     （ミトコンドリア・リボソームの遺伝子はイントロンが少ない）。
  3. ICVCoh も他より低い（0.70〜0.73）。unspliced が少ないと velocity の推定が不安定になる。
- 確かめる方法の案（今回はしない）：細胞ごとの UMI・ミトコンドリアの割合・unspliced の割合の分布を、クラスタごとに並べる（HealthOmics の run で）。

## 11. 論文との比較

論文（Oldak ほか 2023）は RNA velocity をしていない。比べるのは、論文の monocle3 の擬似時間の向き（ED Fig. 11・13）と、今回の velocity の向き。

| 論文の向き | 今回の結果 | 判断 |
|---|---|---|
| YS-like → SYS-like（ED Fig. 13c） | YS_1 → SYS は両モデルで正（0.35・0.52、境界 406）。流線も YS_1 から SYS へ | **再現できた**（CBDir は参考扱い。流線・ICVCoh〔0.88〜0.92〕と合わせて） |
| epiblast-like → posterior epiblast-like（ED Fig. 11b–d） | Epiblast_1 → Posterior_Epiblast_2 は両モデルで負（−0.31・−0.22、境界 1,169） | **不一致** |
| epiblast-like → committed epiblast-like（同上） | Epiblast_1 → Commited_Epiblast_3 は stochastic で正（0.20）、dynamical で負（−0.11）。stochastic の流線は Commited_Epiblast_3 へ向かう | **判断できない**（モデルで向きが違う） |
| 早い ExEM（cluster 2・8）→ 遅い ExEM（cluster 6・0）（解析のコードの比較の表。擬似時間ではない） | Early_ExEM_2 → ExEM_1 は両モデルで正（0.61・0.58）。流線も ExEM_4・Early_ExEM_2 から ExEM_1・ExEM_3 へ。latent time も同じ並び | **おおむね整合**（論文の擬似時間ではなく、コードのクラスタ名からの推測の遷移ペア。caution） |
| CTB → STB（一般の知見） | 境界の細胞が 1 | **判断できない** |
| YS_2 → SYS | 境界の細胞が 4 | **判断できない** |

**不一致・判断できない理由の候補**（断定しない）
1. **作り直した UMAP と統合していない3時点**：著者は Seurat で時点を統合した UMAP の上で擬似時間を引いている。今回は統合せずにまとめたので、
   Posterior_Epiblast_2 が2か所に分かれるなど、時点の違いが埋め込みに出ている可能性。境界の細胞が「時点の違い」で選ばれると、向きが分化を表さない。
2. **胚盤葉上層の状態の差が小さい**：Epiblast_1・Posterior_Epiblast_2・Commited_Epiblast_3 は同じ胚盤葉上層の中の状態の違いで、velocity の差が小さい可能性。
   dynamical の ICVCoh も胚盤葉上層で低め（0.72〜0.78）。
3. **論文の起点と終点の対応が分からない**：ED Fig. 11 の擬似時間は胚盤葉上層だけを再クラスタした A〜E の上で引かれており、Seurat のクラスタ（今回のラベル）との対応は推測（5節）。
4. **dynamical の velocity 遺伝子が少ない**（485。stochastic の 862 の約半分）：当てはめの良い遺伝子が限られ、胚盤葉上層の向きが不安定になった可能性。
5. **latent time の最も早いところが YS_2 の付近**：起点（Epiblast_1）の指定は事前の情報として使われるだけで、時間は遺伝子ごとの当てはめでほぼ決まる（docs/methods.md）。
   系列をまたいだ latent time は比べられないので、系列の中の並び（ExEM の系は整合）だけを見る。

**前例**：このデータ（GSE229578）で RNA velocity をした前例は、調査（docs/survey/production_candidates.md）では見つけていない（**判断できない**）。

## 12. 判定（2026-11-28）

**基準をそろえた（2026-12-09）**：報告書（docs/report/report.md）3.4 節の基準を当てはめた。判断に使う遷移ペアは、論文の本文・図に向きの根拠があり、caution が無く、境界の細胞が 20 以上の遷移ペア。下の判定の日付と、判定のときの文面は変えない。
- 判断に使う遷移ペア：Epiblast_1 → Posterior_Epiblast_2（両モデルで負）、Epiblast_1 → Commited_Epiblast_3（モデルで符号が分かれる）、YS_1 → SYS（両モデルで正）。Early_ExEM_2 → ExEM_1 は caution なので数えない。
- 整合の判定：**部分的に整合**（変わらない）。

受託者の判定（2026-11-28）：
- **状態：解析完了**。FASTQ から velocity まで通り、既知の方向と数値・図で照らし合わせた。
- **論文との整合：部分的に整合**。
  - YS → SYS は両モデルで整合（CBDir 0.35〜0.52、流線も合う）。
  - ExEM の系（早い ExEM → 遅い ExEM。コードの比較の表からの推測の遷移ペア）も両モデルで整合（0.58〜0.61、latent time の並びも合う）。
  - 胚盤葉上層の epiblast → posterior epiblast は両モデルで逆向き（−0.31〜−0.22）。
  - ほかは判断できない：epiblast → committed epiblast はモデルで向きが違う（0.20／−0.11）。CTB → STB・YS_2 → SYS は境界の細胞が 1・4。
- **CBDir は作り直した UMAP（3時点を統合していない）上の値なので参考扱い**。velocity を写す近傍のグラフと埋め込みが同じ前処理から作られ、
  著者の埋め込みでの値（GSE146736・GSE288441）と比べにくい。判断は ICVCoh（0.82〜0.91。埋め込みに写す前の velocity で測る）と、流線・latent time の図を合わせて行った。
- **unspliced の割合は 0.222**（練習のデータ 0.10〜0.18、GSE146736 0.080、GSE288441 0.050 より高い）。STB_like（0.78）と Epiblast_4（0.04）が外れている（理由の候補は10.3節。確かめていない）。
- **見直す余地**（今回はしない）：
  - 時点（Day4・6・8）で色分けした UMAP の図。Posterior_Epiblast_2 が2か所に分かれているのが時点の違いかを確かめる。
  - 3時点を統合した UMAP（著者と同じ Seurat の統合、または scanpy の統合の方法）の上で CBDir を測り直す。
  - 細胞型ごとの UMI・ミトコンドリアの割合・unspliced の割合の分布（STB_like・Epiblast_4 の外れ値の理由）。
- docs/status.tsv の GSE229578 の行を、この判定で更新した（scope・status・summary）。

## 13. 時間と費用・片付け（2026-11-28）

| run | 時間（run の実行） | 主なタスク | 費用 |
|---|---|---|---|
| velocity_batch（版7、GSE132188、確かめ） | 15分 | 動的モデル 1.9分（omics.c.4xlarge） | 0.05 USD |
| velocity_batch（版7、GSE229578） | 20分 | 動的モデル 2.3分（omics.c.4xlarge）、preprocess 1.4分（12,190 細胞） | 0.06 USD |

- 2026-11-26 の 9 run（約 1.41 USD）と star_index（約 1.13 USD）を合わせ、GSE229578 の計は**約 2.6 USD**（見積もり 3.6〜5.0 USD の内）。
- 片付け（2026-11-28、判定の後に実施。消す前に一覧を出し、消した後に 0 件になったことを確かめた）：
  - raw/sra/ の SRA 6 件（12.6 GB）と raw/fastq/ の FASTQ 12 本（25.1 GB）を消した（docs/architecture.md 11節）。datasets.yaml の該当の行に `s3_deleted: "2026-11-28"`。
  - ヒトの STAR のインデックス（29.7 GB、約 0.74 USD/月）を消した。references.yaml の `gencode_v32_grch38_10x2020a.star_index` に `s3_deleted` と作り直し方
    （star_index 版4、約 1.5 時間・約 1.1 USD。GENCODE の FASTA・GTF は S3 に残してある）。make_run_inputs.py fastq_counts は s3_deleted があると止まる。
  - 残したもの：GENCODE の FASTA・GTF（0.89 GB）、fastq_counts・fastq_compare の出力、まとめた h5ad（0.5 GB）、velocity_batch の出力（velocity の h5ad 0.93 GB など）、
    2026-11-26 の FAILED の velocity_batch の logs。run の出力は計 4.2 GB、GSE229578 の分の残りは計 約 5.6 GB（約 0.14 USD/月）。
