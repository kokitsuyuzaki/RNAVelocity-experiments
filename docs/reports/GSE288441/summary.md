# GSE288441（イソギンチャク成体の神経、MARS-seq、③）本番：SoxC の系列の velocity

- 状態：**解析完了**（2026-11-25）。論文との整合は**部分的に整合**（「12. 判定（2026-11-25）」）。
- 論文：Plessier F, Marlow H、Nat Commun 2026;17:2611（doi:10.1038/s41467-026-68802-9、https://pmc.ncbi.nlm.nih.gov/articles/PMC13003132/ ）。
  論文では RNA velocity をしていない（Slingshot、光変換による時間の記録）。
- 設定：`config/datasets.yaml` の GSE288441（`selected_main: true`）、参照は `config/references.yaml` の `janemvect1_1_kikgr_ercc`、
  ケミストリは `config/chemistries.yaml` の `mars_seq_reformatted`。
- run ID・所要時間の細部は作業記録を参照（リポジトリには書かない）。

**要点**
- 対象は SoxC>KikGR の 24 ライブラリ（28 run、spot 3.4 億、著者の細胞 3,451）。STARsolo は著者の pool ごとに流し（3試料）、細胞名を Well_ID にしてまとめた。
- 著者の細胞 3,451 は全て STARsolo の細胞セットにあり、全てアノテーションと対応した（欠け 0）。
- unspliced の割合は全体で **0.050（5.0%）**（pool ごとに 4.3〜6.4%）。GSE146736（著者の細胞で 8%）より低い。前処理の後に残った遺伝子は 1,035、velocity 遺伝子は 289〜300。
- 埋め込みとラベルは、著者の SoxC の細胞だけの Seurat オブジェクト（Zenodo、CC-BY-4.0）の UMAP とクラスタ（broad_cluster）を使った。
- CBDir（dynamical）：Progenitor → Developing cnidocytes **0.73**、Progenitor → Neural 1 0.37、Progenitor → Neural 2 0.48（caution）は正。
  Developing cnidocytes → Neural 4 は **−0.17**（caution・境界の細胞 13）。stochastic も符号は同じ（0.71・0.14・0.26・0.04）。
- 光変換の色（green の割合）と latent time の順位相関は、系列の5クラスタで **ρ = −0.40**（期待どおり負、ただし p = 0.50）、全13クラスタでは +0.32（p = 0.29）。
- 費用は11 run で約 2.4 USD（Run Analyzer の概算）。前日の star_index を足して約 2.5 USD。約4分の3（1.8 USD）が sra_to_fastq（小さい run ごとに 16 vCPU のインスタンス）。

## 1. 対象の範囲：SoxC>KikGR を選んだ（2026-11-24）

GEO の 84 ライブラリ（半分のプレート）・92 run は、レポーターごとに次のとおり（ENA の read_count・fastq_bytes。細胞数・クラスタは GEO のアノテーション）。

| レポーター | ライブラリ | run | spot | FASTQ | 著者の細胞 | Progenitor | Developing cnidocytes | Neural 4 | Neural 1・2・3 | 分泌系 |
|---|---|---|---|---|---|---|---|---|---|---|
| SoxC | 24 | 28 | 3.41 億 | 18.7 GB | 3,451 | 78 | 177 | 250 | 758 | 1,235 |
| Elav | 19 | 21 | 2.81 億 | 15.3 GB | 2,764 | 254 | 31 | 9 | 1,435 | 384 |
| FoxL2 | 41 | 43 | 6.33 億 | 35.0 GB | 6,137 | 589 | 113 | 229 | 2,473 | 1,054 |

（Neural 1・2・3 と分泌系〔Secretory、Secretory - Mucous cells〕は broad_cluster の合計。cluster_annotation の 45 クラスタから数えた）

理由
- SoxC は前駆細胞の目印で、論文は「SoxC+ の前駆が SoxC 陰性のニューロンと刺胞細胞を生む」としている（Fig. 3A）。前駆・刺胞細胞の発生途中と成熟・ニューロンがそろう。
- 大きさは Elav（15.3 GB）に次いで小さい。FoxL2 は約2倍。
- Elav は刺胞細胞の発生途中が 31・成熟（Neural 4）が 9 と少なく、刺胞細胞の系列を測れない。
- 弱み：SoxC の Progenitor は 78 細胞と少ない（Elav は 254）。前駆を起点にする遷移ペアは境界の細胞が少なくなりうる。
- 光変換の後の日数は 2日 614・4日 1,106・7日 1,731 細胞。全てを使う（日数では絞らない）。FACS の枠は全て「KikGR+ FACS sorting gate」。

## 2. リードの構成と細胞バーコード（2026-11-24）

fastq イメージ（sra-tools 3.4.1）を Mac で `docker run` し、NCBI から 28 run の先頭だけを読んだ（`vdb-dump -R 1 -C READ_TYPE,READ_LEN,SPOT_LEN`、
`fastq-dump -X 5000 --split-files`）。保存した FASTQ は作業用の一時ディレクトリだけ。照合は Mac で行った（5,000 本 × 28 run の文字列の照合。解析の計算ではない確認として。GSE146736 と同じ扱い）。

- リードの種類は2本とも BIOLOGICAL。1本目が mRNA（20 run は 66 bp、8 run は 42 bp）、2本目が 19 bp。ENA の FASTQ にも2本ある。
  42 bp の 8 run は、SB34 の E の4ライブラリと、O の4ライブラリの小さい再シーケンス（0.3〜1.5 百万 spot）。
- 2本目 = 細胞バーコード 11（ライブラリ 4 ＋ ウェル 7）＋ UMI 8（GEO の説明と論文の STARsolo の設定のとおり）。
- **どの run も1つのライブラリだけ**：2本目の先頭 4 塩基が、28 run とも先頭 5,000 spot の 100% で同じ。
- 著者の pool の表（`cellBarcodeToCellIdentifier_DemultiplexingPool*`）との一致（1塩基違いまで）：表のある 24 run で 90.8〜96.2%（完全一致 82〜91%）。
- ウェルの 7 塩基は、全ライブラリで共通の 192 通り。O の半分のプレートは奇数のウェル、E は偶数のウェルで、E の番号 = O の番号 + 1（表の全ライブラリで同じ対応）。

**表に無いライブラリ**：RP0762_O・RP0773_O・RP0777_O・RP0789_O（SoxC。著者の細胞 574）と、Elav・FoxL2 の4つ（RP0766_O・RP0770_O・RP0782_O・RP0796_O）は、
どの pool の表にも無い（再シーケンスしたライブラリ。SB34 の表の名前は「withResequencedLibraries」だが、入っているのは E の側だけ）。
- リードの先頭 4 塩基（100% 同じ）をライブラリの 4 塩基とし、O のウェルの 7 塩基の対応で 192 ウェルの表を作った（`scripts/gse288441_barcode_tables.py`）。
  RP0762_O = AGTC、RP0773_O = TGAT、RP0777_O = ACTT、RP0789_O = TTTC。
- 作った表との一致（1塩基違いまで）は 95.6%（完全一致 90.7%）で、著者の表のある run（93.0〜95.1%）と同じくらい。
- 著者の SoxC の 3,451 細胞は、全てバーコードが決まった。空のウェル（NegControl_NoCell）の細胞は無い。

**STARsolo の CB との対応：pool ごとに流す（3試料）と決めた**
- 細胞 ID（Well_ID、例：RP0762_W001）= プレート ＋ ウェル。CB（11 塩基）は pool の中でだけ一意で、pool の間では重なる。
  SoxC の中でも、ライブラリの 4 塩基 CGCC が RP0777_E（SB34）と RP0838_E（SB40）、ACTT が RP0777_O（作り直し）と RP0838_O（SB40）で同じ。
  まとめて1回の STARsolo にすると、この4ライブラリの細胞が混ざる。
- 著者も pool ごとに STARsolo を流している（GEO の説明）。
- 試料：SoxC_SB34（SB34 の4ライブラリ ＋ 作り直した O の4。12 run、ウェル 1,536、著者の細胞 1,128）、SoxC_SB40（10 ライブラリ、10 run、1,920、1,406）、
  SoxC_SB41（6 ライブラリ、6 run、1,152、917）。各試料の中で、バーコードと Well_ID は一意（スクリプトで確かめる）。
- ホワイトリスト（許可リスト）は試料ごと（SoxC のライブラリのウェルだけ。空のウェルも含む）。STARsolo の後に、`GSE288441_SoxC.barcode_to_well.tsv`
  （試料・バーコード → Well_ID）で著者の細胞 ID に直す。
- 別の案（1回にまとめ、バーコードの重なるライブラリを別に流す）は、組み方が複雑になるので採らなかった。

**STARsolo の設定**：著者（2.7.10b）の `--soloType CB_UMI_Simple --soloCBlen 11 --soloCBstart 1 --soloUMIstart 12 --soloUMIlen 8
--soloCBmatchWLtype 1MM --soloUMIdedup Exact` に、`--soloFeatures Gene GeneFull Velocyto` を足す（fastq_counts 版5。STAR は 2.7.11b）。
- バーコードのリードは SRA の2本目なので、datasets.yaml では `r1_read: 2`・`r2_read: 1`（fastq_counts の R1 = バーコードのリード）。
- 鎖の向き（`--soloStrand`）は著者の設定に無く、STAR の既定（Forward）と同じにした。run の「Reads Mapped to Gene: Unique Gene」が 0.30〜0.33 で、
  ゲノムに1か所でマップしたリード（0.36〜0.43）の大部分が遺伝子に入った（逆向きなら遺伝子に入るリードは少なくなる）ので、向きは合っていると見なした（6節）。
- 細胞の判定（CellRanger2.2）は参考で、細胞セットは著者の細胞（`fastq_input.samples[].cell_set`。docs/architecture.md 8節の13）。
  expected_cells は試料のウェルの数にした。

## 3. 参照（著者のゲノム jaNemVect1.1 ＋ KikGR ＋ ERCC）

- GEO の `GSE288441_genome_..._withERCCKikGRadded.fna.gz`（75 MB）と `..._gtf_...gtf.gz`（12 MB）を Mac で取得し、S3 の `references/janemvect1_1_kikgr_ercc/` に置いた（2026-11-24）。
  GEO に md5 が無いので、大きさを HTTP の Content-Length と照合し、sha256 をメタデータに入れた。
- 配列 140 本（染色体 15、断片 32、ERCC 92、KikGRwUTR）、計 269,502,175 bp。GTF は gene 38,856 行（protein_coding 19,231、tRNA 9,571、rRNA 4,063、lncRNA 3,258 など）。
  遺伝子名は RefSeq の LOC…。3' UTR の行は無い（exon に含まれる）。
- star_index（版3、gene_biotype で絞らない）：exon の行の gene_id 38,094 が expected_genes と一致。`--sjdbOverhang 65`（mRNA のリードの長い方 66 − 1）、
  `--genomeSAindexNbases 13`。run 全体 14分、genome_generate 3.7分（omics.r.2xlarge、メモリ最大 8.2 GiB）。見積もり 約 0.1 USD（1 USD 未満なので run した）。
- インデックスの tar（3.17 GB）を `references/star/janemvect1_1_kikgr_ercc_sjdb65/` に写し、CRC64NVME が run の出力と一致することを確かめた。
  run の出力の tar は、写しと照合した後に削除した（2026-11-25、受託者の判断）。
- starsolo のメモリは 32 GiB にした。run では omics.c.4xlarge で動き、メモリの最大は 6.2 GiB（6節）。
- 注：tRNA・rRNA も遺伝子として数える（著者と同じ）。velocity の遺伝子の選択では発現の多い rRNA が混ざりうる（推測）。


## 4. ラベルと埋め込み（2026-11-25 に著者の Seurat オブジェクトに替えた）

- GEO のアノテーション（`GSE288441_cell_metadata_GlobalKikGRclustering.txt.gz`、12,352 細胞。空白区切り・引用符付き）：
  Well_ID、Library_identifier、Reporter_line、Day_post_photoconversion、cluster_annotation（45）、broad_cluster（13）、reporter_color_status（green・orange・red・NA）など。
  クラスタは全 KikGR 細胞（3レポーター）で作ったもの。UMAP は無い。
- **著者の SoxC の Seurat オブジェクト**（受託者の判断で使う。2026-11-25）：Zenodo の記録 10.5281/zenodo.18225118（CC-BY-4.0）の zip（6.9 GB）から、
  `_SeuratObjects/02_SeuratObj_Subclustering_SoxCKikGRcellsonly_annot_Frozen.RDS`（888 MB）だけを HTTP の Range で取り出し、CRC32 と大きさを zip の目次と照合した。
  gzip にして S3 の `inputs/GSE288441/` に置き、seurat_labels（版1）で CSV にした（run 全体 7分、約 0.01 USD）。
  - 中身：Seurat v5.0.2、3,451 細胞（細胞名 = Well_ID。GEO の SoxC の細胞と1対1）、meta.data に current_clusters_annot（41）・broad_cluster（13）、reductions に umap・pca。
  - クラスタは SoxC の細胞だけで作り直したもの（subclustering）。UMAP も同じ解析のもの。
- **ラベル**：Seurat の broad_cluster（13）を使い、UMAP と同じ解析のクラスタにそろえた。GEO の broad_cluster は `global_broad_cluster` として残した。
  同じ名前のクラスタは大部分が一致（Progenitor 96 のうち 76、Developing cnidocytes 184 のうち 172、Neural 4 264 のうち 237、Neural 1 444 のうち 302）。
  Neural 2 は Seurat で 60、GEO で 149（GEO の Neural 2 のうち 68 は Seurat の Neural 1）。
- **細胞型アノテーションの CSV**：Seurat のクラスタ・UMAP と、GEO の光変換の色・ライブラリ・日数を Well_ID で合わせた（`scripts/gse288441_annotation.py`。日数は両方で一致）。
- **埋め込み**：著者の UMAP を primary にした（`from: obsm`）。作り直した UMAP は使わない。

| broad_cluster（Seurat） | 細胞 | green | orange | red | NA | green の割合（NA を除く） |
|---|---|---|---|---|---|---|
| Progenitor | 96 | 57 | 20 | 16 | 3 | 0.61 |
| Developing cnidocytes | 184 | 104 | 69 | 10 | 1 | 0.57 |
| Neural 4 | 264 | 27 | 48 | 188 | 1 | 0.10 |
| Neural 1 | 444 | 80 | 135 | 214 | 15 | 0.19 |
| Neural 2 | 60 | 15 | 2 | 43 | 0 | 0.25 |
| Neural 3 | 210 | 45 | 58 | 105 | 2 | 0.22 |
| Gastrodermis | 747 | 557 | 129 | 44 | 17 | 0.76 |
| Secretory | 910 | 313 | 285 | 280 | 32 | 0.36 |

## 5. 既知の分化方向と、光変換の色での確かめ

**expected_transitions**（label_column: broad_cluster。名前は Seurat と GEO で同じ）
- Progenitor → Developing cnidocytes（SoxC+ の前駆が刺胞細胞を生む。Fig. 3A）
- Developing cnidocytes → Neural 4（刺胞細胞の発生途中 → 成熟。caution：論文は Neural 4 を「Eag+ の成熟した刺胞細胞などを含む神経の細胞」としている）
- Progenitor → Neural 1（ペプチド作動性ニューロンは多能性の前駆から直接できる。abstract）
- Progenitor → Neural 2（caution：Neural 2 も Elav の低いペプチド作動性ニューロンだが、前駆から直接できるかは書いていない）
- 分泌細胞は入れない（論文は SoxC+ の前駆から分泌細胞ができるとは書いていない）。

**光変換の色**（論文 Fig. 1A）：day 0 に KikGR を赤に変える。green = day 0 の後に発現を始めた新しい細胞、red = day 0 に発現していて今は発現していない子孫、
orange = 発現が続いている細胞。前駆・発生途中で green が多く、成熟した側で red が多い（4節の表）。

**確かめ方（受託者の判断で案2だけ。2026-11-25）**：クラスタごとの green の割合（分母は green・orange・red。NA を除く）と、dynamical の latent time の
クラスタごとの中央値の Spearman の順位相関（`analysis.color_check`。velocity_batch の summarize で計算。負になるはず）。
系列（expected_transitions に出てくる5クラスタ）と、全クラスタ（参考。分母が 20 細胞以上）の2通り。
案1（系列の中で green と red の latent time を比べる）と案3（日数ごとの割合）はしていない。
- 注意：色はレポーター（SoxC）の発現の時期を表すもので、分化の段階そのものではない。orange はどちらとも言えない。
  色の閾値（FACS の枠）は論文に数値が無い。

## 6. run の結果（2026-11-25）

| 段階 | 中身 | 結果 |
|---|---|---|
| SRA の写し（copy_sra.sh） | 28 run、11.4 GB | 28 件ともコピー元の CRC64NVME と一致。size と CRC64NVME を datasets.yaml に記録 |
| sra_to_fastq（版2）× 2 | 66 bp の 20 run、42 bp の 8 run | 28 run ともリードの数 = spot 数、リードの長さも期待どおり。FASTQ 56 本（22.1 GB）を raw/fastq/ に写し、sha256・size・CRC64NVME を記録 |
| fastq_counts（版5）× 3 | pool ごと。1MM・Exact。starsolo 32 GiB | 3つとも COMPLETED（下の表） |
| fastq_compare（版5）× 3 | 細胞セットは著者の細胞（author_cells） | SB34 1,128・SB40 1,406・SB41 917（計 3,451）。全て raw のバーコードにあった |
| fastq_annotated_input（版3） | 3試料をまとめ、Well_ID に | 3,451 細胞・38,094 遺伝子。アノテーションの細胞の欠け 0。h5ad を `inputs/GSE288441_SoxC/` に写して sha256 を記録 |
| velocity_batch（版7） | 著者の UMAP、起点 Progenitor | stochastic・dynamical とも完了（8節） |

**STARsolo**（pool ごと）

| 項目 | SoxC_SB34 | SoxC_SB40 | SoxC_SB41 |
|---|---|---|---|
| リード（spot） | 137,257,380 | 111,596,829 | 92,123,349 |
| 正しいバーコードのリード（1MM） | 92.7% | 91.6% | 88.5% |
| ゲノムに1か所でマップ | 36.0% | 39.2% | 42.5% |
| 複数か所にマップ | 4.6% | 6.2% | 10.8% |
| 短すぎてマップされない | 18.3% | 26.9% | 23.5% |
| 遺伝子に1つだけ入ったリード（Gene） | 30.0% | 32.2% | 33.2% |
| 著者の細胞 | 1,128 | 1,406 | 917 |
| 著者の細胞の Gene の UMI（中央値） | 2,400 | 1,470 | 1,820 |
| STARsolo の判定（CellRanger2.2、参考） | 1,267 | 990 | 839 |

- マップの割合は低い（36〜43%）。「短すぎて」が 18〜27% あり、mRNA のリードにアダプターやポリ A が残っている可能性がある（推測。確かめていない）。
  著者のマップの割合は論文に書かれておらず、比べられない。
- バーコードの一致（88〜93%）は、run の前の 5,000 spot での確かめ（93〜96%）と同じくらい。

## 7. unspliced の割合（著者の細胞 3,451、STARsolo Velocyto）

- 全体：spliced 6,136,618、unspliced 324,087、ambiguous 54,397。**unspliced / (spliced + unspliced) = 0.050**。細胞ごとの中央値 0.053（四分位 0.040〜0.073）。
- pool ごと：SB34 0.047、SB40 0.043、SB41 0.064。
- 練習のデータ（0.10〜0.18）・GSE146736（著者の細胞で 0.080）より低い。

| broad_cluster | 細胞 | unspliced の割合 | 細胞ごとの中央値 |
|---|---|---|---|
| Progenitor | 96 | 0.038 | 0.037 |
| Developing cnidocytes | 184 | 0.047 | 0.048 |
| Neural 4 | 264 | 0.065 | 0.064 |
| Neural 1 | 444 | 0.055 | 0.055 |
| Neural 2 | 60 | 0.065 | 0.069 |
| Neural 3 | 210 | 0.058 | 0.063 |
| Neural 0 | 35 | 0.059 | 0.056 |
| Secretory | 910 | 0.048 | 0.060 |
| Secretory - Mucous cells | 291 | 0.054 | 0.054 |
| Gastrodermis | 747 | 0.047 | 0.045 |
| Epidermis | 90 | 0.048 | 0.045 |
| Muscle | 41 | 0.052 | 0.054 |
| Undetermined | 79 | 0.042 | 0.045 |

- 低い理由の候補（どれも確かめていない）：MARS-seq は 3' 端のリードで、mRNA のリードが 66・42 bp と短い。イントロンに落ちるリードが少ない。
  UMI の数が細胞あたり 1,500〜2,400（中央値）と少なく、unspliced の数そのものも少ない（細胞あたり平均 94）。

## 8. velocity（velocity_batch 版7、2026-11-25）

前処理：min_shared_counts 20 で 38,094 遺伝子 → **1,035 遺伝子**（HVG の 2,000 より少ないので全て残った）→ PCA 30・近傍 30（A と同じ条件）。
埋め込みは著者の SoxC の UMAP。latent time の起点は Progenitor（指定、96 細胞）。

| 項目 | stochastic | dynamical |
|---|---|---|
| velocity 遺伝子 | 289 | 300 |
| CBDir の平均（4ペア） | 0.287 | 0.354 |
| ICVCoh の平均（全13クラスタ） | 0.559 | 0.703 |

**CBDir（UMAP 上）**

| 遷移ペア（起点 → 終点） | stochastic | dynamical | 境界の細胞 | 印 |
|---|---|---|---|---|
| Progenitor → Developing cnidocytes | 0.708 | 0.735 | 26 | |
| Developing cnidocytes → Neural 4 | 0.041 | −0.167 | 13 | caution・境界が少ない |
| Progenitor → Neural 1 | 0.143 | 0.366 | 47 | |
| Progenitor → Neural 2 | 0.256 | 0.484 | 23 | caution |

- 「境界が少ない」は境界の細胞が 20 未満の遷移ペア（GSE146736 と同じ基準）。
- velocity 遺伝子が 300 前後と少ない（GSE146736 は 1,418〜1,738、プラナリアは 82〜143）。前処理で残る遺伝子が 1,035 と少ないため。

**ICVCoh（高次元）**

| クラスタ | stochastic | dynamical |
|---|---|---|
| Progenitor | 0.495 | 0.722 |
| Developing cnidocytes | 0.845 | 0.793 |
| Neural 4 | 0.598 | 0.747 |
| Neural 1 | 0.484 | 0.691 |
| Neural 2 | 0.523 | 0.693 |
| Neural 3 | 0.734 | 0.744 |
| 全クラスタの平均 | 0.559 | 0.703 |

- ICVCoh は練習 A の膵臓（0.79〜0.86）、GSE146736（0.80）より低い。特に stochastic の Progenitor・Neural 1（0.48〜0.50）。クラスタの中の向きのそろいが弱い。

**図**（著者の UMAP 上。色は scanpy の既定）

| 図 | ファイル |
|---|---|
| 流線（stochastic／dynamical） | `GSE288441_SoxC.stochastic.umap.stream.png`／`GSE288441_SoxC.dynamical.umap.stream.png` |
| 矢印（stochastic／dynamical） | `GSE288441_SoxC.stochastic.umap.arrow.png`／`GSE288441_SoxC.dynamical.umap.arrow.png` |
| latent time（dynamical、起点 Progenitor） | `GSE288441_SoxC.dynamical.umap.latent_time.png` |
| 指標（JSON） | `GSE288441_SoxC.metrics.json` |

**見たこと**（目で見たもの。クラスタの位置は細胞型アノテーションの CSV の UMAP の座標のクラスタごとの中央値で照らし合わせた）
- UMAP 上の位置：Progenitor は左の中ほど（−3.2, −1.5）。Developing cnidocytes は Progenitor から左上へ伸びる帯（中央値 −4.5, 2.1）と、上の端の小さな島。
  Neural 4 は上（−0.1, 6.1）、Neural 1 は中央（0.1, 1.2）、Neural 2 は左上（−2.0, 3.2）、Gastrodermis は左下、Secretory は中央から右に広がる。
- 流線：両モデルとも、Progenitor から Developing cnidocytes の帯に沿って上へ向かう太い流れがある（既知の向きと合う）。
  Neural 4 からは下（中央の Neural 1 の方）へ向かう流れが目立つ（成熟の側から外へ向かう向き）。Gastrodermis の中は下・右向きの流れ。
- latent time：Progenitor の付近が最も早い（起点に指定したため）。Developing cnidocytes の帯は中くらいから遅く、上の端の島は最も遅い（ほぼ 1）。
  Neural 4 は中くらい（中央値 0.44）で、Developing cnidocytes（0.69）より早い。Gastrodermis は遅い側（0.52）。

## 9. 光変換の色と latent time の順位相関（dynamical）

| クラスタ（系列） | green の割合 | latent time の中央値 |
|---|---|---|
| Progenitor | 0.61 | 0.10 |
| Developing cnidocytes | 0.57 | 0.69 |
| Neural 2 | 0.25 | 0.36 |
| Neural 1 | 0.19 | 0.39 |
| Neural 4 | 0.10 | 0.44 |

- 系列の5クラスタ：**Spearman ρ = −0.40（p = 0.50）**。符号は期待どおり負だが、5点で有意ではない。
  ずれの元は Developing cnidocytes：green が多い（新しい細胞が多い）のに latent time が遅い（0.69）。Developing cnidocytes を除く4点では ρ = −1（green が多いほど latent time が早い。期待どおり）。
- 全13クラスタ（参考）：ρ = +0.32（p = 0.29）。Gastrodermis（green 0.76、latent time 0.52）が系列の外で遅いことなどによる。
  latent time は系列の外のクラスタでは比べる意味が小さい（推測）ので、系列の値を主に見る。
- まとめ：前駆 → ニューロン（Neural 1・2・4）の向きは光変換の色と合う。刺胞細胞の発生途中（Developing cnidocytes）の latent time が遅すぎる点が、
  CBDir の Developing cnidocytes → Neural 4 の負と同じ向きの不一致になっている。

## 10. 論文・前例との比較

論文（Plessier・Marlow 2026）は velocity をしていない。比べるのは、論文が書いている系列の向き（Slingshot と光変換）と、今回の velocity の向き。

| 論文の系列 | 今回の結果 | 判断 |
|---|---|---|
| SoxC+ の前駆 → 刺胞細胞（Fig. 3A） | Progenitor → Developing cnidocytes は両モデルで正（0.71／0.73、境界 26）。流線も前駆から刺胞細胞の帯に沿う | **再現できた** |
| 前駆 → ペプチド作動性ニューロン（abstract） | Progenitor → Neural 1 は正（0.14／0.37、境界 47）。Neural 2 も正（0.26／0.48、caution）。光変換の色との順位も合う | **おおむね再現できた**（stochastic の Neural 1 は弱い） |
| 刺胞細胞の発生途中 → 成熟（abstract。Neural 4 を成熟した刺胞細胞を含むとみなした） | Developing cnidocytes → Neural 4 は dynamical で負（−0.17）、stochastic でほぼ 0（0.04）。境界 13。latent time も発生途中の方が遅い | **不一致**（境界が少なく、caution の遷移ペア） |
| 光変換の色（新しい細胞 = green が前駆・発生途中に多い） | 系列の5クラスタで ρ = −0.40（p = 0.50） | **判断できない**（向きは合うが有意でない） |

**不一致・判断できない理由の候補**（断定しない）
1. **Neural 4 の中身**：論文は Neural 4 を「Eag+ の成熟した刺胞細胞などを含む神経の細胞」としている。成熟した刺胞細胞以外の細胞が多ければ、
   Developing cnidocytes との境界の向きは刺胞細胞の成熟を表さない。UMAP 上でも Developing cnidocytes の帯と Neural 4 は離れており、境界の細胞は 13 と少ない。
2. **unspliced が少ない（5.0%）・遺伝子が少ない**：前処理で残る遺伝子が 1,035、velocity 遺伝子が 300 前後で、MARS-seq のリードの深さ（細胞あたり UMI 1,500〜2,400）が効いている可能性。
   ICVCoh も 0.56〜0.70 と低い。
3. **刺胞細胞の発生途中の latent time が遅い**：刺胞細胞は大きな刺胞を作る間、多くの遺伝子が強く発現する（推測）。発現の多い遺伝子に
   引っぱられて、dynamical の時間が「遅い」側に置かれた可能性。上の端の島（Developing cnidocytes の一部）が latent time ほぼ 1。
4. **起点の指定**：latent time の起点を Progenitor（96 細胞）に指定した。指定は事前の情報として使われるだけで、時間は遺伝子ごとの当てはめでほぼ決まる（docs/methods.md）。
5. **色の意味**：green は SoxC の発現を始めた時期を表すもので、分化の段階そのものではない。Gastrodermis のように系列の外でも green が多い。

**前例**
- このデータ（GSE288441）で RNA velocity をした前例は、調査（docs/survey/production_candidates.md）では見つけていない（**判断できない**）。
- unspliced が少ないデータで系列の一部の向きが合わない点は、GSE146736（約8%、late → mature が逆向き）やホヤ（約6%）と似ている。ただし、生物種・方法が違うので、原因が同じとは言えない。
- 練習との比較：膵臓（A・B）の CBDir の平均は 0.46〜0.54。今回の前駆 → 刺胞細胞（0.71〜0.73）は高く、系列全体の平均（0.29〜0.35）は低い。

## 11. 時間と費用（2026-11-25。Run Analyzer〔aws-healthomics-tools 0.15.0〕の概算）

| run | 時間（run の実行） | 主なタスク | 費用 |
|---|---|---|---|
| seurat_labels（版1） | 7分 | extract_labels 0.5分（omics.r.2xlarge、最大 2.4 GiB） | 0.01 USD |
| sra_to_fastq（版2）66 bp | 12分 | fasterq_dump 20 タスク 計 86分（omics.c.4xlarge、最大 3.3 GiB） | 1.58 USD |
| sra_to_fastq（版2）42 bp | 9分 | fasterq_dump 8 タスク 計 10分 | 0.23 USD |
| fastq_counts（版5）× 3 | 14〜19分 | starsolo 7〜10分（omics.c.4xlarge、最大 6.2 GiB） | 計 0.51 USD |
| fastq_compare（版5）× 3 | 各 9分 | to_anndata・qc 各 0.3分 | 計 0.02 USD |
| fastq_annotated_input（版3） | 5分 | 0.3分（最大 0.7 GiB） | 0.003 USD |
| velocity_batch（版7） | 16分 | 動的モデル 0.9分（omics.c.4xlarge） | 0.04 USD |
| **計（11 run）** | 18:21〜20:08（並行あり） | | **約 2.4 USD** |

- 前日の star_index（約 0.1 USD）を足すと約 2.5 USD。見積もり（1.8〜2.4 USD）の上の端。
- **sra_to_fastq が 1.8 USD（76%）**：小さい run（リード 0.3〜3 千万）ごとに 16 vCPU・32 GiB のインスタンスを1つずつ使い、各 3〜5分かかった。
  メモリの最大は 3.3 GiB。**直した**（2026-11-25、sra_to_fastq 版3。spot 数 5 千万未満の run は 4 vCPU・8 GiB。docs/architecture.md 12節の18）。
- starsolo の 32 GiB は十分だった（最大 6.2 GiB）。
- 保存料：SRA 11.4 GB、FASTQ 22.1 GB（raw/fastq/）＋ 22.1 GB（sra_to_fastq の run の出力）、Seurat の rds.gz 0.89 GB、STAR のインデックス 3.17 GB。計 約 60 GB（約 1.5 USD/月）。

## 12. 判定（2026-11-25）

**基準をそろえた（2026-12-09）**：報告書（docs/report/report.md）3.4 節の基準を当てはめた。判断に使う遷移ペアは、論文の本文・図に向きの根拠があり、caution が無く、境界の細胞が 20 以上の遷移ペア。下の判定の日付と、判定のときの文面は変えない。
- 判断に使う遷移ペア：Progenitor → Developing cnidocytes（境界 26）と Progenitor → Neural 1（境界 47）。どちらも両モデルで正。
- ただし、判断に使わない刺胞細胞の成熟の側に不一致（Developing cnidocytes → Neural 4 の負と、latent time で発生途中が成熟より遅いこと。9節・10節）があり、他の結果との矛盾とみなした（2026-12-09 受託者判断）。
- 整合の判定：**部分的に整合**（変わらない）。

受託者の判定（2026-11-25）：
- **状態：解析完了**。FASTQ から velocity まで通り、既知の方向・光変換の色との整合を数値と図で確かめた。
- **論文との整合：部分的に整合**。
  - 前駆 → 刺胞細胞（Progenitor → Developing cnidocytes）は両モデルで整合（CBDir 0.71〜0.73）。
  - 前駆 → ペプチド作動性ニューロン（Neural 1・2）は正（0.14〜0.48）。Neural 2 は caution。
  - 刺胞細胞の発生途中 → 成熟（Developing cnidocytes → Neural 4）は逆向きかほぼ 0（−0.17〜0.04。境界の細胞が 13 と少なく、caution）。
  - 光変換の色との順位相関は系列で負（ρ = −0.40）だが有意でなく、判断できない。
- **unspliced の割合は著者の細胞で 0.050（5.0%）**。練習のデータ（0.10〜0.18）・GSE146736（0.080）より低い（7節）。
- **velocity 遺伝子は 289（stochastic）・300（dynamical）と少ない**。min_shared_counts 20 の後に残る遺伝子が 1,035 しかなく、HVG（2,000）より少ない（8節）。
  GSE146736（1,418〜1,738）の約5分の1。
- **MARS-seq（3' 端寄りのリード）の影響の候補**（どれも確かめていない。生物種の違いだけで原因を断定しない）：
  1. リードが転写産物の 3' 端に集まるため、イントロンに落ちるリード（unspliced）が少ない。10x 3' も 3' 端寄りだが、MARS-seq は mRNA のリードが 66・42 bp と短く、
     イントロンとエキソンの境目をまたぐリードも少ない。
  2. 細胞あたりの UMI が 1,500〜2,400（中央値）と少なく、unspliced の数そのものが細胞あたり平均 94 と少ない。spliced と unspliced の両方で
     20 以上の数がある遺伝子が限られ、前処理で遺伝子が減った。
  3. マップの割合が 36〜43% と低く、「短すぎて」が 18〜27%（アダプターやポリ A の残りの可能性。6節）。リードの数のわりに使える数が少ない。
  4. 著者のゲノムのアノテーション（jaNemVect1.1）の 3' UTR の長さ・遺伝子の端の正確さ。3' UTR が短くアノテーションされていると、3' 端のリードがイントロンや遺伝子の外に落ちる（推測）。
- docs/status.tsv の GSE288441 の行を、この判定で更新した（scope・status・summary）。
- 測り直す余地（今回はしない）：Neural 4 の中の成熟した刺胞細胞（細かいクラスタ）だけを終点にする遷移ペア、光変換の色の案1・3。
  sra_to_fastq の資源は版3で入力の大きさに合わせた（11節）。

## 13. 片付け（2026-11-25 に実施。消す前に一覧を出し、消した後に確かめた）

| もの | 大きさ | 結果 | 理由 |
|---|---|---|---|
| SRA の写し（raw/sra/ の 28 件） | 11.4 GB | **削除した**（2026-11-25。datasets.yaml に s3_deleted） | FASTQ を照合した。copy_sra.sh で写し直せる（約5分） |
| FASTQ（raw/fastq/ の 56 本） | 22.1 GB | **削除した**（同上） | docs/architecture.md 11節の決まり |
| sra_to_fastq の run の出力の FASTQ（2 run、56 本） | 22.1 GB | **削除した**（read_stats/ は残した。ログは CloudWatch） | 同じ。raw/fastq/ と同じ名前・大きさであることを確かめてから消した |
| 手元（Mac の作業用の一時ディレクトリ）の取り出した RDS | 1.7 GB | **削除した** | S3 に gzip（sha256 を照合済み）がある |
| fastq_counts の出力（Solo.out の tar.gz ほか） | 計 0.10 GB | 残す | 細胞セットを変えてやり直すときの元 |
| fastq_compare・fastq_annotated_input・velocity_batch の出力 | 計 0.21 GB | 残す | 報告の元 |
| Seurat の rds.gz（inputs/GSE288441/） | 0.89 GB、約 0.02 USD/月 | 残す（ラベルの元） | 取り出し直すと Zenodo から 0.9 GB の取得が要る |
| STAR のインデックス（references/star/） | 3.17 GB、約 0.08 USD/月 | 残す（GSE288441 のやり直しに要る）。案件の終わりに消す | star_index で作り直せる（約14分・約 0.1 USD） |

- 消した後、raw/sra/・raw/fastq/ の 28 run の下にオブジェクトが残っていないこと、run の出力に read_stats だけが残ることを確かめた（バケットは版管理なし）。
- やり直すときは copy_sra.sh → sra_to_fastq（版3、約 1 USD 未満の見込み）→ datasets.yaml の sha256・size・CRC64NVME を照合して s3_deleted を消す。
