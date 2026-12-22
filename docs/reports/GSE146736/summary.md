# GSE146736（マンソン住血吸虫の成体、④）本番：Female 3 の FASTQ からの velocity

- 状態：**解析完了**（2026-11-24）。論文との整合は**部分的に整合**（「13. 判定（2026-11-24）」）。
- 論文：Wendt G ほか、Science 2020;369:1644（doi:10.1126/science.abb7709、https://pmc.ncbi.nlm.nih.gov/articles/PMC7875187/ ）。論文では RNA velocity をしていない。
- 設定：`config/datasets.yaml` の GSE146736（`selected_main: true`）、参照は `config/references.yaml` の `wbps19_smansoni`。
- 細胞セット：著者の Female 3 の 7,037 細胞（`fastq_input.cell_set`。docs/architecture.md 8節の13。8節）。
- run ID・所要時間は作業記録を参照（リポジトリには書かない）。
- このフォルダの図・JSON は run の出力の写し（コンテナの URI のレジストリは `<ECR_REGISTRY>` に置き換えた）。

**結果の要点**
- STARsolo：Reads With Valid Barcodes 97.7%、ゲノムに一意 75.6%、遺伝子に一意 65.9%。UMI の数え方は著者と合う（細胞ごとの UMI 数の比の中央値 1.01）。
- 細胞の判定（CellRanger2.2）に著者の細胞は 21〜47% しか入らず、著者の 7,037 細胞をそのまま使った。
- unspliced の割合は 0.080（細胞ごとの中央値 0.077）。練習のデータ（0.10〜0.18）より低い。
- velocity 遺伝子は 1,738（stochastic）・1,418（dynamical）。
- 卵黄腺の系列の前半3ペア（S1 → S1 progeny → early → late vitellocytes）は、両モデルとも CBDir が正（0.40〜0.76）。late → mature は負（−0.20〜−0.22）。
- 外皮の系列は境界の細胞が 0〜4 で測れない。腸（gut 17 細胞）は参考扱い。

## 1. 試料の選択

**Female 3（GSM4405006。SRR11281996〜SRR11281999 の4レーン、spot 計 433,497,491）を選んだ。**

| 試料（GEO の名前） | 段階 | GSM | run（レーン） | spot の計 |
|---|---|---|---|---|
| Male 1〜3 | 成体の雄 | GSM4405010〜12 | 各4 | 約 2.1億〜6.2億 |
| Female 1 | 成熟した雌 | GSM4405004 | 4 | 475,459,622 |
| Female 2 | 成熟した雌 | GSM4405005 | 4 | 494,618,570 |
| **Female 3** | **成熟した雌** | **GSM4405006** | **4** | **433,497,491** |
| IM1〜3 | 未成熟（未交配）の雌 | GSM4405007〜09 | 各4 | 約 1.9億〜4.3億 |

（spot の数は ENA の filereport の read_count。2026-11-21 に取得したもの）

理由（rds のクラスタの細胞数を見る前に、論文の記述で選んだ）
- 指定の系列のうち、**卵黄腺（卵黄腺の幹細胞 → 卵黄細胞）は成熟した雌にしか無い**。論文：雌の生殖器官（卵巣・卵黄腺）の成熟には雄との接触が要る
  （"sexual maturation of the female worm's reproductive organs, including the ovary and vitellaria, requires sustained physical contact with the male worm"）。
  雄にも卵黄細胞に似た細胞がわずかにある（"a low frequency of vitellocyte-like cells in males"）が、系列はそろわない見込み。
- neoblast → 外皮（tegument）、eled+ neoblasts → 腸（gut）は、雄・雌の両方にある（論文の Fig. 1・3。性による違いは主に生殖系）。
- 成熟した雌の3試料のうち、spot 数が最も小さい Female 3 にした（計算の時間と費用を抑える。1試料の細胞数は、全体 43,642 細胞 ÷ 9試料で平均 約4,800 と推測）。
- 雄（Male 1・2 は spot 約 2.1億で小さい）は卵黄腺の系列が無いので選ばなかった。
- 未確認：Female 3 の細胞数と、各クラスタ（特に S1・卵黄細胞・eled+ neoblasts・gut）の細胞数。ラベルの取り出し（seurat_labels）の後に確かめ、
  少なすぎる系列があれば、試料を変えるか（Female 1・2）、遷移ペア（expected_transitions）を減らす。

## 2. SRA のリードの構成（先頭 5,000 spot、2026-11-21）

fastq イメージ（sra-tools 3.4.1）を Mac で `docker run` し、NCBI から4 run の先頭だけを読んだ（`vdb-dump -R 1-3 -C READ_TYPE,READ_LEN,SPOT_LEN`、
`vdb-dump --info`、`fastq-dump -X 5000 --split-files`）。保存した FASTQ は作業用の一時ディレクトリだけ（リポジトリ・S3 には置かない）。

| run | spot（SRA） | リードの種類 | リードの長さ | 先頭 5,000 spot の長さ | レーン（リードの名前） |
|---|---|---|---|---|---|
| SRR11281996 | 109,205,165 | TECHNICAL, TECHNICAL, BIOLOGICAL | 8, 26, 58 | 全て 8・26・58 | 1 |
| SRR11281997 | 109,198,232 | 同上 | 8, 26, 58 | 同上 | 2 |
| SRR11281998 | 108,452,481 | 同上 | 8, 26, 58 | 同上 | 3 |
| SRR11281999 | 106,641,613 | 同上 | 8, 26, 58 | 同上 | 4 |

- spot の数は ENA の read_count と一致した。4 run とも同じフローセル（H2L7TBGXB）の1〜4レーン。登録のローダは `fastq-load.py`。
- 1本目（8 bp）は I1（試料のインデックス。先頭 5,000 spot の 97.7% が `CCCAATAG`。SRR11281996）、2本目（26 bp）が R1、3本目（58 bp）が R2（cDNA）と判断した。
- **R1・I1 は technical として登録されている**。ENA の FASTQ（base_count / read_count = 58）には R2 しか無い。`fasterq-dump --include-technical` で取る
  （sra_to_fastq 版2で、r1_read = 2、r2_read = 3。I1 は消す）。
- GEO の試料の説明は「8bp index, 28bp barcode, 58bp insert」だが、SRA の R1 は 26 bp。
- **ケミストリは 10x v3 と判断した（2026-11-23）**。R1 の先頭16塩基（各 run の先頭 5,000 spot）を Cell Ranger 10.1.0 のホワイトリスト（許可リスト）と照合した結果：

| run | 10x v2（737K-august-2016） | 10x v3（3M-february-2018_TRU）完全一致 | v3、1塩基違いまで |
|---|---|---|---|
| SRR11281996 | 1.5% | 91.4% | 97.7% |
| SRR11281997 | 1.5% | 95.9% | 97.8% |
| SRR11281998 | 1.2% | 94.4% | 97.7% |
| SRR11281999 | 1.5% | 92.1% | 97.4% |

  - 10x v1（737K-april-2014_rc）とは 0 件、v3 の新しいリスト（3M-3pgex-may-2023_TRU）とは 0.4%。逆相補ではどれも 0.1% 未満。
  - v3 の R1 は 28 bp（バーコード 16 ＋ UMI 12）で、GEO の説明の 28 bp と合う。SRA の 26 bp は、登録の前に R1 を 26 bp に切ったものと推測した。
    UMI は先頭の10塩基だけを使う（`config/chemistries.yaml` の `10x_v3_r1_26`。UMI の種類が 4^12 から 4^10 に減るので、
    同じ細胞・遺伝子の別の分子を1つと数える割合がわずかに増える）。
  - 調査（docs/survey/production_candidates.md）では R1 26 bp から v2 としていたが、誤りだった。
- **制約：SRA の R1 は 26 bp に切られていて、UMI は12塩基のうち先頭の10塩基しか使えない。** UMI の種類が 4^12（約1,680万）から 4^10（約105万）に減り、
  同じ細胞・同じ遺伝子の別の分子が同じ UMI になって1つと数えられる（数え落とす）割合が増える。発現の多い遺伝子ほど影響が大きい（推測。量は未確認）。
  spliced・unspliced の両方に同じようにかかるので、比への影響は小さいと見込む（推測）。元の 28 bp の R1 は公開データに無いので、直せない。
  - 照合は Mac で行った（ホワイトリスト 12〜63 MB と 5,000 本 × 4 run の文字列の照合。解析の計算ではない確認として）。

## 3. 参照（WormBase ParaSite WBPS19、SM_V10）

- ゲノム：`schistosoma_mansoni.PRJEA36577.WBPS19.genomic.fa.gz`（116,797,085 バイト）。配列 10 本（SM_V10_1〜7、Z、WSR、MITO）、計 391,422,299 bp。
- GTF：`schistosoma_mansoni.PRJEA36577.WBPS19.canonical_geneset.gtf.gz`（3,228,084 バイト）。gene 9,920（protein_coding 9,896、pseudogene 24）、
  transcript 10,960、exon 88,812、UTR あり。gene_name の属性は無い（遺伝子名の列も Smp_…）。
- どちらも WBPS19 の CHECKSUMS（md5）と一致した（2026-11-21。Mac に取得）。sha256 は references.yaml。2026-11-23 に S3 に置き、大きさと x-amz-meta-sha256 を照合した。STAR のインデックス（sjdbOverhang 57、genomeSAindexNbases 13）も 2026-11-23 に作った（6節）。
- STAR：GTF は絞らない（star_index 版3）、`--sjdbOverhang 57`（R2 58 − 1）、`--genomeSAindexNbases 13`（min(14, log2(391,422,299)/2 − 1) = 13.27 → 13）。
- 論文は v7 のゲノム。v7 と v10 の遺伝子 ID の違いは未確認（細胞のバーコードでラベルを対応づけるので、ラベルには影響しない見込み）。

## 4. ラベル（クラスタ名）と既知の分化方向

- GEO の補足ファイル `GSE146736_adult_scseq_clusters.xlsx`（1.5 MB。マーカーの表）の `cluster` 列に、68 クラスタの名前があった（2026-11-21 に列名とクラスタ名だけを確かめた）。
  関係するもの：`neoblast`、`neoblast progeny`、`eled+ neoblasts`、`dmrt1+ neoblasts`、`early tsp-2+`、`tegument 1`・`tegument 2`、`gut`、
  `S1`、`S1 progeny`、`early vitellocytes`・`late vitellocytes`・`mature vitellocytes`、外皮の前駆の候補（`egc+`・`meg-1+`・`sm13+`・`zfp-1-1+`・`prom2+`・`hes2+`）。
- 著者の Seurat の rds（`GSE146736_adult_scseq_seurat.rds.gz`、3,755,975,058 バイト）から、seurat_labels（版1）でラベルの CSV を取り出した（2026-11-23）。
  - rds：Seurat 3.0.0.9000 の `Seurat` クラス、43,642 細胞、assay は RNA・integrated（active は integrated）、reductions は pca（100次元）・umap（2次元）。
  - active.ident の68個の名前は、xlsx の名前と全て一致した。expected_transitions の11個の名前もすべて active.ident にある。
  - meta.data：orig.ident（9試料）、run、Group（Female・IM・Male）、nCount_RNA など。細胞 ID は `<バーコード16文字>_<試料の番号>`（9試料で 1〜9）。
  - Female 3（orig.ident `Female_3`、細胞 ID の末尾 `_3`）：**7,037 細胞**（論文の9試料で3番目に多い）。バーコードの重複は無い。UMAP の座標は全細胞にある。
  - 試料ごとの細胞数：Female_1 1,714、Female_2 4,764、Female_3 7,037、IM1 2,093、IM2 2,395、IM3 9,597、Male1 2,288、Male2 2,728、Male3 11,026。
  - Female 3 の、方向を見るクラスタの細胞数：neoblast 375、early tsp-2+ 64、tegument 1 234、tegument 2 11、eled+ neoblasts 103、gut 17、
    S1 136、S1 progeny 107、early vitellocytes 47、late vitellocytes 68、mature vitellocytes 22。**tegument 2（11）と gut（17）は少なく**、
    この2つを終点とする遷移ペアの判定は不安定になりうる（推測）。
- 決めた値（`datasets.yaml`）：`expected_cells: 14000`（7,037 の約2倍）、`sample_filter: ["orig.ident=Female_3"]`、
  `cell_id_regex: "^(?P<barcode>[ACGT]{16})_3$"`（末尾の _3 まで照合する）。
- Female 3 の SRA（GSM4405006）と rds の `Female_3` が同じ試料かは、GEO の試料名（Female 3）と番号の順から判断した。
  STARsolo の細胞のバーコードとの重なりで、fastq_annotated_input の段階で確かめる（重なりが少なければ止まる。`max_missing_fraction` 0.05）。
- expected_transitions（`datasets.yaml`。label_column は `active_ident`）

| 遷移ペア | 出典・根拠 |
|---|---|
| neoblast → early tsp-2+ | 論文：外皮の前駆を示すクラスタが8つ（Fig. 1・S2）。tsp-2 は外皮の前駆の目印（Wendt 2018 eLife）。8つのうち early tsp-2+ を代表にした（推測。caution） |
| early tsp-2+ → tegument 1、→ tegument 2 | 同上（推測） |
| eled+ neoblasts → gut | 論文：「eled+ neoblasts から gut への細胞の道筋」（Fig. 3・S12）。起点を neoblast ではなく eled+ neoblasts にした |
| S1 → S1 progeny → early vitellocytes → late vitellocytes → mature vitellocytes | 論文：卵黄腺の「幹細胞から成熟した組織への系列」（Fig. 2）。S1 を卵黄腺の幹細胞とみなした（Wang & Collins 2016 の目印。推測。caution） |

## 5. 足したワークフローの機能（docs/survey/production_candidates.md 4.2節の 1・3・4）

- 3（複数の run）：sra_to_fastq 版2（run ごとに scatter。リードの並び `read_lengths`・`r1_read`・`r2_read`）、fastq_counts 版3（`--readFilesIn` にカンマ区切り）。
- 4（GTF を絞らない）：star_index 版3（`filter_biotypes = false`。遺伝子数は exon の行の gene_id の種類の数で照合）。
- 1（本番の velocity の入力）：fastq_compare 版3（公開 h5ad を省ける）、fastq_annotated_input 版1（細胞型アノテーションの CSV のラベル・埋め込みを、
  正規表現で取り出した16文字のバーコードで付ける。X = spliced）、seurat_labels 版1（rds → 細胞型アノテーションの CSV。seuratobject イメージ）、`make_run_inputs.py velocity_batch --main`。
- どれも合成データのテストで WDL のコマンドを最後まで通した（GSE146736 と同じ3本のリードの SRA、2レーンの FASTQ、絞らない GTF、Seurat の形の細胞型アノテーションの CSV、合成の Seurat の rds）。
  動作の確認は GSE146736 の最初の run で兼ねる。

## 6. run の見積もりと実績

練習 B の実績（docs/reports/GSE132188/practiceB/summary.md の「振り返り」）を、spot 数・リードの長さ・ゲノムの大きさで比べた推測。
単価は練習 B の計算（omics.c.4xlarge 約 1.1 USD/時、omics.r.4xlarge 約 1.6 USD/時、omics.r.2xlarge 約 0.8 USD/時）から逆算したもので、未確認。

| 段階 | 中身 | 時間（run 全体） | 費用 |
|---|---|---|---|
| 参照のアップロード（済、2026-11-23） | ゲノム・GTF（計 120 MB）と 10x v3 のホワイトリスト（63 MB）を Mac から S3 へ | 1分未満 | 保存料 約 0.005 USD/月 |
| rds のアップロード（済、2026-11-23） | GEO → Mac → S3（3.76 GB。GEO が 403 を返して2回やり直した） | 取得 約1分＋アップロード 約2分 | 保存料 約 0.09 USD/月 |
| star_index（版3。**済、2026-11-23**） | 391 Mb のゲノム。genome_generate は omics.r.2xlarge | 実績：run 全体 14分、genome_generate 4.5分（メモリ最大 11.2 GiB） | 実績から 約 0.1 USD（推測。インデックスの保存料 約 0.1 USD/月） |
| seurat_labels（版1。**済、2026-11-23**） | rds.gz 3.5 GiB の展開と readRDS。omics.r.2xlarge | 実績：run 全体 9分、タスク 1.3分（展開 16秒・取り出し 43秒、メモリ最大 5.0 GiB） | 実績から 約 0.02 USD（推測） |
| SRA の写し（copy_sra.sh。**済、2026-11-23**） | 4 run、計 24.2 GB（S3→S3、us-east-1 → 東京） | 実績：13分（各 3〜4分） | 0〜0.48 USD（転送料。コピー元の所有者が払う見込み）。FASTQ にした後に消したので保存料はわずか |
| sra_to_fastq（版2。**済、2026-11-23**） | 4 run を並行（各 約1.1億 spot） | 実績：run 全体 27分、タスク 12〜16分（計 56.5分、CPU 最大 15.4・メモリ最大 9.9 GiB・作業領域 最大 約 75 GB） | 実績から 約 1.0〜1.1 USD（推測） |
| fastq_counts（版3。**済、2026-11-23**） | 4.3億 リード（R2 58 bp）、小さいゲノム。starsolo は omics.m.4xlarge | 実績：run 全体 64分、starsolo 52分（CPU 最大 14.6・メモリ最大 23.6 GiB）、cell_filter 1.3分 | Run Analyzer の概算 約 1.13 USD |
| fastq_compare（版3。**済、2026-11-23**） | to_anndata・qc（公開 h5ad 無し。細胞セットは expected_3000・expected_14000） | 実績：run 全体 13分 | 約 0.01〜0.03 USD |
| fastq_compare（版4。**済、2026-11-24**） | 細胞セットを著者の細胞（author_cells）にしてやり直し | 実績：run 全体 14分（to_anndata 2.4分、メモリ最大 2.9 GiB） | Run Analyzer の概算 約 0.01 USD |
| fastq_annotated_input（版1。**済、2026-11-24**） | アノテーションを付けた入力 | 実績：run 全体 8.5分（タスク 35秒） | 0.01 USD 未満 |
| velocity_batch（版7。**済、2026-11-24**） | 7,037 細胞・9,920 遺伝子 | 実績：run 全体 19分（動的モデル 3.9分、omics.c.4xlarge） | Run Analyzer の概算 約 0.09 USD |
| **計（実績）** | | **run の合計 約 3時間**（待ち時間を含む。SRA の写し・star_index から velocity_batch まで） | **約 2.4 USD**（推測。保存料・転送料を除く） |

- 手作業（入力の確認・照合・記録）は 1件あたり半日程度を見込む（推測）。
- FASTQ（R1 + R2。gz で計 31.6 GB。見込みの 15〜20 GB より大きかった）は、11節の決まりどおり、解析が終わって判定したら消す。


## 7. STARsolo の集計（fastq_counts 版3、2026-11-23）

| 項目（Gene の Summary.csv） | 値 |
|---|---|
| リードの数 | 433,497,491（4レーン） |
| Reads With Valid Barcodes | 0.977 |
| Q30（CB+UMI／cDNA） | 0.972／0.873 |
| Sequencing Saturation | 0.645 |
| ゲノムに割り当て（一意＋複数／一意） | 0.873／0.756 |
| 遺伝子に一意に割り当て | 0.659（GeneFull 0.703） |
| 推定細胞数（STARsolo の既定 CellRanger2.2 3000 0.99 10） | 2,196（GeneFull 2,316） |
| 細胞に入った一意のリードの割合 | 0.382 |
| 細胞あたり UMI・遺伝子の中央値（上の 2,196 細胞） | 12,018・3,271 |
| 検出された遺伝子 | 9,265（参照 9,920） |

- Log.final.out：一意 75.62%、複数 11.70%、多すぎる座位 3.58%、短すぎて割り当てなし 6.90%、その他 2.19%、塩基あたりの不一致 0.46%、平均の割り当て長 57.75（R2 58 bp）。
- 細胞に入ったリードの割合が 0.38 と低いのは、STARsolo の判定が著者より厳しく（8節）、著者の細胞の多くを「細胞外」と数えたためと考えられる（推測）。

## 8. 細胞の対応：著者の細胞セットを使った（2026-11-24 受託者判断）

| 細胞セット | 細胞数 | 著者の Female 3（7,037）のうち入った数 | UMI の下限 |
|---|---|---|---|
| STARsolo の filtered（想定 3,000） | 2,196 | 1,492（21%） | 7,293 |
| cell_filter（想定 14,000） | 4,531 | 3,295（47%。重ならない割合 53%） | 3,787 |
| **著者の細胞（author_cells、fastq_compare 版4）** | **7,037** | **7,037（100%）** | 1,446 |

- 著者の 7,037 細胞は、すべてのバーコードが STARsolo の raw の行列にあった。細胞ごとの Gene の UMI 数は著者の nCount_RNA とほぼ同じ（比の中央値 1.01）。数え方は合っていて、違うのは細胞の判定だけと判断した。
- 著者の細胞の UMI 数（Gene）は、最小 1,446・中央値 3,549・最大 21,494。STARsolo の判定の細胞（中央値 12,018）よりかなり少ない。著者は少ない細胞まで拾っている。著者の判定の方法（Cell Ranger の版など）は論文で確かめていない。
- STARsolo の細胞セットにあって著者に無い細胞は、704（filtered）・1,236（cell_filter）。著者の品質の絞り込み（percent.mt など）で除いた細胞かもしれない（推測。確かめていない）。
- cell_filter の遷移ペアで進めると、系列の細胞が半分ほどに減っていた（neoblast 127/375、tegument 1 123/234、late vitellocytes 47/68 などが落ちる）。そのため、著者の細胞セットを使うことにした（docs/architecture.md 8節の13）。
- fastq_annotated_input：アノテーションの 7,037 細胞がすべて対応した（重ならない細胞 0）。h5ad は 7,037 細胞 × 9,920 遺伝子、X = spliced。

## 9. unspliced の割合

| 細胞セット | u/(s+u)（全体） | 細胞ごとの中央値 | spliced／unspliced／ambiguous（合計に占める割合） |
|---|---|---|---|
| STARsolo の filtered（2,196） | 0.053 | 0.052 | 94.2%／5.3%／0.5% |
| cell_filter（4,531） | 0.061 | 0.060 | 93.4%／6.0%／0.5% |
| **著者の細胞（7,037）** | **0.080** | **0.077**（四分位 0.055〜0.109） | **91.5%／7.9%／0.6%** |

- 著者の細胞セットで割合が上がった（0.053〜0.061 → 0.080）。加わったのは STARsolo の判定が落とした UMI の少ない細胞で、これらの細胞の unspliced の割合が高いと考えられる（推測。細胞ごとの UMI 数との関係は確かめていない）。
- 練習のデータとの比較：マウス膵臓 0.13〜0.16（練習 B の STARsolo 0.133）、歯状回 0.10、プラナリア 0.18。今回の 0.08 は最も低い。
- 方向を見るクラスタの割合（`GSE146736_Female3.unspliced_fraction_by_active_ident.tsv`）

| クラスタ | 細胞数 | u/(s+u) | 細胞ごとの中央値 |
|---|---|---|---|
| neoblast | 375 | 0.078 | 0.077 |
| early tsp-2+ | 64 | 0.065 | 0.062 |
| tegument 1 | 234 | 0.066 | 0.057 |
| tegument 2 | 11 | 0.066 | 0.041 |
| eled+ neoblasts | 103 | 0.074 | 0.069 |
| gut | 17 | 0.050 | 0.044 |
| S1 | 136 | 0.053 | 0.045 |
| S1 progeny | 107 | 0.053 | 0.049 |
| early vitellocytes | 47 | 0.080 | 0.106 |
| late vitellocytes | 68 | 0.119 | 0.179 |
| mature vitellocytes | 22 | 0.089 | 0.085 |

- 低い理由の候補（どれも確かめていない）
  - 住血吸虫の遺伝子にはイントロンが短いものや少ないものが多く、イントロンに落ちるリードが少ない。
  - R2 が 58 bp と短い。エキソンとイントロンの境界をまたぐリードは ambiguous になりやすく、イントロンだけに収まるリードは少ない。
  - canonical GTF の遺伝子モデル。UTR の長さやアイソフォームの違いで、イントロンと数えられる範囲が変わる。
  - UMI が10塩基しか使えない（2節）。比への影響は小さいと見込む。

## 10. velocity（velocity_batch 版7、2026-11-24）

前処理：min_shared_counts 20 で 6,812 遺伝子 → HVG 2,000 → PCA 30・近傍 30（A と同じ条件）。埋め込みは著者の rds の UMAP（全9試料で作ったもの）。latent time の起点は neoblast（指定）。

| 項目 | stochastic | dynamical |
|---|---|---|
| velocity 遺伝子 | 1,738 | 1,418 |
| CBDir の平均（測れた遷移ペア。下の注を参照） | 0.090 | 0.123 |
| CBDir の平均（gut を除く5ペア） | 0.290 | 0.325 |
| CBDir の平均（卵黄腺の4ペア） | 0.470 | 0.399 |
| ICVCoh の平均（全クラスタ） | 0.803 | 0.795 |

**CBDir（UMAP 上。カッコ内は境界の細胞の数）**

| 遷移ペア（起点 → 終点） | stochastic | dynamical | 境界の細胞 | 印 |
|---|---|---|---|---|
| neoblast → early tsp-2+ | 測れない | 測れない | 0 | caution・境界なし |
| early tsp-2+ → tegument 1 | −0.430 | 0.030 | 4 | 境界が少ない |
| early tsp-2+ → tegument 2 | 測れない | 測れない | 0 | 参考（tegument 2 は 11 細胞）・境界なし |
| eled+ neoblasts → gut | −0.911 | −0.888 | 8 | 参考（gut は 17 細胞）・境界が少ない |
| S1 → S1 progeny | 0.673 | 0.399 | 134 | caution |
| S1 progeny → early vitellocytes | 0.764 | 0.716 | 12 | 境界が少ない |
| early vitellocytes → late vitellocytes | 0.663 | 0.679 | 43 | |
| late vitellocytes → mature vitellocytes | −0.220 | −0.197 | 12 | 境界が少ない |

- 「境界が少ない」は境界の細胞が 20 未満の遷移ペア（練習 A の Delta 22・Epsilon 35〜37 より少ない）。値は数個の細胞で決まり、不安定になりうる。
- 境界の細胞が 0 の遷移ペアは、Female 3 の細胞で作り直した近傍のグラフ（30 近傍）で、起点と終点の細胞が隣り合っていないことを示す。
  UMAP 上でも、neoblast（中央の上）と early tsp-2+（右下）、early tsp-2+ と tegument 2（左上）は離れている。論文は外皮の前駆を8クラスタとしており、間に別のクラスタがある（推測）。
- 起点・終点の両方が測れた遷移ペアは6つ。平均は gut の遷移ペアの −0.9 に強く引っぱられる。

**ICVCoh（高次元。方向を見るクラスタ）**

| クラスタ | stochastic | dynamical |
|---|---|---|
| neoblast | 0.831 | 0.714 |
| early tsp-2+ | 0.758 | 0.718 |
| tegument 1 | 0.770 | 0.739 |
| tegument 2 | 0.643 | 0.675 |
| eled+ neoblasts | 0.805 | 0.702 |
| gut | 0.720（17 細胞のうち 9 を評価） | 0.734 |
| S1 | 0.785 | 0.751 |
| S1 progeny | 0.847 | 0.712 |
| early vitellocytes | 0.713 | 0.762 |
| late vitellocytes | 0.799 | 0.789 |
| mature vitellocytes | 0.723（22 のうち 16） | 0.722 |
| 全クラスタの平均 | 0.803 | 0.795 |

- ICVCoh は練習 A の膵臓（0.79〜0.86）と同じくらい。クラスタの中の向きはそろっている。ただし、向きがそろっていることと、既知の方向に向いていることは別。

**図**（rds の UMAP 上。色は scanpy の既定。68 クラスタあり、似た色が多い）

| 図 | ファイル |
|---|---|
| 流線（stochastic／dynamical） | `GSE146736_Female3.stochastic.umap.stream.png`／`GSE146736_Female3.dynamical.umap.stream.png` |
| 矢印（stochastic／dynamical） | `GSE146736_Female3.stochastic.umap.arrow.png`／`GSE146736_Female3.dynamical.umap.arrow.png` |
| latent time（dynamical、起点 neoblast） | `GSE146736_Female3.dynamical.umap.latent_time.png` |

**見たこと**（目で見たもの。クラスタの位置は、細胞型アノテーションの CSV の UMAP の座標のクラスタごとの中央値で照らし合わせた）
- UMAP 上の位置：neoblast は中央の上、eled+ neoblasts はその右。卵黄腺の系列は中央にあり、S1（中央）、S1 progeny（その左）、early・late vitellocytes（その下）、mature vitellocytes（S1 の右上）の順に並ぶ。
  外皮は early tsp-2+（右下）と tegument 1（中央の下の左）。gut（中央の下）は eled+ neoblasts から離れている。神経・筋肉の多くのクラスタは左側に島として散らばる。
- 流線（stochastic）：neoblast から下（中央の大きな領域）へ向かう流れがある。中央の卵黄腺の領域には渦のような流れがある。parenchyma 1（下）では下向きにそろう。dynamical では流れが短く、まとまりが弱い。
- latent time：起点（neoblast）が最も早いのは、起点に指定したため。GSC・GSC progeny・female gametes（右）も早い。late vitellocytes の小さな領域と parenchyma 1（下）が最も遅い。
  卵黄腺の系列では、S1・S1 progeny が早く、late vitellocytes が遅い。外皮では early tsp-2+ が tegument 1 より早い（目で見た範囲）。
  左側の神経・筋肉の島は、どれも中くらいの値になる。離れた島どうしの latent time の比較には意味が無い（推測）。

## 11. 論文・前例との比較

論文（Wendt 2020）は velocity をしていない。比べるのは、論文が書いている系列の向きと、今回の velocity の向き。

| 論文の系列 | 今回の結果 | 判断 |
|---|---|---|
| 卵黄腺：幹細胞（S1）→ 成熟した卵黄細胞（Fig. 2） | S1 → S1 progeny → early → late の3ペアは、両モデルで正（0.40〜0.76）。latent time も S1 が早く late vitellocytes が遅い。late → mature は負（−0.20〜−0.22、境界 12） | **前半は整合**。最後の段階は不一致（境界が少なく参考） |
| neoblast → 外皮の前駆 → 外皮（Fig. 1・S2） | neoblast → early tsp-2+ と early tsp-2+ → tegument 2 は境界の細胞が 0 で測れない。early tsp-2+ → tegument 1 は境界 4 でモデルにより符号が変わる（−0.43／0.03）。latent time では early tsp-2+ が tegument 1 より早い | **判断できない** |
| eled+ neoblasts → gut（Fig. 3・S12） | 両モデルで強く負（−0.91／−0.89）。ただし境界 8・gut 17 細胞 | **参考扱い**（数値は逆向きだが、細胞が少なく判断しない） |

**不一致・判断できない理由の候補**（断定しない）
1. **遷移ペアの選び方**：外皮の前駆は8クラスタあり、論文はどれがどれかを書いていない。early tsp-2+ を代表にしたが、neoblast と隣り合う前駆は別のクラスタかもしれない（`neoblast progeny`、`egc+`、`meg-1+`、`sm13+`、`zfp-1-1+`、`prom2+`、`hes2+` など）。遷移ペアを足して測り直す余地がある（今回はしていない）。
2. **細胞が少ない**：Female 3 1試料の gut 17、tegument 2 11、mature vitellocytes 22 細胞。境界の細胞が 20 未満の遷移ペアは値が不安定になりうる。
3. **埋め込み**：UMAP は全9試料（雄・未成熟の雌を含む）で作ったもの。Female 3 の細胞だけで見ると、系列の途中の細胞がまばらで、近傍のグラフ（Female 3 の自分のカウントで作り直したもの）と UMAP の隣り合いが合わない可能性がある。
4. **unspliced が少ない（約8%）**：細胞あたりの unspliced は中央値で 270 前後（UMI 3,549 × 0.077）と少なく、moments の平滑化の後も推定がばらつきやすい（推測）。
   ただし velocity 遺伝子は 1,418〜1,738 あり、プラナリア（82〜143）のように遺伝子が足りないわけではない。
   late vitellocytes（0.12〜0.18）と S1・S1 progeny（約0.05）のように、クラスタで割合が大きく違うことが、向きの推定に影響しているかもしれない。
5. **卵黄細胞の成熟の終わり**：mature vitellocytes は UMAP 上で S1 の近くに戻る位置にあり、late → mature の境界の向きが UMAP の配置に左右されている可能性。

**前例**（docs/survey/production_candidates.md 2節に記録したもの）
- 同じデータを STARsolo で再解析した前例（GSE207933）、同種のミラシジウムでの scVelo（eLife 2024、doi:10.7554/eLife.95628）、日本住血吸虫での velocyto ＋ scVelo の前例がある。
  調査では、これらの結果の向き・指標の値・unspliced の割合までは確かめていない。今回の結果と数値で比べることはできない（**判断できない**）。
- 別の生物での似た前例：ホヤ（Bernadskaya 2025、別データ GSE274445）は unspliced がリードの約6%と少なく、velocyto ＋ dynamo で流れが一部逆になった（調査の表）。
  unspliced が少ないデータで、系列の一部の向きが既知と合わない点は似ている。ただし、生物種・方法が違うので、原因が同じとは言えない。
- 練習との比較：膵臓（A・B）は CBDir の平均 0.46〜0.54、プラナリアは epidermal neoblasts → early で 0.79（dynamical）。今回の卵黄腺の前半（0.40〜0.76）は同じくらい。系列全体の平均は低い。

## 12. 費用と時間（今回の作業分。Run Analyzer の概算と実績から推測）

| run | 時間（run 全体） | 主なタスク | 費用 |
|---|---|---|---|
| fastq_counts（版3、2026-11-23） | 64分 | starsolo 52分（omics.m.4xlarge） | 約 1.13 USD |
| fastq_compare（版3、2026-11-23） | 13分 | to_anndata・qc 計 2.5分 | 約 0.01〜0.03 USD |
| fastq_compare（版4、2026-11-24） | 14分 | to_anndata 2.4分（omics.r.large） | 約 0.01 USD |
| fastq_annotated_input（版1） | 8.5分 | 35秒 | 0.01 USD 未満 |
| velocity_batch（版7） | 19分 | 動的モデル 3.9分（omics.c.4xlarge）、他 計 4分 | 約 0.09 USD |

- GSE146736 全体（SRA の写しから）は 6節の表：run の合計 約3時間、約 2.4 USD（保存料・転送料を除く）。
- 保存料：FASTQ 31.6 GB（約 0.8 USD/月）、rds 3.76 GB、STAR のインデックス 4.1 GB、Solo.out 約 0.9 GB など。

**Run Analyzer の見直しの案**（aws-healthomics-tools 0.15.0。次の版で直す候補。今回は直していない）

| タスク | 今 | 実測の最大 | 推奨 | 案 |
|---|---|---|---|---|
| fastq_counts.starsolo | 16 CPU・64 GiB（omics.m.4xlarge） | CPU 14.6・23.6 GiB | 16 CPU・32 GiB | 32 GiB（omics.c.4xlarge）に下げる。概算 1.10 → 0.96 USD。練習 B の最大 36.9 GiB（マウス）を超えるので、ゲノムの大きいデータでは 64 GiB のままにする（入力で変えられるようにする案） |
| fastq_counts.cell_filter | 2 CPU・16 GiB | 1.4 GiB | 2 CPU・4 GiB | 4 GiB に下げる |
| fastq_compare.to_anndata | 2 CPU・16 GiB | 2.9 GiB | 2 CPU・4 GiB | 8 GiB に下げる（細胞数の多いデータに余裕を残す） |
| fastq_compare.qc | 2 CPU・8 GiB | 0.7 GiB | 2 CPU・4 GiB | 4 GiB に下げる |
| fastq_annotated_input.annotated_input | 2 CPU・16 GiB | 0.9 GiB | 2 CPU・4 GiB | 8 GiB に下げる |
| velocity_batch（全タスク） | 版7のまま | 動的モデル 15.9 CPU・6.9 GiB | 変更なし | 変えない（版6で、manifest の最大は抜き取りの値で実際のピークより低く、メモリ不足で止まった例がある） |

- どれも 1回あたり 0.01 USD 未満の差（starsolo だけ約 0.14 USD）。本番のデータを増やすときに、まとめて直すのがよい（推測）。
- **直した（2026-11-24 受託者判断）**：fastq_counts 版4（starsolo のメモリを入力 starsolo_memory で変えられるようにし、既定は 64 GiB のまま。WBPS19 は references.yaml の star_index.starsolo_memory で 32 GiB）、cell_filter・qc 4 GiB、to_anndata・annotated_input 8 GiB（fastq_compare 版5、fastq_annotated_input 版2）。velocity_batch は変えない（docs/architecture.md 12節の17）。

## 13. 判定（2026-11-24）

**基準をそろえた（2026-12-09）**：報告書（docs/report/report.md）3.4 節の基準を当てはめた。判断に使う遷移ペアは、論文の本文・図に向きの根拠があり、caution が無く、境界の細胞が 20 以上の遷移ペア。下の判定の日付と、判定のときの文面は変えない。
- 判断に使う遷移ペア：early vitellocytes → late vitellocytes（境界 43、両モデルで正）の1つだけ。S1 → S1 progeny は caution、ほかは境界の細胞が 20 未満。
- 整合の判定：**部分的に整合**（変わらない。判断に使う遷移ペアが1つ以下で、latent time の並びが卵黄腺の系列と合う）。

受託者の判定（2026-11-24）：
- **状態：解析完了**。FASTQ から velocity まで通り、既知の方向との整合を数値と図で確かめた。
- **論文との整合：部分的に整合**。
  - 卵黄腺の系列の前半（S1 → S1 progeny → early → late vitellocytes）は、両モデルで既知の向きと整合（CBDir 0.40〜0.76）。
  - late → mature は逆向き（−0.20〜−0.22。境界の細胞が 12 と少ない）。
  - 外皮は測れない遷移ペアが多く、判断できない。
  - 腸は参考扱い（gut 17 細胞）。
- unspliced の割合は、著者の細胞で 0.080（約8%）、STARsolo の判定の細胞セットで 0.053〜0.061（5〜6%）。練習のデータ（0.10〜0.18）より低い（9節）。
- 外皮の前駆のクラスタ（neoblast progeny、egc+、meg-1+ など）を遷移ペアに足した測り直しは**しない**。測り直す余地として 11節・14節に残す。
- docs/status.tsv の GSE146736 の行を、この判定で更新した（scope・status・summary・reason）。

## 14. 残っていること・片付け

| もの | 大きさ・料金 | 案 | 理由 |
|---|---|---|---|
| FASTQ（raw/fastq/ の8本） | 31.6 GB、約 0.8 USD/月 | **削除した（2026-11-24）**。datasets.yaml に s3_deleted | 11節の決まり。SRA から copy_sra.sh → sra_to_fastq で作り直せる（約40分・約 1.1 USD） |
| fastq_counts の出力（Solo.out の tar.gz ほか） | 0.96 GB | 残す | 細胞セットを変えてやり直すときの元（fastq_compare から流し直せる） |
| fastq_compare 版3の run の出力（expected_3000・expected_14000 の h5ad） | 0.17 GB | **削除した（2026-11-24）**。ログだけ残した | 版4の run で作り直した（expected_3000 は版4にもある） |
| fastq_compare 版4・fastq_annotated_input・velocity_batch の出力 | 計 0.98 GB（velocity_batch 0.64 GB） | 残す | 報告の元。velocity の h5ad は A・B と比べるときに使える |
| inputs/GSE146736/ の rds（3.76 GB） | 約 0.09 USD/月 | 残す（案件の終わりに確認） | ラベルを取り直すときの元。GEO から取り直せる |
| STAR のインデックス（4.1 GB） | 約 0.1 USD/月 | 残す（案件の終わりに確認） | 同じ種の別の試料に使い回せる |
| Mac の local/inputs/GSE146736/（バーコードのファイル 120 KB） | − | 残す | S3 と同じもの。小さい |
| HealthOmics の fastq_compare 版3 | 料金なし | 残す | 練習 B の再現に使う |
| sra_to_fastq の run の出力の FASTQ（raw/fastq/ に写す前の元） | 31.6 GB、約 0.8 USD/月 | 削除済み（2026-11-25。FASTQ 8本。logs/ と read_stats/ は残した） | raw/fastq/ と同じもの。architecture.md 11節の FASTQ の保持期間に、両方を消す決まりとして書き足した |

- 未確認・次に確かめられること（今回はしていない）
  - 外皮の前駆の別のクラスタ（neoblast progeny、egc+、meg-1+ など）を遷移ペアに足して CBDir を測る。
  - Female 1・2（同じ成熟した雌）で同じ向きが出るか。
  - 前例（GSE207933、ミラシジウム、日本住血吸虫）の unspliced の割合と向きの値。
