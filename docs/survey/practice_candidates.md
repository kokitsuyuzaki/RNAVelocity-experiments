# 再現の練習用候補の調査

- 調査日：2026-11-05
- 対象：`config/datasets.yaml` で `role: practice_candidate` の6件
- 調べた資料：GEO、原著論文、後続研究、scVelo・velocyto・CellRank・dynamo の公式データセットとチュートリアル、公開コードのリポジトリ
- 進め方
  - データ本体はダウンロードしていない。ファイルの有無とサイズは、HTTP の HEAD 応答とディレクトリ一覧で確かめた。
  - 例外として、GSE119945 の `embryo_annotation.csv`（2 KB のメタデータ）だけは中身を取得した。
  - 主要なファイルのサイズは、調査とは別に、まとめる段階でもう一度 HEAD で確かめた（下の「サイズの再確認」）。
- 表記
  - 「未確認」：確かめられなかった点。
  - 「（推測）」：資料に直接の記載がなく、調査者が判断した点。
  - 列やラベルの中身は、ファイルを開かずにチュートリアルのノートブックの出力やコードで確かめたものである。

## 1. 一覧

| GEO ID | 分類 | 解析済みファイル（形式・サイズ） | spliced / unspliced | ラベル・時点 | 論文・チュートリアルでの方向 | 公開コード | 細胞数 | 評価 |
|---|---|---|---|---|---|---|---|---|
| GSE132188（マウス膵臓） | ① | scVelo の h5ad（約50 MB、E15.5）。GEO の h5ad（約318 MB、4時点） | scVelo 版：あり。GEO 版：おそらく無い（未確認） | `clusters`（8種）。scVelo 版は E15.5 の1時点のみ | Ductal → Ngn3 low EP → Ngn3 high EP → Pre-endocrine → Alpha/Beta/Delta/Epsilon | scVelo 公式チュートリアル。著者のノートブック（古い版） | 3,696 | ◎ |
| GSE95315（マウス歯状回） | ① | scVelo の h5ad（約24 MB、10X43_1） | あり | `clusters`、`age(days)`（P12 / P35） | nIPC → Neuroblast → Granule immature → Granule mature。OPC → OL | scVelo 公式チュートリアル | 2,930 | ◎ |
| GSE52529（ヒト筋芽細胞） | ① | GEO は FPKM 行列のみ（約11 MB）。FASTQ は約148 GB（単一細胞分） | 公開されたものは見つからない | 時点（0/24/48/72 h）。細胞型ラベルなし | 増殖する筋芽細胞 → 分化細胞（筋管）。間質系の分岐 | velocity のコードは見つからない | 約300 | △ |
| GSE119945（マウス器官形成期 MOCA） | ② | カウント行列（約4 GB）とアノテーション。h5ad は無し | 公開されたものは見つからない（後続研究 TOME の置き場所は空） | 主要細胞型・軌跡・胚の時点（E9.5〜E13.5） | TOME（後続研究）：神経前駆 → 中間前駆 → 各ニューロン。血液前駆 → 赤血球など | TOME のノートブック（入力が入手できない） | 約200万 | △（×寄り） |
| GSE122662（マウス線維芽細胞の初期化） | ② | CellRank の h5ad（serum 版 約3.85 GB）など。いずれも正規化済み | 公開されたものは見つからない。BAM から作る必要あり | 時点（day 0〜18）、細胞集合 | MEF → MET → iPSC / trophoblast / neural。stromal は行き止まり | VeloVAE の scVelo スクリプト（入力が非公開） | 約31.5万（論文） | △ |
| GSE103633（プラナリア全身） | ④ | velocyto の loom（約57 MB）と細胞型アノテーションの CSV（約3.8 MB）。著者のポータルで公開 | あり | `final_Id`（51クラスタ）、`time`、tSNE 座標 | neoblast → 前駆細胞 → 分化細胞。表皮・筋の系列 | 著者の velocyto ノートブック（古い版） | 19,141（loom） | ◎ |

## 2. 候補ごとの詳細

### GSE132188：マウス膵臓の内分泌細胞の分化（Bastidas-Ponce et al. 2019, Development）

**解析済みファイル**

| 用途 | URL | 形式・サイズ | 中身 |
|---|---|---|---|
| scVelo 版（練習の本命） | https://github.com/theislab/scvelo_notebooks/raw/master/data/Pancreas/endocrinogenesis_day15.h5ad | h5ad、52,477,898 B | E15.5、3,696細胞 × 27,998遺伝子 |
| GEO 版 | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132188/suppl/GSE132188_adata.h5ad.h5 | h5ad（拡張子は `.h5ad.h5`）、333,642,690 B | 前処理済み・アノテーション付き |
| GEO の生カウント | `GSE132188_RAW.tar` | 約410 MB | 4時点（E12.5〜E15.5、GSM3852752〜55）の 10x MTX |
| CellRank 版 | https://github.com/theislab/cellrank/blob/main/src/cellrank/datasets.py | figshare 上の h5ad。サイズは未確認（HEAD が 403） | E15.5、2,531細胞。raw 版には spliced/unspliced あり |

- `scv.datasets.pancreas()` はこの scVelo 版の URL を読む：https://github.com/theislab/scvelo/blob/main/scvelo/datasets/_datasets.py
- dynamo の `pancreatic_endocrinogenesis()` も同じファイルを読む。
- GEO ページ：https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132188

**spliced / unspliced**
- scVelo 版：layers に `spliced` と `unspliced` がある（チュートリアルの出力で確認）。https://github.com/theislab/scvelo_notebooks/blob/master/VelocityBasics.ipynb
- GEO 版：GEO の説明が「preprocessed, normalized and annotated」なので、おそらく入っていない（中身は未確認）。
- 著者は BAM から `velocyto run10x` で loom を作っている：https://github.com/theislab/pancreatic-endocrinogenesis/blob/master/scRNA_seq_RNAvelocity_estimation.ipynb

**ラベル・時点**
- scVelo 版の obs 列：`clusters`、`clusters_coarse`、`S_score`、`G2M_score`。UMAP は計算済みで入っている。
- `clusters` の値：Ductal, Ngn3 low EP, Ngn3 high EP, Pre-endocrine, Alpha, Beta, Delta, Epsilon。
- scVelo 版に時点の列は無い（全細胞が E15.5）。
- 著者のコードでは、4時点を `day` 列で区別している。

**既知の方向**（scVelo チュートリアル）
- Ductal → Ngn3 low EP → Ngn3 high EP → Pre-endocrine → Alpha / Beta / Delta / Epsilon。
- Ductal には細胞周期のループがある。
- Beta 細胞は途中段階、Alpha 細胞は終点に近いと説明されている。
- 論文（Fig. 6B）は、時点ごとに scVelo のストリームプロットを示している。本文の記述は未確認。

**公開コード・解析条件**
- scVelo 公式：`filter_and_normalize(min_shared_counts=20, n_top_genes=2000)` → `moments(n_pcs=30, n_neighbors=30)` → `velocity()` → `velocity_graph()`。動的モデルの手順もある。
  - https://github.com/theislab/scvelo_notebooks
  - 出力される「Filtered out 20801 genes」は、再現できたかの目安になる。
- 著者のコード：https://github.com/theislab/pancreatic-endocrinogenesis
  - scVelo 0.1.16.dev、scanpy 1.3.2 と古いため、そのままは動かない見込み（推測）。

**細胞数**
- 3,696細胞と小さいので、絞り込みは不要。
- 4時点を合わせると約3.8万細胞（velocyto の結合直後、フィルタ前）。

**注意点**
- scVelo 版は GEO シリーズのうち E15.5 だけである。「GSE132188 全体の再現」ではないので、使用範囲として記録する。
- 3,696細胞が E15.5 の全細胞なのか、一部の集団を抜き出したものなのかは未確認。
- 時点の列が無いため、時点との整合は見られない。評価は細胞型と既知の分化関係で行う。

**評価：◎**
- spliced/unspliced・ラベル・UMAP がそろった 50 MB の h5ad があり、FASTQ からの処理が要らない。
- 公式チュートリアルに、パラメータと期待される方向がはっきり書かれている。
- 論文自体が RNA Velocity を実施している。

### GSE95315：マウス海馬歯状回（Hochgerner et al. 2018, Nat Neurosci）

**GEO の構成**
- GSE95315 は SuperSeries GSE95753 の下の「10X」サブシリーズ。5,454細胞、P12 / P16 / P24 / P35。
  - https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE95315&targ=self&form=text&view=brief
  - https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE95753&targ=self&form=text&view=brief
- 10x のランは2つある。
  - 10X43_1：P12 が1,129細胞、P35 が1,822細胞。
  - 10X46_1：P16 と P24。
- velocyto 論文（La Manno 2018）の歯状回データ（P0 / P5、`DentateGyrus.loom`）は、別シリーズの GSE104323 である。GSE95315 と混同しない。https://pmc.ncbi.nlm.nih.gov/articles/PMC6130801/

**解析済みファイル**

| 用途 | URL | 形式・サイズ | 中身 |
|---|---|---|---|
| scVelo 版（練習の本命） | https://github.com/theislab/scvelo_notebooks/raw/master/data/DentateGyrus/10X43_1.h5ad | h5ad、24,878,752 B | 10X43_1 由来。`scv.datasets.dentategyrus()` が読む |
| 未調整の loom | http://pklab.med.harvard.edu/velocyto/DG1/10X43_1.loom | loom、サイズは未確認 | HEAD ではボット対策のページが返り、実ファイルを確認できなかった |
| GEO 本体 | `GSE95315_10X_expression_data_v2.tab.gz` | 8,545,287 B | 細胞ごとの総分子数の表。spliced/unspliced は無い |

- FASTQ：SRP100932。1細胞1 run に分割されていて（5,454 run）、合計約12.7 GB。

**spliced / unspliced**
- scVelo 版：あり。layers は `spliced`、`unspliced`、`ambiguous`。spliced と unspliced の割合はおよそ 0.9 : 0.1。
- 出典はノートブックの出力：https://github.com/theislab/scvelo_notebooks/blob/master/DentateGyrus.ipynb

**ラベル・時点**
- obs 列：`clusters`（Granule immature / mature, Neuroblast, nIPC, Radial Glia-like, OPC, OL, Astrocytes, Cajal Retzius など）、`age(days)`（12 / 35）、`clusters_enlarged`。
- UMAP は obsm の `X_umap` に入っている。
- ラベルの細かい綴りの一部は未確認。

**既知の方向**（scVelo 論文：https://www.biorxiv.org/content/10.1101/820936v1.full 。2026-11-13 に確認）
- 顆粒細胞の系譜：nIPC → Neuroblast → Granule immature → Granule mature。
- OPC → OL：動的モデルでは正しい向きになる。定常状態モデルでは逆向きになると書かれている。
- Cajal-Retzius 細胞：動的モデルでは終末（速度ほぼゼロ）。定常状態モデルでは大きな速度が出てしまう。
- Granule mature の内部にも余分な流れが出ることを、著者自身が書いている。

**公開コード・解析条件**
- scVelo 公式：`filter_and_normalize(min_shared_counts=30, n_top_genes=2000)` → `moments(n_pcs=30, n_neighbors=30)` → `velocity()` → `velocity_graph()`。
  - https://github.com/theislab/scvelo_notebooks/blob/master/DentateGyrus.ipynb
- velocyto.py の公式ノートブックは GSE104323（P0 / P5）を使っており、本件とは別のデータである。https://github.com/velocyto-team/velocyto-notebooks/blob/master/python/DentateGyrus.ipynb

**細胞数**：2,930細胞 × 13,913遺伝子。絞り込みは不要。

**注意点**
- scVelo 版は GSE95315 のうち 10X43_1（P12 / P35）だけで、10X46_1 は含まない。使用範囲として明記する。
- h5ad は「adjusted」版で、2,951 → 2,930細胞に減っている。調整の中身は未確認。
- FASTQ から作り直すのは難しい。1細胞1 run に分割されていて、10x v1 の化学なので、BAM を組み直す必要がある。
- 定常状態モデルで OPC や Cajal-Retzius の向きが不自然になるのは既知の性質で、失敗ではない。動的モデルと比べる材料になる。

**評価：◎**
- 24 MB の h5ad に spliced/unspliced・ラベル・時点・UMAP がそろっている。
- 公式チュートリアルと、論文に書かれた期待どおりの方向（正解）がある。
- 計算も最小限で済む。

### GSE52529：ヒト骨格筋芽細胞の分化の時系列（Trapnell et al. 2014, Nat Biotechnol）

**解析済みファイル**
- GEO の補足ファイルは FPKM 行列だけである。
  - 置き場所：https://ftp.ncbi.nlm.nih.gov/geo/series/GSE52nnn/GSE52529/suppl/
  - `GSE52529_fpkm_matrix.txt.gz`：11,474,398 B
  - `GSE52529_truseq_fpkm_matrix.txt.gz`：約1.1 MB
- .h5ad や .loom は無い。scVelo と dynamo の組み込みデータにも含まれていない。
- 二次加工版はあるが、どちらも spliced/unspliced ではない。
  - Bioconductor の HSMMSingleCell：https://rdrr.io/github/cole-trapnell-lab/HSMMSingleCell/man/HSMM.html
  - conquer：https://github.com/markrobinsonuzh/conquer
- FASTQ：SRP033135 / PRJNA229164。384 run で、すべてペアエンド。
  - 0 / 24 / 48 h：2×100 bp。
  - 72 h：2×75 bp（使った機種も違う）。
  - 単一細胞の分だけで約148 GB。
  - 一覧：https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA229164&result=read_run

**spliced / unspliced**
- 公開されたものは見つからなかった。
- 候補一覧にある「後続研究で scVelo」は確認できなかった（未確認）。
- 近い例として、PseudoGA（NAR 2021）が HSMM を含むデータで scVelo を比較対象に挙げている。ただし、実行方法もデータも公開されていない。https://pmc.ncbi.nlm.nih.gov/articles/PMC8661435/

**ラベル・時点**
- GEO のサンプル情報に、時点（0 / 24 / 48 / 72 h）、debris、対照ウェル、ウェル内の細胞数が入っている。
- 細胞型ラベルは無い。
- 論文の擬似時間と State が HSMMSingleCell に入っているかは未確認。

**既知の方向**（原著：https://pmc.ncbi.nlm.nih.gov/articles/PMC4122333/ ）
- 増殖する筋芽細胞（主に 0 h）から、分化した細胞・筋管（24〜72 h）へ進む。
- 途中から、筋原性マーカーを持たない PDGFRA+ の間質系の細胞が分かれる（混入と解釈されている）。

**公開コード・解析条件**
- 原著の処理条件は GEO に書かれている（TopHat 2.0.9、hg19、GENCODE v17、Monocle）。
- RNA Velocity のコードやパラメータは見つからなかった。

**細胞数**
- 単一細胞の run は372件。
- 「細胞1個・debris なし・対照でない」で絞ると306細胞（0 h：81、24 h：76、48 h：85、72 h：64）。

**注意点**
- SMART-seq 系の全長型データで、UMI は無い。
- 細胞ごとにアラインメントして、`velocyto run-smartseq2` などで集計する必要がある。
- 72 h だけリード長と機種が違うので、時点とバッチの違いが重なる。

**評価：△**
- 論文やその後の研究で RNA Velocity が実施された例を確認できず、比べる相手が無い。
- FASTQ からの処理が必須である。
- 一方で、時点と方向がはっきりしていて規模も小さい。全長型データでの試行として、本番の分類①の候補に回すのがよい。

### GSE119945：マウス器官形成期の細胞アトラス MOCA（Cao et al. 2019, Nature）

**論文での RNA Velocity**
- 原著は RNA Velocity を実施していない。PMC の本文に velocity / velocyto / spliced の語が無い。ただし Extended Data の後半は未確認。https://pmc.ncbi.nlm.nih.gov/articles/PMC6434952/
- 同じ研究室の後続論文 TOME（Qiu et al. 2022, Nat Genet）が velocyto と scVelo を使っている。https://pmc.ncbi.nlm.nih.gov/articles/PMC8920898/
  - 入力は GSE119945 ではなく、同じライブラリを追加で深く読んだ GSE186068 である。
- 候補一覧にある「不整合の報告」は、MOCA については見つからなかった（未確認）。
  - 近い報告として Barile et al. 2021 がある。ただしこれはマウス原腸形成期の別のデータ（Pijuan-Sala）で、赤血球系の結果が時系列と合わないという報告である。https://pubmed.ncbi.nlm.nih.gov/34225769/

**解析済みファイル**
- GEO：https://ftp.ncbi.nlm.nih.gov/geo/series/GSE119nnn/GSE119945/suppl/
  - `GSE119945_gene_count.txt.gz`：3,953,838,019 B
  - `GSE119945_cell_annotate.csv.gz`：約106 MB
  - `GSE119945_gene_annotate.csv.gz`
- 研究室のサーバ：https://shendure-web.gs.washington.edu/content/members/cao1025/public/mouse_embryo_atlas/
  - RDS 形式。100k細胞のサブセット版や、軌跡ごとのファイルがある。
- GSE186068：https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186068
  - `GSE186068_gene_count.loom.gz`：9,008,469,945 B
  - エキソンとイントロンの層を持つかは未確認。確かめるには 9 GB の取得が要る。
- .h5ad は見つからなかった。

**spliced / unspliced**
- GEO のカウントは、エキソンとイントロンの UMI を合算したもの（GEO の処理説明と論文）。
- TOME の解析コードには、velocity 用のエキソン/イントロン別の行列の置き場所が書かれている。
  - コード：https://raw.githubusercontent.com/ChengxiangQiu/tome_code/main/Section3_RNA_velocity.R
  - 置き場所：https://shendure-web.gs.washington.edu/content/members/cxqiu/public/nobackup/tome_summary_data/velocity/
  - このディレクトリは現在空である（2026-11-05 に一覧を取得して確認）。
- FASTQ（SRP161714）から sci-RNA-seq3 用の処理をやり直す必要があり、重い。

**ラベル・時点**
- `cell_annotate` に、主要細胞型・主要軌跡・部分軌跡・胚ID・発生段階・UMAP が入っていると見られる（列名は未確認）。
- 時点は E9.5〜E13.5 の5点で、計61胚。
- 部分軌跡は56本。

**既知の方向**（TOME）
- 神経系：神経前駆細胞 → 中間前駆細胞 → 各種ニューロン。
- 血液系：血液前駆細胞 → 白血球・巨核球・成体型赤血球。
- 系譜のつながりを、k近傍グラフによる推定と velocity による推定で比べ、「largely concordant」としている。

**公開コード・解析条件**
- TOME のノートブック：https://github.com/ChengxiangQiu/tome_code
- 主な条件：`filter_genes(min_counts=5, min_counts_u=5)`、`n_top_genes=3000`、`moments(n_pcs=30, n_neighbors=30)`、確率モデル。各細胞状態を1,500細胞に間引いている。
- ただし、入力の行列が入手できない。

**細胞数**
- 約200万細胞。
- 絞り込むなら、血液系（約5万細胞）か神経系の部分軌跡を1本選び、細胞状態ごとに間引く。

**注意点**
- 細胞ではなく核から取ったデータで、イントロン由来の UMI が多い。
- 細胞あたりの UMI も少ない（中央値671）。
- 原著の軌跡は velocity ではなく Monocle 3 で推定したもの。

**評価：△（実質は×寄り）**
- spliced/unspliced の行列の公開先が空で、FASTQ からの再処理が必要。
- 規模も大きい。練習には向かない。

### GSE122662：マウス線維芽細胞から iPS 細胞への初期化（Schiebinger et al. 2019, Cell）

**解析済みファイル**
- GEO：https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122662/suppl/
  - `GSE122662_RAW.tar`：1,865,574,400 B
  - 中身はサンプルごとの 10x カウント行列（MTX / h5）。
  - SuperSeries で、サブシリーズは GSE106340 と GSE115943。
- CellRank が配布する h5ad：https://github.com/theislab/cellrank/blob/main/src/cellrank/datasets.py
  - 全体版：https://ndownloader.figshare.com/files/28618734 。236,285細胞。サイズは未確認。
  - serum 版：https://figshare.com/articles/dataset/MEF_to_iPSC_reprogramming_-_Serum_condition/20051492 。3,851,223,922 B、165,892細胞。正規化済み。
- wot チュートリアルのデータ：https://broadinstitute.github.io/wot/tutorial/
  - log-TPM の行列、時点、細胞集合、力学的レイアウトの座標。サイズは未確認。

**spliced / unspliced**
- 公開されたものは見つからなかった。
- VeloVAE（Gu et al.）がこの系で RNA Velocity を推定している。
  - 論文：https://www.biorxiv.org/content/10.1101/2022.07.08.499381v2.full
  - コード：https://github.com/welch-lab/VeloVAE
  - ただし入力の `IPSC_pp.h5ad` の公開先が見つからない。
  - VeloVAE の論文で、このデータを使ったと明記された箇所は確認できていない。細胞型名・マーカー・時点の使い方が一致するので、同じデータとみている（推測）。
- ENA（PRJNA505909）に、全190 run の投稿 BAM がある。合計約1.39 TB、1 run あたり約5〜16 GB。
  - https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA505909&result=read_run&fields=run_accession,sample_title,fastq_bytes,submitted_format,submitted_bytes,submitted_ftp&format=tsv
  - BAM に細胞バーコードのタグ（CB / UB）があるか、参照ゲノムの版は、どちらも未確認。

**ラベル・時点**
- 時点は39点（day 0〜18、半日ごと）。
- 細胞集合（iPSC / Stromal / Epithelial / Neural / Trophoblast など）は、wot の `major_cell_sets.gmt` と CellRank 版の `cell_sets` にある。名前の正確な一覧は未確認。
- 細胞IDの付け方と、BAM のバーコードとの対応規則は未確認。

**既知の方向**（原著の抄録）
- 線維芽細胞（MEF）は、行き止まりの stromal 状態か、MET（間葉上皮転換）状態に進む。
- MET 側から、iPSC・胚体外（trophoblast）・神経に近い集団が生じる。

**公開コード・解析条件**
- 原著の手法は最適輸送（wot）で、RNA Velocity ではない。
- 「論文結果の再現」は wot のチュートリアル、「velocyto/scVelo での試行」は VeloVAE リポジトリの scVelo スクリプト（`Reproducibility/scvelo_script/IPSC_scvelo.py`）が手がかりになる。両者は区別して扱う。
- VeloVAE の解析は26,682細胞。どの日・条件に絞ったかは未確認。

**細胞数と絞り込みの案**
- 論文では約31.5万細胞。
- 案：serum 系統に限り、8〜10時点を選んで、時点ごとに1チャネル分の BAM で velocyto を回す。転送量は約50〜150 GB の見込み。

**注意点**
- spliced/unspliced は自分で作るしかない。
- 2017年分と2018年分で、形式とバッチが違う。
- 途中で Dox を除き、培地を切り替える処理がある。そのため転写の動きが一定という前提が崩れやすい（推測）。

**評価：△**
- 時点と方向の基準ははっきりしている。
- しかし BAM（1チャネル約10 GB）から velocyto を回す必要がある。
- 練習ではなく、本番の候補か、時間が余ったときの候補にするのがよい。

### GSE103633：プラナリア全身の細胞アトラス（Plass et al. 2018, Science）

**論文での RNA Velocity**
- 原著で velocyto を使っている。本文に「RNA velocity confirms lineage relationships predicted by PAGA」という節がある（Fig. 3E–G, fig. S12A）。
  - 論文：https://doi.org/10.1126/science.aaq1723
  - 全文：https://push-zb.helmholtz-munich.de/deliver.php?id=21852

**解析済みファイル**
- 著者のポータル（PSCA）の downloads：https://shiny.mdc-berlin.de/psca/
- ファイルの実体は `https://bimsbstatic.mdc-berlin.de/rajewsky/PSCA/` にある。

| ファイル | サイズ | 中身 |
|---|---|---|
| `all_sgete_4GU75.loom.gz` | 57,009,018 B | velocyto の loom、spliced/unspliced 入り |
| `Planaria_Seurat_annot.csv` | 3,775,327 B | 細胞ID、細胞型、tSNE 座標、time |
| `dge.txt.gz` | 約19 MB | 統合したカウント行列 |
| `R_pca_seurat.txt` | 約19 MB | Seurat の PCA |
| `pseudotime.txt` | 約0.4 MB | 擬時間 |

- GEO（https://ftp.ncbi.nlm.nih.gov/geo/series/GSE103nnn/GSE103633/suppl/ ）にあるのは、サンプルごとのカウント行列とトランスクリプトーム（dd_Smed_v6）だけである。loom は無い。

**spliced / unspliced**
- loom に入っている。著者のノートブックが、この loom から spliced/unspliced を読んでいる。
- 作り直す場合はゲノムと遺伝子モデルが必要になる。使ったゲノムの版と GTF は未確認。

**ラベル・時点**
- 細胞型アノテーションの CSV の列：`New_CBC`（細胞ID）、`final_Id`（細胞型、51クラスタ）、`col_hex`、`time`、`tSNE1`、`tSNE2`。
- loom の CellID からバーコード部分を切り出して `New_CBC` と対応づける（著者のコード）。
- サンプル構成（11件）
  - 野生型（生細胞・凍結・固定）
  - RNAi（gfp / h2b）
  - X1（G2/M期の neoblast を分取）とその対照
  - 再生 day 0 / 2 / 4
- `time` 列の中身は未確認。

**既知の方向**（原著）
- 均一な幹細胞（neoblast）集団 → 前駆細胞 → 分化細胞。
- 始点は neoblast の領域、終点は分化細胞の領域（Fig. 3F/G）。
- 表皮系列：epidermal neoblasts → early → late epidermal progenitors → epidermis。
- muscle progenitors → pharynx muscle も確かめられている。
- 論文は「Velocyto cannot provide information from disconnected clusters」と注意している。

**公開コード・解析条件**
- 著者のリポジトリ：https://github.com/rajewsky-lab/planarian_lineages
  - velocyto のノートブック：`PlanariaVelocytoAnalysis.ipynb`
  - 主な条件：`score_cv_vs_mean(4000)`、75 PC、`knn_imputation(k=200)`、`estimate_transition_prob(n_neighbors=5000)`。
- PAGA のリポジトリ：https://github.com/theislab/paga （`planaria/`）
  - 表皮系列（3,514細胞）と筋系列（2,143細胞）の velocyto ノートブックがある。
- どちらも古い API（velocyto 0.17 系、Python 3.6 前後）なので、現行版に合わせて書き直しが必要（推測）。

**細胞数と絞り込みの案**
- loom は19,141細胞。論文の計21,612細胞との差の理由は未確認。
- 案：まず表皮系列（約3.5千細胞）で、著者の図と比べる。

**注意点**
- Drop-seq で、細胞あたり平均約970 UMI と浅い。unspliced の割合は未確認。
- 多くのサンプルが固定または凍結されている。
- loom（ゲノム基準の遺伝子）と DGE（トランスクリプトームのコンティグ）とで、遺伝子の体系が違う。
- 置き場所は研究所のサーバで、恒久的な保存先ではない。
- 原著は velocyto と PAGA である。scVelo での試行は「論文結果の再現」とは分けて記録する。

**評価：◎**
- spliced/unspliced 入りの loom（57 MB）とアノテーションがそろっている。
- 著者の velocyto ノートブックと、比べられる図がある。
- 方向がはっきりしていて、ヒト・マウス以外の生物種である。

## 3. 練習データのおすすめ（3件）

1. **GSE95315（マウス歯状回、scVelo 版 10X43_1）**：最初の1件。
   - 24 MB と最も小さく、spliced/unspliced・ラベル・時点・UMAP がそろっている。
   - 公式チュートリアルの条件と、論文に書かれた期待どおりの方向（顆粒細胞の系譜、OPC → OL）がある。
   - 定常状態モデルと動的モデルで向きが変わる既知の例（OPC、Cajal-Retzius）もあり、モデルの違いを確かめる練習になる。
2. **GSE132188（マウス膵臓、scVelo 版 E15.5）**
   - 同じく h5ad が1つで完結し、公式チュートリアルの出力（除外された遺伝子数など）と照らし合わせて再現できたかを判定しやすい。
   - 分岐が4方向あり、細胞周期のループもあるので、1件目より読み取る要素が多い。
3. **GSE103633（プラナリア、表皮系列から）**：ヒト・マウス以外の1件として含めるのがよい。
   - spliced/unspliced 入りの loom が公開されていて、原著で velocyto が実施されている。練習の条件を満たす、ヒト・マウス以外の唯一の候補である。
   - 浅い Drop-seq・固定サンプル・ゲノムの整備状況など、ヒト・マウス以外の生物種で起こりうる問題を、本番の前に一度経験できる。
   - 著者のコードが古いので、そのまま再現するより、条件を読み取って現行の velocyto / scVelo で組み直す形になる見込み（推測）。工数がかかりすぎる場合は、理由を記録して2件で終える。

**練習から外す3件**
- GSE52529、GSE119945、GSE122662 はいずれも spliced/unspliced 入りの公開ファイルが無く、FASTQ / BAM からの処理が必要である。練習には向かない。
- GSE52529 は小規模で時点と方向がはっきりしているので、全長型データの例として本番の候補に回すのがよい。

## 4. 候補一覧（datasets.yaml）との食い違い

調査の結果、別表の「論文での RNA Velocity の実施状況」と合わない、または確認できなかった点がある。datasets.yaml はまだ直していない。

| GEO ID | 別表の記載 | 調査結果 |
|---|---|---|
| GSE52529 | 後続研究で scVelo | 実施例とデータを確認できなかった（未確認） |
| GSE119945 | 一部系譜で scVelo 等。不整合の報告あり | velocity は後続研究 TOME（別シリーズ GSE186068 を使用）のみ。MOCA での「不整合の報告」は見つからなかった（未確認）。原腸形成期の別データの報告（Barile 2021）を指している可能性がある |
| GSE122662 | 後続研究で VeloVAE 等 | VeloVAE のコードはあるが、入力データは非公開 |
| GSE95315 | scVelo・velocyto | scVelo の例題は GSE95315 の一部（10X43_1）。velocyto 論文の歯状回データは別シリーズ（GSE104323） |

## 5. サイズの再確認（2026-11-05、まとめる段階で HEAD を再取得）

| ファイル | Content-Length（B） |
|---|---|
| scVelo `endocrinogenesis_day15.h5ad` | 52,477,898 |
| GEO `GSE132188_adata.h5ad.h5` | 333,642,690 |
| scVelo `10X43_1.h5ad` | 24,878,752 |
| GEO `GSE95315_10X_expression_data_v2.tab.gz` | 8,545,287 |
| GEO `GSE52529_fpkm_matrix.txt.gz` | 11,474,398 |
| GEO `GSE119945_gene_count.txt.gz` | 3,953,838,019 |
| GEO `GSE186068_gene_count.loom.gz` | 9,008,469,945（1回目は 403、再試行で 200） |
| GEO `GSE122662_RAW.tar` | 1,865,574,400 |
| figshare `reprogramming_schiebinger_only_serum.h5ad` | 3,851,223,922（figshare API） |
| PSCA `all_sgete_4GU75.loom.gz` | 57,009,018 |
| PSCA `Planaria_Seurat_annot.csv` | 3,775,327 |
| TOME の velocity 用ディレクトリ | 空（一覧で確認） |

## 6. B（FASTQからの処理）の候補

- 調査日：2026-11-05
- 目的：FASTQ から spliced/unspliced を作り、公開ファイルと突き合わせる練習の材料を調べる。
- 進め方：読み取りのみ。GEO のテキスト出力、ENA の filereport、NCBI SRA の efetch（run のメタデータ）、著者リポジトリのノートブックを確かめた。FASTQ の中身は取得していない。

### 6.1 GSE132188（マウス膵臓）E15.5

**サンプルと run**
- GEO の対応：GSM3852752 = E12.5、GSM3852753 = E13.5、GSM3852754 = E14.5、GSM3852755 = E15.5（各 GSM のテキスト出力で確認）。
  - https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3852755&targ=self&form=text&view=brief
- E15.5 の run は1本だけである。
  - https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRX5973211&result=read_run&fields=run_accession,sample_title,read_count,base_count,fastq_bytes,fastq_ftp&format=tsv

| GSM | SRX | SRR | 読み取り数（spot） | 塩基数 | fastq_bytes（R1 / R2） | 合計 |
|---|---|---|---|---|---|---|
| GSM3852755（E15_5） | SRX5973211 | SRR9201794 | 556,154,708 | 98,439,383,316 | 10,324,882,692 / 57,036,135,612 | 67,361,018,304 B（約67.4 GB） |

- ENA の FASTQ の場所
  - `ftp.sra.ebi.ac.uk/vol1/fastq/SRR920/004/SRR9201794/SRR9201794_1.fastq.gz`
  - `ftp.sra.ebi.ac.uk/vol1/fastq/SRR920/004/SRR9201794/SRR9201794_2.fastq.gz`
- 投稿時の元ファイル（NCBI SRA の efetch で確認）
  - `E15_5_R1.fastq.gz`：11,674,111,891 B
  - `E15_5_R2.fastq.gz`：62,412,096,160 B
- SRA 形式のファイルは AWS の公開データにも置かれていて、HEAD で 200 が返った（50,016,601,895 B）：`https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR9201794/SRR9201794`
  - このバケットのリージョンは HEAD では分からず、未確認（記憶では us-east-1）。
  - 使えれば、run の外で S3 から S3 へ直接コピーできる。その場合は FASTQ への展開（sra-tools）が別に必要になる。

**ケミストリとリードの構成**
- ケミストリ：10x Chromium Single Cell 3' v2（GEO：「ChromiumTM Single cell 3`library and gel bead kit v2 (PN #120237)」）。
- シーケンサ：HiSeq 4000。
- リード長（NCBI SRA の Statistics）
  - R1：26 bp（細胞バーコード 16 bp ＋ UMI 10 bp。v2 の構成）
  - R2：151 bp（GEO には「For read 2 150bp were considered for alignment」とある）
  - I1（インデックス）：SRA にも投稿ファイルにも無い（リードは2本だけ）。cellranger や STARsolo の処理には I1 は要らない見込み（推測）。

**参照ゲノムとアノテーション**
- GEO の記載：「Genome_build: mm10」、「Cellranger v.2.1」。アノテーションの版は書かれていない。
- 著者の loom を結合したデータは 27,998 遺伝子で（ノートブックの出力 `37977 × 27998`）、scVelo 版 h5ad も 27,998 遺伝子である。
  - この遺伝子数は、10x の参照パッケージ `refdata-cellranger-mm10-1.2.0`（Ensembl 84 相当）の遺伝子数と同じなので、これを使った可能性が高い（推測。記憶にもとづく。著者の記載では確認できていない）。
  - 突き合わせでは、同じ参照パッケージを使うのがよい。版が違うと遺伝子の集合がずれる。

**著者が loom を作った手順**（https://github.com/theislab/pancreatic-endocrinogenesis/blob/master/scRNA_seq_RNAvelocity_estimation.ipynb ）
- ノートブックの注記：「Loom files were generated using the velocyto and loompy package from the bam files that are output of the cellranger pipeline via velocyto run10X」。
- 4時点の loom を `loompy.combine` で結合している。E15.5 は `possorted_genome_bam_SIT4Y.loom`。
- ファイル名の「possorted_genome_bam_<5文字>」は、velocyto が BAM のファイル名に乱数の5文字を足して付ける名前の形に見える。`run10x` ではなく `velocyto run`（BAM を直接指定する方法）だった可能性がある（推測）。
- velocyto のバージョン、マスク用の GTF（repeat mask）の有無、細胞バーコードの指定は書かれておらず、未確認。
- 使われたソフトの版：scVelo 0.1.16.dev13、loompy 2.0.12、scanpy 1.3.2、anndata 0.6.10（ノートブックの出力）。

**細胞バーコードの突き合わせ**
- 著者のコードは、loom の細胞名 `possorted_genome_bam_SIT4Y:<16塩基のバーコード>x` から、
  - 22〜26文字目のサンプル記号（SIT4Y → `3`）
  - 28〜43文字目のバーコード
  
  を取り出して、`<バーコード>-1-3` の形に直している。そのうえで、アノテーション済みデータ（`adata_hvg.h5ad`）の細胞名と照合している。
- scVelo 版 `endocrinogenesis_day15.h5ad` の細胞名（obs_names）の形式は、ノートブック・チュートリアル・検索のいずれでも確認できず、未確認。
  - 著者のデータから作られたなら `<バーコード>-1-3` か、それに近い形と考えられる（推測）。
  - 解析用のコンテナで、`obs_names` の先頭数件を表示するだけで確かめられる。
- 見込み
  - FASTQ を cellranger（v2 のホワイトリスト（許可リスト））で処理すれば、細胞名は `<16塩基>-1` になる。
  - 16塩基のバーコード部分で突き合わせられる見込みが高い（推測）。同じライブラリ・同じケミストリなので、バーコードの体系は同じ。
  - 細胞の集合は、scVelo 版が3,696細胞、著者の4時点の結合が37,977細胞（フィルタ前）である。突き合わせは、scVelo 版の細胞に絞って行う。

**B の候補としての評価**
- 入力が1 run（FASTQ 約67 GB）で済み、ケミストリ・ゲノムの版・著者の手順がおおむね分かっていて、照合の手がかり（細胞名の作り方）もある。
- 未確認の点（scVelo 版の細胞名、velocyto のマスクの有無と版、アノテーションの版）は、解析用のコンテナでの確認と、結果の照合で詰める。
- 計算の規模（推測）
  - cellranger 2.1 相当のアラインメントは、5.6億 spot で数時間かかる。
  - velocyto もメモリを多く使う（数十 GB）。
  - HealthOmics のインスタンスとストレージの見積もりは、実行前に別途行う（下の追記）。

#### 6.1 の追記：練習 B の事前調査（2026-11-17）

読み取りのみ（メタデータ、公開ページ、著者のノートブック、手元の h5ad の細胞名）。データのコピー・ダウンロードはしていない。
この調査をもとにした判断（2026-11-17 受託者）：入力は公開 S3 の SRA 形式、GTF は mm10-1.2.0 と同じ3つの biotype で絞る、
細胞の判定は `CellRanger2.2`、R2 は 151 bp のまま使う。

**SRA（SRR9201794）**
- 公開 S3：`s3://sra-pub-run-odp/sra/SRR9201794/SRR9201794`（us-east-1、SRA Normalized 形式、50,016,601,895 B）。`aws s3 ls --no-sign-request` で見えた。
  - 6.1 で未確認としたリージョンは us-east-1（AWS Open Data の説明）：https://registry.opendata.aws/ncbi-sra/
- 投稿時の元ファイルは FASTQ（BAM ではない）。`E15_5_R1.fastq.gz`・`E15_5_R2.fastq.gz` は Requester Pays のバケット（`sra-pub-src-15`・`sra-pub-src-17`）にあり、署名なしでは見られない（AccessDenied）。
- リードの構成（efetch の Statistics）：2本。index 0 が 26 bp（R1：バーコード 16 bp ＋ UMI 10 bp）、index 1 が 151 bp（R2：cDNA）。spot は 556,154,708。**R1・R2 とも入っている**。
  - https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR9201794&retmode=xml
  - vdb-dump では確かめていない（未確認。メタデータと元ファイル名で十分と判断）。
- 転送料：`sra-pub-run-odp` は Requester Pays ではない。通常のバケットでは転送料は所有者が払う（https://docs.aws.amazon.com/AmazonS3/latest/userguide/RequesterPaysBuckets.html ）ので、
  東京への S3→S3 のコピーで、こちらに転送料はかからない見込み（推測を含む。未確認）。かかるのは東京での保存（50 GB で月 約 1.3 USD）とリクエスト料。

**著者の処理**
| 項目 | 内容 | 出典 |
|---|---|---|
| Cell Ranger の版 | v2.1。「For read 2 150bp were considered for alignment」 | GEO GSM3852755 の data_processing |
| 参照 | 「mm10」とだけある。著者の行列は 27,998 遺伝子で、mm10-1.2.0（Ensembl 84）と同じ形。refdata の名前の記載は無い（推測） | GEO、著者のノートブック（scrublet の「Filtering genes from 27998」） |
| 細胞の判定 | Cell Ranger 2.1 の既定（knee 法）。`--expect-cells` の値は未確認。論文は「target cell number of 10,000 cells per sample」 | 論文の Methods |
| 著者の QC | `mt_frac < 0.2`、`min_genes = 1200`、遺伝子は `min_cells = 20`。scrublet 0.1（E15.5 の閾値 0.21） | https://github.com/theislab/pancreatic-endocrinogenesis （1e08f100adeb）の scRNA_seq_qc_preprocessing_clustering.ipynb のセル 12・47・48 |
| E15.5 の細胞数 | QC 後で scrublet に入れた数 11,422（二重細胞と判定 810）。論文は「10,886 cells at E15.5」（4時点の合計 36,351）。両者の関係は未確認 | 同ノートブックのセル 48、論文の Results |
| scVelo 版 h5ad | 3,696 細胞。細胞名は末尾の付加が無い 16 塩基（3,696 件とも16文字、重複なし。2026-11-17 に手元のファイルで確認） | `endocrinogenesis_day15.h5ad` |

**参照（Ensembl 84、GRCm38）**
- FASTA：https://ftp.ensembl.org/pub/release-84/fasta/mus_musculus/dna/Mus_musculus.GRCm38.dna.primary_assembly.fa.gz （805,986,941 B）
- GTF：https://ftp.ensembl.org/pub/release-84/gtf/mus_musculus/Mus_musculus.GRCm38.84.gtf.gz （28,840,481 B）
- CHECKSUMS は `sum`（BSD 形式）。取得後の照合と sha256 は config/references.yaml。
- mm10-1.2.0 の `mkgtf` は `gene_biotype` を **protein_coding・lincRNA・antisense** に絞る（mm10-2.1.0 は IG・TR の遺伝子を足した別物）。
  10x の旧ページのアーカイブ：https://web.archive.org/web/20190922062803/https://support.10xgenomics.com/single-cell-gene-expression/software/release-notes/build 。
  この条件で 27,998 遺伝子になるかは、star_index の filter_gtf で数えて確かめる（未確認）。

**10x v2 のホワイトリスト（737K-august-2016.txt）**
- 公式の入手先は Cell Ranger の配布物（`lib/python/cellranger/barcodes/737K-august-2016.txt`）。取得には 10x の使用許諾への同意が要る。
  10x のライセンスは内部利用に限り、再配布・サブライセンスを禁じる（https://raw.githubusercontent.com/10XGenomics/cellranger/main/LICENSE ）。
- STARsolo の説明書が案内する GitHub のパス（10XGenomics/cellranger の master）は 404 で、今のタグにもファイルは無い。Teichlab/scg_lib_structs の写しはライセンスが無く使わない。
- 方針：Cell Ranger の配布物から取り出し、非公開の S3 の `references/10x/` にだけ置く。リポジトリには入れない（config/references.yaml）。
- scVelo 版 h5ad の 3,696 細胞の細胞名は、すべて 737K-august-2016.txt に入っていた（2026-11-17 に取り出したホワイトリストで確認）。

**STARsolo の条件の案**（STAR 2.7.11b、https://github.com/alexdobin/STAR/blob/master/docs/STARsolo.md ）
- `--readFilesIn R2 R1`（cDNA が先）、`--soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 10`、`--soloCBwhitelist 737K-august-2016.txt`。
- `--soloFeatures Gene GeneFull Velocyto`、`--soloCellFilter CellRanger2.2 <想定細胞数> 0.99 10`（著者の想定細胞数は未確認。3000〔既定〕と 10000〔論文の目標〕を比べる案）。
- バーコードと UMI の扱いは既定（`1MM_multi`、`1MM_All`、basic filtering）。説明書に「CellRanger 2.x.x と最もよく合うように作った」とある。
- インデックスは `--sjdbOverhang 150`。
- 照合：STARsolo の barcodes.tsv と scVelo 版 h5ad の細胞名を、先頭16文字で照らす（Cell Ranger の `-1`、著者の結合データの `-1-3` は除く）。

**fastq イメージ**：sra-tools 3.4.1・STAR 2.7.11b・samtools 1.24・pigz 2.8（containers/fastq/）。

**資源と費用の見込み**（推測。東京の単価は docs/architecture.md 7節）
| 段階 | インスタンスの案 | 時間 | 計算料 | 打ち切り時間の案 |
|---|---|---|---|---|
| SRA → FASTQ | omics.c.4xlarge（16 vCPU・32 GiB） | 3〜5 h | 3〜6 USD | 10h |
| STAR インデックス（1回） | omics.r.2xlarge（8 vCPU・64 GiB） | 約 1 h | 約 1 USD | 3h |
| STARsolo | omics.r.4xlarge（16 vCPU・128 GiB） | 3〜6 h | 5〜10 USD | 12h |
| to_anndata | omics.r.large | 15分以内 | 0.1 USD 未満 | 1h |
- 合計：計算料 10〜20 USD、run のストレージ 2〜3 USD（SRA → FASTQ で最大 約 550 GB）、東京の S3 に約 150 GB を置いて月 約 4 USD。
- STARsolo（Velocyto モード、5.6億リード）のメモリと時間、omics.r.4xlarge の単価は未確認。

**未確認の点**
- 著者の `--expect-cells` と参照パッケージの名前。27,998 遺伝子が3つの biotype で再現されるか。
- 論文の 10,886 細胞とノートブックの 11,422 細胞の関係。
- 元の FASTQ（Requester Pays）を使う場合の手続き。リージョン間の S3→S3 コピーで転送料がかからないこと。
- STARsolo のメモリと時間。

### 6.2 GSE103633（プラナリア）参考

**run の一覧**（ENA、PRJNA403817：https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA403817&result=read_run&fields=run_accession,sample_alias,sample_title,read_count,base_count,fastq_bytes&format=tsv ）
- 11 run、すべてペアエンド、NextSeq 500。

| SRR | GSM | サンプル | 読み取り数（spot） | fastq_bytes（R1 / R2） |
|---|---|---|---|---|
| SRR6020452 | GSM2777013 | live | 87,071,704 | 1,415,427,766 / 3,963,207,994 |
| SRR6020453 | GSM2777014 | dmso | 69,400,210 | 1,125,752,029 / 3,162,342,680 |
| SRR6020454 | GSM2777015 | fix 1 | 153,281,041 | 2,464,266,856 / 6,610,696,441 |
| SRR6020455 | GSM2777016 | fix 2 | 109,994,823 | 1,692,349,944 / 4,569,465,550 |
| SRR6020456 | GSM2777017 | h2b(RNAi) | 129,387,851 | 2,066,183,976 / 5,518,624,763 |
| SRR6020457 | GSM2777018 | gfp(RNAi) | 152,785,482 | 2,446,487,157 / 6,559,698,769 |
| SRR6020458 | GSM2777019 | x1 | 115,786,923 | 1,825,167,364 / 4,314,412,797 |
| SRR6020459 | GSM2777020 | x1 control | 118,149,246 | 1,858,770,205 / 4,550,011,585 |
| SRR6667826 | GSM2977587 | cut day 0 | 73,821,371 | 1,263,166,866 / 2,950,595,953 |
| SRR6667827 | GSM2977588 | cut day 2 | 99,383,934 | 1,705,293,259 / 4,062,827,905 |
| SRR6667828 | GSM2977589 | cut day 4 | 90,945,130 | 1,556,436,990 / 3,487,425,105 |

- 合計：R1 が 19.42 GB、R2 が 49.75 GB、計 69,168,611,954 B（約69.2 GB）。
- AWS の公開データにも SRA 形式で置かれている（例：SRR6020452 が 3,701,145,437 B、SRR6667827 が 3,998,095,077 B。HEAD で確認）。

**Drop-seq のリード構成**（NCBI SRA の Statistics。SRR6020452 と SRR6667827 で確認）
- R1：20 bp。Drop-seq の標準どおりなら、細胞バーコード 12 bp ＋ UMI 8 bp（推測。論文に構成の記載は見当たらない）。
- R2：64 bp（cDNA）。
- I1 は無い。

**著者が使ったゲノムの版**
- カウント行列（DGE）：「reads were mapped to the S. mediterranea dd_Smed_v6 transcriptome」（論文 Methods）。
- velocyto 用：「we mapped the reads from all datasets to the planarian genome to extract spliced and unspliced reads」とだけ書かれていて、ゲノムの版・遺伝子モデル（GTF）・マッピングのソフトは未確認。
  - 論文の本文（https://push-zb.helmholtz-munich.de/deliver.php?id=21852 ）と、著者・PAGA のノートブックで確かめた。補足資料（Supplementary Materials）は読んでいない。
- 確かめる手段の案
  - (1) 補足資料の Methods を読む。
  - (2) 公開 loom（57 MB）の遺伝子の属性（Accession や Chromosome）をコンテナで表示し、遺伝子IDの形から版を推定する。
- ヒト・マウスと違い、標準的な GTF が整っていない（記憶）。FASTQ からの処理は、ゲノムと遺伝子モデルの準備から必要になる。

**B の候補としての評価（参考）**
- FASTQ は約69 GB と GSE132188 の E15.5 と同程度で、11 run に分かれている。
- 著者が使ったゲノムの版が分からないので、突き合わせの条件をそろえられるかが未確定。
- B の最初の候補は GSE132188 の E15.5 とし、プラナリアはゲノムの版が分かってから検討するのがよい（推測にもとづく提案）。

## 7. 選定結果（2026-11-05）

1〜6節の調査をもとに、練習データを次のとおり決めた。練習には2種類ある。
- A（下流の再現）：解析済みファイルから scVelo 等で再現する。
- B（FASTQからの処理）：FASTQ から spliced/unspliced を作り、公開ファイルと突き合わせる。

| GEO ID | 練習の種類 | 使用範囲 |
|---|---|---|
| GSE95315 | A | scVelo 版 10X43_1.h5ad（10X43_1 のラン、P12・P35、2,930細胞）。10X46_1（P16・P24）は使わない |
| GSE132188 | A＋B | A：scVelo 版 endocrinogenesis_day15.h5ad（E15.5、3,696細胞）。B：E15.5 の SRR9201794（10x 3' v2、FASTQ 約67.4 GB）から spliced/unspliced を作り、scVelo 版 h5ad と突き合わせる |
| GSE103633 | A | 著者ポータル（PSCA）の velocyto loom（all_sgete_4GU75.loom.gz）と細胞型アノテーションの CSV（Planaria_Seurat_annot.csv）。まず表皮系列（約3.5千細胞）に絞る。工数がかかりすぎる場合は理由を記録して2件で終える |

- 練習に使わない3件：GSE52529、GSE119945、GSE122662。
  - 理由：spliced/unspliced 入りの公開ファイルが無く、FASTQ/BAM からの処理が必要なため。
  - GSE52529 は、全長型（SMART-seq 系）データの例として、本番候補に回せるかを後で検討する。
- 選定の内容は `config/datasets.yaml` に書いた。
  - 項目：`selected_practice`、`practice_mode`、`scope`、`files`
  - `files` の sha256 は取得時に記録する。
- 実施状況は `docs/status.tsv` で管理する。
