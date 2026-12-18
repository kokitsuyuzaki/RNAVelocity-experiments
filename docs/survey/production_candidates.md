# 本番の候補の調査

- 調査日：2026-11-21
- 対象：`config/datasets.yaml` の候補のうち、練習で使っていないもの（`docs/status.tsv` が「未着手」）の17件。
  - 本番の候補14件。
  - 練習に不採用だった3件（GSE52529・GSE119945・GSE122662）。
- 調べた資料：GEO、原著論文と後続研究（PMC・Europe PMC）、ENA の filereport（run ごとのリードの数・塩基数・FASTQ の大きさ）、SRA のメタデータ、著者のポータル・cell browser、ゲノムの配布サイト。
- 進め方
  - データ本体（FASTQ・BAM・行列・h5ad・ゲノム）はダウンロードしていない。コピー・run もしていない。
  - ファイルの大きさは、HTTP の HEAD（Content-Length）とメタデータで確かめた。
  - 次のものは、列名やリードの構成を見るために少しだけ読んだ（保存はしていない）。
    - GTF・GFF3・FASTQ の先頭の数 KB（Range 指定）
    - 小さな細胞アノテーション（GSE229578 の細胞型アノテーションの CSV 250 KB、cells.ucsc.edu の meta.tsv 約 200 KB）
  - 調べる作業は、生物種ごとに4つの調査エージェントに分けた。表の値はその報告の値で、ここでもう一度すべてを確かめてはいない。
- 表記：「未確認」は確かめられなかった点、「（推測）」は資料に直接の記載が無く判断した点。
- 分類：① ヒト・マウス／単純、② ヒト・マウス／複雑、③ その他の生物種／単純、④ その他の生物種／複雑（別表と status.tsv のとおり）。

## 0. 結論（分類ごとのおすすめ・予備・見送りの候補）

| 分類 | おすすめ | 予備 | 見送りの候補（status.tsv の「情報不足で見送り」などに使う） |
|---|---|---|---|
| ① | **GSE98664**（マウス ES → 原始内胚葉、RamDA-seq） | GSE75478（ヒト HSPC、Smart-seq2/Quartz-seq。個体1つに絞る） | GSE52529（約270細胞、細胞型ラベル無し、FASTQ 約148 GB） |
| ② | **GSE229578**（ヒト胚モデル SEM、10x v3.1） | GSE122662（マウス初期化、10x v2。1時点の BAM） | GSE107552（細胞型ラベル無し、C1 HT のリードの構成が不明）、GSE114218（クラスタの細胞ごとの割り当てが未公開、行列は MAGIC で補完したもの。2026-11-30 に「予備の次」から変えた）、GSE119945（sci-RNA-seq3、約200万細胞。組み合わせバーコードと浅さで工数が大きい） |
| ③ | **GSE288441**（イソギンチャク成体の神経、MARS-seq） | GSE79866（プラナリア頭部、Smart-seq2、168細胞） | GSE106269（アホロートル。ゲノム約29 Gb で STAR に約300 GB のメモリ、10x は BAM からの戻しが必要）、GSE99844（ホヤ。細胞型ラベル未公開、1,823 run） |
| ④ | **GSE146736**（住血吸虫成体、10x v3〔R1 を 26 bp に切ったもの。2026-11-23 に訂正〕） | GSE200198（イソギンチャク発生、10x v2/v3。③のおすすめと参照を共用できる） | 下の「④の残り」を参照 |

- ④の残り（GSE121617 ヒドラ、GSE160701 ホヤ、GSE277281 Platynereis）は見送りにしない。どれも予備の次の候補とする。
  - GSE121617（ヒドラ）：系列が明確で、ラベルもある。ただし Drop-seq で、AEP 株のゲノムの GFF3 を GTF に直す必要がある。
  - GSE160701（ホヤ初期胚）：ウニと近い「海産無脊椎動物の初期胚」で、比べる価値が高い。
  - GSE277281（Platynereis）：想定する変化が脱分化で、FASTQ も大きい。
- おすすめの理由（要点）
  - **ラベルと細胞 ID の対応が公開されていること**を最も重く見た。本番には公開 h5ad が無く、ラベルを自分で作ると工数がかかるため（練習 B の振り返り）。
  - 次に、今のワークフロー（STARsolo の CB_UMI_Simple）で扱えるか、を見た。
  - ① だけは、3件ともプレート型の全長法である。どれを選んでも、STARsolo の SmartSeq モードへの対応（下の 4 節）が要る。
- 本番を始める前に、ワークフローの足りない点がある（4 節）。どの候補でも要るのは次の2つ。
  - 細胞型アノテーションの CSV からの velocity の入力（公開 h5ad の無い本番の入力の経路）
  - ケミストリの追加（10x v3 など）

## 1. 候補の一覧

### 1.1 データの形・大きさ・ケミストリ

| GEO ID | 分類 | 生物種 | 論文での RNA Velocity | 公開されているデータの形 | 大きさ（run・spot・FASTQ・細胞） | ケミストリ |
|---|---|---|---|---|---|---|
| GSE52529 | ① | ヒト | していない（Monocle）。後続の PseudoGA が比較に scVelo を挙げるが、結果の掲載は未確認 | FPKM 行列のみ。FASTQ（細胞ごと） | 単一細胞 372 run、spot 9.7億、FASTQ 約147 GB、約270細胞 | Fluidigm C1 ＋ SMARTer（全長、UMI・バーコード無し）、2×100・2×75 |
| GSE75478 | ① | ヒト | していない（STEMNET）。後続も見つからない | 細胞ごとのカウント CSV、FACS のインデックスの値。FASTQ | 3,854 run、spot 30.8億、FASTQ 約418 GB（個体1 約175 GB、個体2 約243 GB）、QC 後 1,413細胞 | Smart-seq2（改変）と QUARTZ-Seq（個体で違う。図の凡例と食い違いあり、未確認）、ペア |
| GSE98664 | ① | マウス | していない（diffusion map）。後続も見つからない | TPM・カウントの表、bigWig、新しく組み立てた転写産物を足した GTF。FASTQ | 時間経過の分 456 run（5時点で各約90細胞）、spot 21.6億、FASTQ 約77 GB | RamDA-seq（ランダムプライミングの全長 total RNA、UMI・バーコード無し）、片側 76 |
| GSE119945 | ② | マウス | 原著はしていない。後続の TOME（GSE186068、深く読み直したもの）が velocyto・scVelo で実施 | カウント行列（約4 GB）、細胞アノテーション（UMAP・細胞型）。FASTQ | 760 run（PCR のウェル）、spot 110.7億、FASTQ 約505 GB、約206万細胞（GSE186068 は FASTQ 約1.9 TB） | sci-RNA-seq3（核、3段の組み合わせインデックス）、R1 36・R2 56 |
| GSE114218 | ② | マウス | していない。後続も見つからない | MAGIC で補完した行列（生カウントではない）。ENA に Cell Ranger の BAM | 2 run（day4・day6）、spot 2.85億、BAM 計 約61 GB、約1万細胞 | 10x 3'（v1 か v2 かは未確認）、Cell Ranger 2.0 |
| GSE107552 | ② | ヒト | していない（Seurat・Monocle）。後続も見つからない | featureCounts の DGE。FASTQ（IFC ごとにまとめたもの） | 単一細胞 13 run、spot 43.2億、FASTQ 約668 GB、4,822細胞 | Fluidigm C1 HT（3' 端、800細胞）。UMI の有無・列のバーコードは未確認 |
| GSE122662 | ② | マウス | していない（wot）。VeloVAE のスクリプトに scVelo があるが、入力は非公開 | 10x 行列、wot のチュートリアルの h5ad（log TPM）・時点・細胞集合・FLE 座標。ENA の投稿 BAM（一部の run は NCBI にだけある） | 172 run（単一細胞）、BAM 計 約1.39 TB、約32.5万細胞。1時点（serum の C1＋C2）の BAM は 5.6〜18.7 GB | 10x 3' v2（v1 もあり）。SRA の正規化 FASTQ はバーコードが失われている |
| GSE229578 | ② | ヒト | していない（monocle3）。後続も見つからない | 10x の filtered 行列、raw カウント、**細胞ごとのアノテーション**。FASTQ（10x 形式） | 6 run（3時点 × 2レーン）、spot 3.24億、FASTQ 約18 GB（各時点 約6 GB）、12,190細胞 | 10x 3' v3.1、R1 28・R2 90 |
| GSE106269 | ③ | アホロートル | していない（diffusion pseudotime・MERLoT）。別データのアホロートル肢再生で Dynamo の例あり | 10x 行列、細胞型・時点付きの TPM の表（Table S3 など）。10x は SRA に Cell Ranger の BAM | 10x 10 run（BAM 計 約197 GB）、C1 1,594 run。10x の再生芽は 2,861〜9,939細胞/試料 | 10x 3' v2 と C1/Smart-seq2 |
| GSE99844 | ③ | ホヤ | していない。後続（Bernadskaya 2025、別データ GSE274445）が velocyto ＋ dynamo で試したが、流れが一部逆になり、unspliced はリードの約6% | FPKM の表のみ。FASTQ（細胞ごと） | 1,823 run、spot 約7.3億、FASTQ 約30 GB、848細胞 | Smart-seq2（改変）。SRA は片側 50（論文はペアと記載。不一致） |
| GSE79866 | ③ | プラナリア | していない（Waterfall）。プラナリアの別データ（Plass 2018）で velocity の例あり | raw・正規化カウントの表のみ。FASTQ | 171 run、リード 7.95億、FASTQ 約25 GB、168細胞 | FACS ＋ Smart-seq2、片側 50（一部 約73） |
| GSE288441 | ③ | イソギンチャク | していない（Slingshot、光変換による時間記録） | **STARsolo 用に整形済みの FASTQ**、raw カウントの RDS、**細胞型アノテーション**、バーコードの表、使ったゲノムと GTF | 92 run、spot 12.5億、FASTQ 約69 GB（Elav 15 GB、SoxC 19 GB、FoxL2 35 GB）、12,352細胞 | MARS-seq（384 ウェル）、R1 66 が mRNA、R2 19 がバーコード 11 ＋ UMI 8 |
| GSE121617 | ④ | ヒドラ | していない（URD）。ヒドラでの velocity の例は見つからない | UMI カウントの表（105株のゲノム版・AEP の転写産物版）。ラベル・座標は Broad Single Cell Portal（SCP260）、Dryad、NHGRI の rds | Drop-seq 15 run、spot 25.1億、FASTQ 約148 GB、24,985細胞。1ライブラリ 5〜15 GB | Drop-seq（R1 20 = CB 12 ＋ UMI 8、R2 約55） |
| GSE200198 | ④ | イソギンチャク | していない（Monocle3・CytoTRACE） | mtx と細胞名（NVE モデル、3' に延ばした GTF）、Nv2 で数えた行列。ラベル・UMAP は cell browser（sea-anemone-atlas） | 16 試料・77 run、spot 21億、FASTQ 約208 GB。1試料 4.5〜27.6 GB | 10x 3' v2 と v3 が混在。ENA の FASTQ は一部の run でバーコードのリードが欠けている |
| GSE160701 | ④ | ホヤ | していない。後続も見つからない | dropSeqPipe の Seurat の rds（raw・processed）。ラベル・UMAP は cells.ucsc.edu（ciona-dev） | 24 run、FASTQ 約78 GB。無処理（DMSO）の3時点で 40.9 GB・6,030細胞 | Dolomite Nadia（Drop-seq 系）、R1 26（CB 12 ＋ UMI 8〜9。要確認）、R2 116 |
| GSE277281 | ④ | Platynereis | していない（CytoTRACE） | Seurat の RData（3.2 GB、アノテーション・時点入り）。FASTQ | 9 run、spot 25.5億、FASTQ 約400 GB（1試料 37〜54 GB）、80,298細胞 | 10x 3' v3（細胞は ACME で固定）、R1 150・R2 150 |
| GSE146736 | ④ | 住血吸虫 | していない。後続：同じデータの再解析（GSE207933）が STARsolo を使用。同種のミラシジウムで scVelo の例、日本住血吸虫で velocyto ＋ scVelo の例 | Seurat の rds（3.8 GB、68クラスタ）、マーカーの表。FASTQ（SRA に元の I1/R1/R2） | 36 run（9試料 × 4レーン）、spot 33.2億、43,642細胞。1試料 spot 1.9〜6.2億 | 10x 3' v3（R1 を 26 bp に切ったもの。2026-11-23 にホワイトリスト（許可リスト）との照合で訂正。当初は v2 と書いた）、R1 26・R2 58 |

出典（共通）
- GEO：https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=<GEO ID>
- ENA の filereport：https://www.ebi.ac.uk/ena/portal/api/filereport?accession=<PRJNA/SRP>&result=read_run&fields=run_accession,sample_title,read_count,base_count,fastq_bytes,submitted_bytes&format=tsv
- 候補ごとの論文・ポータルは 2 節。

### 1.2 参照・ラベル・既知の分化方向

| GEO ID | 参照ゲノムと GTF（論文 → 今の入手先） | 細胞型のラベルと埋め込み | 既知の分化方向（expected_transitions にできるか） |
|---|---|---|---|
| GSE52529 | hg19 ＋ GENCODE v17 → GENCODE release 17 | 時点（0/24/48/72 h）のみ。細胞型ラベル・埋め込みは無い | 増殖する筋芽細胞 → 筋細胞（MYOG+）→ 筋管。時点の遷移ペアなら可 |
| GSE75478 | GRCh37 Ensembl 68 ＋ ERCC → Ensembl release 68 | 細胞型ラベルは無い。FACS の表面マーカーの値（CD34・CD38・CD45RA・CD90 など）が細胞ごとにあり、自分でゲートを引ける（推測）。座標は未確認 | HSC → MPP → CMP → MEP／GMP、MPP → MLP（自分で付けたゲートで。推測） |
| GSE98664 | mm10 ＋ GENCODE vM9 → GENCODE release M9 | 時点（0/12/24/48/72 h）が細胞と対応。ES・PrE のラベルは無い。座標は未確認 | ES → PrE（0h → 12h → 24h → 48h → 72h）。時点の遷移ペアで書ける |
| GSE119945 | mm10 ＋ GENCODE vM11/vM12 → GENCODE release M12 | 著者のポータルに Main_cell_type（38種）・軌跡・UMAP（細胞 ID で対応） | Radial glia → 神経前駆 → ニューロン、間葉 → 筋・軟骨、Pax7+ → Myod+ → Myog+ など |
| GSE114218 | mm10 ＋ GFP など（Cell Ranger 2.0 の参照。推測）→ Ensembl 84 が近い（推測） | 時点のみ。クラスタ（D4_G1〜8、D6_G1〜10）の細胞ごとの割り当ては未公開 | D4_G2（中内胚葉）→ D6_G4、D4_G5（多能性）→ D6_G3 など（自分のクラスタに対応づける必要。推測） |
| GSE107552 | GRCh38（GTF の版は未記載）→ GENCODE | 細胞型ラベル・座標は無い。時点・株はサンプル単位 | Primed H9 → EB day4 → day8 の6系列（自分でアノテーションし直す必要） |
| GSE122662 | UCSC mm10 ＋ OKSM カセット → mm10-1.2.0 または Ensembl 84 に OKSM を足す | wot のデータに時点・細胞集合・FLE 座標。BAM の CB との対応は未確認（推測では可） | MEF → MET → iPSC／Trophoblast／Neural／Epithelial、Stromal は早く分かれる（正解は wot の推定に頼る） |
| GSE229578 | cellranger 7.1.0・hg38（refdata の版は未確認。既定なら GRCh38-2020-A〔GENCODE v32〕と推測）→ 10x の refdata または GENCODE v32 | **細胞型アノテーションの CSV に細胞型16種・時点**（細胞 ID はバーコード ＋ -1/-2/-3＝Day4/6/8）。UMAP は未公開（著者の Seurat のコードで作り直せる） | Epiblast → Posterior_Epiblast、Epiblast → Commited_Epiblast、YS → SYS（論文の擬似時間）。Early_ExEM → ExEM（推測） |
| GSE106269 | 転写産物 Am_2.2（イントロン無し）→ AmexG_v6.0-DD ＋ AmexT_v47 の GTF（axolotl-omics.org）、NCBI の UKY_AmexF1_1 | Table S3 などに細胞型・時点（10x のバーコードとの対応は未確認） | 結合組織 → 再生芽の前駆 → 骨格系／非骨格系 |
| GSE99844 | KH ＋ KH gene models 2013 → Ghost（HT・KY21）、NCBI、Ensembl の KH | 時点のみ。細胞ごとのクラスタ（TVC・STVC・FHP・SHP・ASM）は未公開 | TVC → STVC → SHP、TVC → FHP、STVC → ASM |
| GSE79866 | 転写産物 SmedASXL → WormBase ParaSite の schMedS3（有性株のゲノム。無性株との差は未確認） | X1/X2 のゲートのみ。付録のクラスタと細胞 ID の対応は未確認。座標は無い | ζ neoblast → 表皮前駆（prog-1+）→ 後期前駆（AGAT-1+） |
| GSE288441 | jaNemVect1.1 ＋ RefSeq AR101 ＋ KikGR ＋ ERCC（**GEO に FASTA と GTF がある**） | **GEO の細胞型アノテーションにクラスタと光変換の色**。Well_ID とバーコードの表で STARsolo の CB と対応。UMAP は未確認 | SoxC+／FoxL2+ の前駆 → ペプチド作動性ニューロン・刺胞細胞・分泌細胞。刺胞細胞の early → late。光変換の色（green・red）は向きの独立な検証に使える |
| GSE121617 | 105株の 2.0 ゲノム、AEP の転写産物 → AEP の染色体レベルのゲノム（Cazet 2023、GFF3） | Broad SCP260・Dryad・NHGRI の rds に細胞型と t-SNE/UMAP | ISC → nematoblast → nematocyte、ISC → 神経・腺の共通前駆 → neuron／gland。上皮の軌跡は体軸の位置なので使わない |
| GSE200198 | JGI v1.0 ＋ NVE（3' に 1 kb 延長）、または Nvec200 ＋ Nv2 → RefSeq の jaNemVect1.1 も候補 | **cell browser に細胞型（14大分類と細分類）と UMAP**（細胞 ID は試料 ＋ 10x のバーコード） | SoxB2a+／SoxC+ の前駆 → ニューロン・刺胞細胞、刺胞細胞の early → mature |
| GSE160701 | KH2012（ANISEED）→ Ghost、NCBI、Ensembl の KH | **cells.ucsc.edu に CellType と UMAP**（細胞 ID は条件・時点 ＋ 12 nt のバーコード） | 系統樹は完全に決まっている（64細胞期 → 112細胞期 → 原腸胚中期）。時点ごとにラベルが別なので、時点をまたぐ遷移ペアは自分で定義する必要がある |
| GSE277281 | EMBL_pdum_1.0 ＋ アノテーション v021（Zenodo、CC-BY-4.0） | RData にアノテーション（38クラスタ中35に名前）と時点。UMAP も入っている見込み（推測） | 表皮 → 表皮由来の PSC 様細胞、体腔中胚葉 → PSC（**脱分化**の向き） |
| GSE146736 | v7 ゲノム → WormBase ParaSite WBPS19 の SM_V10 ＋ canonical GTF（UTR 付き） | rds に68クラスタ（バーコードと対応。推測）。時点は無い（性・成熟度の3群） | neoblast → tegument progenitor → tegument、eled+ neoblast → gut、卵黄腺の幹細胞 → 卵黄細胞 |

## 2. 候補ごとの詳細

### 分類①

**GSE98664（おすすめ）**：Hayashi T ほか、Nat Commun 2018;9:619、doi:10.1038/s41467-018-02866-0（https://pmc.ncbi.nlm.nih.gov/articles/PMC5809388/ ）
- 系：Gata6-GR を持つ ES 細胞をデキサメタゾンで原始内胚葉（PrE）へ誘導する。系列はほぼ1本で、5時点ある。
- データ：時間経過の分は 456 run（1 run が1細胞）、約77 GB。参照は GENCODE vM9（https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M9/ ）。
- 比べる価値
  - RamDA-seq はランダムプライミングの total RNA 法である。イントロンのリードが poly(A) の方法より多い（推測）。
  - 10x（3' 端）と unspliced の性質の違う例になり、「どんなデータで結果が得られるか」の比較の軸になる。
- 難しさ
  - 細胞ごとの FASTQ なので、STARsolo の SmartSeq モード（細胞ごとの FASTQ の一覧を渡す）か、velocyto の run_smartseq2 が要る。今のワークフローは 10x 型（CB_UMI_Simple）だけである（4節）。
  - 456 個の SRA を取ってくる手順（今の sra_to_fastq は1 run ずつ）も要る。

**GSE75478（予備）**：Velten L ほか、Nat Cell Biol 2017;19:271、doi:10.1038/ncb3493
- 細胞型ラベルは無い。FACS のインデックスの値（CD34・CD38・CD45RA・CD90・CD49f・CD135・CD10・CD7）から、古典的なゲートで HSC／MPP／CMP／GMP／MEP／MLP を付けられる（推測）。
- 個体1（約175 GB）か個体2（約243 GB）の片方に絞る。2つの個体はプロトコルが違い、混ぜにくい。
- 細胞は1,413と少なく、FASTQ は大きい。

**GSE52529（見送りの候補）**：Trapnell C ほか、Nat Biotechnol 2014;32:381、doi:10.1038/nbt.2859
- 約270細胞で、細胞型ラベルが無い（時点のみ）。FASTQ は約147 GB。
- 2026-11-05 の練習の調査（docs/survey/practice_candidates.md）と同じ結論。
- 理由：「細胞が少なく、細胞型ラベルが無い。FASTQ からの処理（約147 GB）とラベル付けの工数に見合わない」。

### 分類②

**GSE229578（おすすめ）**：Oldak B ほか、Nature 2023、doi:10.1038/s41586-023-06604-5（https://pmc.ncbi.nlm.nih.gov/articles/PMC10584686/ ）
- 10x v3.1 で、各時点 約6 GB と小さい。`GSE229578_norm_meta_annotations.csv.gz` に細胞型16種と時点があり、10x のバーコードと対応づけられる。
- 胚の外の組織（ExEM・YS・Amnion・栄養膜）と胚盤葉上層が並ぶ、複数の系列の系。
- 解析のコード：https://github.com/hannalab/Human_SEM_scAnalysis 。UMAP は未公開なので、自分で作る（論文の図と同じになるかは未確認）。
- 弱点：栄養膜の細胞が少ない（CTB_like 31、STB_like 100）。系列の正解は monocle3 の擬似時間の図に頼る。
- 今のワークフローに足すもの：10x v3 のケミストリ（CB 16 ＋ UMI 12、v3 のバーコードの一覧）と、ヒトの参照（star_index）。

**GSE122662（予備）**：Schiebinger G ほか、Cell 2019、doi:10.1016/j.cell.2019.01.006
- 1時点（例：D12〜D18 の serum、C1＋C2）の投稿 BAM（5.6〜18.7 GB）に絞る。系列がそろうのは day 12 以降（推測）。
- ラベルは wot のチュートリアルのデータ（時点・細胞集合・FLE 座標）を使う。細胞 ID と BAM の CB との照合が要る。
- BAM を FASTQ に戻す（bamtofastq）か、velocyto で BAM から直接数える手順が、今のワークフローに無い。

**GSE114218（見送り。2026-11-30 に「予備の次」から変えた）**：Spangler A ほか、Stem Cell Res 2018、doi:10.1016/j.scr.2018.07.022
- Cell Ranger の BAM（約61 GB）が ENA にあり、velocyto で直接数えられる。
- 公開の行列は MAGIC で補完したもので、生のカウントではない。クラスタの細胞ごとの割り当ては未公開なので、細胞型ラベルを自分で作る必要がある。

**GSE107552（見送りの候補）**：Han X ほか、Genome Biol 2018、doi:10.1186/s13059-018-1426-0
- 理由：「細胞型ラベルと埋め込みが公開されていない。C1 HT のリードの構成（UMI の有無、列のバーコードが読みに残っているか）が確かめられない。1 IFC でも FASTQ 25〜80 GB」。

**GSE119945（見送りの候補）**：Cao J ほか、Nature 2019、doi:10.1038/s41586-019-0969-x。後続 TOME：Qiu C ほか、Nat Genet 2022、doi:10.1038/s41588-022-01018-x
- ラベル（38種）と UMAP は著者のポータルにあり、TOME で velocity の前例もある。
- ただし、次の点で工数とリスクが大きい。
  - sci-RNA-seq3 は3段の組み合わせバーコードで、STARsolo の CB_UMI_Complex の設定が要る（試していない）。
  - どの PCR ウェルにも全部の胚の細胞が混ざっており、1時点を取るには全 760 run が要る。
  - 細胞あたり UMI が約670と浅い。
- 理由：「組み合わせバーコードの処理と、ウェルをまたぐ集約の工数が大きい（実行上の問題になりやすい）」。試すなら、深く読み直した GSE186068 の数十ウェルに絞る。

### 分類③

**GSE288441（おすすめ）**：Plessier F, Marlow H、Nat Commun 2026、doi:10.1038/s41467-026-68802-9（https://pmc.ncbi.nlm.nih.gov/articles/PMC13003132/ ）
- GEO に、velocity に要るものがすべてある。
  - STARsolo 用に整形された FASTQ（R1 が mRNA、R2 がバーコード ＋ UMI）
  - pool ごとのバーコードの表
  - 使ったゲノム（jaNemVect1.1 ＋ KikGR ＋ ERCC）と GTF（gene・transcript・exon の階層）
  - 細胞型アノテーション（クラスタ、光変換の色）
- 著者自身が STARsolo 2.7.10b で処理している。
  - 設定：`--soloType CB_UMI_Simple --soloCBlen 11 --soloCBstart 1 --soloUMIstart 12 --soloUMIlen 8 --soloCBmatchWLtype 1MM --soloUMIdedup Exact`
  - `--soloFeatures` に Velocyto を足せばよい見込み（推測）。
- レポーターごと（SoxC 約19 GB など）に絞れる。
- 光変換の色（新しく発現した細胞と、前駆細胞の子孫）は、velocity の向きを独立に確かめる材料になる。
- 注意
  - MARS-seq は 3' 端寄りのリードで、細胞あたりの UMI が少なめである。unspliced の割合は低めかもしれない（推測）。
  - 成体の恒常的な神経新生なので、時点の構造は弱い。

**GSE79866（予備）**：Molinaro AM, Pearson BJ、Genome Biol 2016、doi:10.1186/s13059-016-0937-9
- 25 GB と小さい。ただし168細胞で、片側 50 bp なので、推定は不安定と見込む（推測）。
- Smart-seq2 のプレート型なので、①と同じく SmartSeq モードへの対応が要る。
- 付録のクラスタと細胞 ID の対応は未確認。

**GSE106269（見送りの候補）**：Gerber T ほか、Science 2018、doi:10.1126/science.aaq0681
- 理由：「unspliced を数えるにはゲノム（AmexG_v6.0-DD、約29 Gb）が要り、STAR のインデックスに約300 GB のメモリが要る見込み。10x は SRA に BAM しか無く、FASTQ に戻す必要がある」。
- ゲノムの詳細は 3 節。

**GSE99844（見送りの候補）**：Wang W ほか、Nat Cell Biol 2019、doi:10.1038/s41556-019-0336-z
- 理由：「細胞ごとのクラスタ（TVC・STVC・FHP・SHP・ASM）が公開されていない。1,823 run の Smart-seq2 で、入力の受け渡しの工数が大きい」。
- 同じ研究室の後続研究（Bernadskaya YY ほか、EMBO J 2025、doi:10.1038/s44318-025-00613-y）には、次の報告がある。
  - 別データ（10x、GSE274445）で velocity を試し、流れが一部逆になった。
  - unspliced はリードの約6%だった。ホヤのゲノムがコンパクトで、単一エクソンの遺伝子が多いため。
  - これはウニの不調の仮説を考える材料になる（5節）。

### 分類④

**GSE146736（おすすめ）**：Wendt G ほか、Science 2020;369:1644、doi:10.1126/science.abb7709（https://pmc.ncbi.nlm.nih.gov/articles/PMC7875187/ ）
- 扱いやすい点
  - 10x v2（今のケミストリの設定がそのまま使える）。
  - ゲノムが小さい（約391 Mb、染色体レベル）。GTF に UTR が付いている。
  - Seurat の rds に68クラスタがある。
  - 同じデータを STARsolo で再解析した前例（GSE207933）がある。
  - 同属・同種の別の段階で velocity の実績がある（eLife 2024、doi:10.7554/eLife.95628 など）。
- 1試料（spot 1.9〜6.2億）に絞れる。
- 注意
  - ENA の FASTQ は1 run に1ファイルで、バーコードが欠けている恐れがある。SRA から取る（今の copy_sra.sh → sra_to_fastq の `--include-technical` の経路と同じ）。
  - cDNA のリードが 58 bp と短い。
  - rds のラベルは v7 の遺伝子 ID だが、今の v10 では一部変わっている可能性がある（未確認。細胞のバーコードで対応づけるなら影響は小さい）。
  - rds は 3.8 GB と大きい。ラベルの CSV を取り出す作業が要る。

**GSE200198（予備）**：Steger J ほか、Cell Rep 2022;40:111370、doi:10.1016/j.celrep.2022.111370。Nv2 への再マップ：Cole AG ほか、Front Zool 2024、doi:10.1186/s12983-024-00529-z
- cell browser（https://sea-anemone-atlas.cells.ucsc.edu ）に細胞型と UMAP があり、細胞 ID は10x のバーコードと対応する。
- 1試料（例：2day_rep2 9.4 GB・8,773細胞、または gastrula18h 4.5 GB）に絞れる。10x v3 の試料を選ぶと設定が簡単。
- ③のおすすめ（GSE288441）と同じ種なので、RefSeq の jaNemVect1.1 の参照を使い回せる。ただし、遺伝子名（Nv2 と RefSeq の LOC）が違う。
- ENA の FASTQ は一部の run でバーコードのリードが欠けているので、SRA から `--include-technical` で取る。

**GSE121617（予備の次）**：Siebert S ほか、Science 2019、doi:10.1126/science.aav9314
- 刺胞細胞の分化という明確な系列があり、ラベル・座標もある。
- 課題
  - Drop-seq なので、バーコードの一覧が無い。
  - 細胞は AEP 株なので、AEP のゲノム（Cazet 2023）と GFF3 → GTF の変換が要る。
  - 3' UTR が短い遺伝子モデルがある。

**GSE160701（予備の次）**：Winkley KM ほか、BMC Biol 2021;19:180、doi:10.1186/s12915-021-01122-0
- 無処理（DMSO）の1時点、FASTQ 10〜16 GB。cells.ucsc.edu に CellType・UMAP がある。
- ウニに近い「海産無脊椎動物の初期胚」で、比べる価値が高い。
- 懸念
  - 64細胞期は母性 mRNA が多い。
  - ホヤは unspliced が少ない（上の6%の前例）。
  - Drop-seq 系はバーコードの合成の誤りが多い。

**GSE277281（予備の次）**：Stockinger AW ほか、Nat Commun 2024、doi:10.1038/s41467-024-54041-3
- 10x v3 で時点があり、ゲノム・GTF・ラベルが公開されている。
- 課題
  - 想定する変化が脱分化（分化細胞 → 幹細胞様）なので、向きの解釈が難しい。
  - FASTQ が1試料 37〜54 GB（150 bp × 2）と大きい。
  - ACME 固定が unspliced に与える影響は未確認。

## 3. 参照ゲノムの整っていない生物種の参照

候補にウニは無い。ヒト・マウス以外の7種について、STARsolo（Velocyto）で unspliced を数えるための参照の状況をまとめる。
STARsolo の Velocyto モードには、次の2つが要る。
- ゲノム（転写産物の配列だけではイントロンが無く、unspliced を数えられない）
- エクソンの階層を持つ GTF（gene_id・transcript_id の属性）

今の star_index は、GTF の `gene_biotype` で遺伝子を絞る（mkgtf と同じ）。この属性の無い GTF では、絞らずに使う設定が要る（4節）。

| 生物種 | 候補 | 使う参照（案） | 形式 | ゲノムの大きさ・STAR のメモリの見込み | STARsolo での注意 |
|---|---|---|---|---|---|
| イソギンチャク | GSE288441、GSE200198 | RefSeq の jaNemVect1.1（GCF_932526225.1、アノテーション AR101）。GSE288441 は GEO にある著者の FASTA・GTF（KikGR・ERCC 入り） | GTF（gene・transcript・exon） | 269 Mb、15 染色体。約3 GB | GSE200198 の論文は NVE モデル（3' UTR が無く、3' に 1 kb 延ばしたもの。GEO の `GSE200198_NVEmodels.gtf.gz`）で数えている。RefSeq で数え直すと遺伝子名が変わる |
| 住血吸虫 | GSE146736 | WormBase ParaSite WBPS19 の SM_V10（PRJEA36577）の canonical_geneset.gtf | GTF（exon・UTR 付き、gene_id Smp_…） | 約391 Mb、染色体レベル。約4 GB | 論文は v7。遺伝子 ID の一部の変更は未確認 |
| ヒドラ | GSE121617 | Cazet 2023 の AEP ゲノム（HVAEP.genome.fa.gz）と HVAEP.GeneModels.gff3.gz（https://research.nhgri.nih.gov/HydraAEP/download/ ） | GFF3（gene・mRNA・exon・UTR）。gffread などで GTF に直す | 約0.9 Gb、15 染色体。約9〜10 GB | 3' UTR が短いモデルがある。Cazet 2023 は再解析で転写産物の配列に対応づけた（イントロンへの誤マップを避けるため） |
| ホヤ | GSE160701、GSE99844 | NCBI RefSeq の HT（GCF_009617815.1、アノテーション 2026-10）または Ensembl の KH（release 116）。論文は KH2012・KH2013 | GTF（NCBI・Ensembl）。Ghost の KY21 は GFF3 | 約115〜123 Mb、14 染色体。約1〜2 GB | 遺伝子が密で、オペロンや単一エクソンの遺伝子が多く、unspliced の割合が低い（後続研究で約6%）。FASTA と GTF の染色体名をそろえる |
| プラナリア | GSE79866 | WormBase ParaSite WBPS19 の schMedS3 haplotype 1 | GTF（gene_id h1SMcG…） | 約840 Mb、染色体レベル。約9 GB | 有性株（S2）のゲノム。論文の無性株との差は未確認。2014 年の古いアセンブリは使わない |
| Platynereis | GSE277281 | EMBL_pdum_1.0（GCA_026936325.1）＋ アノテーション v021（Zenodo doi:10.5281/zenodo.14904116、`pdumv021_agat.gtf`） | GTF（StringTie 由来。gene_id XLOC_…） | 1.47 Gb、scaffold レベル。約15 GB | GTF の配列名（scaffold_N）と NCBI の FASTA の名前（JAPTHN01…）が違うので、assembly_report で付け替える。GTF のミトコンドリアは NCBI のアセンブリに無い |
| アホロートル | GSE106269 | AmexG_v6.0-DD ＋ AmexT_v47（axolotl-omics.org）、または NCBI の UKY_AmexF1_1（GCF_040938575.1） | GTF。transcript_id に空白や角括弧が入る（整形が要る。推測） | 約29 Gb。約300 GB（`--genomeSAsparseD` で減らせる。推測） | 後続研究は STAR 2.7.10 で使えている。インスタンスの大きさと時間から、見送りの候補 |

出典
- イソギンチャク
  - https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/932/526/225/GCF_932526225.1_jaNemVect1.1/
  - Nv2 は SIMRbase（https://simrbase.stowers.org 。接続できず、中身は未確認）
- 住血吸虫：https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/current/species/schistosoma_mansoni/PRJEA36577/
- ヒドラ：https://github.com/cejuliano/brown_hydra_genomes
- ホヤ
  - https://ghost.zool.kyoto-u.ac.jp/download_ht.html
  - https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/617/815/GCF_009617815.1_ASM961781v2/
  - https://ftp.ensembl.org/pub/release-116/gtf/ciona_intestinalis/
- プラナリア：https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/current/species/schmidtea_mediterranea/
- Platynereis：https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/026/936/325/GCA_026936325.1_EMBL_pdum_1.0/
- アホロートル：https://www.axolotl-omics.org/assemblies

STAR のメモリは「ゲノムの大きさ × 約10 バイト」の目安で、確かめていない（推測）。

## 4. 1件あたりの見込みと、今のワークフローに足りないもの

### 4.1 見込み（推測）

練習 B の実績（docs/reports/GSE132188/practiceB/summary.md）から、塩基数に比例させて見積もった。
- 練習 B の値：98 Gb で、sra_to_fastq と fastq_counts の合計が約 3.7 USD・約3時間。つまり約 0.04 USD/Gb・約 2分/Gb。
- 加える固定分
  - 参照の準備（star_index）：約 0.1〜0.6 USD（ゲノムの大きさによる）
  - velocity：約 0.1 USD
  - run ごとの待ち時間：約 7分
- 含めないもの：S3 の保存料（約 0.025 USD/GB 月）と転送料。
- starsolo は版2で 64 GiB にしたので、練習 B より少し安くなる見込み（omics.m の単価は未確認）。

| 候補 | 範囲（案） | 塩基数の見込み | 時間の見込み | AWS 費用の見込み | 難しさ |
|---|---|---|---|---|---|
| GSE229578 | 3時点すべて（6 run） | 約38 Gb | 約2〜3時間 | 約2〜3 USD（ヒトの star_index 約0.6 を含む） | 低い（10x v3 の設定とヒトの参照を足す） |
| GSE146736 | 1試料（例：Male 2） | 約20 Gb | 約1.5〜2時間 | 約1 USD | 低い（ラベルを rds から CSV に出す） |
| GSE288441 | 1レポーター（例：SoxC 28 run） | 約25〜30 Gb（推測） | 約2時間 | 約1〜1.5 USD | 低〜中（MARS-seq の設定、28 run をまとめて渡す） |
| GSE200198 | 1試料（10x v3） | 約10〜30 Gb（推測） | 約1.5〜2時間 | 約1 USD | 中（バーコードのリードを SRA から取る。参照は GSE288441 と共用） |
| GSE122662 | 1時点（serum、C1＋C2 の BAM） | 約7〜25 Gb | 約1.5〜2時間 | 約1 USD | 中（BAM → FASTQ、wot の細胞 ID との照合） |
| GSE98664 | 時間経過の 456細胞 | 約147 Gb | 約6〜8時間 | 約6〜7 USD | 中〜高（SmartSeq モード、456 個の SRA） |
| GSE75478 | 個体1つ | 約300 Gb（推測） | 約10〜12時間 | 約12 USD | 高（SmartSeq モード、1,000 個以上の SRA、FACS でラベル付け） |
| GSE79866 | 全168細胞 | 約42 Gb | 約2〜3時間 | 約2 USD | 中（SmartSeq モード、ラベルの対応が未確認） |
| GSE121617 | 1ライブラリ | 約10〜15 Gb | 約1.5〜2時間 | 約1 USD | 中（Drop-seq、GFF3 → GTF） |
| GSE160701 | DMSO の1時点 | 約26 Gb | 約2時間 | 約1〜1.5 USD | 中（Drop-seq 系、UMI の長さの確認） |
| GSE277281 | 2時点 × 1試料 | 約140 Gb | 約5〜6時間 | 約6 USD | 中（FASTQ が大きい、配列名の付け替え） |
| GSE114218 | 2時点（BAM） | 約28 Gb | 約2時間 | 約1.5 USD | 中（BAM → FASTQ、ラベルを自分で作る） |
| GSE119945 | 数十ウェル | 約50 Gb〜（推測） | 不明 | 数 USD〜（推測） | 高（sci-RNA-seq3） |
| GSE106269 | 10x の1試料 | 約25 Gb（推測） | 不明（star_index に約300 GB のメモリ） | star_index だけで数十 USD の恐れ（推測） | 高 |

- 手作業は、1件あたり入力の確認・ラベルの準備・記録で半日〜1日を見込む（推測）。ラベルを自分で作る候補（GSE114218・GSE75478 など）は、さらに増える。
- 作業量を抑えるためにも、ラベルと細胞 ID の対応が公開されている候補を優先するのがよい。

### 4.2 今のワークフローに足りないもの（本番の前に要る）

| # | 足りないもの | 要る候補 | 案 |
|---|---|---|---|
| 1 | 公開 h5ad の無い本番の velocity の入力（to_anndata の h5ad ＋ 細胞型アノテーションの CSV〔細胞 ID・ラベル・埋め込み〕） | すべて | velocity_batch は既に細胞型アノテーションの CSV（annotation）を読み、埋め込みもアノテーションから（`from: annotation`）か作り直し（`from: recompute`）で用意できる。足りないのは、to_anndata の h5ad（S3 の run の出力）を velocity_batch の matrix に渡す経路と、細胞 ID の形（例：試料 ＋ バーコード）を STARsolo の CB に合わせる変換。X を spliced にするか Gene にするかも決める（練習 B は spliced） |
| 2 | ケミストリの追加 | 10x v3（GSE229578・GSE200198・GSE277281）、Drop-seq（GSE121617・GSE160701）、MARS-seq（GSE288441） | `config/chemistries.yaml` に足す。10x v3 は CB 16 ＋ UMI 12 と v3 のバーコードの一覧。Drop-seq はバーコードの一覧が無い（`--soloCBwhitelist None`）。MARS-seq は著者の表を使う |
| 3 | 1試料が複数の run（レーン）のとき | GSE229578（2レーン）、GSE146736（4レーン）、GSE288441（28 run など） | sra_to_fastq と fastq_counts が FASTQ の一覧を受け取れるようにする（STAR の `--readFilesIn` はカンマ区切りで複数のファイルを読める） |
| 4 | GTF の gene_biotype で絞らない設定、GFF3 → GTF | ヒト・マウス以外のすべて（ヒドラは GFF3） | star_index に「絞らない」設定を足す。GFF3 は gffread で GTF に直すタスクを足す。expected_genes の照合は、絞らない場合の遺伝子数で行う |
| 5 | プレート型の全長法（細胞ごとの FASTQ） | ①の3件、GSE79866、GSE99844 | STARsolo の `--soloType SmartSeq`（細胞ごとの FASTQ の一覧）。Velocyto の特徴量がこのモードで出るかは未確認なので、先に合成データで確かめる |
| 6 | BAM → FASTQ | GSE114218、GSE122662、GSE106269 | 10x の bamtofastq のタスクを足すか、velocyto run で BAM から直接数える（どちらも未確認） |

- おすすめの4件に要るもの
  - GSE229578：1・2・3
  - GSE146736：1・3・4
  - GSE288441：1・2・3・4
  - GSE98664：1・5
- ①を後回しにすれば、最初に要るのは 1〜4 になる。

## 5. ウニとの比較に関わる点（仮説の材料。断定しない）

- 候補にウニは無い。海産の無脊椎動物は、ホヤ（GSE99844・GSE160701）とイソギンチャク（GSE288441・GSE200198）である。
- ホヤでは、同じ研究室の後続研究（Bernadskaya 2025、別データ）が次のように報告している。
  - unspliced はリードの約6%しか無かった。
  - RNA velocity の流れが一部逆になった。
  - 理由として、ゲノムがコンパクトで単一エクソンの遺伝子が多いことを挙げている。
- 「ゲノムの構造（イントロンの少なさ、遺伝子の密度）や 3' UTR のアノテーションの不足で unspliced が少なく、velocity が不安定になる」という仮説を、ほかの生物種でも確かめられる。
  - 確かめる指標は、生物種ごとの unspliced の割合と、velocity の結果。
  - 3' UTR のアノテーションが足りない例：イソギンチャクの NVE モデルは 3' UTR が無く、著者が 1 kb 延ばした。ヒドラにも 3' UTR の短いモデルがある。
- 練習 B では、STARsolo の unspliced が velocyto.py より約2割少なかった。生物種の間で unspliced の割合を比べるときは、同じ集計ツールで比べる。

## 6. 未確認の点（主なもの）

- GSE114218 の 10x の版（v1 か v2）と、BAM の CB/UB のタグ。
- GSE122662 の wot の細胞 ID と、BAM の CB との対応。
- GSE288441 の UMAP の座標の有無（RDS の中身）。
- GSE146736 の v7 と v10 の遺伝子 ID の違い。
- GSE160701 の UMI の長さ（8 か 9 nt）。
- GSE200198 の v2 と v3 の試料の区別（バーコードの先頭から推測したもの）。
- STARsolo の SmartSeq モードで Velocyto の特徴量が出るか。
- SIMRbase（イソギンチャクの Nv2）の配布ファイルの形式（接続できなかった）。
- 主な見込みの値（塩基数・費用・時間）は推測。run の後に実績で直す。
