# GSE98664（マウス ES → 原始内胚葉、RamDA-seq）本番：時間経過の 421 細胞の FASTQ からの velocity

- 作成日：2026-11-29
- 状態：**解析完了・おおむね整合**（2026-11-30 受託者判定。17節）。集計は案 A（3節）、細胞セットは著者の TPM の表の 421 細胞、PCR の重複も数える、参照は Ensembl 84 の使い回し
  （2026-11-29 受託者判断。9節）。ワークフローは sra_cells_to_fastq 版2・fastq_counts 版7（時点ごと）・fastq_compare 版5・fastq_annotated_input 版3・velocity_batch 版7
  （docs/workflows.md「1細胞 = 1 run の SRA → 10x の形の FASTQ」）。5時点まとめての STARsolo（fastq_counts 版6）は集計が終わらず止め、時点ごとに分けて流した（10節）。
  結果は 11〜14節（unspliced の割合 0.387、velocity 遺伝子 1,663／1,451、latent time は時点の順）。
- 分類：①ヒト・マウス／単純（本番。論文は RNA velocity をしていない。diffusion map の DC1 を擬似時間にしている）
- 論文：Hayashi T ほか、Nat Commun 2018;9:619、doi:10.1038/s41467-018-02866-0（https://pmc.ncbi.nlm.nih.gov/articles/PMC5809388/ ）
- 系：Gata6-GR を持つ ES 細胞（5G6GR）を、デキサメタゾンで原始内胚葉（PrE）へ誘導する（論文の Methods「Cell culture」）。

## 1. 範囲と、SRA の run と細胞・時点の対応

- GEO の Series の説明（overall_design の (2)）：「456 RamDA-seq samples with mouse ES cells collected 0, 12, 24, 48, and 72 h after the induction」。
- ENA の filereport（PRJNA385832、1,507 run）の試料名 `RamDA_mESC_<時点>h_<ウェル>` で、時間経過の 456 run を取り出した。
  1 run = 1 試料（GSM）= 1 細胞。すべて片側（SINGLE）、NextSeq 500。
- 対応表：`docs/reports/GSE98664/GSE98664_timecourse_runs.tsv`（細胞 ID〔試料名〕・SRR・GSM・時点・リードの数・塩基数・FASTQ の大きさ・著者の表に入っているか）。

| 時点 | 細胞（run） | うち著者の TPM の表にある細胞 | リードの数（中央値・最小〜最大、百万） | 塩基数 | FASTQ（gzip） |
|---|---|---|---|---|---|
| 0 h | 92 | 90 | 4.53（3.62〜5.11） | 27.7 Gb | 14.5 GB |
| 12 h | 91 | 68 | 4.68（3.12〜5.87） | 28.8 Gb | 14.8 GB |
| 24 h | 93 | 90 | 4.77（3.36〜6.68） | 30.9 Gb | 16.5 GB |
| 48 h | 87 | 82 | 5.13（3.44〜7.70） | 30.3 Gb | 15.9 GB |
| 72 h | 93 | 91 | 4.57（3.71〜5.83） | 29.1 Gb | 15.4 GB |
| 計 | **456** | **421** | 計 21.6 億 | 146.9 Gb | 77.0 GB |

- **著者の処理済みの表は 421 細胞**（GEO の補足ファイル `GSE98664_tpm_sailfish_mergedGTF_RamDA_mESC_differentiation_time_course.txt.gz` の列。
  456 のうち 421 がすべて入り、表にだけある細胞は無い）。論文の Methods「Defining "outlier cells"」に、一意にマップしたリードが Q1 − 1.5 × IQR より少ない細胞と、
  rRNA のリードの割合が Q3 + 1.5 × IQR より多い細胞を外れ値として除いたとある。35 細胞はこれで除かれたものと考えられる（推測。除いた細胞の一覧は公開されていない）。
  12 h が 23 細胞と多い。
- 指示は「456 細胞すべてを著者の細胞として使う」。対応表の `in_author_tpm` で 421 細胞を区別できるようにした（6節の決めていただきたいこと）。

## 2. リードの構成（先頭のリードで確かめた）

各時点の最初の細胞（SRR5516688・SRR5516780・SRR5516871・SRR5516964・SRR5517051）の ENA の FASTQ の先頭 3 MB（約 1 万リード）を取り、Mac で数えた。

| 項目 | 結果 |
|---|---|
| リード | 片側。リードの名前は `SRR….n n/1` の1本だけ |
| 長さ | 最長 76 bp（76 bp が 38〜47%、75 bp が約 17%）、最短 35 bp。**アダプターを切った後のリード**（GEO の data_processing：fastq-mcf の `-l 36 --lowcomplex-pct 74 --homopolymer-pct 74 -k 4`。論文の Methods はシーケンスを「single-read 76 cycle」と記載）。ENA の平均の長さは細胞ごとに 62〜72 bp |
| Nextera のアダプター（CTGTCTCTTATACACATCT）の全長 | リードの中に 0%（切られている） |
| アダプターだけのリード | リードの始まりが ME の末尾（CTTATACACATCT…）で、その後が i7 のインデックスと P7（…ATCTCGTATGCCGTCTTCTGCTTG）のリード（挿入の無いアダプターの二量体）が **0.2〜4.8%** 残る。ゲノムには載らないので、集計の数には入らない見込み |
| ポリ A・ポリ T（15 塩基） | 0.01% 以下 |
| ポリ G（15 塩基。NextSeq の空のリード） | 0.01〜0.07% |
| 先頭の塩基の偏り | 先頭の約 10 塩基で塩基の割合が偏る（Tn5〔Nextera XT〕の切れ目の偏りの形。推測）。RamDA-seq の NSR プライマーの配列そのものはリードの始まりに見えない |
| 鎖 | **区別なし**。ライブラリは Nextera XT（論文の Methods「Sequencing library DNA preparation was performed using the Tn5 tagmentation-based method with … Nextera XT」）。論文の Discussion にも「It is also important to achieve strand-specific sequencing in RamDA-seq」とあり、鎖の区別が無いことが前提 |
| UMI・細胞バーコード | 無い（1 run = 1 細胞） |

- リードの切り直しはしない（著者が切った後の FASTQ が SRA にある）。アダプターの二量体はマップされないので、そのまま渡す案。

## 3. STARsolo の SmartSeq モードで Velocyto の行列が出るか（合成データ）

`tests/test_starsolo_smartseq_synthetic.py`（fastq イメージ fastq2.7.11b-1、STAR 2.7.11b、Mac の Docker でネットワークを切って実行。6 件とも通った）。
合成データ：fastq_counts のテストと同じ合成ゲノム（遺伝子 3 つ）、細胞 6 個の細胞ごとの FASTQ（片側 76 bp、UMI 無し、半分のリードは遺伝子と逆向き、
エキソンをまたぐリード・エキソンの中のリード・イントロンにかかるリード、同じ配列の写し）。細胞の一覧は `--readFilesManifest` で渡した。

| 確かめたこと | 結果 |
|---|---|
| `--soloType SmartSeq` ＋ `--soloFeatures Gene GeneFull Velocyto` | **STAR が止まる**：「EXITING because of fatal PARAMETERS error: --soloFeatures Velocyto is presently not compatible with --soloType SmartSeq .」 |
| `--soloType SmartSeq` ＋ `Gene GeneFull`（`--soloStrand Unstranded`、`--soloUMIdedup NoDedup`） | 動く。細胞は manifest の細胞名、Gene はエキソンの中 ＋ エキソンをまたぐリードと一致（逆向きのリードも数える） |
| 同じ、`--soloUMIdedup Exact`（始まりと終わりが同じリードをまとめる） | 写しの分（と、偶然同じ位置になったリード）だけ減る |
| **代わりの案 A（仮のバーコード）**：細胞ごとに 16 塩基の仮のバーコード、リードごとに違う 12 塩基の仮の UMI を R1 として作り、10x と同じ `CB_UMI_Simple`（`--soloUMIdedup Exact`、`--soloStrand Unstranded`、`--soloCBmatchWLtype Exact`）で数える | **Velocyto の spliced・unspliced・ambiguous が出る**。spliced はエキソンをまたぐリード以上、unspliced はイントロンにかかるリードと一致。Gene は SmartSeq モードの NoDedup と一致 |

- STARsolo は同じ塩基だけの UMI（AAAAAAAAAAAA など）を数えない。案 A で 0 番目の UMI を AAAAAAAAAAAA にしたら1リード減ったので、テストでは飛ばした。
  本番では1細胞あたり最大 770 万リードなので、CCCCCCCCCCCC（559 万番目）なども飛ばす必要がある。

### 3.1 代わりの案の比べ（決めていただきたいこと）

| | 案 A：仮のバーコード ＋ STARsolo（CB_UMI_Simple、Velocyto） | 案 B：velocyto の `run-smartseq2`（BAM から数える） |
|---|---|---|
| 数え方 | STARsolo の Velocyto（本番3件・練習 B と同じ規則）。spliced・unspliced・ambiguous | velocyto の SmartSeq2 の規則（`velocyto/logic.py` の `class SmartSeq2`：鎖を見ない、層は spliced・unspliced・ambiguous・spanning） |
| 他のデータとの比べやすさ（4〜6節の unspliced の割合） | **同じツール・同じ規則**で比べられる（練習 B では、同じ細胞で STARsolo の unspliced が velocyto より約2割少なかった。ツールをそろえるのが大事） | 規則とツールが違う。他のデータと比べるときに、その差を分けられない |
| 手順 | SRA → FASTQ の後に、細胞ごとの FASTQ を時点ごとの R1（仮のバーコード ＋ 仮の UMI）・R2 にまとめるタスクを足す。fastq_counts はそのまま使い、鎖（Unstranded）・照合（Exact）・細胞の判定（None）を入力で変えられるようにする | STAR で細胞ごとに BAM を作り（manifest のリードのグループで分ける）、並べ替えて velocyto に渡すタスクを足す。velocyto のイメージ（velocyto0.17.17-1）は既にある |
| 時間・費用（見込み） | fastq_counts（STARsolo 1 回）約 2〜2.5 時間・約 3.5 USD（練習 B の 98 Gb・86 分・2.3 USD から塩基数で比例） | STAR の BAM 出力 約 2〜3 時間 ＋ velocyto 456 BAM（数時間。未確認）。約 4〜6 USD（推測） |
| 危うい点 | 仮の UMI の付け方の間違い（同じ塩基だけの UMI など）。合成データのテストで押さえられる | velocyto 0.17.17 の SmartSeq2 の規則は、STARsolo の Velocyto と同じ結果にならない。数時間の run の失敗の恐れ |

- **おすすめは案 A**。理由：(1) この案件の比べる軸（unspliced の割合）を他のデータと同じツール・同じ規則で出せる、(2) 今のワークフロー（fastq_counts 以降）をほぼそのまま使える、
  (3) 合成データで Velocyto の数が正しいことを確かめられた。
- 案 A でも、10x（鎖を区別する、UMI で分子を数える）とは、次の2点が違う。比べるときに必ず書く。
  - 鎖の区別が無い（`--soloStrand Unstranded`）。逆向きに重なる遺伝子のリードは、どちらの遺伝子か決められず数えられない。
  - UMI が無いので、分子ではなく**リードの数**を数える（PCR の重複も数える。論文の sailfish の定量もリードの数）。
- 案 B は、案 A の結果の確かめとして、一部の細胞（例：各時点 5 細胞）だけで比べる使い方もできる（今はしない）。

## 4. 参照：練習 B の Ensembl 84 の STAR のインデックスを使い回せるか

`config/references.yaml` の `ensembl84`（GRCm38 primary assembly ＋ Ensembl 84 の GTF を 3 つの gene_biotype〔protein_coding・lincRNA・antisense〕に絞ったもの、
`--sjdbOverhang 150`、STAR 2.7.11b。`references/star/ensembl84_sjdb150/`、27 GB）。

| 点 | 判断 |
|---|---|
| ゲノムと遺伝子の版 | 論文は mm10 ＋ GENCODE vM9。GENCODE vM9 は Ensembl 84 と同じ遺伝子の版（GENCODE の版の対応）、mm10 は GRCm38 と同じ組み立て。座標と遺伝子のモデルは同じ（GENCODE は chr 付きの名前、Ensembl は付かない。細胞の数え方には関係しない） |
| `--sjdbOverhang 150` を 76 bp のリードに使ってよいか | **使ってよい**。STAR のマニュアル（2.7.11b、`--sjdbOverhang`）は「ideally = (mate_length - 1)」とし、リードより長い値は、スプライスの接合部の前後にリードの長さより長い配列を持つだけで、短いリードの照合を妨げない（STAR の作者の説明。推測を含む）。作り直す（75 にする）と約 0.5 USD・約 45 分 |
| 3 つの biotype に絞っていること（total RNA の RamDA-seq に合うか） | **velocity には使ってよいが、論文の定量とは遺伝子の集合が違う**。除かれるのは主に processed_transcript・snoRNA・miRNA・misc_RNA・rRNA・偽遺伝子など。論文が強調する non-poly(A) の転写産物のうち、ヒストン（protein_coding）・Neat1（lincRNA）は残る（Ensembl 84 での Neat1 の biotype は未確認）。rRNA（リードの 10〜35%、論文の Discussion）は遺伝子に数えられない方がよい。除いた遺伝子に重なるリードは、残した遺伝子のイントロンにあれば unspliced に入る（影響は小さいと考える。推測） |
| 他のデータとの比べやすさ | 練習 B（マウス、10x）と同じインデックスになり、unspliced の割合をツールと参照をそろえて比べられる（使い回す利点） |
| 論文の新しい転写産物（mergedGTF）を足すか | 足さない（Ensembl 84 にない遺伝子は数えない）。論文の再現ではなく scVelo での試行なので、アノテーションは他のデータの考え方にそろえる |

- **おすすめ：使い回す**（作り直さない）。S3 にインデックスが残っていることは 2026-11-29 に確かめた（references/star/ensembl84_sjdb150/ の tar 1つ、26.9 GB）。run の前に head-object で CRC64NVME も照合する。
- 作り直す場合の見積もり（sjdbOverhang 75、または絞らない GTF）：star_index 版3、約 45 分・約 0.5 USD。

## 5. 細胞セット・ラベル・既知の方向（案。run の前に datasets.yaml に書く）

- 細胞：456 細胞すべて（指示どおり）。細胞 ID は試料名（`RamDA_mESC_00h_A04` など）。著者の表の 421 細胞を `in_author_tpm` で区別する。
- ラベル：時点（0h・12h・24h・48h・72h）。ES・PrE の細胞型のラベルは公開されていない。
- 埋め込み：公開されていない（論文の Fig. 3a は diffusion map。座標の表は GEO・論文の補足に見当たらない）。velocity_batch で作り直す（`from: recompute`）。
  CBDir は作り直した埋め込みの上の値なので参考扱い（GSE229578 と同じ）。
- expected_transitions：時点の遷移ペア 0h → 12h → 24h → 48h → 72h（隣り合う4ペア）。
  - 出典：論文の Methods「Analyses of time-series data」（diffusion map の DC1 を擬似時間とした）と Fig. 3a（時点で色分けした diffusion map）。
    Results に「Diffusion map analysis revealed variability within cells even at the same time points」とあり、同じ時点の中のばらつきは大きい。
- マーカー（velocity の向きを見るときの補助。図に出す候補）
  - ES：Nanog・Pou5f1・Zfp42・Sox2（論文の Fig. 1 の凡例で、mESC の遺伝子として RT-qPCR に使った4つ）。
  - PrE：Gata6（誘導の導入遺伝子。内在の Gata6 との区別はリードでは付かない）、Gata4（論文の Results に「GATA4, a late PrE marker」、
    出典は Frankenberg S ほか Dev Cell 2011;21:1005〔論文の文献 34〕）。Sox17・Pdgfra は一般の知見（Frankenberg 2011 の PrE の段階の記述。未確認）。
- 細胞周期のデータ（G1・S・G2M の 277 細胞）、C1-RamDA-seq、batch effect の 384 細胞は使わない。

## 6. unspliced の割合を記録できるようにする（この案件の考察の大事な点）

- RamDA-seq はランダムプライミングの total RNA の方法で、イントロンのリードが多い（論文の Results「Due to the large number of intronic reads (Supplementary Fig. 4i)」）。
  3' 端の 10x（練習 0.10〜0.18、本番 0.05〜0.22）と比べてどう出るかを必ず記録する。
- 記録の仕方（今のワークフローで出るもの）：fastq_compare の qc（細胞ごとの spliced・unspliced・ambiguous の合計と u/(s+u)）、velocity_batch の inspect_input（全体の割合）、
  時点ごとの割合（GSE146736・練習 B の `unspliced_fraction_by_*` と同じ表）。
- 案 A では「リードの数」の割合になる（10x は UMI の数）。鎖の区別が無いことと合わせて、production_summary.md の表に注記する。

## 7. 456 個の SRA の取得と FASTQ への変換（案。3節の方法が決まってから直す）

- 今の copy_sra.sh・sra_to_fastq（版3）は「1試料の複数の run」を前提にし、sra_to_fastq は run ごとに1タスク（scatter）。456 run を同じ形で流すと、
  タスクが 456 個（各1分以上の課金、1タスク 4 vCPU）になり、待ちと費用が増える（456 × 約3分 × omics.c.xlarge で約 6 USD の恐れ。推測）。
- **案：時点ごとに1タスク（5 タスク）で、1つの run にまとめる**。1タスクが約 90 run を順に fasterq-dump し、案 A なら同じタスクで仮のバーコードの R1・R2 にまとめる。
  - 理由：(1) 1タスクのリードは約 30 Gb で、練習 B の sra_to_fastq（98 Gb を omics.c.4xlarge で 68 分）から約 20〜30 分、(2) 時点ごとに分ければ、失敗した時点だけやり直せる
    （CACHE_ON_FAILURE）、(3) fastq_counts には 5 対の R1・R2 をレーンと同じ形で渡せる（版3 のカンマ区切り）。
  - 1つの run にまとめる理由：run ごとの待ち（約 7 分）を5回払わない。時点ごとに run を分けるのは、1つの run の中で失敗が続くときの次の手にする。
- copy_sra.sh：456 run の SRA（NCBI の公開データの S3、us-east-1）を S3→S3 で写す。GSE288441（28 run）は約 5 分だったので、456 run で約 30〜60 分（推測）。

## 8. 残りの run の見積もり（止めている。案 A・インデックスの使い回しの場合）

| 段階 | 規模 | 時間（見込み） | 費用（見込み） |
|---|---|---|---|
| SRA の写し（copy_sra.sh、run の外） | 456 run、約 60〜80 GB（推測。ENA の FASTQ は 77 GB） | 約 30〜60 分 | 転送料 0〜約 1.5 USD（コピー元の所有者が払う見込み） |
| sra_to_fastq（時点ごと 5 タスク、仮のバーコードの R1・R2 まで） | 147 Gb | 約 1 時間 | 約 2〜2.5 USD |
| fastq_counts（STARsolo 1 回、Unstranded、Velocyto） | 21.6 億リード | 約 2〜2.5 時間 | 約 3.5 USD |
| fastq_compare（to_anndata・qc）・fastq_annotated_input | 456 細胞 | 約 30 分 | 約 0.1 USD |
| velocity_batch | 456 細胞 | 約 20 分 | 約 0.06 USD |
| **計** | | **約 4.5〜5.5 時間**（待ちを含む） | **約 6〜7 USD**（転送料・保存料を除く） |

- 保存料：SRA 約 70 GB ＋ FASTQ（まとめた R1・R2）約 90 GB を判定まで置くと、約 4 USD/月（判定の後に消す。architecture.md 11節）。
- ワークフローの変更の作業（3節で案 A に決まった場合）：sra_to_fastq に「時点ごとにまとめ、仮のバーコードを付ける」タスク、fastq_counts に鎖・照合・細胞の判定の入力、
  chemistries.yaml・make_run_inputs.py・datasets.yaml、合成データのテスト。約 3〜4 時間（推測）。

## 9. 決めたこと（2026-11-29 受託者判断）

1. 集計は案 A（細胞ごとの仮のバーコード ＋ リードごとの仮の UMI で、10x と同じ CB_UMI_Simple の数え方、鎖の区別なし）。
   10x と違う点（鎖の区別が無い、分子ではなくリードを数える）は、この summary と production_summary.md の比べる箇所に必ず書く。
2. 細胞セットは著者の TPM の表の 421 細胞（④ GSE146736 で決めた「著者の細胞セットを使う」に合わせる）。456 との差（35 細胞）は1節の表と
   scripts/gse98664_cells.py の出力に記録する。SRA の取得・FASTQ への変換も 421 細胞だけにした（除いた 35 細胞は写していない）。
3. PCR の重複も含めてリードをすべて数える。
4. 参照は練習 B の Ensembl 84 のインデックスを使い回す（run の前にチェックサムを確かめる）。

以下は相談のときの元の問い（記録として残す）。

### 相談のときの問い

1. 集計の方法：案 A（仮のバーコード ＋ STARsolo）か案 B（velocyto run-smartseq2）か（3.1節。おすすめは A）。
2. 細胞セット：456 細胞すべてか、著者の表の 421 細胞か（1節。指示は 456。421 に絞ると著者の外れ値の除き方にそろう）。456 で解析し、421 との差を記録する案もある。
3. 重複の扱い：リードをすべて数える（PCR の重複も数える。論文の定量と同じ）でよいか。
4. 参照：Ensembl 84 のインデックス（sjdbOverhang 150、3 つの biotype）の使い回しでよいか（4節。おすすめは使い回す）。

## 10. run の経過（2026-11-29〜30）

1. sra_cells_to_fastq 版2（時点ごとに5タスク、1 run）：421 細胞 → 時点ごとの R1・R2（10 ファイル、約 78 GB）。40 分、約 2.3 USD。
   リードの数の合計 2,004,190,485（ENA の read_count の合計と一致）。R1・R2 を raw/fastq/GSE98664_TC/ に写した（files に記録）。
2. fastq_counts 版6（5時点まとめて1回の STARsolo。16 vCPU・64 GiB）：**止めた**（受託者判断）。位置合わせは 1 時間 22 分で終わったが、
   集計（Solo counting）に入ってから 6 時間を超えても STAR の Log.out が進まなかった（run 全体 7 時間 43 分、約 10.5 USD〔Run Analyzer の概算〕。
   メモリ最大 54.2 GiB、CPU 平均 12.8）。UMI の設定は --soloUMIdedup Exact・--soloUMIfiltering は STAR の既定（-）で、1MM_All の総当たりではなかった。
   集計は位置合わせと同じタスクの中なので、キャッシュで位置合わせの分を使い回すことはできない（HealthOmics のキャッシュは終わったタスクの単位）。
3. 直したこと（docs/architecture.md 12節の21）：fastq_counts 版7（--soloUMIfiltering を明示、測定用の --readMapNumber、集計の秒数の記録）。
   datasets.yaml の fastq_input.count_by_group で時点ごとに fastq_counts・fastq_compare を流し（5つの run を並べる）、
   fastq_annotated_input で試料・バーコード → 細胞 ID の表（GSE98664_TC.cell_id_map.tsv）を使ってまとめる。細胞型アノテーションの CSV とは元の細胞 ID（cell_name）で対応づける。
4. 測定（fastq_counts 版7、00h の先頭の細胞だけ。--readMapNumber でリードの数を切る。2つの run を並べて、約 0.4 USD）：

   | 細胞 | リード | 位置合わせ | 集計（Solo counting） | 集計のリードあたり | STARsolo のメモリ最大 |
   |---|---|---|---|---|---|
   | 5 | 21,937,506 | 97 秒 | 36 秒 | 1.64 µs | 29.4 GiB |
   | 20 | 89,292,078 | 383 秒 | 148 秒 | 1.66 µs | 29.4 GiB |

   - 集計の時間はリードの数にほぼ比例した（4.07 倍のリードで 4.11 倍）。この比で 20 億リードは約 55 分になるはずで、5時点まとめての run（6 時間を超えても終わらなかった）は
     比例から大きく外れている。原因は分かっていない（メモリが 64 GiB のうち最大 54.2 GiB まで使われていたことは確か。足りなくなりかけて遅くなった可能性は推測）。
   - 20 細胞：Gene の「UMIs in Cells」35,300,213 が「Unique Reads in Cells Mapped to Gene」と同じで、仮の UMI はまとめられずリードの数どおりに数えられた。
     1細胞あたり Gene のリード 約 177 万、遺伝子 約 12,300。一意に位置が決まったリード 75.3%。

5. 時点ごとの fastq_counts 版7（5つの run を並べた。2026-11-29 23:00〜11-30 00:08）：5つとも COMPLETED。集計（Solo counting）は 9〜13 分で、相談の目安の 60 分を超えなかった。

   | 時点 | 細胞 | リード | 一意に位置が決まったリード | 位置合わせ | 集計（Solo counting） | STARsolo のメモリ最大 | run 全体 | 費用（概算） |
   |---|---|---|---|---|---|---|---|---|
   | 00h | 90 | 405,865,647 | 75.5% | 1,184 秒 | 525 秒 | 32.8 GiB | 47 分 | 0.69 USD |
   | 12h | 68 | 326,217,672 | 73.9% | 1,496 秒 | 539 秒 | 29.9 GiB | 51 分 | 0.81 USD |
   | 24h | 90 | 437,729,919 | 76.1% | 1,970 秒 | 751 秒 | 37.2 GiB | 64 分 | 1.07 USD |
   | 48h | 82 | 416,489,554 | 75.8% | 1,294 秒 | 555 秒 | 33.9 GiB | 45 分 | 0.72 USD |
   | 72h | 91 | 417,887,693 | 75.9% | 1,305 秒 | 545 秒 | 35.6 GiB | 47 分 | 0.73 USD |
   | 計 | **421** | 2,004,190,485 | | | | | | **約 4.0 USD** |

   - 集計のリードあたりは 1.3〜1.7 µs で、測定（4.）の 1.64〜1.66 µs とほぼ同じ。時点ごとに分ければ比例どおりに終わった。
     5時点まとめた run が終わらなかったのは、リードの数（約5倍）だけでは説明できない（原因は確かめていない。メモリの使い方の違いは推測）。
   - メモリの最大は 29.9〜37.2 GiB（割り当て 64 GiB）。CPU の平均は 9.9〜10.6（16 のうち）。
   - 仮の UMI はリードの数どおりに数えられた（UMI の重複除きは Exact、`--soloUMIfiltering -`）。
6. fastq_compare 版5（時点ごと、5つの run を並べた。00:09〜00:23）：各 9〜14 分、計 0.03 USD 未満。著者の細胞セット（author_cells）は 90・68・90・82・91 で、ホワイトリスト（許可リスト）のすべての細胞が入った。
   参考：STARsolo の cell_filter（CellRanger2.2、期待の細胞数＝その時点の細胞数）は、どの時点でも 1 細胞を落とした（使っていない）。
7. fastq_annotated_input 版3（00:25〜00:35）：5試料をまとめ、細胞名を元の細胞 ID（`RamDA_mESC_00h_A04` など）にした。421 細胞・27,998 遺伝子、アノテーションの 421 細胞は全て見つかった（欠け 0）。
   出力の h5ad を s3://<S3_BUCKET>/inputs/GSE98664_TC/ に写し、大きさ・sha256・CRC64NVME を確かめて datasets.yaml の main_input に書いた。
8. velocity_batch 版7（--main、00:36〜00:52）：COMPLETED。14 分、約 0.04 USD。

## 11. 細胞の対応

| 時点 | 456 の run | 著者の TPM の表（421） | STARsolo の細胞（ホワイトリスト） | h5ad の細胞 | velocity に使った細胞 |
|---|---|---|---|---|---|
| 00h | 92 | 90 | 90 | 90 | 90 |
| 12h | 91 | 68 | 68 | 68 | 68 |
| 24h | 93 | 90 | 90 | 90 | 90 |
| 48h | 87 | 82 | 82 | 82 | 82 |
| 72h | 93 | 91 | 91 | 91 | 91 |
| 計 | 456 | **421** | 421 | 421 | **421** |

- 細胞ごとの数が 0 の細胞は無い（Gene・Velocyto とも）。1細胞あたりの Gene の数（＝リードの数）の中央値は時点ごとに 177 万〜215 万。

## 12. unspliced の割合（案 A の数え方。10x と並べて見るときの注意を下に書く）

| 時点 | 細胞 | u/(s+u) | u/(s+u+ambiguous) | 細胞ごとの中央値（最小〜最大） |
|---|---|---|---|---|
| 00h | 90 | 0.394 | 0.370 | 0.392（0.153〜0.484） |
| 12h | 68 | 0.372 | 0.349 | 0.374（0.133〜0.476） |
| 24h | 90 | 0.401 | 0.376 | 0.403（0.237〜0.555） |
| 48h | 82 | 0.362 | 0.341 | 0.358（0.231〜0.558） |
| 72h | 91 | 0.400 | 0.376 | 0.400（0.264〜0.510） |
| **全体** | **421** | **0.387** | 0.363 | 0.387（四分位 0.358〜0.417） |

- 時点の差は小さい（0.36〜0.40）。時点の順に増える・減るという形は無い。
- 10x のデータとの比べ（どれも STARsolo か velocyto の u/(s+u)）

  | データ | 方法 | u/(s+u) |
  |---|---|---|
  | **GSE98664（今回）** | **RamDA-seq（全長・ランダムプライマー・total RNA）、案 A** | **0.387** |
  | GSE229578（本番 ②） | 10x 3' v3.1 | 0.222 |
  | GSE146736（本番 ④） | 10x 3' v3 | 0.080 |
  | GSE288441（本番 ③） | MARS-seq | 0.050 |
  | 練習 GSE103633 | Drop-seq（velocyto） | 0.180 |
  | 練習 GSE132188（A／B） | 10x 3' v2（velocyto／STARsolo） | 0.163／0.133 |
  | 練習 GSE95315 | 10x 3'（velocyto） | 0.104 |

  これまでで最も高く、10x の 2〜8 倍。

- **RamDA-seq と案 A の数え方の違い（10x の値とそのまま比べられない点）**
  1. **プライマーの位置**：10x は oligo-dT で 3' 端の近くだけを読む。RamDA-seq はランダムプライマー（NSR）で転写産物の全長を読み、ポリ A の無い RNA も拾う。
     論文の Results に「Due to the large number of intronic reads (Supplementary Fig. 4i)」とあるとおり、イントロンのリードが多い。今回の高い割合はこれと合う（主な理由と見込むが、分けて確かめていない）。
  2. **分子ではなくリードを数える**：10x は UMI（分子）の数。案 A はリードごとに別の仮の UMI を付けたので、PCR の重複も含めてリードの数になる（9節の3）。
     重複の率がエキソンとイントロンで違えば、比は分子の比からずれる（どちらにずれるかは確かめていない）。数の大きさも 10x と桁が違う（1細胞あたり Gene のリード 約 200 万）。
  3. **鎖の区別が無い**（Nextera XT、`--soloStrand Unstranded`）：10x は向きで遺伝子を決める。今回は逆向きのリードも数えるので、
     遺伝子が重なる場所や、逆向きの転写（アンチセンス）のリードが、その遺伝子のイントロン・エキソンに数えられうる。
  4. **リードが片側で長さが 35〜76 bp**（アダプターを切った後）：10x の R2（90 bp など）より短いリードも多く、エキソンとイントロンの境界にかかるリードの割合が違う。
  5. **参照**：Ensembl 84 の3つの biotype（練習 B と同じ。protein_coding・lincRNA・antisense）。著者の定量（Sailfish、独自にまとめた GTF）とは違う。
- このため、production_summary.md の「unspliced の割合」の比べでは、GSE98664 を「全長・リードの数・鎖なし」と注記して別扱いにする。

## 13. velocity（velocity_batch 版7、2026-11-30）

前処理：min_shared_counts 20 で 27,998 → 16,230 遺伝子 → HVG 2,000 → PCA 30・近傍 30（A と同じ条件）。埋め込みは作り直した UMAP（著者の diffusion map の座標は公開されていない）。
latent time の起点は 00h（指定）。

| 項目 | stochastic | dynamical |
|---|---|---|
| velocity 遺伝子 | 1,663 | 1,451 |
| CBDir の平均（4ペア。作り直した UMAP 上なので参考） | 0.573 | 0.337 |
| CBDir の平均（境界の細胞が 20 以上の2ペア） | 0.327 | 0.311 |
| ICVCoh の平均（5時点） | 0.923 | 0.929 |

**CBDir（作り直した UMAP 上。参考扱い）**

| 遷移ペア（起点 → 終点） | stochastic | dynamical | 境界の細胞 | 印 |
|---|---|---|---|---|
| 00h → 12h | 0.847 | 0.896 | 1 | 境界が少ない |
| 12h → 24h | 0.286 | 0.161 | 32 | |
| 24h → 48h | 0.792 | −0.169 | 3 | 境界が少ない（モデルで符号が変わる） |
| 48h → 72h | 0.369 | 0.460 | 70 | |

- 00h は UMAP の上で他から離れた島になり、近傍のグラフ（30 近傍）で 12h と隣り合う細胞は 1 つだけ。00h → 12h の値はほぼ1細胞で決まる。
- 24h → 48h も境界が 3 細胞で、モデルで符号が変わる。
- 境界が 20 以上の2ペア（12h → 24h、48h → 72h）は、両モデルで正（0.16〜0.46）。大きくはない。

**ICVCoh（高次元）**

| 時点 | stochastic | dynamical |
|---|---|---|
| 00h | 0.935 | 0.936 |
| 12h | 0.928 | 0.978 |
| 24h | 0.930 | 0.972 |
| 48h | 0.924（82 のうち 81 を評価） | 0.857 |
| 72h | 0.899 | 0.899 |
| 平均 | 0.923 | 0.929 |

- これまでの全データ（本番 0.56〜0.91、練習 0.57〜0.89）で最も高い。時点の中の向きはよくそろっている。
  ただし細胞が 421 と少なく、30 近傍が各時点（68〜91 細胞）の3〜4割にあたるので、近傍の平均で向きがそろいやすい可能性がある（推測）。

**図**（作り直した UMAP 上。色は時点。scanpy の既定の色）

| 図 | ファイル |
|---|---|
| 流線（stochastic／dynamical） | `GSE98664_TC.stochastic.umap.stream.png`／`GSE98664_TC.dynamical.umap.stream.png` |
| 矢印（stochastic／dynamical） | `GSE98664_TC.stochastic.umap.arrow.png`／`GSE98664_TC.dynamical.umap.arrow.png` |
| latent time（dynamical、起点 00h） | `GSE98664_TC.dynamical.umap.latent_time.png` |

**見たこと**（目で見たもの）
- UMAP の配置：00h（左下）は離れた島。12h（中央）も島で、24h・48h の細胞が数個まじる。24h（右上の左）と 48h・72h（右上の右）は隣り合い、48h と 72h はほぼ重なる（72h が下側に伸びる）。
  論文の diffusion map（Fig. 3a）でも 0h と 12h 以降が分かれ、時点の中のばらつきが大きいとされている。
- 流線：右上の領域で、24h から 48h・72h の方へ（左から右へ）流れ、その後 72h の下の方へ向かう。両モデルで同じ形。
  12h の島は上下に流れ、00h の島の流れは短く、まとまらない（島の間は流線ではつながらない）。
- latent time：00h（0、起点に指定）→ 12h（約 0.3〜0.4）→ 24h（約 0.6）→ 48h（約 0.7〜0.8）→ 72h（約 0.9〜1）と、**時点の順に並ぶ**。72h の中でも下側ほど遅い。
  12h の島にまじる 24h・48h の細胞は、12h と同じくらいの値。

## 14. 論文との比較

論文（Hayashi 2018）は velocity をしていない。比べるのは、diffusion map の DC1（擬似時間）が時点の順に並ぶこと（Methods「Analyses of time-series data」、Fig. 3a）と、今回の velocity の向き・latent time。

| 論文の記述 | 今回の結果 | 判断（17節の判定） |
|---|---|---|
| ES（0h）→ PrE（72h）へ時点の順に進む（DC1 の順） | latent time は時点の順に並んだ（目で見た範囲）。CBDir は境界の細胞が 20 以上の2ペア（12h → 24h、48h → 72h）で両モデルとも正（0.16〜0.46）。流線は 24h → 48h・72h の向き | **おおむね整合**（CBDir は作り直した埋め込み上で参考、latent time は起点を 00h に指定） |
| 0h と 12h の間の変化（Dex で Gata6 を誘導した直後） | UMAP の上で 00h が離れた島になり、境界の細胞が 1 つで測れない | **判断できない** |
| 同じ時点の中のばらつきが大きい（Results） | 12h の島に 24h・48h の細胞がまじる。48h と 72h は重なる | 似た傾向（数値では比べていない） |

**注意**
1. 埋め込みは作り直した UMAP で、論文の diffusion map ではない。CBDir は参考扱い（GSE229578 と同じ）。
2. latent time の起点を 00h に指定しているので、00h が最も早いのは指定による。12h〜72h の順は指定していない。
3. 細胞が 421 と少なく、時点の島が離れているので、隣の時点への境界は少ない遷移ペアがある。
4. マーカー（Nanog・Pou5f1・Gata6・Gata4）の発現・velocity の図は出していない（今のワークフローに無い。次の手として 16節に残す）。

## 15. 費用と時間

| 段階 | run | 時間（run 全体） | 費用（Run Analyzer の概算） |
|---|---|---|---|
| sra_cells_to_fastq 版2 | 1 | 40 分 | 約 2.3 USD |
| fastq_counts 版6（5時点まとめ。止めた） | 1 | 7 時間 43 分 | 約 10.5 USD |
| 集計の時間の測定（版7、5・20 細胞） | 2 | 各 約 20 分 | 約 0.35 USD |
| fastq_counts 版7（時点ごと） | 5（並べた） | 45〜64 分 | 約 4.0 USD |
| fastq_compare 版5（時点ごと） | 5（並べた） | 10〜14 分 | 0.03 USD 未満 |
| fastq_annotated_input 版3 | 1 | 10 分 | 0.01 USD 未満 |
| velocity_batch 版7 | 1 | 14 分 | 約 0.04 USD |
| **計** | | | **約 17.3 USD**（うち止めた run 約 10.5 USD） |

- 今回の流し（2026-11-29 23:00 開始 → 11-30 00:52 velocity_batch 終了）：約 1 時間 52 分、約 4.1 USD。見込み（約2〜2.5時間・約4〜6 USD）の範囲。
- 止めた run が無ければ約 6.8 USD。8節の見込み（約 6〜7 USD）とほぼ同じ。
- 保存料（2026-11-30 に S3 で測った大きさ。約 0.025 USD/GB 月）：16節。

## 16. 残っていること・片付け（2026-11-30 に実施。消す前に一覧を出し、消した後に確かめた）

- 消す前に一覧（441 件、210.6 GB）を出し、SRA 419 件は細胞の表の run・大きさと、二重の FASTQ は raw/fastq/ の名前・大きさと一致することを確かめた。
- 一覧のキーだけを指定して消した（エラー 0）。消した後の一覧で、対象はすべて 0 件、対象以外のオブジェクトは名前・大きさとも変わっていなかった。
- datasets.yaml に、FASTQ 10 本は `s3_deleted: "2026-11-30"`、SRA と登録者の FASTQ は `fastq_input.sra_deleted: "2026-11-30"` と書いた（make_run_inputs.py はどちらもあると止まる）。

| もの | 大きさ | 月額 | 扱い | 理由 |
|---|---|---|---|---|
| sra_cells_to_fastq の run の出力の R1・R2（r1_fastq_gz・r2_fastq_gz、10 ファイル） | 78.1 GB | 約 1.95 USD | **削除した**（10 件） | raw/fastq/GSE98664_TC/ と大きさ・CRC64NVME が一致する二重の写し。run の入力は raw/fastq/ を読む。細胞ごと・時点ごとの集計の表（数 KB）は残す |
| raw/fastq/GSE98664_TC/（R1・R2、10 ファイル） | 78.1 GB | 約 1.95 USD | **削除した**（10 件） | SRA から sra_cells_to_fastq で作り直せる（40 分、約 2.3 USD） |
| raw/sra/ の GSE98664 の 419 run | 54.1 GB | 約 1.35 USD | **削除した**（419 件） | NCBI の公開の S3 から copy_sra.sh で写し直せる |
| raw/fastq_src/（公開の S3 に SRA が無い 2 細胞の FASTQ） | 0.38 GB | 約 0.01 USD | **削除した**（2 件） | SRA の登録者の FASTQ から写し直せる |
| fastq_counts 版7 の run の出力（時点ごとの Solo.out など） | 0.22 GB | 小さい | 残す | velocity の入力の元 |
| 止めた run・測定の run の出力 | 0.02 GB | 小さい | 残す（消してもよい） | 測定・止めた run の記録 |
| fastq_compare・annotated_input・velocity_batch の出力、inputs/GSE98664・GSE98664_TC | 約 0.3 GB | 小さい | 残す | |
| Ensembl 84 の STAR のインデックス（練習 B と共用） | 26.9 GB | 約 0.67 USD | 残す | GSE98664 でも使った。他のマウスのデータで使わないなら消す |

- 残った GSE98664 だけの保存は約 0.6 GB（約 0.02 USD/月）＋共用のインデックス（26.9 GB、約 0.67 USD/月）。
- 残っている作業の候補（していない）：マーカー（Nanog・Pou5f1・Gata6・Gata4）の velocity・発現の図、00h の島の扱い（埋め込みの作り方を変える）、
  456 細胞での比べ（35 細胞を足す）。どれも必要になったら行う。

## 17. 判定（2026-11-30）

**基準をそろえた（2026-12-09）**：報告書（docs/report/report.md）3.4 節の基準を当てはめた。判断に使う遷移ペアは、論文の本文・図に向きの根拠があり、caution が無く、境界の細胞が 20 以上の遷移ペア。下の判定の日付と、判定のときの文面は変えない。
- 判断に使う遷移ペア：12h → 24h（境界 32）と 48h → 72h（境界 70）。どちらも両モデルで正。00h → 12h（境界 1）と 24h → 48h（境界 3）は判断できないだけで不一致ではないので、他の結果との矛盾には数えない。
- 整合の判定：**おおむね整合**（変わらない）。

受託者の判定（2026-11-30）：
- **状態：解析完了**。
- **論文との整合：おおむね整合**。根拠は次の2つ。
  - latent time が時点の順に並んだ。起点は 00h を指定したが、12h 以降の順は指定していない。
  - 境界の細胞が十分な2ペアの CBDir が、両モデルで正（12h → 24h：0.286／0.161、境界 32。48h → 72h：0.369／0.460、境界 70）。
- **判断できない遷移ペア**：00h → 12h（境界 1 細胞）と 24h → 48h（境界 3 細胞。モデルで符号が変わる）。
- 注記
  - 埋め込みを作り直したので、CBDir は参考。
  - ICVCoh（0.923／0.929）は、細胞が少ないため高く出やすい。
  - unspliced の割合 0.387 は、RamDA-seq（全長・total RNA）・リードの数（PCR の重複を含む）・鎖の区別なしの数え方なので、10x とはそのまま比べない（12節）。
- **止めた run の記録**：5時点まとめた fastq_counts 版6（10節の2）は、集計が6時間を超えても終わらず止めた（run 全体 7 時間 43 分、約 10.5 USD）。
  時点ごとに分けると、集計は各10分前後（525〜751 秒）で終わった。**原因は未解明**（リードの数の違いだけでは説明できない。メモリの影響は推測）。
- docs/status.tsv の GSE98664 の行を、この判定で更新した（scope・status・summary・reason）。
