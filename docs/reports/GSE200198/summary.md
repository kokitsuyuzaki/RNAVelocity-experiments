# GSE200198（イソギンチャクの発生、2日目のプラヌラ、10x 3' v3、④）本番：run の前の準備・run の結果・velocity の評価

- 状態：**解析完了・部分的に整合**（2026-12-05 受託者の判定。11節）
- 論文：Steger J, Cole AG ほか、Cell Rep 2022;40(12):111370（doi:10.1016/j.celrep.2022.111370）。本文は購読が必要で、読めていない（2026-12-04。
  出版社のページは 403、Europe PMC では非公開）。2026-12-05 にも再び試したが読めなかった：PMC は PMCID が無く（Europe PMC の記録も isOpenAccess N・inPMC N）、
  cell.com・ScienceDirect は 403、bioRxiv の前刷り（doi:10.1101/2022.05.11.491463、bioRxiv の記録のライセンスは cc_no）も本文は 403 で、要旨だけ読めた。要旨（Europe PMC）と、著者の図のコード（https://github.com/technau/CellReports2022 、CC0、
  コミット 44d9aec）、Nv2 への再マップの論文 Cole AG ほか、Front Zool 2024;21:8（doi:10.1186/s12983-024-00529-z、CC BY 4.0、PMC10946136）を使った。
  論文では RNA velocity をしていない（Monocle3 の軌跡と CytoTRACE。コードで確かめた）。
- 設定：`config/datasets.yaml` の GSE200198（`selected_main: true`）、参照は `config/references.yaml` の `janemvect1_1_kikgr_ercc`（③ GSE288441 と同じ）、
  ケミストリは `config/chemistries.yaml` の `10x_v3`。アノテーションは `scripts/gse200198_annotation.py` で作った。
- run ID・所要時間の細部は作業記録を参照（リポジトリには書かない）。

## 1. 対象の範囲：2日目のプラヌラ（planula2d）の神経分泌の細胞（2026-12-04）

GEO の試料は 16（2022 年の 12 は NextSeq 500、2024 年に足した 4 は NovaSeq 6000）。細胞型ラベルと UMAP は UCSC Cell Browser
（https://cells.ucsc.edu/sea-anemone-atlas/ ）にあり、細胞 ID は `<ライブラリ>_<バーコード16文字>-1`。

神経分泌の系列は、Cell Browser の部分集合 `neurosec-subsets/dev`（「PLANULA - PRIMARY POLYP SUBSET」、7 ライブラリ・10,819 細胞）にそろっている。
著者のコード（`DataS6_Merge2Figures.R` の `ectderiv.dev`、Fig. 3C）で作られたもので、ラベルは `IDs.new`（16 種）。ライブラリごとの細胞数（抜粋）：

| IDs.new | planula2d | planula3d | planula4d | planula4d2c | polyp16d | polyp8d | tentaclebud5d |
|---|---|---|---|---|---|---|---|
| progenitor | 557 | 23 | 287 | 140 | 41 | 31 | 281 |
| NPCs | 229 | 105 | 100 | 58 | 15 | 31 | 48 |
| cycling cells | 601 | 198 | 325 | 226 | 63 | 69 | 530 |
| nematocyte | 368 | 153 | 127 | 230 | 87 | 102 | 336 |
| cnidocytes.mature | 98 | 28 | 221 | 174 | 168 | 79 | 290 |
| Nl | 128 | 31 | 24 | 26 | 1 | 6 | 1 |
| Ni+ | 40 | 35 | 123 | 197 | 195 | 264 | 529 |
| 計（16 種） | 2,323 | 705 | 1,418 | 1,343 | 1,010 | 1,071 | 2,949 |
| 10x の版（2節） | v3 | v2 | （未確認） | （未確認） | v2 | （未確認） | v2 |
| SRA（GB）・spot | 3.7・6,494 万 | 4.0・7,758 万 | 20.7・1.84 億 | 11.9・1.06 億 | 3.7・7,060 万 | 10.5・1.64 億 | 7.1・1.26 億 |

**planula2d（GSM6021902）を選んだ**
- 前駆（progenitor 557・NPCs 229）→ 発生途中の刺胞細胞（nematocyte 368）→ 成熟した刺胞細胞（cnidocytes.mature 98）と、ニューロン（Nl 128・Ni+ 40）がそろう。
  ③ GSE288441（成体の SoxC の系列：Progenitor → Developing cnidocytes → Neural 4、Progenitor → Neural 1・2）と同じ形の遷移ペアを作れる。
- v3 で、SRA が最も小さい（3.7 GB、4 run）。polyp16d（3.7 GB）・planula3d（4.0 GB）は v2 で、前駆が少ない（41・23）。
- 1 ライブラリだけなので、時点を分けて流す必要は無い（① の教訓は、複数の時点をまとめるときに当てはまる）。v2 と v3 の試料を混ぜない。
- 細胞セットは、planula2d のうち部分集合に入っている 2,323 細胞（著者の細胞セット。docs/architecture.md 8節の13）。全体のデータ（Cell Browser の all）の planula2d は 3,974 細胞。
- ③ との違い：③ は成体（SoxC>KikGR の陽性細胞を FACS で集めた MARS-seq）、こちらは幼生の全身（10x、細胞を選んでいない）。

## 2. リードの構成と細胞バーコード（2026-12-04）

fastq イメージ（sra-tools 3.4.1）を Mac で `docker run` し、NCBI から先頭だけを読んだ（`vdb-dump -R 1 -C READ_TYPE,READ_LEN,SPOT_LEN`、
`fastq-dump -X 5000 --split-files`）。保存した FASTQ は作業用の一時ディレクトリだけ。照合は Mac で行った（5,000 本の文字列の照合。解析の計算ではない確認として。
GSE229578 などと同じ扱い）。ホワイトリスト（許可リスト）は Cell Ranger 10.1.0 の v3（`3M-february-2018_TRU`）と v2（`737K-august-2016`）。

| run | 試料 | リード（種類・長さ） | v3 と完全一致 | v3 と1塩基違いまで | v2 と完全一致 | N を含む |
|---|---|---|---|---|---|---|
| SRR18643549 | planula2d | I1 8・R1 28（TECHNICAL）、R2 98（BIOLOGICAL） | 94.7% | 97.7% | 1.9% | 32 |
| SRR18643550 | planula2d | 同上 | 95.3% | 97.8% | 1.9% | 5 |
| SRR18643551 | planula2d | 同上 | 96.3% | 98.1% | 1.8% | 10 |
| SRR18643552 | planula2d | 同上 | 94.9% | 97.7% | 1.7% | 43 |
| SRR18643521 | tentaclebud5d | 同上（R1 28） | 6.3% | 7.1% | 95.8% | 18 |
| SRR18643522 | tentaclebud5d | 同上（R1 28） | 6.6% | 7.0% | 96.2% | 1 |
| SRR18643502 | polyp16d | I1 8・R1 26・R2 98 | 6.7% | 7.2% | 92.6% | 168 |
| SRR18643517 | planula3d | I1 8・R1 26・R2 98 | 6.5% | 7.1% | 93.7% | 116 |

- **planula2d は 10x v3**：R1 28 bp（CB 16 ＋ UMI 12）。著者の 2,323 細胞のバーコードは全て v3 のリストにある。
- **R1 の長さだけでは版を決められない**：tentaclebud5d は R1 が 28 bp だが v2 のリストと一致する（v2 の R1 26 bp に 2 塩基多く読んだもの）。
  GEO の記載は「vs2 and vs3 reagents」だけで、試料ごとの版は書かれていない。
- R1 は SRA で TECHNICAL として登録されている。ENA の FASTQ に R1 が無い run があるのはこのため（推測）。`sra_to_fastq` は `--include-technical` で取る。
- ケミストリは `10x_v3`（GSE229578 と同じ。照合と UMI の扱いは STAR の既定）。

## 3. 参照（③ と同じ著者のゲノム jaNemVect1.1 ＋ KikGR ＋ ERCC）

- ③ GSE288441 の参照とインデックス（`references.yaml` の `janemvect1_1_kikgr_ercc`、STAR 2.7.11b、`--sjdbOverhang 65`）をそのまま使う。
  unspliced の割合を ③ と同じ遺伝子モデル・同じ数え方で比べるため（受託者の指定）。S3 のインデックス（3,165,818,880 バイト）の CRC64NVME が記録と一致することを確かめた。
- **sjdbOverhang 65 で R2 98 bp を数えてよいか**：使える。STAR は、リードが sjdbOverhang ＋ 1 より長くても、既知のスプライス部位をまたぐリードを位置合わせできる
  （sjdbOverhang は、既知の部位の両側に足す配列の長さで、片側が 65 塩基以内の部分をその配列で種として探せる。片側が 65 塩基を超えるリードは、
  ゲノムへの位置合わせと、短い側の種をつなげて探す）。STAR のマニュアルは「理想はリードの長さ − 1。多くの場合は既定の 100 でも同じように働く」としている（記憶による。
  2026-12-04 にマニュアルを開いては確かめていない）。spliced・unspliced の判定は、位置合わせの結果をエキソン・イントロンと照らして決めるので、
  sjdbOverhang の違いの影響は小さいと考える（推測）。
  - **注意**：リードの長さ（98 bp）に合わせた値（97）ではなく ③ と同じ 65 のまま数えたのは、③ と数え方（インデックス・位置合わせの条件）をそろえるため。
    ④ の unspliced の割合と velocity 遺伝子の数は、この条件での値である。
  - 作り直す場合の見積もり：star_index（版4）で `--sjdbOverhang 97` のインデックスを作る run が約15分・約 0.1 USD（③ の実績 14分・約 0.1 USD）、
    保存料 約 0.08 USD/月。ただし ③ と数え方の条件が変わるので、今回は作り直さない。
- **著者の遺伝子モデルとの違い**：著者は JGI のゲノム（Vs1）と NVE モデルを 3' 側に 1 kb 延ばした GTF で数えた（GEO の data_processing。2024 年の 4 試料は Nv2）。
  こちらは RefSeq の jaNemVect1.1（3' UTR を含むエキソン）。ラベルは細胞のバーコードで対応づけるので、遺伝子名の違いは差し支えない。
  違いが出うるのは、細胞ごとの UMI 数（著者の細胞の判定と、こちらの数え方の差）。著者の細胞が STARsolo の raw の行列に全てあるかと、
  細胞ごとの UMI 数を、著者の nCount_RNA と比べて確かめる（6節）。

## 4. ラベルと埋め込み

- Cell Browser の3つのファイルを 2026-12-04 に Mac に取得した（大きさは HTTP の Content-Length と一致。Last-Modified 2024-03-13）：
  `neurosec-subsets/dev/meta.tsv`・`UMAP.coords.tsv.gz`、`all/meta.tsv`。提供者は Cole・Steger（Technau 研究室）、版 3（2022-09-09）。
  **ライセンスの記載は無い**（Cell Browser の説明に無い）ので、リポジトリ・報告書には載せず、細胞型アノテーションの CSV を作るのにだけ使う。
- `scripts/gse200198_annotation.py`：planula2d の 2,323 細胞の細胞型アノテーションの CSV（`cell`・`sample`・`cluster`〔IDs.new〕・`seurat_cluster`・`nCount_RNA`・`nFeature_RNA`・
  `global_cluster`〔全体の IDs〕・`umap_1`・`umap_2`）とバーコードの一覧を作る。合成の表のテスト（`tests/test_gse200198_annotation.py`）で確かめた。
  両方を S3 の `inputs/GSE200198/` に置き、大きさと x-amz-meta-sha256 を照合した。
- 埋め込み：部分集合（7 ライブラリ）の著者の UMAP から planula2d の細胞を取り出して使う（作り直さない）。
- **図の出典**：このフォルダの図（流線・矢印・latent time）の座標は、UCSC Cell Browser の sea-anemone-atlas（https://cells.ucsc.edu/sea-anemone-atlas/ 、
  neurosec-subsets/dev の UMAP.coords.tsv.gz。提供者 Cole・Steger、Steger ほか 2022）の著者の UMAP。velocity の矢印・色はこちらの解析の結果。
- ラベルと全体の分類（`global_cluster`）の対応（planula2d の 2,323 細胞）：

| IDs.new | 細胞 | 全体の分類（主なもの） |
|---|---|---|
| cycling cells | 601 | NPC 601 |
| progenitor | 557 | NPC 556 |
| nematocyte | 368 | cnidocyte 363 |
| NPCs | 229 | NPC 226 |
| gland.M | 159 | gland.mucous 157 |
| Nl | 128 | neuronal 127 |
| cnidocytes.mature | 98 | cnidocyte.mature 98 |
| gland.D | 59 | secretory 56 |
| Ni+ | 40 | neuronal 30、NPC 10 |
| S1・spirocyte・neurons.eN.1・S1/FoxQ2d・Ni-・S2 | 34・33・7・5・4・1 | secretory・cnidocyte・neuronal など |

- クラスタ名の意味は、論文の本文が読めないので、名前と全体の分類と Cole 2024 から推測した：NPCs = 神経腺の前駆（Cole 2024「ectodermal neuroglandular progenitors (NPC)」）、
  Ni+・Ni- = INSM 陽性・陰性のニューロン（Cole 2024 の N1・N2）、Nl = 幼生のニューロン（Cole 2024 の N1.L）、tRM = 触手の牽引筋（著者のコードの変数名）。
- ラベルの「+」「/」「.」が解析の全段階を通ることを、合成データのテスト（`tests/test_pipeline.py` の `test_label_names_with_symbols`）で確かめた。

## 5. 既知の分化方向（expected_transitions）

| 遷移ペア | ③ の対応する遷移ペア | 出典 | 印 |
|---|---|---|---|
| progenitor → nematocyte | Progenitor → Developing cnidocytes | 要旨「neurons, stinging cells, and gland cells arise from a common multipotent progenitor population」 | |
| nematocyte → cnidocytes.mature | Developing cnidocytes → Neural 4 | クラスタ名と全体の分類（cnidocyte → cnidocyte.mature）。Cole 2024「Cnidocyte trajectories described in Steger et al. 2022 are recovered (Fig. 6)」 | caution |
| progenitor → Nl | Progenitor → Neural 1・2 | 要旨（同上） | caution（Nl の意味は推測。progenitor と NPCs のどちらが直接の起点か分からない） |
| progenitor → Ni+ | 同上 | 要旨（同上） | caution（意味は推測。40 細胞） |
| progenitor → gland.M | （③ は分泌細胞を入れていない） | 要旨（同上） | caution |

- 起点（latent time の root）：`progenitor`。
- 入れないもの：NPCs と cycling cells（progenitor との前後関係が書かれていない。全体の分類ではどちらも NPC）。spirocyte（33）・S1 など。
- 論文は Monocle3 の軌跡（`learn_graph`）を CytoTRACE の値で色づけしているが、コードでは `order_cells` が使われておらず（アノテーションで外されている）、擬似時間の向きの指定は無い。
  CytoTRACE の値は Cell Browser の dev の部分集合には無い（cnidocytes の部分集合にはある）。
- **caution の理由（2026-12-05 に書き直した）**：論文の本文を確かめようとしたが、出版社・PMC・bioRxiv のどれからも読めなかった（冒頭の論文の項）。
  前刷りの要旨で確かめられたのは「neurons, stinging cells, and gland cells arise from a common multipotent progenitor population」と、
  SoxC が全ての神経分泌の系列の上流にあることだけ。次の3点は、本文では確かめられておらず、クラスタ名・全体の分類・Cole 2024 からの推測のまま：
  (1) nematocyte → cnidocytes.mature の向き（全体の分類の cnidocyte → cnidocyte.mature と Cole 2024 の刺胞細胞の軌跡による）、
  (2) Nl・Ni+ をニューロンとみなすこと（全体の分類で neuronal。Ni+ は 10 細胞が NPC）、
  (3) progenitor と NPCs・cycling cells の前後関係（要旨の「共通の前駆」がどのクラスタかは書かれていない）。
  遷移ペアを変える根拠は見つからなかったので、遷移ペアは変えず、最初の遷移ペア以外の caution を続ける。本文が入手できたら、この3点を見直す。


## 6. run の結果（2026-12-04）

| 段階 | 結果 |
|---|---|
| SRA の写し（copy_sra.sh） | 4 run・3.7 GB。大きさが一致し、写しの CRC64NVME を記録した |
| sra_to_fastq（版3） | 4 run ともリードの数 = spot 数、R1 28・R2 98 bp。spot 1.5〜1.7 千万なので各 4 vCPU（版3の式どおり）。FASTQ 8 本（6.3 GB）を raw/fastq/ に写し、sha256・size・CRC64NVME を記録 |
| fastq_counts（版7） | リード 64,939,313、有効なバーコード 97.7%、ゲノムに一意 88.2%（複数 3.8%）、遺伝子に一意 76.8%、配列の飽和度 41.5%。STARsolo の判定 1,333 細胞、cell_filter（想定 7,000）1,784 細胞 |
| fastq_compare（版5） | 細胞セット author_cells（著者の 2,323 細胞）の h5ad。著者の細胞は全て raw の行列にあった |
| fastq_annotated_input（版3） | 2,323 細胞・38,094 遺伝子（欠け 0）。S3 の `inputs/GSE200198_planula2d/` に写し、大きさ・CRC64NVME・sha256 を照合 |
| velocity_batch（版7） | 全タスク成功 |

- **著者の細胞と STARsolo の判定**：cell_filter の 1,784 細胞に、著者の 2,323 細胞のうち 1,174（51%）しか入らなかった（判定の UMI の下限は STARsolo の判定で 5,413、著者の細胞の UMI は最小 233・中央値 3,886）。
  GSE146736 と同じく、著者の細胞セットを使った（docs/architecture.md 8節の13）。
- **UMI の数え方**：細胞ごとの Gene の UMI 数は、著者の nCount_RNA の約 0.74 倍（比の中央値 0.739、5〜95% は 0.66〜0.78）で、細胞の間の相関は 0.999（対数）。
  細胞の対応は合っていて、こちらの方が一様に約 26% 少ない。著者は遺伝子モデルを 3' 側に 1 kb 延ばしていて（3節）、遺伝子に割り当たるリードが多い可能性がある（推測。
  ほかに Cell Ranger と STARsolo の数え方の違いもありうる）。GSE146736（著者と同じ遺伝子モデルの系統で比 1.01）とは違う。
- 確認の仕方：velocity の入力の h5ad の obs の2列（`starsolo_n_umi_gene`・`nCount_RNA`）だけを、Mac で scvelo イメージを動かして読んだ（解析の計算ではない確認として）。

## 7. unspliced の割合と、③ GSE288441 との比較

- 全体（著者の 2,323 細胞）：spliced 13,518,231、unspliced 585,933、ambiguous 178,902。**unspliced / (spliced + unspliced) = 0.042**。
  細胞ごとの中央値 0.039（四分位 0.024〜0.050）。③（0.050）よりやや低く、練習のデータ（0.10〜0.18）・GSE146736（0.080）より低い。
- クラスタごとの値は `GSE200198_planula2d.unspliced_fraction_by_cluster.tsv`。

**③ と共通する細胞型を並べた表**（③ は docs/reports/GSE288441/summary.md 7・8節。細胞型の対応は推測〔5節〕）

| 細胞型（④ planula2d ／ ③ 成体 SoxC） | 細胞（④／③） | unspliced の割合（④／③） | 細胞ごとの中央値（④／③） |
|---|---|---|---|
| 前駆：progenitor ／ Progenitor | 557 ／ 96 | 0.041 ／ 0.038 | 0.041 ／ 0.037 |
| 発生途中の刺胞細胞：nematocyte ／ Developing cnidocytes | 368 ／ 184 | 0.042 ／ 0.047 | 0.040 ／ 0.048 |
| 成熟した刺胞細胞：cnidocytes.mature ／ Neural 4 | 98 ／ 264 | 0.063 ／ 0.065 | 0.061 ／ 0.064 |
| ニューロン：Nl ／ Neural 1 | 128 ／ 444 | 0.043 ／ 0.055 | 0.041 ／ 0.055 |
| ニューロン：Ni+ ／ Neural 2 | 40 ／ 60 | 0.044 ／ 0.065 | 0.037 ／ 0.069 |
| 粘液の腺細胞：gland.M ／ Secretory - Mucous cells | 159 ／ 291 | 0.040 ／ 0.054 | 0.038 ／ 0.054 |
| 全体 | 2,323 ／ 3,451 | 0.042 ／ 0.050 | 0.039 ／ 0.053 |

| 項目 | ④ planula2d | ③ 成体 SoxC |
|---|---|---|
| 方法 | 10x 3' v3（細胞を選ばない幼生の全身から、神経分泌の部分集合を後で選んだ） | MARS-seq（SoxC>KikGR の陽性細胞を FACS で選んだ） |
| mRNA のリードの長さ | 98 bp | 66・42 bp |
| 細胞あたりの UMI（中央値） | 3,886（Gene） | 1,500〜2,400 |
| 細胞あたりの unspliced（平均） | 252 | 94 |
| min_shared_counts 20 の後の遺伝子 | 4,847（→ HVG 2,000） | 1,035（HVG より少なく全て残った） |
| velocity 遺伝子（stochastic ／ dynamical） | 796 ／ 821 | 289 ／ 300 |
| 参照・集計 | 同じ（jaNemVect1.1 ＋ KikGR ＋ ERCC、STARsolo 2.7.11b の Velocyto、sjdbOverhang 65） | 同じ |

- **両方で同じ傾向**：前駆が低く（0.04 前後）、成熟した刺胞細胞が高い（0.063・0.065）。
- **違い**：ニューロンと粘液の腺細胞は ③ の方が高い（0.054〜0.065 ／ 0.040〜0.044）。全体も ③ の方が少し高い。
- **大事な点**：同じ生物種・同じ参照・同じ数え方で、方法が 10x でも unspliced の割合は 0.042 と、③ の MARS-seq（0.050）と同じく低い。
  このため、イソギンチャクの unspliced の低さ（練習のデータは 0.10〜0.18）は、方法よりも生物種かゲノムのアノテーション（遺伝子モデル）による可能性が高い。
  ただし断定はしない（発生段階・深さ・細胞の選び方の違いもあり、生物種とアノテーションのどちらかは分けられていない）。
- **velocity 遺伝子は ④ の方が約 2.7 倍多い**：細胞あたりの UMI と unspliced の数が多く、min_shared_counts 20 を満たす遺伝子が多いため（推測）。
- 違いの理由は断定しない。候補：方法（10x と MARS-seq、リードの長さ、3' 端からの距離）、発生段階（幼生と成体。成体の細胞は FACS で選んでいる）、深さ（UMI の数）、
  細胞の選び方（④ は部分集合を後で選んだ、③ はレポーターの陽性細胞）、細胞型の対応のずれ（クラスタの定義が別。5節の推測）。どれも確かめていない。

## 8. velocity（velocity_batch 版7、2026-12-04）

前処理：min_shared_counts 20 で 38,094 遺伝子 → 4,847 → HVG 2,000 → PCA 30・近傍 30（A と同じ条件）。
埋め込みは著者の神経分泌の部分集合の UMAP（planula2d の細胞だけ）。latent time の起点は progenitor（指定、557 細胞）。

| 項目 | stochastic | dynamical |
|---|---|---|
| velocity 遺伝子 | 796 | 821 |
| CBDir の平均（5ペア。progenitor → Nl は境界 0 で除く） | −0.149 | −0.361 |
| ICVCoh の平均（全15クラスタ。S2 は 1 細胞で除く） | 0.756 | 0.678 |

| 遷移ペア | 境界の細胞 | CBDir（stochastic） | CBDir（dynamical） | 印 |
|---|---|---|---|---|
| progenitor → nematocyte | 11 | −0.88 | −0.91 | |
| nematocyte → cnidocytes.mature | 6 | 0.89 | 0.39 | caution |
| progenitor → Nl | 0 | — | — | caution |
| progenitor → Ni+ | 2 | −0.77 | −0.94 | caution |
| progenitor → gland.M | 1 | 0.17 | 0.02 | caution |

- **境界の細胞が少ない**：著者の UMAP では、progenitor と各系列が隣り合っていない。nematocyte の帯は progenitor ではなく cycling cells の端から伸び、
  ニューロン（Nl・Ni+）は NPCs の先にある。progenitor と接する細胞は nematocyte で 11、Ni+ で 2、gland.M で 1、Nl で 0。
  境界の少ない遷移ペアの CBDir は、少数の細胞の向きで決まるので判断に使えない（progenitor → nematocyte の 11 も少ない）。
- **図（流線）**：
  - 刺胞細胞の帯：stochastic では、cycling cells の端から nematocyte の帯を上り、cnidocytes.mature（左端）へ向かう流れが続く（既知の向きと整合）。
    dynamical では、帯の下半分は上向きだが、cnidocytes.mature の中は右向き（nematocyte の側へ戻る向き）で、終わりの部分がそろわない。
  - progenitor の中は、両モデルとも cycling cells の側へ下る渦のような流れで、刺胞細胞・ニューロンへ出ていく流れは見えない。
  - NPCs → Ni+ → Nl の領域は流れが弱く、向きがはっきりしない。
- **latent time（dynamical、起点 progenitor）**：progenitor と cycling cells が低く、nematocyte の帯で上がって帯の先端（上端）が最も高い。
  cnidocytes.mature は帯の先端より少し低い（0.7〜0.8 程度。図の目視）。NPCs・Nl・gland.M は高い側。おおむね「前駆が早く、分化した細胞が遅い」並びで、
  刺胞細胞の成熟の最後の部分だけ順が合わない（③ の Developing cnidocytes → Neural 4、GSE146736 の late → mature vitellocytes と似た形。理由は確かめていない）。
- **事後に気づいたこと（評価の遷移ペアには足さない）**：著者の UMAP では、刺胞細胞の帯が cycling cells（全体の分類では NPC）につながっている。
  cycling cells → nematocyte は、図では stochastic で流れが合うが、遷移ペアとして決めていなかったので数値にはしない。

## 9. 論文・前例との比較

- 論文は velocity をしていない。Monocle3 の軌跡（向きの指定なし）と CytoTRACE で、「神経・刺胞細胞・腺細胞は共通の前駆から」「SoxC が上流」とする（要旨）。
  本文が読めないので、図（Fig. 3C の軌跡）との形の比較はしていない。
- ③（成体の SoxC の系列、同じ参照・同じ集計）と比べて：③ では Progenitor → Developing cnidocytes が両モデルで正（0.71〜0.73）だったが、
  ④ では progenitor と nematocyte が UMAP 上で離れていて、境界の 11 細胞では負。刺胞細胞の発生途中 → 成熟は、③ は逆向きかほぼ 0（−0.17〜0.04）、
  ④ は正（0.89・0.39、境界 6）。どちらも境界の細胞が少ない。
- 埋め込みは7ライブラリ（2〜16日）で作られたもので、planula2d だけの構造とは違いうる（他のライブラリの細胞が間を埋めていた可能性。推測）。

## 10. 時間と費用（2026-12-04。Run Analyzer〔aws-healthomics-tools 0.15.0〕の概算）

| run | 全体 | 主なタスク | 概算 |
|---|---|---|---|
| sra_to_fastq（版3） | 15分 | fasterq_dump 4 タスク 計 24分（omics.c.xlarge、最大 1.1 GiB） | 0.11 USD |
| fastq_counts（版7） | 18分 | starsolo 8.4分（omics.c.4xlarge、最大 8.1 GiB）、cell_filter 0.5分 | 0.16 USD |
| fastq_compare（版5） | 10分 | to_anndata・qc 各 1分未満 | 0.005 USD |
| fastq_annotated_input（版3） | 8分 | annotated_input 1分未満 | 0.003 USD |
| velocity_batch（版7） | 18分 | 動的モデル 1.0分（omics.c.4xlarge） | 0.04 USD |
| **計（5 run）** | 16:09〜17:24（順に実行） | | **約 0.32 USD** |

- 見積もり（準備の段階で 1 USD 前後）より低かった。star_index は作り直していない（③ のものを使った）。
- 保存料：SRA 3.7 GB（raw/sra/）、FASTQ 6.3 GB（raw/fastq/）＋ 6.3 GB（sra_to_fastq の run の出力）、STARsolo の出力 0.29 GB、velocity の入力の h5ad 0.05 GB。計 約 17 GB（約 0.42 USD/月）。
- 作業の時刻：開始 15:53、run の終了 17:24、記録の終了は作業記録を参照。

## 11. 判定（2026-12-05 受託者の判定）

**基準をそろえた（2026-12-09）**：報告書（docs/report/report.md）3.4 節の基準を当てはめた。判断に使う遷移ペアは、論文の本文・図に向きの根拠があり、caution が無く、境界の細胞が 20 以上の遷移ペア。下の判定の日付と、判定のときの文面は変えない。
- 判断に使う遷移ペア：無い（caution の無い progenitor → nematocyte も境界 11）。
- 整合の判定：**部分的に整合**（変わらない。latent time の並びが要旨の記述と合う）。

**解析完了・部分的に整合**（判断できない遷移ペアが多い。下は判定の前に書いた案のまま）

- 再現できた点（既知の向きと合う点）
  - latent time が、前駆（progenitor・cycling cells）で低く、刺胞細胞の帯・ニューロン・腺細胞で高い（起点は progenitor を指定）。
  - 刺胞細胞の帯：stochastic の流線は発生途中（nematocyte）から成熟（cnidocytes.mature）へ向かい、CBDir も両モデルで正（0.89・0.39）。ただし境界は 6 細胞で caution。
- 合わない点
  - dynamical の流線は、cnidocytes.mature の中で nematocyte の側へ戻る向き。latent time も成熟した刺胞細胞が帯の先端より低い（③・GSE146736 と似た形）。
  - progenitor → nematocyte の CBDir は両モデルで負（−0.88・−0.91）だが、境界は 11 細胞で、UMAP 上で隣り合っていない。
- 判断できない点
  - 前駆 → ニューロン（Nl は境界 0、Ni+ は 2）、前駆 → 粘液の腺細胞（境界 1）。
  - progenitor と NPCs・cycling cells の前後関係（論文の本文が読めず、遷移ペアに入れていない）。
- unspliced の割合（0.042）は ③（0.050）よりやや低い。velocity 遺伝子は ③ の約 2.7 倍（796・821）。
  同じ生物種・同じ参照なら 10x でも unspliced は低く、方法よりも生物種かゲノムのアノテーションによる可能性が高い（断定しない。7節）。

**status.tsv の行**（2026-12-05 に書いた）

- scope：本番：2日目のプラヌラ planula2d（GSM6021902、10x 3' v3、4 run・spot 6,494 万）の FASTQ を STARsolo（③ と同じ著者のゲノム jaNemVect1.1 ＋ KikGR ＋ ERCC）で集計し、
  Cell Browser の著者の神経分泌の部分集合（neurosec-subsets/dev）の 2,323 細胞・クラスタ（IDs.new）・UMAP を付けて scVelo で解析
- status：解析完了
- summary：FASTQ からの処理（STARsolo 2.7.11b、Velocyto）→ 著者の細胞 2,323（欠け 0。STARsolo の判定には 51% しか入らず、著者の細胞セットを使った）。unspliced の割合は 0.042 と ③（0.050）よりやや低い
  （共通の細胞型では、前駆が低く成熟した刺胞細胞が高い点は同じ）。同じ生物種・同じ参照なら 10x でも unspliced は低く（③ の MARS-seq は 0.050）、
  イソギンチャクの unspliced の低さは方法よりも生物種かゲノムのアノテーションによる可能性が高い（断定しない。発生段階・深さ・細胞の選び方の違いもある）。
  velocity 遺伝子 796（stochastic）・821（dynamical）と ③ の約 2.7 倍。部分的に整合：latent time は前駆で低く分化した細胞で高い。
  刺胞細胞の発生途中 → 成熟は CBDir が正（0.89・0.39、境界 6 細胞）だが、dynamical は成熟の部分で逆向き。前駆 → 刺胞細胞は負（−0.88・−0.91）だが境界 11 細胞、
  前駆 → ニューロン・腺細胞は境界 0〜2 細胞で判断できない（著者の UMAP で前駆と各系列が隣り合っていない）。論文は velocity をしていない（Monocle3・CytoTRACE）。詳細は docs/reports/GSE200198/summary.md
- reason：論文（Cell Rep 2022）の本文が読めず、クラスタの意味と系列の遷移ペアはクラスタ名・要旨・Cole 2024 からの推測。著者の UMAP（7 ライブラリで作ったもの）では前駆と各系列の境界の細胞が少なく、CBDir で判断できる遷移ペアが少ない

## 12. 片付け（2026-12-07、受託者の了承の後に行った）

| 対象 | 大きさ・保存料 | 案 | 作り直すとき |
|---|---|---|---|
| SRA の写し（raw/sra/ の 4 件） | 3.7 GB、約 0.09 USD/月 | 削除済み（2026-12-07。docs/architecture.md 11節） | copy_sra.sh（約 2分） |
| FASTQ（raw/fastq/ の 8 本） | 6.3 GB、約 0.16 USD/月 | 削除済み（2026-12-07） | copy_sra.sh → sra_to_fastq（約 20分・約 0.1 USD） |
| sra_to_fastq の run の出力の FASTQ（8 本） | 6.3 GB、約 0.16 USD/月 | 削除済み（2026-12-07。logs/・read_stats/ は残した） | 同上 |
| STARsolo の出力（Solo.out の tar.gz） | 0.29 GB | 残す | |
| velocity の入力の h5ad（inputs/GSE200198_planula2d/） | 0.05 GB | 残す | |
| 細胞型アノテーションの CSV・バーコード（inputs/GSE200198/） | 0.24 MB | 残す | |

- 消す前に一覧（20 件、16.3 GB）を出し、消した後の一覧で0件（run の出力は logs/・read_stats/ だけ）を確かめた。`config/datasets.yaml` の該当の 12 項目に `s3_deleted: "2026-12-07"` を書いた。

## 13. 再実行の確かめ（2026-12-09〜12-10。README の 7.2 節の手順、run キャッシュなし）

検収で代表例を再現できるかを確かめるため、SRA の写しから velocity と評価までを流し直し、前回（6・8 節）と比べた。run ID と所要時間は作業記録にある。

| 段階 | 比べたもの | 結果 |
|---|---|---|
| copy_sra.sh | 4 件の大きさ・CRC64NVME | 同じ（3.7 GB） |
| sra_to_fastq（版3） | read_stats.tsv のリードの数・塩基数・リードの長さ・展開後の大きさ（8 本） | 同じ。gz の sha256・CRC64NVME は違う（gz の頭に圧縮した時刻が入るため。大きさは同じ） |
| fastq_counts（版7） | リード・有効なバーコード・ゲノムに一意・細胞の判定 | 同じ（64,939,313、97.7%、88.2%、1,333 細胞、cell_filter 1,784 細胞） |
| fastq_compare（版5） | qc.json | STAR のログの時刻と速さを除いて同じ |
| fastq_annotated_input（版3） | h5ad の sha256 | 同じ（`f915266931ec…`、2,323 細胞 × 38,094 遺伝子） |
| velocity_batch（版7） | metrics.json（`scripts/compare_metrics.py` の 58 項目）、前処理の後の遺伝子、unspliced | 下の表 |

| 値 | 前回 | 再実行 |
|---|---|---|
| 前処理の後の遺伝子 | 4,847 | 4,847 |
| velocity 遺伝子（stochastic／dynamical） | 796／821 | 796／821 |
| unspliced（全体） | 585,933（0.042） | 585,933（0.042） |
| CBDir の平均（stochastic） | −0.148570 | −0.148569 |
| CBDir の平均（dynamical） | −0.360572 | −0.360362 |
| ICVCoh の平均（stochastic） | 0.756049 | 0.756049 |
| ICVCoh の平均（dynamical） | 0.677652 | 0.677647 |
| 違う項目（許す差 1e-6） | — | 58 項目のうち 23（stochastic 3、dynamical 20）。差の最大は stochastic 0.000013、dynamical 0.000688（progenitor → gland.M、0.018134 → 0.018822） |

- 境界の細胞の数は全ての遷移ペアで同じ。遷移ペアごとの CBDir は小数第2位で同じで、dynamical の CBDir の平均だけ、小数第3位で −0.361 から −0.360 になる。判定（11 節）は変わらない。
- 同じイメージ（ダイジェストも同じ）・同じワークフローの版・同じ入力（sha256 が同じ）・同じ条件・同じインスタンスの種類で流した。それでも差が出た理由は確かめていない
  （計算の順序による浮動小数点の丸めの違いの可能性がある）。膵臓（GSE132188）の再実行では差が出なかった。
- 図は5枚ともバイト列が違った。違う画素は 0.4〜3.9%（stochastic の流線 2,778／790,092、dynamical の latent time 19,317／499,824）。
  dynamical の流線の図を目で並べて見ると、流れの形と向きは同じだった（ほかの4枚は目では比べていない）。図はリポジトリの前回のもの（このフォルダの PNG）を使い続ける。
- 計算料（Run Analyzer の概算）：sra_to_fastq 0.1007、fastq_counts 0.1645、fastq_compare 0.005、fastq_annotated_input 0.0026、velocity_batch 0.0377、計 約 0.31 USD。
- 再実行で S3 に増えたもの（SRA の写し 3.7 GB、FASTQ 6.3 GB、run の出力 約 6.9 GB）は、片付けの了承待ち。
