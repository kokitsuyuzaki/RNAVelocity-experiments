# GSE122662（マウス線維芽細胞の初期化、serum の D14・D16.5・D18、10x 3' v2、②）本番：run の前の準備・run の結果・velocity の評価

- 状態：**解析完了・部分的に整合**（2026-12-08 受託者の判定。11節）
- 論文：Schiebinger G ほか、Cell 2019;176(4):928-943（doi:10.1016/j.cell.2019.01.006、PMC6402800〔著者原稿〕）。本文は NCBI E-utilities の efetch（db=pmc）で 2026-12-05 に読んだ。
  原著の手法は最適輸送（Waddington-OT、wot）で、RNA velocity ではない。後続研究（VeloVAE など）は velocyto/scVelo 以外の手法で、入力の h5ad の公開先は見つからなかった。
- 設定：`config/datasets.yaml` の GSE122662（`selected_main: true`。role は別表の分類〔練習の候補〕のまま）、参照は `config/references.yaml` の `ensembl84`（練習 B・① と同じ）、
  ケミストリは `config/chemistries.yaml` の `10x_v2`。アノテーションは `scripts/gse122662_annotation.py` で作った。
- run ID・所要時間の細部は作業記録を参照（リポジトリには書かない）。

## 1. 対象の範囲：serum の後半の3時点（2026-12-05）

- serum 条件の D14・D16.5・D18 の各 C1・C2（6 ライブラリ。10x のチャネル）。著者の細胞（wot のチュートリアルのデータにある細胞）は計 12,202。
- 選んだ理由：著者の示した運命の分かれ（iPSC・間質・上皮・栄養膜・神経）がそろい、細かい集合（栄養膜の前駆 → 海綿状栄養膜・らせん動脈栄養膜巨細胞、
  放射状グリア → ニューロン・OPC・アストロサイト）も見える day 14 以降から、間隔をあけて3時点（細胞の合計 1.5 万以下）。
  条件は serum にそろえた（らせん動脈栄養膜巨細胞は serum だけ。本文）。
- C1・C2 は別のチャネルで、細胞バーコードがライブラリの間で重なる。そのため **ライブラリごとに STARsolo を流し**（fastq_counts × 6、fastq_compare × 6）、
  `fastq_annotated_input` で「試料・バーコード → wot の細胞 id」の表（`GSE122662_serum_late.barcode_to_cell.tsv`）を使ってまとめる。

| ライブラリ | GSM | SRR | BAM（GB） | spot | 著者の細胞 |
|---|---|---|---|---|---|
| D14_serum_C1 | GSM3195736 | SRR7357326 | 6.7 | 70,077,873 | 2,032 |
| D14_serum_C2 | GSM3195737 | SRR7357327 | 9.3 | 97,873,582 | 1,726 |
| D16.5_serum_C1 | GSM3195756 | SRR7357346 | 12.9 | 135,481,875 | 2,350 |
| D16.5_serum_C2 | GSM3195757 | SRR7357347 | 5.1 | 52,474,229 | 2,295 |
| D18_serum_C1 | GSM3195768 | SRR7357358 | 11.2 | 118,165,004 | 1,897 |
| D18_serum_C2 | GSM3195769 | SRR7357359 | 7.5 | 77,222,647 | 1,902 |

## 2. 公開されているリード：Cell Ranger の BAM（2026-12-05）

- SRA の正規化された形式は細胞バーコードが失われている。SRA に投稿された元のファイル（Cell Ranger の BAM。AWS の `s3://sra-pub-src-1/<SRR>/`、us-east-1）を使う。
  大きさは ENA の submitted_bytes と一致。2026-12-07 に `scripts/copy_sra.sh --submitted sra-pub-src-1` で東京の S3 に写した（6本・52.8 GB、大きさが一致）。
- D14_serum_C1 の BAM の先頭（8 MB、20,000 記録）で確かめたこと
  - @PG は STAR 2.5.1b・`refdata-cellranger-mm10-1.2.0`（著者は Cell Ranger 2.0.0。本文の STAR Methods）。
  - 全記録に CR（16）・CY・UR（10）・UY・BC（8）、98% に CB、ほぼ全てに UB。リードは 98 bp。CR 16 ＋ UR 10 は 10x 3' v2 の形。
  - 二次の位置合わせ（flag 256・272）が 7%。位置の合わないリードも入っている（outSAMunmapped Within）。
  - @CO に 10x_bam_to_fastq の指定（R1 = CR:CY,UR:UY）があり、10x の bamtofastq でも FASTQ に戻せる。

## 3. 数え方：BAM を STARsolo に直接読ませる（fastq_counts 版8、2026-12-05 受託者判断の案a）

- `STAR --readFilesType SAM SE`、`--readFilesCommand samtools view -@ 4 -F 0x900`（二次・補助の位置合わせを除き、1つのリードを1回だけ読む）、
  `--soloInputSAMattrBarcodeSeq CR UR`・`--soloInputSAMattrBarcodeQual CY UY`。位置合わせはやり直す（Ensembl 84 のインデックス。著者の BAM の位置は使わない）。
  バーコードの照合・UMI の扱い・細胞の判定は FASTQ のときと同じ（10x v2、ホワイトリスト（許可リスト） 737K-august-2016）。
- 合成データのテスト（`tests/test_fastq_counts_synthetic.py` の `TestFastqCountsBam`）で、BAM から数えた行列が同じリードの FASTQ から数えたものと同じになることを確かめた
  （逆鎖のリード・二次の位置合わせ・位置の合わないリード・重複の印を含む）。わざと壊すと失敗することも確かめた。
- 最初の1本（D14_serum_C1）で、リードの数・正しいバーコードの割合・マップ率・著者の細胞との対応を確かめてから、残りの5本を流す（2026-12-07 受託者の指示）。

## 4. 最初の1本（D14_serum_C1）の確認（2026-12-07）

fastq_counts 版8の run（STAR 2.7.11b、16 vCPU・64 GiB、全体 約21分〔位置合わせ 215 秒・集計 174 秒〕）の Log.final.out・Gene.Summary.csv・cell_filter の出力から。

| 項目 | 値 | 判断 |
|---|---|---|
| リードの数（Number of input reads） | 70,077,873 | SRA の spot 数と完全に一致（-F 0x900 で各リードを1回だけ読んだ） |
| 正しいバーコードのリード（Reads With Valid Barcodes） | 0.983 | 10x v2 のホワイトリストとよく合う |
| ゲノムにユニークにマップ／複数箇所を含む | 79.0%／95.2% | 練習 B・① の 10x と同じ程度 |
| 遺伝子にユニークに割り当て（Reads Mapped to Gene: Unique Gene） | 0.724 | |
| STARsolo の判定（CellRanger2.2 3000） | 1,977 細胞（UMI の中央値 11,079、遺伝子の中央値 2,930） | |
| 判定のやり直し（cell_filter、想定 2,032 = 著者の細胞の数） | 1,909 細胞 | **1,909 細胞すべてが著者の細胞**。著者の 2,032 細胞の 94% が入った |

- 判断：BAM から数えた結果は正しく、バーコードも著者の細胞と対応している。残りの5本を流した（2026-12-07）。
- 細胞セットは著者の 2,032 細胞を使う（docs/architecture.md 8節の13）。判定に入らなかった著者の 123 細胞の UMI 数は、fastq_compare の to_anndata の出力で確かめる。

## 5. 6 ライブラリの集計（fastq_counts 版8・fastq_compare 版5、2026-12-07〜08）

| ライブラリ | リードの数（= spot 数） | 正しいバーコード | ユニークにマップ | STARsolo の判定 | cell_filter（想定 = 著者の細胞） | うち著者の細胞 | 著者の細胞の UMI（最小／中央値） | unspliced の割合（著者の細胞） |
|---|---|---|---|---|---|---|---|---|
| D14_serum_C1 | 70,077,873 | 0.983 | 79.0% | 1,977 | 1,909（2,032） | 1,909 | 3,937／10,795 | 0.131 |
| D14_serum_C2 | 97,873,582 | 0.983 | 78.1% | 1,707 | 1,679（1,726） | 1,679 | 4,794／14,680 | 0.123 |
| D16.5_serum_C1 | 135,481,875 | 0.982 | 77.8% | 2,329 | 2,293（2,350） | 2,293 | 4,742／13,343 | 0.149 |
| D16.5_serum_C2 | 52,474,229 | 0.982 | 77.9% | 2,264 | 2,219（2,295） | 2,219 | 2,356／6,294 | 0.143 |
| D18_serum_C1 | 118,165,004 | 0.983 | 75.9% | 1,834 | 1,780（1,897） | 1,780 | 3,912／9,830 | 0.130 |
| D18_serum_C2 | 77,222,647 | 0.983 | 75.9% | 1,856 | 1,794（1,902） | 1,794 | 3,720／9,025 | 0.117 |

- 6本ともリードの数は SRA の spot 数と完全に一致した。cell_filter の細胞はすべて著者の細胞で、著者の細胞の 94〜98% が入った。
- 著者の 12,202 細胞は全て raw の行列にあり、UMI 0 の細胞・Velocyto の数が 0 の細胞は無かった（to_anndata の author_cells の遷移ペア）。
- unspliced の割合 u/(s+u) は 0.117〜0.149（練習 B の膵臓 GSE132188 の STARsolo の 0.133 と同じ程度）。
- fastq_counts の run は全体で 18〜29 分（STAR の位置合わせと集計 5〜15 分）、fastq_compare は約 9 分。

## 6. run の結果（2026-12-07〜08）

| 段階 | 結果 |
|---|---|
| BAM の写し（copy_sra.sh --submitted） | 6本・52.8 GB。大きさが一致し、写しの CRC64NVME を記録した |
| fastq_counts（版8）× 6 | 6本ともリードの数 = spot 数（5節）。BAM を直接読んだので FASTQ は作っていない |
| fastq_compare（版5）× 6 | 細胞セット author_cells（ライブラリごとの著者の細胞）の h5ad。著者の細胞は全て raw の行列にあり、UMI 0 の細胞は無かった |
| fastq_annotated_input（版3） | 6試料を「試料・バーコード → wot の細胞 id」の表でまとめ、12,202 細胞・27,998 遺伝子（欠け 0）。ラベルの数は datasets.yaml の notes と一致。S3 の `inputs/GSE122662_serum_late/` に写し、大きさ・CRC64NVME・sha256 を照合 |
| velocity_batch（版7） | 全タスク成功（12,202 細胞。8,192 以上でも前処理の近傍は総当たり〔docs/architecture.md 12節の19〕で通った） |

**unspliced の割合（ラベルごと。`GSE122662_serum_late.unspliced_fraction_by_cell_set.tsv`）**：全体 0.133（細胞ごとの中央値 0.136）。
IPS 0.095・SpongioTropho 0.093 が低く、Neuron 0.193・Astrocyte 0.164・SpiralArteryTrophoGiant 0.153・OPC 0.153 が高い。Epithelial 0.132、Stromal 0.148。

## 7. velocity（velocity_batch 版7、2026-12-08）

前処理：A と同じ scVelo チュートリアルの条件（min_shared_counts 20、HVG 2,000、PCA 30、近傍 30）。min_shared_counts 20 で 27,998 遺伝子 → 11,052 → HVG 2,000。
出どころ：`GSE122662_serum_late.run_info.json` の `steps` の preprocess の項（`n_genes_input` 27998、`n_genes_after_min_shared_counts` 11052、`n_genes_after_hvg` 2000）。metrics.json には遺伝子の数は無い（2026-12-09 確認）。
埋め込みは wot の FLE（全時点・両条件の 251,203 細胞で作られたもの。選んだ 12,202 細胞だけを取り出した。主）と、選んだ細胞だけで作り直した UMAP（参考）。
latent time の起点は Epithelial（指定）。

| 項目 | stochastic | dynamical |
|---|---|---|
| velocity 遺伝子 | 1,551 | 947 |
| CBDir の平均（7ペア、FLE） | 0.240 | 0.282 |
| CBDir の平均（7ペア、UMAP・参考） | 0.124 | 0.178 |
| ICVCoh の平均（14 ラベル） | 0.843 | 0.757 |

| 遷移ペア | 境界の細胞 | FLE stochastic | FLE dynamical | UMAP stochastic | UMAP dynamical | 印 |
|---|---|---|---|---|---|---|
| Epithelial → Trophoblast | 294 | −0.01 | 0.28 | 0.19 | 0.38 | |
| Epithelial → RadialGlia | 9 | 0.69 | 0.77 | 0.20 | 0.65 | caution |
| RadialGlia → Neuron | 15 | **0.91** | **0.92** | 0.62 | 0.67 | |
| RadialGlia → OPC | 70 | 0.19 | 0.06 | 0.10 | −0.18 | caution |
| RadialGlia → Astrocyte | 84 | −0.35 | −0.38 | −0.08 | −0.11 | caution |
| ProgenitorTropho → SpongioTropho | 26 | −0.20 | 0.07 | −0.54 | −0.48 | caution |
| ProgenitorTropho → SpiralArteryTrophoGiant | 43 | 0.45 | 0.27 | 0.38 | 0.31 | caution |

- **神経の突起（neural spike）**：FLE・UMAP、両モデルとも、Neural・RadialGlia の領域から突起の先端の Neuron へ向かう流れが続く。RadialGlia → Neuron の CBDir は FLE で 0.91・0.92。
  latent time（dynamical）は突起の根元（RadialGlia の下側）で低く、先端の Neuron で最も高い。本文の「突起の根元に放射状グリア・神経幹細胞の印、先の方にニューロンの分化の印」と整合する。
- **上皮 → 栄養膜**：UMAP（参考）では両モデルとも Epithelial から Trophoblast・SpiralArteryTrophoGiant の側へ流れる（CBDir 0.19・0.38）。
  FLE では stochastic が 0（−0.01）、dynamical が 0.28。FLE は 25 万細胞の配置で、選んだ細胞の中では Epithelial と Trophoblast の領域が重なっているため、流線がまとまらない（図の目視）。
  latent time は Epithelial（起点）が低く、Trophoblast の上側・SpiralArteryTrophoGiant で高い。
- **グリアの細かい集合（caution）**：RadialGlia → OPC はほぼ 0、→ Astrocyte は負（−0.35・−0.38）。グリアの集合は大きく重なり（本文）、OPC・Astrocyte だけに属す細胞は 49・23 と少ない。判断に使わない。
- **栄養膜の細かい集合（caution）**：ProgenitorTropho → SpiralArteryTrophoGiant は正（0.27〜0.45）、→ SpongioTropho は負か 0（−0.54〜0.07）。前駆だけに属す細胞は 48 と少ない。
- **Epithelial → RadialGlia（caution）**：正（0.69・0.77）だが境界は 9 細胞。移り変わりの多くは選んだ時点（day 14 以降）より前と考えられる（datasets.yaml の caution）。
- **遷移ペアに入れていない領域**：IPS は FLE の左上に離れていて、velocity は IPS の中でまとまった向きを持つ。latent time は中ほど〜高め（0.6 前後。図の目視）。
  Stromal（行き止まり、本文「terminal stromal state」）は UMAP で全体に下向きの流れ、latent time は中ほど。
- **時点の順（参考）**：latent time・velocity の向きが D14 → D16.5 → D18 と合うかは、時点ごとの latent time の集計が velocity_batch の出力に無いため、見ていない
  （velocity の h5ad を読む集計が要る。今回はしない）。

## 8. 論文・前例との比較

- 論文は最適輸送（wot）で、velocity はしていない。wot の推定（神経の突起は放射状グリアの根元から先端のニューロンへ、上皮様の状態から栄養膜と神経へ）と、
  velocity の向きは神経の突起ではよく合い、上皮 → 栄養膜は UMAP（参考）と latent time で合う。
- unspliced の割合（0.133）は、練習 B の膵臓（マウス、10x、STARsolo）の 0.133 と同じ。
- 注意：細胞は全て wot の著者の細胞で、細胞の判定・ラベル・FLE は著者のもの。BAM の位置合わせは捨てて、Ensembl 84 で位置合わせし直した（3節）。

## 9. 時間と費用（2026-12-07〜08。Run Analyzer〔aws-healthomics-tools 0.15.0〕の概算）

| run | 全体 | 主なタスク | 概算 |
|---|---|---|---|
| fastq_counts（版8）× 6 | 各 18〜29分（並行） | starsolo 各 6.8〜16.8分（omics.m.4xlarge、メモリ最大 29.4〜30.3 GiB） | 計 1.28 USD（0.15〜0.37） |
| fastq_compare（版5）× 6 | 各 約 9分（並行） | to_anndata・qc | 計 0.03 USD |
| fastq_annotated_input（版3） | 約 7分 | annotated_input | 0.003 USD |
| velocity_batch（版7） | 22分 | 動的モデル 5.2分（omics.c.4xlarge、メモリ最大 8.3 GiB） | 0.12 USD |
| **計（14 run）** | | | **約 1.43 USD** |

- 見積もり（最大 約 3.6 USD）の内。BAM のコピーの転送料は、コピー元の所有者の負担の見込み（かかった場合 約 1.06 USD）。
- Run Analyzer の starsolo の推奨は 16 vCPU・32 GiB（今は 64 GiB。メモリ最大 約 30 GiB で余裕が小さいので、既定は変えない）。
- 保存料：BAM 52.8 GB（raw/submitted/。約 1.32 USD/月）、STARsolo の出力（Solo.out の tar.gz 6本）、velocity の入力の h5ad 0.45 GB。

## 10. 決めたことと変えた条件

- 範囲：serum の D14・D16.5・D18 の 6 ライブラリだけ（全 236,285 細胞のうち 12,202）。条件は serum だけ（2i は使わない）。
- 数え方：BAM を STARsolo に直接読ませた（案a、2026-12-05 受託者判断）。FASTQ に戻していない。
- 細胞セット：著者の細胞（wot の cell_days.txt にある細胞）。STARsolo の判定は参考（5節）。
- role は別表の分類（練習の候補）のまま、本番の2件目（②）として実施した（2026-12-07 受託者の指示）。

## 11. 判定（2026-12-08 受託者の判定）

**基準をそろえた（2026-12-09）**：報告書（docs/report/report.md）3.4 節の基準を当てはめた。判断に使う遷移ペアは、論文の本文・図に向きの根拠があり、caution が無く、境界の細胞が 20 以上の遷移ペア。下の判定の日付と、判定のときの文面は変えない。
- 判断に使う遷移ペア：Epithelial → Trophoblast（境界 294）の1つだけで、モデルで符号が分かれる（FLE −0.01／0.28）。
- RadialGlia → Neuron は境界 15 で判断に使えない。両モデルで強く合う（0.91・0.92）ことは参考として書く。下の「本文の根拠が強い2ペア」は、この基準では「判断に使う遷移ペア」1つと参考の1ペアにあたる。
- 整合の判定：**部分的に整合**（変わらない）。

**解析完了・部分的に整合**（案は「おおむね整合」だったが、ほかの5件と同じ基準にそろえて変えた）

- 判定の理由
  - 本文の根拠が強い2ペアのうち、両モデルではっきり合うのは RadialGlia → Neuron（FLE の CBDir 0.91・0.92）だけ。
  - Epithelial → Trophoblast は stochastic で 0 前後（FLE −0.01）。dynamical（0.28）と latent time（Epithelial が低く栄養膜で高い）は合う。
  - caution の遷移ペアには負の遷移ペア（RadialGlia → Astrocyte、−0.35・−0.38）もある。
  - 比べた例：① GSE98664 は根拠の強い2ペアが両モデルで正、latent time も時点の順だったので「おおむね整合」とした。
- 合う点
  - 神経の突起：流線と latent time が、根元（RadialGlia）から先端（Neuron）へ。本文の「突起の根元に放射状グリアの印、先の方にニューロンの分化の印」と整合する。
  - 上皮 → 栄養膜：UMAP（参考）の CBDir は正（0.19・0.38）。latent time は Epithelial が低く、栄養膜・らせん動脈栄養膜巨細胞で高い。
- 合わない・判断できない点
  - FLE の stochastic の Epithelial → Trophoblast（0 前後）。caution の遷移ペアのうち RadialGlia → Astrocyte は負、ProgenitorTropho → SpongioTropho は負か 0
    （細かい集合が重なり、1つだけに属す細胞が少ない）。Epithelial → RadialGlia は境界 9 細胞。
- unspliced の割合：0.133 で、練習 B の膵臓（マウス、10x、STARsolo）の 0.133 と同じ。同じ生物種・同じ方法では値がそろう。
- 見直す余地（今回は行わない）
  - 時点ごとの latent time の集計（D14 → D16.5 → D18 の順と合うか）。ただし Waddington-OT の設計では、同じ時点に未分化から分化した細胞までが混ざるので、
    時点の順は判定のはっきりした材料にならない（2026-12-08 受託者判断で足さない）。
  - FLE は全時点・両条件の 25 万細胞の配置で、選んだ細胞の中では Epithelial と Trophoblast の領域が重なる。選んだ細胞の UMAP では上皮 → 栄養膜の流れが見えた。

## 12. 片付け（2026-12-08、受託者の了承の後に行った）

| 対象 | 大きさ・保存料 | 状態 | 作り直すとき |
|---|---|---|---|
| Cell Ranger の BAM（raw/submitted/ の 6 本） | 52.8 GB、約 1.32 USD/月 | 削除済み（2026-12-08。docs/architecture.md 11節の FASTQ と同じ扱い） | copy_sra.sh --submitted（約 30分） |
| STARsolo の出力（Solo.out の tar.gz 6本） | 計 1.8 GB | 残す | |
| velocity の入力の h5ad（inputs/GSE122662_serum_late/） | 0.45 GB | 残す | |
| 細胞型アノテーションの CSV・バーコード（inputs/GSE122662/） | 2.1 MB | 残す | |

- 消す前に一覧（6 件、52.8 GB）を出し、消した後の一覧で0件を確かめた。`config/datasets.yaml` の BAM の 6 項目に `s3_deleted: "2026-12-08"` を書いた。
