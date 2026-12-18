# 解析基盤の構成案

- 作成日：2026-11-05
- 状態：構成は決定（2026-11-05、決定事項は8節）。
- 更新：2026-11-10（HealthOmics で確かめたことを7節の後半、運用を11節に追記）、2026-11-13（練習 A の振り返り。課題の一覧を12節に追加）
- 前提：計算はすべて AWS HealthOmics で行う。ワークフロー言語は WDL。
  - Mac で行うのは次の4つだけで、解析の計算はしない。
    - コードの作成
    - コンテナのビルドと push
    - 構文チェック
    - コンテナの簡単な起動確認
- 表記
  - 「（推測）」：資料に直接の記載がない判断。
  - 「未確認」：確かめられなかった点。
  - 出典は「9. 出典」に番号でまとめた。

## 1. ディレクトリ構成

```
config/
  aws.env.example        環境固有の値の見本（コミットする）
  aws.env                環境固有の値（Git管理外）
  datasets.yaml          候補データ20件と、練習・本番の範囲（既存）
  containers.yaml        イメージ名・タグ・Dockerfile の場所（レジストリのURIは書かない）
  workflows.yaml         HealthOmics に登録するワークフローと、run で使う版（ワークフロー ID は書かない。11節）
  references.yaml        参照ゲノム・アノテーションの入手先・版・S3 の相対パス
  chemistries.yaml       ケミストリごとの集計条件（10x v2、10x v3 の R1 を 26 bp に切ったもの〔GSE146736〕。Drop-seq などは使うときに足す）
.dockerignore            ビルドのコンテキスト（リポジトリ直下）から、イメージに入れるもの以外を除く（5節）
containers/
  scvelo/                Dockerfile、env.yaml（バージョン固定）、env.lock（展開済みの一覧）。src/ もイメージに入れる
  fastq/                 Dockerfile、env.yaml、env.lock（sra-tools、STAR、samtools など）
  velocyto/              Dockerfile、env.yaml、env.lock（現行版の velocyto.py。プラナリアの論文結果の再現用）
  report/                Dockerfile、env.yaml、env.lock（pandoc、WeasyPrint、Noto CJK。報告書の PDF・Word を Mac で作る。ECR には push しない）
src/
  rnavelocity/           解析コードの Python パッケージ（metrics.py：CBDir・ICVCoh など）。scvelo イメージに入れ、
                         タスクの command からは `python -m rnavelocity.…` の形で呼ぶ（長い Python を command に書かない）
tests/                   src/ の単体テスト（unittest）。scvelo イメージの中で実行する（Mac には入れない）
workflows/
  common/                共通の struct とタスク（WDL の import で使う）
  velocity_downstream/   A：1データ分の下流解析（main.wdl、README.md）
  velocity_batch/        A：datasets.yaml の複数データを scatter で一括実行
  velocyto_repro/        プラナリアの論文結果の再現（velocyto イメージ。docs/methods.md 3節）
  star_index/            B・本番：参照ごとの STAR インデックス作成（1参照につき1回）
  sra_to_fastq/          B・本番：SRA → FASTQ（gz）。1試料の全 run を scatter で（版2。2026-11-19 で fastq_counts から分けた）
  fastq_counts/          B・本番：FASTQ → spliced/unspliced の集計（使い回す部分）。starsolo → cell_filter（2026-11-20）
  fastq_compare/         B（練習）：STARsolo の出力の h5ad 化・集計の品質・公開ファイルとの突き合わせ。to_anndata → qc → compare_published（2026-11-21）
  fastq_velocity_input/  B（練習）：STARsolo の h5ad に公開 h5ad の細胞・ラベル・UMAP を付けた velocity の入力（2026-11-21）
  seurat_labels/         本番：著者の Seurat の rds から細胞名・クラスタ・埋め込みを CSV に出す（2026-11-21）
  fastq_annotated_input/ 本番：STARsolo の h5ad に細胞型アノテーションの CSV のラベル・埋め込みを細胞のバーコードで付けた velocity の入力（2026-11-21）
  smoketest/             疎通テスト（手元専用。コミットしない。2026-11-17 に削除済み）
scripts/
  validate_datasets.py   datasets.yaml と status.tsv の確認（既存）
  build_push.sh          コンテナのビルド（linux/amd64）、ECR への push、アーキテクチャの確認
  fetch_inputs.sh        A：解析済みファイルを取得し、sha256 を記録して S3 へ置く（run の外）
  copy_sra.sh            B：SRA の公開 S3 から自分の S3 へコピー（S3→S3、run の外）
  make_run_inputs.py     datasets.yaml から run の入力 JSON を作る
  register_workflow.sh   ワークフローの zip 化・登録・バージョン追加
  start_run.sh           config/aws.env を読んで start-run する
  run_analyzer.sh        公式の Run Analyzer（aws-healthomics-tools）を一時的なコンテナで動かす（資源の見直し）
  wdl_resources.py       WDL の call ごとの資源・打ち切り時間とインスタンスの見込み（start_run.sh の表示に使う）
  extract_notebook_figures.py  著者のノートブックの出力の図を取り出す（論文結果の再現の比較用）
  collect_run.py         run 後の get-run・タスク・ログ・S3 出力の収集と要約（ログ解析）
  build_report.sh        報告書の PDF・Word を作る（report イメージ。docs/report/README.md）
  report/                報告書を作る補助（付録 A の表を作る Lua フィルタ、Word の書式の見本、出来上がりの確かめ、本文の数値の出典の照合）
docs/
  architecture.md        この文書
  methods.md             解析の方法（評価指標の式・出典・計算の前提）
  status.tsv             候補全件の実施状況一覧（納品物）
  survey/                候補の調査結果
  reports/<GEO_ID>/      報告書用の図表と要約（小さいファイルだけ）
  report/                納品する報告書（report.md、style.css。出来上がりの build/ は Git 管理外）
local/                   run の記録や一時ファイル（Git管理外にする）
```

**S3 の置き方**（`config/aws.env` の `S3_BUCKET` を基準にした相対パス。バケット名はコミットしない）

| 相対パス | 中身 |
|---|---|
| `inputs/<GEO_ID>/` | 解析済みファイル（h5ad、loom、細胞型アノテーションの CSV） |
| `raw/sra/<SRR>/` | SRA 形式のファイル（B・本番） |
| `references/<参照ID>/` | ゲノム FASTA、GTF、STAR インデックス、細胞バーコードのホワイトリスト（許可リスト） |
| `healthomics-runs/` | run の出力先（`--output-uri`） |
| `deliverables/<GEO_ID>/<ワークフロー>/` | run の出力のうち主要なファイルの写し（run ID を含まない納品用のパス。2026-12-18。docs/deliverables.md） |
| `run-cache/` | run のキャッシュ（8節の9） |

## 2. 処理の流れ

### 2.1 A（下流の再現）

| 段階 | 実行場所 | ワークフロー / タスク | 内容 |
|---|---|---|---|
| データ取得 | Mac（run の外） | `scripts/fetch_inputs.sh <GEO_ID>` | `datasets.yaml` の `files` の URL から取得 → sha256 を計算して `datasets.yaml` に記録 → `inputs/<GEO_ID>/` へ置く。数十MB 程度のファイルに限る |
| データ確認 | HealthOmics | `velocity_downstream.inspect_input` | 細胞数、遺伝子数、layers（spliced/unspliced の有無）、obs の列、unspliced の割合を JSON に出す。spliced/unspliced が無ければここで止める |
| 整形 | HealthOmics | `velocity_downstream.prepare` | 使用範囲（`scope`）に合わせた絞り込み（`datasets.yaml` の `analysis.subset`。プラナリアは表皮系列の5クラスタ）。loom と細胞型アノテーションの CSV の細胞ID の照合。埋め込みの用意（h5ad の obsm、または細胞型アノテーションの CSV の列） |
| 前処理 | HealthOmics | `velocity_downstream.preprocess` | `filter_and_normalize` と `moments` に当たる処理（scVelo 0.3.4 では明示的に書く。docs/methods.md 2.2）。条件は `datasets.yaml` の `analysis.preprocess`（チュートリアル・論文の値） |
| velocity 推定 | HealthOmics | `velocity_downstream.velocity`（2回） | 定常状態（stochastic、2 vCPU・4 GiB）と動的モデル（`recover_dynamics`、`latent_time`。16 vCPU・32 GiB）の両方 |
| 可視化・評価 | HealthOmics | `velocity_downstream.summarize`（モデルごと） | 埋め込みごとの流線と矢印の図、`expected_transitions` に対する CBDir（遷移ペアごと、境界の細胞の数、注意が要る遷移ペアの印）と ICVCoh（クラスタごと） |
| まとめ | HealthOmics | `velocity_downstream.finalize` | `<GEO_ID>.metrics.json`（2つのモデルの指標）と `<GEO_ID>.run_info.json`（解析条件、パッケージの版、イメージのダイジェストと revision） |
| 報告書用の図表 | Mac | `collect_run.py` の後、手作業 | run の出力から図表を `docs/reports/<GEO_ID>/` に取り込み、`status.tsv` の summary を書く |

- 既知の分化方向との整合は、`datasets.yaml` に `expected_transitions`（例：`[nIPC, Neuroblast]`）を書いておき、それと照らし合わせて数値で示す。図でも確かめる（8節の7）。
  - 指標の例：境界をまたぐ方向の正しさ。scVelo / UniTVelo 系の評価で使われている CBDir などがある。
- 論文が velocyto.py（プラナリア）の場合は、「論文結果の再現」と「scVelo での試行」を別の出力として分ける（8節の8）。

### 2.2 B（FASTQからの処理）

| 段階 | 実行場所 | ワークフロー / タスク | 内容 |
|---|---|---|---|
| データ取得 | run の外（Mac から AWS CLI で指示。データは Mac を通らない） | `scripts/copy_sra.sh <SRR>` | `aws s3 cp s3://sra-pub-run-odp/sra/<SRR>/<SRR> s3://<S3_BUCKET>/raw/sra/<SRR>/<SRR> --source-region us-east-1` |
| 参照の準備（参照ごとに1回） | Mac → HealthOmics | `star_index` | FASTA・GTF を S3 に置く（run の外）→ STAR の `genomeGenerate`。インデックスを S3 に残して使い回す |
| SRA → FASTQ | HealthOmics | `sra_to_fastq`（別のワークフロー。2026-11-19） | `fasterq-dump --split-files --include-technical` → pigz。R1（バーコード＋UMI）と R2（cDNA）の fastq.gz と、リードの数・長さの集計を出す。spot 数と先頭のリードの長さが期待と違えば、fasterq-dump の前に止める |
| spliced/unspliced の集計 | HealthOmics | `fastq_counts.starsolo` | STARsolo（`--soloFeatures Gene GeneFull Velocyto`、`--soloCellFilter CellRanger2.2 3000 0.99 10`、`--outSAMtype None`）。バーコード・UMI の位置は `chemistries.yaml` から渡す。Solo.out を tar.gz で出す |
| 細胞の判定のやり直し | HealthOmics | `fastq_counts.cell_filter` | Gene の raw の行列から `STAR --runMode soloCellFiltering`（`CellRanger2.2 <想定細胞数> 0.99 10`。GSE132188 は 10,000）。STAR 2.7.11b は raw の最後の列のバーコードを落とす（README） |
| 共通形式への変換 | HealthOmics | `fastq_compare.to_anndata`（2026-11-21 で fastq_compare に入れた） | Gene の raw を X、Velocyto の raw の spliced/unspliced/ambiguous を layers にした h5ad を、細胞の判定（STARsolo の filtered と cell_filter の判定）ごとに作る。細胞名はバーコードの先頭16文字、遺伝子は ID（名前は var の gene_symbols） |
| 集計の品質 | HealthOmics | `fastq_compare.qc` | 読み取りの割り当て率（Log.final.out）、細胞数、公開の細胞が判定に入った数・raw で UMI が1以上の数、spliced/unspliced/ambiguous の合計と割合 |
| 公開ファイルとの突き合わせ | HealthOmics | `fastq_compare.compare_published` | 細胞バーコード（16塩基）と遺伝子で照合する（「2.3 突き合わせの指標」） |
| velocity の入力（練習 B） | HealthOmics | `fastq_velocity_input`（2026-11-21） | `to_anndata` の h5ad から公開 h5ad と同じ細胞・遺伝子を取り出し、公開 h5ad の clusters・X_umap・色を付ける。S3 の `inputs/<name>/` に写して `datasets.yaml` の `practice_b_input` に記録する |
| ラベルの取り出し（本番） | HealthOmics | `seurat_labels`（2026-11-21） | 著者の Seurat の rds（GEO の補足ファイル）から、細胞名・active.ident・meta.data・埋め込みを CSV に出す。Mac では rds を読まない |
| velocity の入力（本番） | HealthOmics | `fastq_annotated_input`（2026-11-21） | `to_anndata` の h5ad（公開 h5ad 無しの `fastq_compare` 版3）に、細胞型アノテーションの CSV のラベル・埋め込みを付ける。細胞 ID は正規表現で16文字のバーコードにして対応づける。X = spliced。S3 の `inputs/<name>/` に写して `datasets.yaml` の `main_input` に記録し、`velocity_batch --main` で流す |
| 以降 | HealthOmics | `velocity_batch`（`make_run_inputs.py velocity_batch --practice-b`） | 自分で作ったカウントで A と同じ下流解析を行う（解析条件は A と同じ）。図と指標を A と並べて比べる |

- 公開 h5ad（scVelo 版）には遺伝子 ID が無い（var_names は遺伝子名を `var_names_make_unique` で一意にしたもの。2026-11-21 に確認）。
  `compare_published` は、GTF を gene_biotypes で絞った遺伝子を GTF に現れる順（Cell Ranger の genes.tsv と同じ並び。推測）に並べ、
  同じ方法で名前を一意にして遺伝子 ID を付ける。並びが公開 h5ad と完全に一致したかを記録する（`gene_mapping.published_names_equal_gtf_order`）。
- 公開 S3（`sra-pub-run-odp`）は us-east-1 にある。バケットの HEAD 応答（`x-amz-bucket-region: us-east-1`）と、AWS Open Data のページ[19]で確かめた。
- run は同じリージョンの S3 しか読めない[11][12]ので、東京のバケットへのコピーが必要になる。
- `aws s3 cp` で S3 から S3 へコピーする場合、データは S3 の中で複製される。リージョンをまたぐ転送料金がかかる（金額は未確認）。
  - `sra-pub-run-odp` は Requester Pays ではないので、転送料はコピー元の所有者が払う見込み（推測。docs/survey/practice_candidates.md 6.1 の追記）。かかった場合も 0.02 USD/GB。
  - `scripts/copy_sra.sh` は、コピー先に CRC64NVME（ファイル全体の値）を付け、大きさを照合する。コピー元には CRC64NVME が無い（SRR9201794 で確認）。
- SRA → FASTQ を `fastq_counts` から別のワークフロー（`sra_to_fastq`）に分けた（2026-11-19）。展開した FASTQ を作り直さずに、集計の条件だけ変えて流し直せるようにするため。

**2.3 突き合わせの指標（compare_published）**
- 細胞
  - 公開 h5ad の細胞のうち、自分のカウントにも現れる細胞の割合。
  - 細胞ごとの spliced 合計・unspliced 合計の相関。
- 遺伝子
  - 遺伝子ごとの spliced・unspliced の合計の相関。
  - unspliced の割合の分布。
  - 公開ファイルにだけある遺伝子と、自分のカウントにだけある遺伝子の一覧。
- velocity
  - 同じ細胞・同じ条件で推定した velocity の、細胞ごとの向き（埋め込み上のベクトル）のコサイン類似度。
    （未実施。練習 B では、velocity 遺伝子の数・CBDir・ICVCoh と図で比べた。velocity_batch は velocity の h5ad〔出力の velocity_h5ad〕を
    S3 に出力しているので〔docs/methods.md〕、A・B の h5ad から計算できる。以前ここに「出力にしていない」と書いたのは誤りだった〔2026-11-21 訂正〕）
  - ストリームプロットを並べて比べる。

**2.4 本番への使い回し**
- `star_index` と `fastq_counts` は、データに依存する値を入力で受け取る形にし、どのデータにも使えるようにする。
  - 参照は `references.yaml`、ケミストリは `chemistries.yaml` から渡す。
  - `fastq_compare` の `compare_published` は練習 B だけで使う。本番では公開 h5ad を渡さず（版3）、`to_anndata`・`qc` だけを使い回す
    （2026-11-21 に決めた。上の表の「本番」の2行）。
  - 1試料が複数の run（レーン）に分かれているデータは、`sra_to_fastq` 版2（run ごとに scatter）と `fastq_counts` 版3（`--readFilesIn` にカンマ区切り）で1試料にまとめる。
  - ヒト・マウス以外の GTF は gene_biotype で絞らない（`star_index` 版3。`references.yaml` の `filter_gene_biotypes: false`）。
- ケミストリの例
  - 10x v2：CB 16 / UMI 10、ホワイトリストあり。
  - 10x v3：CB 16 / UMI 12。
  - Drop-seq：CB 12 / UMI 8、ホワイトリストなし（`--soloCBwhitelist None`）。
  - SMART-seq 系：`--soloType SmartSeq`。Velocyto モードとの組み合わせは未確認[22]。
- 非モデル生物は、ゲノム FASTA と GTF（遺伝子モデル）があることが前提になる。
  - トランスクリプトームしかない場合は、どのツールでもイントロンを定義できない。「情報不足で見送り」の候補として理由を記録する（推測）。
- 1データ＝1 run を基本にする。データの規模やケミストリが違い、必要な計算資源も違うため（「4. 一括実行」）。

## 3. B の集計ツールの比較

| 観点 | Cell Ranger ＋ velocyto run10x（著者と同じ） | STARsolo（Velocyto モード） | kallisto\|bustools（kb-python） | alevin-fry（simpleaf） |
|---|---|---|---|---|
| 著者の結果の再現 | 最も近い。ただし Cell Ranger 2.1 の入手可否は未確認[20] | 近い。velocyto に近い数え方で、Cell Ranger に合わせる設定が公式にある[22] | 中くらい。擬似アラインメントで、分類の仕方が違う[24] | 中くらい。splici 索引と USA モード[26] |
| 本番への使い回し（非モデル生物・Drop-seq） | Drop-seq は不可（dropEst 経由が必要）[21] | ゲノム＋GTF があれば可。Drop-seq は `CB_UMI_Simple` とホワイトリストなしで公式に対応[22] | ゲノム＋GTF。Drop-seq は組み込みの指定があるという二次情報のみ | ゲノム＋GTF。Drop-seq は独自に配置を指定する必要がある[27] |
| コンテナ化とライセンス | 10x の EULA（再配布・サブライセンス不可、他ソフトとの組み合わせ不可の条項あり）[20]。公開リポジトリにバイナリも取得URLも置けない。velocyto.py は保守終了[21] | GPLv3、bioconda にあり（STAR 2.7.11b）[23] | BSD-2、bioconda にあり[25] | BSD-3、bioconda にあり[26] |
| 計算資源の目安（マウス、約5.6億リード対）（推測） | 8コア・64GB 以上（推奨 128GB）[20]、十数時間＋velocyto に数時間 | インデックスに約32GB の RAM（sparse 指定で約16GB）。16スレッドで数時間 | 数GB〜十数GB、数時間 | 十数GB 以下、数時間 |
| ベンチマーク | Soneson 2021 では基準として扱われている[28] | Soneson 2021 で、同じ膵臓 E15.5 のデータを使い、良好なグループに入った[28] | 「separate-exclude」の設定が良好[28]。nac には批判的な検証がある[29] | 「separate-gtr」の設定が良好[28] |

**採用：STARsolo（`--soloFeatures Gene GeneFull Velocyto`）**（8節の1）
- OSS で bioconda から入れられ、イメージを自分たちで作って ECR に置ける。ライセンス上の懸念が少ない。
- velocyto.py の README が、保守終了とともに STARsolo を勧めている[21]。
- Soneson 2021 では、今回と同じ膵臓 E15.5 のデータで良好なグループに入っている[28]。
- Cell Ranger に合わせる設定（`--soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR`、`--soloCellFilter EmptyDrops_CR`）が公式にあり、公開 h5ad と比べやすい[22]。
- 10x v2/v3 と Drop-seq を1つのツールで扱えるので、本番の共通ワークフローにしやすい。
- 注意点
  - Velocyto モードと velocyto.py との具体的な差は、公式に文書化されていない[22]。
  - 突き合わせでは、差を「ツールの違い」として記録する。
  - 余裕があれば、alevin-fry で1件だけ処理して、集計ツールの違いで velocity が変わるかを確かめる。

## 4. 一括実行（仕様書4.4）

**入力の作り方**
- `scripts/make_run_inputs.py` が、`config/datasets.yaml` から run の入力 JSON を作る。
  - S3 の URI は、`config/aws.env` の `S3_BUCKET` と、datasets.yaml の相対パスから組み立てる。
  - コンテナの URI は、`ECR_REGISTRY` と `containers.yaml` のタグから組み立てる。
  - 解析条件（`DatasetSpec.analysis_config`）は、データごとのファイル（1行の JSON）にして File で渡す（8節の12）。
  - パラメータの値（文字列）がすべて 1024 文字（UTF-8 のバイト数でも）以下かを確かめ、超えたら止める。start-run が受け付けないため（2026-11-12、版3で `ValidationException: Parameter value must be at most 1024 characters`）。
- 対象は次の条件で選ぶ。
  - `selected_practice: true`、`practice_mode` に downstream / fastq を含む。
  - または、本番用に後で追加する選択の項目。
- 1データ分は、WDL の struct（`DatasetSpec`：geo_id、入力ファイル、形式、ラベル列、時点列、絞り込みの条件、解析条件）にまとめる。
  - File を含む struct は HealthOmics で使えた。
  - start-run は空文字列のパラメータを受け付けないので、無いことがある値は「0個か1個の配列」にする（`workflows/common/structs.wdl`）。

**展開の方法（2通り）**
1. **WDL の scatter**：`velocity_batch` が `Array[DatasetSpec]` を受け取り、`scatter (d in datasets) { call velocity_downstream.run { input: spec = d } }` で展開する。
   - 1 run で済むので、run ごとの待ち時間（約7分）が1回で済む。
   - 1つの run の中で同時に動くタスクは、既定で25までである[16]。
   - 1件が失敗すると run 全体が失敗扱いになる（推測）。run のキャッシュを使えば、成功した部分を再計算せずにやり直せる[8]。
   - サブワークフロー（import。`../` を含む相対パス）は HealthOmics で使えた（2026-11-10、7節の後半）。
2. **1データ＝1 run**：`start_run.sh` をデータごとに繰り返す。または `start-run-batch`（2026-03 追加）で、まとめて投入する[18]。
   - 失敗の切り分けがしやすく、データごとに計算資源を変えられる。
   - `start-run-batch` の細かい動きは、まだ試していない（未確認）。

**採用**（8節の3）
- A（小さい解析済みファイル）：1 の scatter で一括実行する。検収の再現手順も1コマンドで済む。
- B と本番の FASTQ 処理：2 の 1データ＝1 run にする（データが大きく、資源も違うため）。

## 5. コンテナの方針

**イメージの分け方**
- `scvelo`
  - 中身：Python、scVelo、scanpy、anndata、loompy、matplotlib、pandas、h5py、pyyaml。
    - scvelo0.3.4-2 から、解析コード `src/rnavelocity/` も入れる（`/opt/rnavelocity/src`、`PYTHONPATH` で import できる。2026-11-11 受託者判断）。
  - 用途：A の全タスクと、B の `to_anndata`・`compare_published`。
  - `make_run_inputs.py` と `validate_datasets.py` も、Mac からこのイメージを `docker run` して動かす（8節の6）。
  - `tests/` の単体テストも、このイメージで実行する（docs/methods.md 1.7）。
- `fastq`
  - 中身：sra-tools 3.4.1、STAR 2.7.11b、samtools 1.24、pigz 2.8（`fastq2.7.11b-1`。conda 環境は env.lock から入れる。containers/fastq/README.md）。
  - 用途：`star_index`、`sra_to_fastq`、`starsolo`。
- `seuratobject`（2026-11-21）
  - 中身：R 4.4.3、SeuratObject 5.4.0、Matrix 1.7-5、pigz 2.8（`seuratobject5.4.0-1`。conda 環境は env.lock から入れる。containers/seuratobject/README.md）。
  - 用途：本番の `seurat_labels`（著者の Seurat の rds からラベル・埋め込みを取り出すだけ。Seurat 本体の解析の関数は入れない）。
- `report`（2026-12-03）
  - 中身：pandoc 3.14、WeasyPrint 70.0、poppler 26.11.0、python-docx 1.2.0、matplotlib-base 3.10.8（概要図）、Noto CJK（Debian の fonts-noto-cjk。版を指定）（`pandoc3.14-2`。containers/report/README.md）。
  - 用途：報告書（docs/report/report.md）から PDF・Word を作る（`scripts/build_report.sh`）。解析の計算ではないので Mac で動かし、ECR には push しない（`scripts/build_push.sh report --build-only`）。
  - PDF は HTML を経由して WeasyPrint で作る（日本語の表の折り返しと図の置き方のため。理由は containers/report/README.md）。
- `velocyto`
  - 中身：現行版の velocyto.py（版は作るときに固定する）と、それが動く numpy など。
  - 用途：プラナリアの著者ノートブックのパラメータをなぞる「論文結果の再現」だけ（8節の8）。
  - 現行の依存パッケージで動かず、古い版の環境の再構築が必要になったら、そこで止めて理由を記録する。

**バージョンの固定**
- `env.yaml` では、全パッケージを `=` で版まで固定し、チャネルも明記する（conda-forge、bioconda）。
- 展開済みの一覧（`micromamba env export --explicit --md5`）を `env.lock` としてコミットする（2026-11-11 受託者判断）。
  - `env.lock` は、タグに依存しない中身（決まった見出しと、パッケージの一覧だけ）にする。ビルドはコミット済みの `env.lock` を書き換えない。
  - `scripts/build_push.sh` は、ビルドしたイメージから展開した結果を `local/containers/<イメージ名>/<タグ>/env.lock`（Git 管理外）に書き出し、コミット済みの `env.lock` とパッケージの行（URL と md5）を並べ替えて比べる。違えば差分を表示して、push の前に止める。
  - scvelo は、Dockerfile で `env.lock` から conda の環境を入れる（scvelo0.3.4-4 から。2026-11-17 受託者判断）。`env.yaml` から入れると、固定していない依存パッケージがビルドのたびに解き直されて版が変わり、照合で止まった（0.3.4-4 を最初に作ったとき、195 件のうち 32 件が違った。conda の層のキャッシュは、ビルドキャッシュを消すと効かない）。velocyto は今のところ `env.yaml` から入れる（作り直さないため。12節）。
  - `env.yaml` を変えたとき：`scripts/build_push.sh <イメージ名> --update-lock` で `env.lock` を書き直す。イメージはビルドせず、Dockerfile の FROM のベースイメージを一時的に起動して、その中で `env.yaml` を解く（push もしない）。`env.yaml` と一緒にコミットしてから、オプションなしでビルドする。
  - 作り直さずに確かめるとき：`--check-lock` で、ローカルにあるイメージと照合する。
  - `env.yaml` は Dockerfile が COPY するので、コメントだけの変更でも conda の層のキャッシュが効かなくなる（scvelo は env.lock から入れるので版は変わらないが、作り直しに時間がかかる）。中身を変えるとき以外は編集しない（`env.yaml` の2行目のコメント「ビルド時に書き出す」は古い表記だが、この理由で直していない）。
- ベースイメージは、タグとダイジェストの両方で指定する（例：`mambaorg/micromamba:<版>@sha256:...`）。

**解析コードの入れ方**（scvelo。2026-11-11 受託者判断）
- 解析コードは `src/rnavelocity/` にパッケージとして置き、イメージに入れる。タスクの command に長い Python を書かない。
  - 比べた案：S3 に置いて File 入力で渡す（Git のコミットとずれる恐れ）、command に直接書く（テストできない）、別のイメージにする（管理が増える）。
- ビルドのコンテキストはリポジトリ直下（`config/containers.yaml` の `context: .`）。リポジトリ直下の `.dockerignore` で、`containers/scvelo` と `src` 以外を除く。
  - イメージを足すときは、そのディレクトリを `.dockerignore` に足す。
- `src` は Dockerfile の最後の層で COPY する。コードを直したときは、この層だけが作り直される。
- `scripts/build_push.sh` は、作業ツリーに未コミットの変更（追跡していないファイルを含む）が無いときだけビルドする。
  - HEAD のコミットを `LABEL org.opencontainers.image.revision` と環境変数 `RNAVELOCITY_REVISION` に入れ、イメージの中身とコミットを一致させる。
  - ビルドの後と、ECR への push の後に、revision が HEAD と一致することを確かめる。
  - ベースイメージ（micromamba）にも revision の LABEL があるが、これは本リポジトリのコミットではない。Dockerfile の LABEL で上書きする。
  - `env.lock` はビルドで書き換えないので（「バージョンの固定」）、ビルドの後も作業ツリーは変わらない。
- コードを直したら、`config/containers.yaml` の連番を上げてコミットしてから、ビルドする（ECR のタグは IMMUTABLE）。
- 解析の出力には `RNAVELOCITY_REVISION` を書き、どのコードで計算したかを残す。

**アーキテクチャ**
- HealthOmics は x86_64 だけで、ARM は使えない[5]。
- Mac（arm64）では、必ず `docker buildx build --platform linux/amd64` でビルドする。
- push 後に `docker manifest inspect` / `aws ecr describe-images` でアーキテクチャを確かめる。

**ENTRYPOINT**
- 書かない。HealthOmics がコマンドを上書きするため[5]。
  - 実際に、ENTRYPOINT は実行されなかった。タスクは `/bin/bash -c ...` で始まり、`mambauser` で動いた（2026-11-10）。
  - micromamba のベースイメージの ENTRYPOINT が残っていても害はない。conda 環境は PATH で使えた。
- `/tmp` はマウントで上書きされる前提にする[5]。

**ECR**
- リポジトリ名は `rnavelocity/<イメージ名>`。
- タグは IMMUTABLE にする。形式は `<主なツールの版>-<連番>`（例：`scvelo0.3.4-2`）。
- リポジトリポリシーで `omics.amazonaws.com` に pull を許可し、`aws:SourceAccount`（必要なら `aws:SourceArn`）の条件で自アカウントの HealthOmics に限定する[6][7]。
- タグ `Project=rnavelocity` を付ける。
- IMMUTABLE タグを公式が推奨しているかは未確認。本案件では CLAUDE.md の方針として採用する。

**WDL での指定**
- `container` はワークフローの入力（`String container_scvelo` など）で受け取る。
  - 公式も、ECR の URI を入力で渡す形を推奨している。run の開始前に pull の権限を確かめられるため[3]。
- ECR の URI は `start_run.sh` が `config/aws.env` から組み立てて渡すので、コミットしない。
- 実際に使われたイメージのダイジェストは、run manifest に残る[13]。`collect_run.py` で記録する。

## 6. run の実行と後処理

**`scripts/start_run.sh <ワークフロー名> <入力JSON> [--cache | --cache-id <ID>] [--cache-behavior <動き>]`**
- 準備
  - `config/aws.env` を読む。
  - ワークフロー ID は、名前から `list-workflows` で引く。ID はコミットしない。
  - 使う版は `config/workflows.yaml` から読み、`--workflow-version-name` で必ず明示する。既定の版は使わない（11節）。
  - 入力 JSON の `container_<名前>_digest` に、ECR から引いたダイジェストを入れる（`<入力JSON>.resolved.json`）。
  - `<入力JSON>.uploads.tsv`（解析条件のファイルの一覧）を確かめる。手元の sha256 が一覧と合うか、S3 に同じキーが既にあるか（メタデータの sha256 を比べ、違えば止める）。
- 実行の前に、使うインスタンスの見込みと、データの規模を表示し、確認を求める。料金がかかるため。
- 確認で y の後にだけ、解析条件のファイルを `s3://<S3_BUCKET>/run-inputs/<ワークフロー>/<GEO_ID>/<sha256 の先頭12桁>.json` に置く。
  - 既にあるものは置き直さない。置くときも上書きしない（`put-object --if-none-match "*"`。メタデータに sha256 を付ける）。
  - n なら何も置かない。
- 実行するコマンド：`aws omics start-run` に次を付ける。
  - `--storage-type DYNAMIC`（必ず明示する）
  - `--output-uri s3://<S3_BUCKET>/healthomics-runs/`
  - `--tags Project=rnavelocity,...`
  - `--log-level ALL`
  - `--name <ワークフロー>-<GEO_ID>-<日付>`
  - キャッシュを使う場合は `--cache-id`（`--cache` なら `config/aws.env` の `OMICS_RUN_CACHE_ID`）。`--cache-behavior` を指定したときだけ、それも付ける（8節の9）
- run ID は `local/runs/` に保存する（Git管理外）。

**`scripts/collect_run.py <run ID>`（ログ解析）**
- Python の標準ライブラリと AWS CLI だけで書く。Mac に新しいパッケージを入れないため。
- 集める情報
  - `get-run`：状態、失敗の理由、時刻、ストレージの最大使用量。
  - `list-run-tasks` と `get-run-task`：タスクごとの状態、CPU・メモリ、インスタンス、キャッシュの当たり外れ。
  - CloudWatch Logs `/aws/omics/WorkflowLog` の次のストリーム[13]。
    - `run/<id>`
    - `run/<id>/engine`
    - `run/<id>/task/<taskID>`
    - `manifest/run/<id>/<uuid>`
  - S3 の出力一覧と、出力の一覧ファイル（`output.json`。公式の文書で `outputs.json` と表記が揺れている[10][13]）。
- 出力：`local/runs/<id>/summary.md`
  - 要約（状態、所要時間、タスクごとの資源の予約と実使用、失敗タスクのログ末尾、出力の場所、概算の料金）。
  - 報告書と作業記録には、ここから必要な部分を転記する。
- run manifest には、タスクごとの CPU・メモリの平均・最大と予約量が入っている[13]。資源の割り当ての見直しに使う。
- 公式の Run Analyzer（`aws-healthomics-tools`）は、資源の推奨値と概算の料金を CSV で出す[14]。資源の割り当ての見直しに使い、コンテナの中で動かす（8節の11）。

## 7. HealthOmics で使えそうな機能（2026-11-05 時点の公式ドキュメント）

| 機能 | 内容 | 使い方の案 |
|---|---|---|
| 東京リージョンの提供範囲 | 2026-07 から private workflows のみ。エンドポイントは Workflows だけで、Storage（参照・配列ストア）と Analytics は無い[17][1] | 参照ゲノムは S3 に置く |
| WDL の版 | 1.0 / 1.1 / development。Directory 型は development のみ。エンジンは `WDL`（仕様に厳密）と `WDL_LENIENT`（Cromwell 互換）[2] | `version 1.1` と `WDL` エンジン（8節の4・5） |
| WDL の runtime 属性 | `cpu`、`memory`、`disks`、GPU、`maxRetries`（メモリ不足のときメモリを倍にして再試行）、`preemptible`、`omicsTimeout` など[2] | タスクごとに cpu・memory を明記する。大きいタスクは `omicsTimeout` を付ける |
| 入力の URI | `s3://` と `omics://` のみ。https・ftp は不可[2] | 取得は run の外で行い、S3 に置く（方針どおり） |
| 定義の登録 | zip は 4.4MB まで、S3 の URI は 100MB まで、Git 連携も可。パラメータテンプレートは省略すると WDL から自動で作られる（`parameter_meta` が説明になる）。登録時に WDL が自動で lint され、エラーなら ACTIVE にならない。README.md を付けられる[3][4] | zip で登録する。`parameter_meta` を必ず書く。登録前に `miniwdl check` |
| ワークフローの版 | `create-workflow-version` で版を足し、`--workflow-version-name` で選ぶ[3] | 1ワークフロー1名前にして、変更は版で管理する。既定の版は使わず、使う版を `config/workflows.yaml` で管理する（11節） |
| コンテナ | 同じリージョンのプライベート ECR。x86_64 のみ。pull-through cache で Docker Hub などの公開レジストリも使える[5][6] | 自前でビルドしたイメージを ECR に置く（pull-through cache は使わない） |
| run のストレージ | DYNAMIC（自動で伸縮、NFS、開始が速い）と STATIC（1,200GiB から、Lustre）。ユーザーガイドは既定を DYNAMIC としているが、CLI リファレンスは STATIC と書いていて食い違う[9][15] | 常に `--storage-type DYNAMIC` を明示する。NFS なので `rm -f`・`mkdir -p` など、繰り返しても安全な書き方にする |
| タスクの一時領域 | `--scratch-storage-mode LOCAL` で、タスクごとに `/tmp` を使える（16GiB まで無料、最大 3,072GiB）[15] | FASTQ の展開など、一時ファイルが多いタスクで検討する |
| run のキャッシュ | `create-run-cache` で S3 の場所を指定して作る。`start-run --cache-id` で使う。タスク単位で、ECR のダイジェストと S3 の ETag をもとに判定する。自動では消えない。動き（cache-behavior）の既定は `CACHE_ON_FAILURE` で、作成時に変えられ、`start-run --cache-behavior` で run ごとに上書きできる[8] | `s3://<S3_BUCKET>/run-cache/` に作り、練習と本番の再実行で使う（8節の9）。S3 のライフサイクルで古いものを消す |
| ログ | `/aws/omics/WorkflowLog` に run・engine・task・manifest のストリームがある。保持期間は既定で無期限。run manifest にタスクごとの資源の使用量とイメージのダイジェストが入る[13] | `collect_run.py` で集める |
| リアルタイムの指標 | CloudWatch に CPU・メモリ・ファイルシステムの使用量（ロールに `cloudwatch:PutMetricData` が必要）[13] | 必要になったら検討する（ロールの変更は権限上できない可能性がある） |
| インスタンス | omics.c / m / r（large〜48xlarge）。要求した CPU・メモリを満たす最小のインスタンスが選ばれる。指定しなければ omics.c.large・1 vCPU・1GiB[16] | 例：STAR のインデックス作成と STARsolo は 8〜16 vCPU・64GiB（omics.r.2xlarge か omics.m.4xlarge）（推測） |
| ネットワーク | 既定は RESTRICTED（同じリージョンの S3・ECR だけ）。2026-03 から VPC モード（NAT 経由でインターネットに出られる）もある[11][12] | 使わない。データの取得は run の外で行う（方針どおり） |
| run グループ | 同時実行数・CPU・実行時間の上限をまとめて設定できる[16] | 料金の上限管理として、必要なら検討する |
| 料金 | インスタンス時間（秒単位、タスクごとに最低60秒）と、ストレージの GB 時間。東京の単価の例：omics.c.large $0.1384/h、omics.r.2xlarge $0.7967/h、DYNAMIC ストレージ $0.000493/GB 時[18] | 実行前の見込みに使う。単価は料金ページで再確認する |

**規模の目安**（推測。実行前に改めて見積もり、作業記録に残す）
- A（1データ）
  - 使うインスタンスは c / m の xlarge 程度で、数十分。
  - 1 run あたり 1 USD 未満の見込み。
- B（GSE132188 E15.5）
  - コピー：約50GB をリージョン間でコピーする。
  - SRA → FASTQ：数時間。
  - STAR のインデックス作成（1回）：omics.r.2xlarge で約1時間。
  - STARsolo：16 vCPU・64GiB で数時間。
  - DYNAMIC ストレージ：数百GB を数時間。
  - 合計で十〜数十 USD 程度の見込み。

**HealthOmics で確かめたこと**（2026-11-10 の練習 A のデータ確認 run。所要時間などの実行記録は作業記録に残す）
- 定義
  - サブワークフローの import（`import "../velocity_downstream/main.wdl"`、`import "../common/structs.wdl"`）は、zip の中の相対パスで解決できた。
  - File を含む struct（`DatasetSpec`）を入力にでき、scatter で展開できた。
  - start-run は空文字列のパラメータを受け付けない（`ValidationException`：at least 1 characters）。このとき run は作られず、料金はかからない。無いことがある値は「0個か1個の配列」で渡す。
- 実行
  - コンテナの ENTRYPOINT は実行されない（5節）。
  - scatter の出力は、S3 の `healthomics-runs/<run ID>/out/<出力名>/<scatter の番号>/` に、番号ごとのフォルダで置かれる。
  - タスクのログの作業ディレクトリ（`/mnt/workflow/<run ID>/call-run_one-<番号>-.../call-<タスク>/work`）から、scatter の番号が分かる。`collect_run.py` はこれでタスクと GEO ID を対応づける。
  - 出力の接頭辞（`healthomics-runs/<run ID>/`）に、0バイトのオブジェクトが作られることがある。`collect_run.py` は取得の対象から外す。
- 資源（データ確認の `inspect_input`。予約は 2 vCPU・16 GiB で、omics.r.large が選ばれた）
  - 最大メモリ：h5ad の2件は約 0.9 GiB、プラナリアの loom.gz（約 19,000 細胞）は約 5.2 GiB。
  - データ確認だけなら 8 GiB で足りると考えたが、velocity_batch 版5（8 GiB）ではプラナリアのデータ確認がメモリ不足で止まった（12節の5）。データ確認・整形は 16 GiB にする。velocity の推定（特に動的モデル）の資源は別に見積もる。

## 8. 決定事項（2026-11-05 受託者判断）

1. **B の集計ツール**：STARsolo（Velocyto モード。`--soloFeatures Gene GeneFull Velocyto`）を使う。
2. **B の参照ゲノム**：著者に近い Ensembl 84（GRCm38、`refdata-cellranger-mm10-1.2.0` 相当）で作り直す。
3. **A の一括実行**：`velocity_batch` の scatter で1 run にする。
4. **STAR インデックスの渡し方**：WDL 1.1 のまま、インデックスを tar の1ファイルにして渡す。
5. **WDL エンジン**：`WDL`（仕様に厳密）を使う。`WDL_LENIENT` は使わない。
6. **補助スクリプト**（`make_run_inputs.py`、`validate_datasets.py`）：`scvelo` イメージを `docker run` して動かす。Mac には PyYAML などを入れない。
7. **分化方向の評価**：`datasets.yaml` に `expected_transitions`（既知の分化方向）を書き、数値の指標（CBDir など）で整合を示す。あわせて図（埋め込み上の矢印、流線など）でも確かめる。
   - CBDir などの指標は、`expected_transitions` の遷移ペアごとに出す。解釈に注意が要る遷移ペア（定常状態モデルで向きが変わる遷移ペア、出典どうしで食い違う可能性がある遷移ペアなど）は、`datasets.yaml` の notes に理由を書き、報告でも慎重に解釈する（2026-11-11）。
8. **プラナリア（GSE103633）**
   - 論文結果の再現：まず現行版の velocyto.py で、著者のノートブックのパラメータをなぞる。古い版の環境（古い numpy など）の再構築が必要になったら、そこで止めて理由を記録する。
   - これとは別に scVelo での試行も行う。「論文結果の再現」とは区別して記録し、出力も分ける。
   - 再現は別のワークフロー `velocyto_repro` にする（2026-11-16 受託者判断。docs/methods.md 3節）。
     - `velocyto_fit` は 16 vCPU・64 GiB、打ち切り3時間。費用の見込みは 1 回 1〜2 USD、最悪 4 USD 前後。
     - `evaluate` も velocyto イメージで動かす（指標は numpy・scipy だけで計算できるので、scvelo イメージを作り直さない）。
     - 論文との比較は、PDF ではなく著者のノートブック（f778d76）に埋め込まれている出力の図と並べる（Fig. 3E〜G 相当）。
     - 現行の numpy で動かない箇所（`np.stack` に generator を渡す）は、解析コードの側の互換の修正で対応する（containers/velocyto/README.md）。
9. **run キャッシュ**：作った（2026-11-11）。キャッシュの ID は `config/aws.env` の `OMICS_RUN_CACHE_ID`（コミットしない）。
   - 置き場所：`s3://<S3_BUCKET>/run-cache/`（バケット名は `config/aws.env` の `S3_BUCKET`）。HealthOmics がこの下にキャッシュごとのフォルダを作る。
   - 名前は `rnavelocity-run-cache`、タグは `Project=rnavelocity`。
   - 既定の動きは `CACHE_ALWAYS`（成功した run のタスクの出力もキャッシュする）。練習 A でパラメータを変えて再実行するとき、前段のタスクを使い回すため。
     - 公式ドキュメント（2026-11-11 に確認）[8]：`create-run-cache` で省略したときの既定は `CACHE_ON_FAILURE`（失敗した run だけキャッシュする）。作成時の値がそのキャッシュの既定になり、`start-run --cache-behavior` で run ごとに上書きできる。既定は `update-run-cache` で変えられる。
     - AWS は `CACHE_ALWAYS` を、同じテストデータでの開発には勧め、多数の run の一括実行には勧めていない（S3 への書き出しが増え、時間と保存料金が増える）。本番で新しいデータを多数流すときは `--cache-behavior CACHE_ON_FAILURE` で上書きするか、キャッシュを使わない。
   - キャッシュは、`scripts/start_run.sh` に `--cache`（または `--cache-id <ID>`）を付けた run だけで使う。付けない run は何もキャッシュしない。
   - キャッシュはタスク単位。WDL で乱数を使うなど、同じ入力でも結果が変わるタスクは `volatile` でキャッシュから外すことを検討する[8]。
   - サービスロールの書き込み：できる（2026-11-10、ポリシーを読んで確認）。インラインポリシーがバケット全体（`<S3_BUCKET>/*`）に `s3:GetObject`・`s3:PutObject`・`s3:ListBucket` を許可している。バケットポリシーは無く、暗号化は SSE-S3（KMS の権限は不要）。
   - キャッシュは自動では消えない。不要になったら S3 のライフサイクルか手作業で消す。消す前には受託者が判断する（11節）。
10. **ネットワーク**：VPC モードは使わない。RESTRICTED のまま、データの取得（GEO、著者ポータル、SRA の S3→S3 コピー）は run の外で行う。
11. **ログ解析**：自作の `collect_run.py` と、公式の Run Analyzer の両方を使う。
    - `collect_run.py`：run ごとの結果と問題点の要約。
    - Run Analyzer：タスクの資源（CPU・メモリ）の割り当ての見直し用。コンテナの中で動かす。
12. **A の解析の流れ**（2026-11-11 受託者判断。docs/methods.md 2節）
    - 解析コードは `src/rnavelocity/pipeline.py`。タスクから `python -m rnavelocity.pipeline <段階>` で呼ぶ。
    - velocity は、定常状態モデル（stochastic）と動的モデル（dynamical）の両方を出す（歯状回でモデルによって向きが変わる例があるため）。
    - 前処理の条件（min_shared_counts、n_top_genes、n_pcs、n_neighbors）は `datasets.yaml` の `analysis` に書き、チュートリアル・論文の値を初期値にする。出典も書く。
    - 埋め込み：膵臓・歯状回は h5ad の UMAP。プラナリアは細胞型アノテーションの CSV の著者の tSNE（論文と比べる図と CBDir の主な値）と、表皮系列で作り直した UMAP（参考）。
    - 評価は遷移ペアごとの CBDir（境界の細胞の数も）と、クラスタごとの ICVCoh。`expected_transitions.caution` の遷移ペアには、出力にも印を付ける。
    - 解析条件の渡し方（2026-11-12、版4）：データごとのファイル（1行の JSON と改行。版3の `write_lines([文字列])` と同じバイト列）にして、`DatasetSpec` の `File analysis_config` で渡す。
      - 版3は1行の JSON の文字列で渡していたが、start-run のパラメータの値の上限（1024 文字）を超えて開始できなかった（3件とも 1,130〜2,267 バイト。出典を除いてもプラナリアは超える）。
      - 置き場所は `s3://<S3_BUCKET>/run-inputs/<ワークフロー>/<GEO_ID>/<sha256 の先頭12桁>.json`。中身のハッシュで決めるので、同じ条件なら同じ URI になり、run キャッシュが当たる。上書きしない。
      - 置くのは `scripts/start_run.sh`（確認で y の後だけ。6節）。サービスロールはバケット全体に `s3:GetObject` があるので、読める（2026-11-12、インラインポリシーで確認）。
      - 版3と同じ条件になることは、単体テスト（`tests/test_pipeline.py` の `TestConfigFile`）で確かめている。
      - `run-inputs/` は自動では消えない。小さいファイルだけだが、案件の終了時に、消すかどうかを受託者が判断する。
    - 打ち切り時間（`omicsTimeout`）：動的モデルの velocity は 2 時間、その他のタスクは 30 分（2026-11-12 受託者判断）。打ち切られると run 全体が失敗し、scatter の他のデータのタスクも取り消される。`miniwdl check --strict` は独自の属性を警告するので、その行に `# !UnknownRuntimeKey` を付けて抑止している。
13. **本番の細胞セット**（2026-11-24 受託者判断。GSE146736）
    - 著者の細胞のラベルがあるデータでは、細胞セットは著者のものを使う（`datasets.yaml` の `fastq_input.cell_set`。著者の細胞のバーコードのファイルを `fastq_compare` 版4の `refiltered_barcodes` に渡し、細胞セットの名前を `author_cells` にする）。
    - STARsolo の判定（`CellRanger2.2`。`fastq_counts` の filtered と `cell_filter`）は参考として残し、著者の細胞が何割入ったかを報告書に記録する（`fastq_compare` の `qc` は細胞セットごとの細胞数・UMI 数を出す。重なりの数は qc では出さない）。
    - 例：GSE146736 の Female 3 では、`cell_filter`（想定 14,000）の 4,531 細胞に、著者の 7,037 細胞のうち 3,295（47%）しか入らなかった。
      判定の UMI の下限が 3,787 だったのに対し、著者の細胞の UMI 数は最小 1,501。著者の細胞は全て raw の行列にあり、細胞ごとの UMI 数は著者の nCount_RNA とほぼ同じ（比の中央値 1.01）だったので、
      数え方は合っていて、違うのは細胞の判定だけと判断した。`fastq_annotated_input` の重ならない割合の上限（5%）を上げて進める案は、系列の細胞が半分ほどに減るため採らなかった。

## 9. 出典

（2026-11-05 に取得。HealthOmics の個々のページには更新日の表示が無い。変更履歴の最新は 2026-10-16[30]）

1. エンドポイントとクォータ：https://docs.aws.amazon.com/general/latest/gr/healthomics-quotas.html
2. WDL の仕様と対応版：https://docs.aws.amazon.com/omics/latest/dev/workflow-languages-wdl.html 、https://docs.aws.amazon.com/omics/latest/dev/workflows-lang-versions.html
3. 定義の作成・版・パラメータテンプレート：https://docs.aws.amazon.com/omics/latest/dev/workflow-defn-packaging.html 、https://docs.aws.amazon.com/omics/latest/dev/workflow-versions.html 、https://docs.aws.amazon.com/omics/latest/dev/parameter-templates.html 、https://docs.aws.amazon.com/omics/latest/dev/workflow-defn-requirements.html
4. lint、ローカル検証、README：https://docs.aws.amazon.com/omics/latest/dev/workflows-linter.html 、https://docs.aws.amazon.com/omics/latest/dev/workflows-validate-local.html 、https://docs.aws.amazon.com/omics/latest/dev/workflows-readme.html
5. コンテナの要件（x86_64、ENTRYPOINT、/tmp）：https://docs.aws.amazon.com/omics/latest/dev/workflows-ecr.html
6. ECR の権限：https://docs.aws.amazon.com/omics/latest/dev/permissions-ecr.html 、公開レジストリの利用：https://docs.aws.amazon.com/omics/latest/dev/containers-workflow-creation.html
7. confused deputy の防止：https://docs.aws.amazon.com/omics/latest/dev/cross-service-confused-deputy-prevention.html
8. run のキャッシュ：https://docs.aws.amazon.com/omics/latest/dev/how-run-cache.html 、https://docs.aws.amazon.com/omics/latest/dev/workflow-cache-create.html 、https://docs.aws.amazon.com/omics/latest/dev/workflow-cache-per-engine.html
9. run のストレージの種類：https://docs.aws.amazon.com/omics/latest/dev/workflows-run-types.html
10. run の出力：https://docs.aws.amazon.com/omics/latest/dev/workflows-run-outputs.html 、https://docs.aws.amazon.com/omics/latest/dev/workflows-task-outputs.html
11. VPC モード：https://docs.aws.amazon.com/omics/latest/dev/workflows-vpc-networking.html 、https://aws.amazon.com/about-aws/whats-new/2026/03/aws-healthomics-vpc-connected-workflows/
12. 入力の条件（同じリージョン、アーカイブの復元）：https://docs.aws.amazon.com/omics/latest/dev/workflow-defn-requirements.html 、https://docs.aws.amazon.com/omics/latest/dev/workflows-run-inputs.html
13. ログと run manifest：https://docs.aws.amazon.com/omics/latest/dev/monitoring-cloudwatch-logs.html 、https://docs.aws.amazon.com/omics/latest/dev/getinfo-about-runs.html 、https://docs.aws.amazon.com/omics/latest/dev/monitoring-run-metrics.html
14. Run Analyzer：https://docs.aws.amazon.com/omics/latest/dev/workflows-run-optimize.html 、https://github.com/awslabs/amazon-omics-tools
15. start-run（CLI）：https://docs.aws.amazon.com/cli/latest/reference/omics/start-run.html 、一時領域：https://docs.aws.amazon.com/omics/latest/dev/workflows-ephemeral-storage.html
16. インスタンスと既定のクォータ：https://docs.aws.amazon.com/omics/latest/dev/memory-and-compute-tasks.html 、https://docs.aws.amazon.com/omics/latest/dev/service-quotas.html 、https://docs.aws.amazon.com/omics/latest/dev/creating-run-groups.html
17. 東京リージョンの提供開始：https://aws.amazon.com/about-aws/whats-new/2026/07/healthomics-tokyo-ohio/
18. 料金：https://aws.amazon.com/healthomics/pricing/ （東京の単価は、このページが読み込む価格データ https://b0.p.awsstatic.com/pricing/2.0/meteredUnitMaps/omics/USD/current/omics.json から取った）。start-run-batch：https://docs.aws.amazon.com/cli/latest/reference/omics/start-run-batch.html
19. SRA の公開データ（AWS Open Data、us-east-1）：https://registry.opendata.aws/ncbi-sra/
20. Cell Ranger の EULA・必要な計算資源・リリースノート：https://www.10xgenomics.com/support/software/cell-ranger/downloads/eula 、https://10xgenomics.com/support/software/cell-ranger/downloads/cr-system-requirements 、https://support.10xgenomics.com/single-cell-gene-expression/software/release-notes/2-1 （10x のサイトは取得が拒否され、EULA は検索結果の抜粋で確かめた）
21. velocyto.py（保守終了の告知）：https://github.com/velocyto-team/velocyto.py 、CLI：https://velocyto.org/velocyto.py/tutorial/cli.html
22. STARsolo：https://github.com/alexdobin/STAR/blob/master/docs/STARsolo.md
23. STAR の変更履歴と bioconda：https://raw.githubusercontent.com/alexdobin/STAR/master/CHANGES.md 、https://anaconda.org/bioconda/star
24. kb-python：https://kallisto.readthedocs.io/en/latest/manuals/kb.html
25. kb-python のリポジトリと bioconda：https://github.com/pachterlab/kb_python 、https://anaconda.org/bioconda/kb-python
26. alevin-fry：https://www.nature.com/articles/s41592-022-01408-3 、https://github.com/COMBINE-lab/alevin-fry
27. simpleaf のケミストリ定義：https://simpleaf.readthedocs.io/en/latest/chemistry-command.html
28. Soneson et al. 2021, PLoS Comput Biol 17:e1008585：https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1008585
29. He, Soneson, Patro 2023（bioRxiv）：https://www.biorxiv.org/content/10.1101/2023.01.04.522742
30. HealthOmics の変更履歴：https://docs.aws.amazon.com/omics/latest/dev/doc-history.html

## 10. 検収（DSC の AWS で代表例を再現する）

**DSC 側で用意するもの**
- AWS 環境（HealthOmics のワークフローが使えるリージョン。東京を想定）
  - 同じリージョンの S3 バケット
  - HealthOmics のサービスロール
    - 信頼ポリシー：`omics.amazonaws.com`
    - 権限：S3 の読み書き、ECR の pull、CloudWatch Logs の書き込み
  - ECR のリポジトリ `rnavelocity/scvelo`（B も再現する場合は `rnavelocity/fastq`、プラナリアの論文結果の再現も行う場合は `rnavelocity/velocyto`。`scripts/build_push.sh` が無ければ作る）
    - タグは IMMUTABLE
    - 本文書「5. コンテナの方針」のリポジトリポリシーを付ける
  - 作業者の権限：omics、s3、ecr、logs の操作
- 作業用の端末（Mac か Linux）
  - AWS CLI v2
  - Docker（buildx で linux/amd64 をビルドできること）
  - git
  - Python 3（標準ライブラリのみ）
  - 任意：miniwdl

**打つコマンド**（代表例は GSE95315 の A。入力 24MB、料金は1 USD 未満の見込み）

```sh
git clone https://github.com/kokitsuyuzaki/RNAVelocity-experiments.git
cd RNAVelocity-experiments
cp config/aws.env.example config/aws.env   # 自分の環境の値に書き換える
scripts/build_push.sh scvelo               # イメージを linux/amd64 でビルドし、ECR へ push
scripts/fetch_inputs.sh GSE95315           # 入力を取得し、sha256 を照合して S3 へ置く
scripts/register_workflow.sh velocity_downstream
scripts/start_run.sh velocity_downstream GSE95315
scripts/collect_run.py <表示された run ID>  # 状態・ログ・出力の要約を local/runs/ に作る
```

- 結果の照合：`docs/reports/GSE95315/` の図表と要約の指標（細胞数、遺伝子数、既知の分化方向との整合）と比べる。
- B（GSE132188 の FASTQ からの処理）も再現する場合は、`scripts/copy_sra.sh SRR9201794`、`star_index`、`sra_to_fastq`、`fastq_counts` の順に実行する。
  - 料金と時間がかかる（「7. 規模の目安」）ので、検収では任意とする案にする。
- コマンドの名前と引数は、実装時に README に確定版を書く。

## 11. 運用（ワークフローの版、リソースの整理）

**ワークフローの版**
- HealthOmics の既定の版（`create-workflow` で作られる版）は使わない。
  - velocity_batch の既定の版は、空文字列を使っていた最初の定義のままで、今の入力 JSON とは合わない。
- 使う版は `config/workflows.yaml` に、ワークフロー名ごとに書く（ワークフロー ID は環境固有なので書かない）。
  - `scripts/start_run.sh` は、ここの版を `--workflow-version-name` で必ず明示する。版が未登録か ACTIVE でなければ止める。
  - `scripts/register_workflow.sh` は、ここの版を登録する。未登録ならワークフローも作る。同じ版が既にあれば止める。
- WDL を変えたら、`config/workflows.yaml` の版を上げてから `register_workflow.sh` を実行し、その変更と一緒にコミットする。
  - これで、コミットされた WDL と run で使う版が対応する。検収（10節）で新しく登録する場合も、同じ版名で登録される。
  - 例外：登録済みの版とリポジトリの WDL は、2026-12-15 の用語の統一でコメントと文言だけが違う（動きは同じ）。次に登録するときに版を上げる。

**smoketest のリソース（削除済み：2026-11-17。受託者の判断で削除）**
- 疎通テスト用で、納品物には含めない。下の対象はすべて削除した（S3 は `S3_BUCKET` からの相対パス）。

| 種類 | 対象 | 状態 |
|---|---|---|
| ECR | リポジトリ `rnavelocity/smoketest`（イメージ `ubuntu-24.04` を含む） | 削除済み（2026-11-17） |
| HealthOmics | ワークフロー `rnavelocity-smoketest` | 削除済み（2026-11-17） |
| S3 | `smoketest/` の下（疎通テストの入力） | 削除済み（2026-11-17） |
| S3 | `healthomics-runs/` の下の、疎通テストの run の出力（run ID は作業記録を参照） | 削除済み（2026-11-17） |
| 手元 | `workflows/smoketest/`（Git 管理外）と、ローカルの ubuntu のイメージ | 削除済み（2026-11-17） |

- HealthOmics の run の記録（get-run）と CloudWatch Logs のストリームは消していない（ワークフローを消しても残る）。
- 同じ日に、あわせて次も削除した：`healthomics-runs/` の練習 A のデータ確認の run の出力、ECR の `scvelo0.3.4-1`・`-2`（ローカルのイメージも）、velocity_batch の版3（start-run の上限で開始できなかった版。版2・版4は残す）、Docker のビルドキャッシュ。

**ワークフローの版と ECR のイメージの整理（2026-11-30。受託者の判断で削除）**
- 消す前に一覧を取り、どれも今の設定（`config/workflows.yaml`・`config/containers.yaml`）の版ではないことを確かめた。
  消した後の一覧で、版は 33 → 23、scvelo のイメージは 9 → 7 になり、消した分以外は変わっていないことを確かめた。

| 種類 | 削除したもの | 理由 |
|---|---|---|
| HealthOmics の版 | fastq_compare 2、fastq_annotated_input 2、sra_cells_to_fastq 1、fastq_counts 2・4 | run が0回 |
| HealthOmics の版 | star_index 1、velocity_batch 5・6、fastq_counts 6 | 失敗・中止した run だけ |
| HealthOmics の版 | fastq_velocity_input 1 | 入力を版2で作り直した（版2で X を STARsolo の spliced にした。`config/workflows.yaml`） |
| ECR | `scvelo0.3.4-3`（0.66 GB） | 練習 A の版4の run（結果は版7の run で置き換えた） |
| ECR | `scvelo0.3.4-6`（0.61 GB） | fastq_velocity_input 版1の run（入力は版2で作り直した） |

- 残したもの：今の設定の版、今の結果やインデックスを作った古い版とイメージ（`scvelo0.3.4-4`・`-5`・`-7`〜`-11`、ほかの3つのイメージ）、以前「残す」とした velocity_batch 2・4。
- ECR の保存料は、イメージの間で同じレイヤーを共有するので、減るのは約 0.6 GB（約 0.06 USD/月。ほぼ `-3` の分）の見込み。
- 消した版の WDL とイメージの定義は Git の履歴にある。手元（Mac）のイメージは消していない。
- CloudWatch Logs の保存期間は変えない（無期限のまま）。`/aws/omics/WorkflowLog` はアカウントの中で共用で、ほかの利用者に影響しうるため。量は 2.0 MB で、保存料はほぼ0。

**FASTQ の保持期間**（2026-11-21 受託者判断。12節の13）
- B（FASTQ からの処理）の FASTQ と、東京に写した SRA（`raw/sra/<sample>/`）は、そのデータの解析が終わり、受託者が判定したら消す。
  - FASTQ は `raw/fastq/<sample>/` と、sra_to_fastq の run の出力（`healthomics-runs/<run>/out/r1_fastq_gz/`・`r2_fastq_gz/`）の両方を消す。
    run の出力は `raw/fastq/` に写す元で、同じ大きさの写しが残る（GSE146736 で 31.6 GB が残っていた。2026-11-25 に削除）。
    run の出力の logs/ と read_stats/ は小さいので残す。
  - 消す前に一覧（名前・大きさ）を出し、消した後にもう一度一覧を出して0件を確かめる。
  - 消したら、`config/datasets.yaml` のそのファイルの項目に `s3_deleted: "<削除した日>"` を書く。`make_run_inputs.py` は `s3_deleted` のあるファイルを入力にしようとすると止まる。
  - 作り直すとき：SRA は `scripts/copy_sra.sh <sample>`、FASTQ は sra_to_fastq。照合（sha256・size・CRC64NVME）の後に `s3_deleted` を消す。
- 残すもの：STARsolo の出力（Solo.out の tar.gz。作り直すと STARsolo の run が要るため）、velocity の入力の h5ad（`inputs/<name>/`）。
  run の中間の出力（h5ad など、すぐ作り直せるもの）は、判定の後に消すかを受託者が判断する。

**run キャッシュ**（8節の9）
- 使い方
  - 練習 A でパラメータを変えて再実行する：`scripts/start_run.sh <ワークフロー名> <入力JSON> --cache`（既定の `CACHE_ALWAYS`）。
  - 本番で新しいデータを多数流す：`--cache --cache-behavior CACHE_ON_FAILURE`（失敗したときの再実行だけに使う）か、キャッシュを使わない。
  - 開始前の表示で、キャッシュの ID と、この run で使う動き（既定か上書きか）を確かめる。
  - キャッシュが当たったかは、`collect_run.py` の要約（タスクごとのキャッシュの当たり外れ）で確かめる。
- 大きさの確認：HealthOmics はキャッシュの量を報告しない。`aws s3 ls --recursive --summarize s3://<S3_BUCKET>/run-cache/` で確かめ、作業記録に残す。
- 整理
  - WDL・コンテナ・入力が変わると古いエントリは当たらなくなるが、自動では消えない。消しても run は失敗せず、計算し直すだけ[8]。
  - 練習が終わったとき、本番を始める前、案件の終了時（2027-01-31）に、消すかどうかを受託者が判断する。S3 のライフサイクル（例：90日で失効）を付けるかも、そのときに決める。
  - 消す対象：キャッシュのリソース（`delete-run-cache`）と、`run-cache/` の下の S3 のオブジェクト。リソースを消しても S3 のデータは残る（推測。消すときに確かめる）。

## 12. 課題の一覧（本番前の修正の候補）

練習 A の結果（docs/reports/ の3件）から出た修正の候補。2026-11-13 受託者判断で、本番を始める前にまとめて直す。
2026-11-17（練習 B の前）に、1〜8 の scvelo イメージと velocity_batch の分を直した（scvelo0.3.4-4、velocity_batch 版5）。5 は版6で一部を戻し、4 は版7で見送りにした。velocyto イメージと velocyto_repro の分（7・8 の velocyto、9）は見送った。
練習 A の追加の計算（各 summary.md の「確かめる方法の案」）は、今は行わない。

| # | 課題 | 見つけた場面 | 直し方の案 | 状態（2026-11-17） |
|---|---|---|---|---|
| 1 | 図の題名の全角文字が「□」になる | 全データの図。題名の「（primary）」など。コンテナに日本語フォントが無い | 題名を ASCII にする（例：`GSE95315 stochastic / umap (primary)`）。日本語フォントをイメージに入れる方法もあるが、イメージが大きくなるので ASCII を第一候補にする | **直した**（scvelo0.3.4-4。題名を ASCII にした。`pipeline.figure_titles`） |
| 2 | 膵臓のクラスタの色がチュートリアルと違う | GSE132188（Beta と Alpha の色が入れ替わったように見える） | h5ad の `uns["clusters_colors"]` を、ラベルの並べ替え（`prepare` で遷移ペアの順にカテゴリ化）の後もラベル名で対応づけて使う。色が残らない原因は確かめていない（推測：並べ替えで色の対応が外れる） | **直した**（scvelo0.3.4-4。uns の色を並べ替えの前にクラスタ名で控え、並べ替えた後の順に付け直す。原因は推測どおり、並べ替えで位置がずれていた） |
| 3 | プラナリアのクラスタの色が見分けにくい | GSE103633。著者の `col_hex` が5クラスタとも青の濃淡 | 系列に絞ったときは `label_color_column` を使わず、区別しやすい既定のパレットにする（データごとに `datasets.yaml` で選べるようにする） | **直した**（scvelo0.3.4-4。`analysis.label_palette` を足し、プラナリアは `scanpy`。`label_color_column` は velocyto_repro で使うので残した） |
| 4 | 動的モデルの velocity の終了時に、一時ディレクトリを消せないトレースバックがログに出る | 全データの `velocity`（dynamical）。`recover_dynamics` の並列処理の後、`OSError: [Errno 16] Device or resource busy: '/tmp/pymp-…'`。タスクは成功し、結果への影響は見られない | タスクの中で `TMPDIR` を作業ディレクトリの下に設定する。ログの誤解を防ぐため | **見送り**（2026-11-17 受託者判断。velocity_batch 版5・6で全タスクに `TMPDIR=$PWD/tmp` を入れたが、版6の run で動的モデルが3件とも `OSError: AF_UNIX path too long` で止まった。版7で全タスクから外し、版4までと同じ /tmp に戻した。理由は下の注） |
| 5 | タスクの資源の割り当てが実測より大きい | 練習 A の run の manifest。例：`inspect_input`・`prepare` は 16 GiB の予約に対し最大 約4.1 GiB、動的モデルの `velocity` は 16 CPU・32 GiB に対し最大 約12 CPU・約5.7 GiB、`preprocess`・`summarize` は 8 GiB に対し約1 GiB | Run Analyzer（8節の11）で推奨値を出して見直す。本番の大きなデータでは使用量が増えるので、データの規模ごとに入力で上書きできる形を保つ | **直した**（velocity_batch 版5・版6。データ確認・整形は版5で 16→8 GiB にしたが、プラナリアのデータ確認がメモリ不足で止まったので、版6で 16 GiB に戻した。前処理・可視化と評価 8→4 GiB、定常状態モデル 4 CPU・8 GiB→2 CPU・4 GiB。動的モデルは 16 CPU・32 GiB のまま〔Run Analyzer の推奨も同じ〕。打ち切り時間は変えない）。注：run manifest の最大メモリは抜き取りで、実際のピークより低いことがある。データを丸ごと読むタスクは記録の値で減らさない。scatter の1件の失敗で run 全体が止まる |
| 6 | latent time の始点が自動で選ばれ、系列と逆になることがある | GSE95315（始点4領域。Granule mature が低く、Neuroblast から上が高い）。いくつもの系列を含むデータで、始点が Granule mature 側に選ばれた可能性（推測。未切り分け） | `datasets.yaml` で始点のクラスタを指定できるようにし（`scv.tl.latent_time` の `root_key`）、指定したかどうかを `run_info.json` に残す。指定しない場合は今の自動推定のまま | **直した**（scvelo0.3.4-4。`analysis.latent_time_root`。3件とも null〔今の自動推定〕のまま。合成データでは、始点を変えても並びはほとんど変わらなかった〔docs/methods.md 2.1〕） |
| 7 | イメージに修正版のある脆弱性がある（zlib、apt） | velocyto0.17.17-1 の ECR のスキャン（2026-11-16）。zlib の CVE-2026-76844・85091（HIGH）・27171（MEDIUM）は修正版 1:1.3.dfsg+really1.3.1-1+deb13u1、apt の CVE-2026-109518 は 3.0.4。scvelo も同じベースイメージ | ベースイメージ（micromamba の debian13-slim）を新しい版にするか、Dockerfile で `apt-get upgrade` する（scvelo・velocyto の両方）。glibc・dpkg・gcc-14 は修正版が出ていない（2026-11-16）ので、出たら同じように直す | scvelo：**直した**（scvelo0.3.4-4。`apt-get upgrade`。スキャンの HIGH は 4→2、残りは glibc の2件で修正版なし。containers/scvelo/README.md）。velocyto：**見送り**（下の注） |
| 8 | conda のキャッシュがイメージに残っている | 同じスキャン。`/opt/conda/pkgs` の下の qt-main の資料（qtwebengine のライセンス資料）の中に npm の `debug` 3.2.6（CVE-2017-16137、修正版 4.3.1）がある | `micromamba clean --all` が `/opt/conda/pkgs` を消しきっているか確かめ、残っていれば同じ RUN の中で消す。イメージも小さくなる見込み | scvelo：**直した**（scvelo0.3.4-4。`rm -rf /opt/conda/pkgs/*`。1.8 GB → 空、ECR の大きさ 664 MB → 614 MB。npm の `debug` は velocyto のスキャンで見つかったもので、scvelo のスキャンには出ていなかった）。velocyto：**見送り**（下の注） |
| 9 | velocyto_fit の資源が大きい | run（velocyto_repro 版1）の manifest：16 vCPU・64 GiB の予約に対し、CPU は最大 6.2、メモリは最大 30.3 GiB。Run Analyzer の推奨は 8 vCPU・32 GiB（omics.m.2xlarge） | 8 vCPU・64 GiB（omics.r.2xlarge）にする案。32 GiB は最大 30.3 GiB に対して余裕が小さい。2回目の run（psc=1.0）の結果も見て決める | **見送り**（下の注） |
| 10 | starsolo の資源が大きい | 練習 B の fastq_counts の run（manifest）：16 vCPU・128 GiB の予約に対し、メモリ最大 36.9 GiB、CPU 平均 10.5 | `workflows/fastq_counts/main.wdl` の starsolo のメモリを 128 → 64 GiB にする（CPU は 16 のまま） | **直した**（fastq_counts 版2。16 vCPU・64 GiB〔omics.m.4xlarge の見込み〕。動作の確認は本番の最初の run で兼ねる） |
| 11 | to_anndata の資源が大きい | 練習 B の fastq_compare の run（manifest）：4 vCPU・32 GiB の予約に対し、メモリ最大 4.1 GiB、CPU 最大 1.0 | `workflows/fastq_compare/main.wdl` の to_anndata を 4 vCPU・32 GiB → 2 vCPU・16 GiB にする | **直した**（fastq_compare 版2。omics.r.large の見込み。動作の確認は本番の最初の run で兼ねる） |
| 12 | velocity_batch が velocity の h5ad を出力しない（誤り） | 練習 B の A との比較。細胞ごとの velocity の向きの比較（コサイン類似度）ができないと考えた | velocity_batch の出力に velocity の h5ad を足す | **直す必要なし**（2026-11-21 に確認。velocity_batch は版3から出力 `velocity_h5ad` に `<GEO_ID>.stochastic.h5ad`・`.dynamical.h5ad` を S3 に出している。velocity・velocity_graph・埋め込み上の velocity、動的モデルは fit のパラメータと latent_time も含む〔docs/methods.md〕。collect_run.py は 10 MB 以下のファイルだけを Git 管理外の local/runs/ に取得するので、h5ad は docs/reports/ に入らない。「出力しない」は練習 B のまとめでの誤り） |
| 13 | FASTQ を残す期間が決まっていない | 練習 B で FASTQ（73 GB、約 1.8 USD/月）を raw/fastq/ に残していた（2026-11-21 に削除） | 解析が終わって判定したら消す決まりにする | **直した**（11節「FASTQ の保持期間」に決まりを書いた） |
| 14 | 1試料が複数の run（レーン）に分かれたデータを扱えない | 本番の候補の調査（docs/survey/production_candidates.md 4.2節の3。GSE146736 は4レーン） | sra_to_fastq と fastq_counts が1試料の複数の run を受け取れるようにする | **直した**（2026-11-21。sra_to_fastq 版2〔scatter。リードの並び read_lengths・r1_read・r2_read を入力に。I1 を含む3本のリードも扱う〕、fastq_counts 版3〔--readFilesIn にカンマ区切り〕。合成データのテストで WDL のコマンドを通した。動作の確認は GSE146736 の最初の run で兼ねる） |
| 15 | GTF を gene_biotype で絞らない設定が無い | 同じ調査の4.2節の4（ヒト・マウス以外の GTF） | star_index に「絞らない」設定を足し、遺伝子数は絞らない場合の数で照合する | **直した**（2026-11-21。star_index 版3の filter_biotypes。遺伝子数は exon の行の gene_id の種類の数。genomeSAindexNbases は references.yaml の star_genome_sa_index_nbases） |
| 16 | 公開 h5ad の無い本番の velocity の入力の経路が無い | 同じ調査の4.2節の1 | to_anndata の h5ad と細胞型アノテーションの CSV（細胞 ID・ラベル・埋め込み）から velocity_batch の入力を作る。細胞 ID を STARsolo の CB に合わせる変換を入れる。X は spliced | **直した**（2026-11-21。fastq_compare 版3〔公開 h5ad を省ける〕、fastq_annotated_input 版1、seurat_labels 版1〔rds → 細胞型アノテーションの CSV〕、make_run_inputs.py の velocity_batch --main。scvelo0.3.4-8、seuratobject5.4.0-1。合成データのテストで WDL のコマンドを通した）。2026-11-25：試料を分けて STARsolo を流したデータ〔GSE288441 の pool ごと〕のために fastq_annotated_input 版3〔試料ごとの h5ad を、試料・バーコード → 細胞 ID の表で細胞名を細胞 ID にしてまとめる〕、scvelo0.3.4-9） |
| 17 | FASTQ の経路のタスクの資源が大きい（本番 GSE146736） | GSE146736 の run の Run Analyzer（2026-11-24）：starsolo は 64 GiB の予約に対しメモリ最大 23.6 GiB（推奨 16 vCPU・32 GiB）、cell_filter 1.4 GiB・to_anndata 2.9 GiB・qc 0.7 GiB・annotated_input 0.9 GiB（推奨はどれも 4 GiB） | starsolo のメモリを入力で変えられるようにし、既定は 64 GiB のまま（マウスの練習 B は最大 36.9 GiB）。小さいゲノムでは 32 GiB を指定する。cell_filter・qc 4 GiB、to_anndata・annotated_input 8 GiB（細胞数の多いデータに余裕を残す）。velocity_batch は変えない（5 の経緯） | **直した**（2026-11-24。fastq_counts 版4〔入力 starsolo_memory。値は references.yaml の star_index.starsolo_memory、WBPS19 は 32 GiB〕、fastq_compare 版5、fastq_annotated_input 版2。タスクのコマンドは変えていない。動作の確認は次の run で兼ねる） |
| 18 | sra_to_fastq の小さい run の資源が大きい（本番 GSE288441） | GSE288441 の run の Run Analyzer（2026-11-25）：0.3〜3 千万 spot の run ごとに 16 vCPU・32 GiB（omics.c.4xlarge）を使い、メモリの最大 3.3 GiB。sra_to_fastq が 11 run の費用の 76%（1.8 USD） | タスクの vCPU を run の spot 数で変える | **直した**（2026-11-25。sra_to_fastq 版3。5 千万 spot 未満 4 vCPU、2 億未満 8、それ以上 16。メモリは 1 vCPU あたり 2 GiB。式は合成テストで miniwdl で評価した。動作の確認は GSE229578 の最初の run で兼ねる） |
| 19 | 細胞が 8,192 以上だと velocity_batch の preprocess が止まる | 本番 GSE229578（12,190 細胞。2026-11-26）。`sc.pp.neighbors` で `AttributeError: 'csr_array' object has no attribute 'getnnz'`。細胞が 8,192 以上では scanpy 1.11.5 の近傍が sklearn の総当たりから pynndescent に切り替わり、pynndescent 0.7.0（env.yaml で固定していない間接の依存）の返す `csr_array` が scipy 1.16.3 と合わない。これまでのデータは全て 8,192 未満（最大 GSE146736 の 7,037） | `sc.pp.neighbors` に `transformer="sklearn"` を明示し、細胞の数によらず総当たりに固定する。pynndescent の版を変える案は、近似の近傍になり他のデータと条件がそろわないので採らない | **直した**（2026-11-28。scvelo0.3.4-11。8,192 未満では指定が無いときと同じ経路になることを、scanpy のソースと単体テスト〔距離行列が一致〕で確かめた。8,300 細胞の合成データのテストは、直す前のコードで同じエラーになり、直した後は総当たりの kNN と距離が一致する） |
| 20 | プレート型の全長法（細胞ごとの FASTQ、UMI 無し）で、STARsolo の SmartSeq モードから Velocyto の行列が出ない | 本番 ① GSE98664（RamDA-seq、456 細胞。2026-11-29）の準備の合成データのテスト（`tests/test_starsolo_smartseq_synthetic.py`）。STAR 2.7.11b は `--soloType SmartSeq` と `--soloFeatures Velocyto` の組み合わせで「--soloFeatures Velocyto is presently not compatible with --soloType SmartSeq」と止まる（Gene・GeneFull は動く）。docs/survey/production_candidates.md 4.2節の5 の「未確認」が、使えないと分かった | 案 A：細胞ごとに仮のバーコード（16 塩基）と、リードごとに違う仮の UMI（12 塩基。同じ塩基だけのものは飛ばす）を R1 として作り、10x と同じ CB_UMI_Simple（Unstranded、照合 Exact）で数える（合成データで Velocyto の数が正しいことを確かめた）。案 B：velocyto の run-smartseq2（細胞ごとの BAM。数え方の規則が STARsolo と違う） | **案 A で対応**（2026-11-29 受託者判断。新しいワークフロー sra_cells_to_fastq 版1〔時点ごとに1タスクで細胞の SRA を 10x の形の R1・R2 にまとめる〕と fastq_counts 版6〔solo_strand〕、chemistries.yaml の pseudo10x_smartseq_unstranded。合成データのテスト `tests/test_sra_cells_to_fastq_synthetic.py` で、SRA → 仮の R1・R2 → STARsolo の Velocyto の数が期待どおりであることを確かめた。10x との違い〔鎖の区別無し、分子ではなくリードを数える〕は比べる箇所に書く。docs/reports/GSE98664/summary.md 3節） |
| 21 | 仮の UMI（リードごとに全部違う）では、STARsolo の集計（Solo counting）が終わらない | 本番 ① GSE98664 の fastq_counts 版6 の run（2026-11-29。5時点・421 細胞・約 20 億リードを1回の STARsolo で。16 vCPU・64 GiB）：位置合わせは 1 時間 22 分で終わったが、集計に入ってから 6 時間を超えても Log.out が進まず、止めた（run 全体 7 時間 43 分、約 10.5 USD。メモリ最大 54.2 GiB、CPU 平均 12.8）。UMI の設定は --soloUMIdedup Exact・--soloUMIfiltering 既定（-）だった。1細胞あたり約 470 万リードの UMI がまとまらずに、そのまま重複除きと Velocyto の集計にかかる | 仮の UMI では重複除きを必ず Exact・絞り込みを - にする（1MM_All では総当たりの比べ合わせで極端に重くなり、1塩基違いの仮の UMI がまとめられてリードの数より少なくなる）。時点ごとに STARsolo を分けて並べて流す。本番の前に少数の細胞で集計の時間を測り、リードの数に対する増え方から全体の見込みを出す | **直した**（2026-11-29 受託者判断。fastq_counts 版7：umi_filtering を明示〔chemistries.yaml の pseudo10x_smartseq_unstranded は Exact・-〕、測定用の read_map_number、starsolo_stats の seconds_mapping・seconds_solo。datasets.yaml の fastq_input.count_by_group で時点ごとに fastq_counts・fastq_compare を流し、fastq_annotated_input で cell_id_map を使ってまとめる。合成データのテスト `tests/test_sra_cells_to_fastq_synthetic.py` で、1MM_All はリードの数より少なく、Exact はリードの数どおりと確かめた。測定の結果は docs/reports/GSE98664/summary.md） |

- 10〜13 は練習 B の振り返り（docs/reports/GSE132188/practiceB/summary.md の「本番前に直すとよい点」）から足した。直すのは本番の最初の run の前（2026-11-21 受託者判断）。
  2026-11-21（本番の前）に 10・11・13 を直した（fastq_counts 版2、fastq_compare 版2）。12 は誤りで、直す必要が無かった。
- 1〜3 と 6 は `src/rnavelocity/pipeline.py`（と `datasets.yaml` の項目）、4・5 は WDL（`workflows/velocity_downstream/main.wdl` の command と資源の既定値）、7・8 は Dockerfile の変更で直した。
- 直したら、コンテナのタグ（`scvelo0.3.4-*`）とワークフローの版を上げる（11節）。
- 見送りの理由（4。2026-11-17 受託者判断）
  - トレースバックは計算の後（`recover_dynamics` の並列処理の片付け）に出るだけで、タスクは成功し、結果に影響しない。
  - 作業ディレクトリ（`/mnt/workflow/<run ID>/call-run_one-<添字>-<名前>/call-<タスク>/work`）の下はパスが長い。並列処理のソケット（`pymp-…/listener-…`）のパスが AF_UNIX の上限（107 文字）を超え、作れない。
  - 短いパスとして /dev/shm も考えたが、コンテナでは容量が小さいことがあり、HealthOmics で使えるかを確かめるには run が要る。
  - 今後 TMPDIR を触るときの備えに、tests/test_wdl_resources.py でソケットのパスの長さを確かめる（velocyto_repro の `velocyto_fit` は TMPDIR を作業ディレクトリの下にしているが、並列処理のソケットを使わず、パスも上限内）。
- 見送りの理由（7・8 の velocyto、9。2026-11-17 受託者判断）：velocyto_repro（プラナリアの論文結果の再現）は締めていて、今後 run を回す予定が無い。
  直すとイメージのタグ（`velocyto0.17.17-2`）とワークフローの版が変わり、報告した結果（`velocyto0.17.17-1`、版1）を出した環境と別のものになる。
  イメージは ECR に残し、velocyto_repro を回し直すことになったら、そのときに 7・8・9 をまとめて直す。
- 単体テストが試していたコード（2026-11-26 記録）：2026-11-25 のコミット（GSE229578 の準備）より前は、`scripts/check_before_commit.sh` の単体テストが
  scvelo イメージの中の `src/`（`PYTHONPATH=/opt/rnavelocity/src`。ビルドした時点のコード）を試していて、作業ツリーの変更を試していなかった。
  今は作業ツリーの `src/` を重ねて動かす（合成データのテストは `RNAVELOCITY_SRC=1` で重ねる）。
  run はイメージの中のコードで動くので、これまでの run の結果には影響しない（テストが新しいコードの誤りを見逃していた可能性があるだけ）。
