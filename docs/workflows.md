# ワークフローとスクリプトの詳しい説明

この文書は、2026-12-09 までの README.md の内容（ワークフローごとの詳しい説明・作業の記録）をそのまま移したもの。
初めて使うときの手順は、リポジトリの最上位の [README.md](../README.md) を見る。コマンドの例のイメージのタグや run の形は、
作業した時点のもの（最新のタグは `config/containers.yaml`、版は `config/workflows.yaml`）。


多様な単一細胞RNAシーケンスの公開データに RNA Velocity（velocyto / scVelo）を適用し、結果を比較するための作業用リポジトリ。
構成と決定事項は [docs/architecture.md](architecture.md) にまとめている。

## 準備

- `config/aws.env.example` を `config/aws.env` にコピーし、`<...>` を実際の値に置き換える（`config/aws.env` は Git 管理外）。
- 解析の計算はすべて AWS HealthOmics で行う。Mac（または手元の端末）では、コードの作成、コンテナのビルドと push、構文チェック、コンテナの簡単な起動確認だけを行う。
- コミットの前に `scripts/check_before_commit.sh [--synthetic tests/test_*_synthetic.py ...] [--grep <run ID など>]` を動かし、
  `scripts/check_before_commit.sh && git commit ...` のようにつなぐ。単体テスト（scvelo イメージ）・合成データのテスト・
  datasets.yaml の検査のどれかが1件でも失敗するか、`git grep` で config/aws.env の値（アカウント ID・バケット名など）や `--grep` の文字列が
  見つかると、0 以外で終わってコミットに進まない。

## コンテナ

イメージの一覧は `config/containers.yaml`（イメージ名・タグ・Dockerfile の場所）。

| イメージ | 定義 | 用途 |
|---|---|---|
| `scvelo` | [containers/scvelo/](../containers/scvelo/README.md) | 下流解析（scVelo、scanpy）、補助スクリプト |
| `velocyto` | [containers/velocyto/](../containers/velocyto/README.md) | プラナリア（GSE103633）の論文結果の再現（velocyto.py 0.17.17）。現行の numpy に合わせた互換の修正が1つある（README の「互換の修正」） |
| `fastq` | [containers/fastq/](../containers/fastq/README.md) | B・本番の参照の準備、SRA → FASTQ、STARsolo（sra-tools、STAR） |
| `seuratobject` | [containers/seuratobject/](../containers/seuratobject/README.md) | 本番：著者の Seurat の rds からラベル・埋め込みを取り出す（R、SeuratObject） |
| `report` | [containers/report/](../containers/report/README.md) | 報告書の PDF・Word を作る（pandoc、WeasyPrint、Noto CJK）。Mac で使い、ECR には push しない |

ビルドと ECR への push（linux/amd64 でビルドし、push 後にアーキテクチャを確認する）：

```sh
scripts/build_push.sh scvelo
scripts/build_push.sh velocyto
```

ECR から取得する場合は、`config/aws.env` を読み込んでから次のようにする。

```sh
source config/aws.env
aws --profile "$AWS_PROFILE" --region "$AWS_REGION" ecr get-login-password \
  | docker login --username AWS --password-stdin "$ECR_REGISTRY"
docker pull --platform linux/amd64 "$ECR_REGISTRY/rnavelocity/scvelo:scvelo0.3.4-11"
docker tag "$ECR_REGISTRY/rnavelocity/scvelo:scvelo0.3.4-11" rnavelocity/scvelo:scvelo0.3.4-11
```

## 報告書の PDF・Word（scripts/build_report.sh）

本文は `docs/report/report.md`。PDF と Word（.docx）は report イメージの中の pandoc で作り、`docs/report/build/`（Git 管理外）に出す。
書き方の決まり・確かめ方・`build/` の扱いは [docs/report/README.md](report/README.md)。

```sh
scripts/build_push.sh report --build-only   # report イメージのビルド（初めてのとき。push しない）
scripts/build_report.sh                     # PDF・.docx・HTML を作り、ページ数・フォント・表と図を確かめる
scripts/build_report.sh --preview           # あわせて PDF の各ページを PNG にする（docs/report/build/preview/）
```

## 候補データの設定の確認（scripts/validate_datasets.py）

`config/datasets.yaml` と `docs/status.tsv` の整合を確かめる。PyYAML を手元に入れず、`scvelo` イメージで動かす。
リポジトリの最上位で実行する。

```sh
docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work \
  rnavelocity/scvelo:scvelo0.3.4-11 python scripts/validate_datasets.py
```

問題がなければ `OK` を出して終了コード 0、問題があれば内容を出して終了コード 1 で終わる。
別のファイルを確かめるときは `--datasets` / `--status` で指定する（パスはコンテナ内のもの）。

## データの取得（scripts/fetch_inputs.sh）

練習 A（下流の再現）の解析済みファイルを取得し、sha256 を `config/datasets.yaml` に記録して S3 に置く。
HealthOmics の run はインターネットに出られないため、取得は run の外（手元の端末）で行う。

- 対象：`config/datasets.yaml` で `selected_practice: true` かつ `practice_mode` に `downstream` を含むデータの、`files` のうち `mode: downstream` のもの（B の FASTQ・SRA は対象外）。
- 取得先：`local/inputs/<GEO_ID>/`（Git 管理外）
- S3 の置き場所：`s3://$S3_BUCKET/inputs/<GEO_ID>/`（`S3_BUCKET`、`AWS_PROFILE`、`AWS_REGION` は `config/aws.env` から読む）
- 取得後に sha256 を計算し、`datasets.yaml` の値が `null` なら書き込む。値があれば照合し、違えば止める。
- アップロード後に、S3 上のサイズが手元のファイルと一致することを確かめる。
- 1GB を超える（またはサイズが分からない）ファイルがあると、ダウンロードの前に止まる。確認したうえで `--allow-large` を付けて実行する。
- 必要なもの：bash、curl、shasum、AWS CLI v2

リポジトリの最上位で実行する。

```sh
# サイズの確認だけ（ダウンロードしない）
scripts/fetch_inputs.sh --check-only GSE95315 GSE132188 GSE103633
# 取得 → sha256 の記録・照合 → S3 へのアップロード → サイズの照合
scripts/fetch_inputs.sh GSE95315 GSE132188 GSE103633
```

| GEO ID | ファイル | 入手先 | サイズ（bytes） | sha256 |
|---|---|---|---|---|
| GSE95315 | `10X43_1.h5ad` | [scvelo_notebooks](https://github.com/theislab/scvelo_notebooks/raw/master/data/DentateGyrus/10X43_1.h5ad)（`scv.datasets.dentategyrus` が読むファイル） | 24,878,752 | `6fbf1ec64e0fba6d18d14bc342b3ba2aab8133972c1e50cb2cb717d4cc336871` |
| GSE132188 | `endocrinogenesis_day15.h5ad` | [scvelo_notebooks](https://github.com/theislab/scvelo_notebooks/raw/master/data/Pancreas/endocrinogenesis_day15.h5ad)（`scv.datasets.pancreas` が読むファイル） | 52,477,898 | `9e3e459eca00ba06b496ec80def32941b5b2889918720e3e7aa6ffb811fbe7c6` |
| GSE103633 | `all_sgete_4GU75.loom.gz` | [PSCA](https://shiny.mdc-berlin.de/psca/)（[直接のURL](https://bimsbstatic.mdc-berlin.de/rajewsky/PSCA/all_sgete_4GU75.loom.gz)） | 57,009,018 | `b2b29501cd3dbefd77473b3b9ed1511e6c7cdc318c46ec9cdc0dec78f51f584a` |
| GSE103633 | `Planaria_Seurat_annot.csv` | [PSCA](https://shiny.mdc-berlin.de/psca/)（[直接のURL](https://bimsbstatic.mdc-berlin.de/rajewsky/PSCA/Planaria_Seurat_annot.csv)） | 3,775,327 | `1bc5387b905873df5c338855907dcac1bd4b5352f5dca4f37fe0a5aa9da14198` |

sha256 とサイズは 2026-11-10 に取得したもの。入手先のファイルが更新されると sha256 が変わり、スクリプトは照合で止まる。
S3 のファイルを作り直すときは、上のコマンドをもう一度実行する（手元に同じサイズのファイルがあれば再取得しない）。

## 練習 A の実行（HealthOmics）

構成は [docs/architecture.md](architecture.md) の2.1節・4節・6節。現在のワークフローは最初の「データ確認」（`inspect_input`）だけ。

| ワークフロー | 内容 |
|---|---|
| `workflows/velocity_downstream/` | 1データ分の処理。データ確認（`inspect_input`）→ 整形（`prepare`）→ 前処理（`preprocess`）→ velocity 推定（`velocity`：定常状態・動的モデル）→ 可視化・評価（`summarize`：流線と矢印の図、CBDir・ICVCoh）→ まとめ（`finalize`：`<GEO_ID>.metrics.json`、`<GEO_ID>.run_info.json`）。解析コードは `src/rnavelocity/pipeline.py`、方法は `docs/methods.md` |
| `workflows/velocity_batch/` | `config/datasets.yaml` の A の対象（`selected_practice: true`、`practice_mode` に downstream）を scatter で1 run にまとめる |
| `workflows/common/structs.wdl` | 1データ分の入力（`DatasetSpec`）。`datasets.yaml` の `downstream_input` から作る |

手順（リポジトリの最上位で。AWS の値は `config/aws.env` から読む。run には料金がかかる）：

```sh
# 1. 構文チェック（miniwdl は一時的なコンテナで動かす）
docker run --rm -v "$PWD/workflows":/wf:ro -w /wf python:3.12-slim sh -c \
  'pip install -q miniwdl==1.16.0 && miniwdl check --strict velocity_batch/main.wdl'
# 2. 登録（zip 化、タグ付け。config/workflows.yaml の version の版を登録する。未登録ならワークフローも作る）
scripts/register_workflow.sh velocity_batch
# 3. run の入力 JSON を作る（scvelo イメージで。出力は Git 管理外の local/。解析条件のファイルと、S3 に置くものの一覧 *.uploads.tsv も作る）
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work \
  rnavelocity/scvelo:scvelo0.3.4-4 \
  python scripts/make_run_inputs.py velocity_batch --out local/run_inputs/velocity_batch.json
# 4. run の開始（入力ファイルとサイズを表示し、確認を求める）
#    container_scvelo_digest は、ECR から引いたダイジェストを入れた JSON（*.resolved.json）で開始する
#    解析条件のファイル（*.uploads.tsv の一覧）は、確認で y の後に s3://<S3_BUCKET>/run-inputs/ へ置く（同じ中身なら置き直さない）
#    使う版は config/workflows.yaml から読んで必ず明示する（既定の版は使わない）
scripts/start_run.sh velocity_batch local/run_inputs/velocity_batch.json
# 5. 終了後の要約（get-run、タスク、CloudWatch Logs、run manifest、S3 の出力。結果は local/runs/<run ID>/）
python3 scripts/collect_run.py <run ID>
```

- 出力は `s3://$S3_BUCKET/healthomics-runs/<run ID>/out/` に置かれる。
- HealthOmics の start-run は空文字列のパラメータを受け付けないため、`DatasetSpec` では、無いことがある値を「0個か1個の配列」で渡している。
- WDL を変えたら、`config/workflows.yaml` の version を上げてから登録し直す（登録済みの版の中身は変えられない）。
- `collect_run.py` の要約のタスク表には、タスクごとのデータ（GEO ID）と呼び出し（例：`run_one[2]/inspect_input`）が入る。
- run ID などの実行記録は、リポジトリではなく報告書・作業記録に残す。

## run の資源の見直し（scripts/run_analyzer.sh）

公式の Run Analyzer（PyPI の `aws-healthomics-tools`）で、run のタスクごとの資源の推奨値（CPU・メモリ・インスタンス）と概算の料金を CSV に出す（docs/architecture.md 8節の11）。

```sh
scripts/run_analyzer.sh <run ID> [<run ID> ...]
```

- 一時的なコンテナ（`python:3.12.12-slim-trixie`、ダイジェストで固定）に `aws-healthomics-tools==0.15.0` を入れて動かす。版はスクリプトの先頭で固定している。Mac にはパッケージを入れない。
- 認証は `aws configure export-credentials` の一時的な値を、スクリプトの中だけで環境変数にして `docker run -e`（値を書かない形）で渡す。`~/.aws` はコンテナに渡さず、値はファイルにもログにも書かない。SSO が切れていれば、先に `aws sso login --profile <AWS_PROFILE>` が要る。
- 出力：`local/runs/<run ID>/run_analyzer/run_<run ID>.csv`（Git 管理外）。scatter で同じタスクが複数ある run では `*.batch.csv` も出る。
- 推奨値は実測の最大値をもとにしたもので、余裕は小さい。採用するときは最大メモリとの差を確かめる。

## プラナリアの論文結果の再現（velocyto.py、HealthOmics）

方法は [docs/methods.md](methods.md) の3節。scVelo での試行（velocity_batch）とは別のワークフロー・イメージ・出力にする。
著者のノートブック（rajewsky-lab/planarian_lineages の `PlanariaVelocytoAnalysis.ipynb`、コミット f778d76）の関数とパラメータを、
現行の velocyto.py 0.17.17 でなぞる。条件は `config/datasets.yaml` の GSE103633 の `repro_velocyto`。

| ワークフロー | 内容 |
|---|---|
| `workflows/velocyto_repro/` | `velocyto_fit`（velocyto.py の解析と図。16 vCPU・64 GiB・打ち切り3時間）→ `evaluate`（CBDir・ICVCoh・Markov 過程の始点と終点のクラスタごとの値、`run_info.json`）。どちらも velocyto イメージ。解析コードは `src/rnavelocity/velocyto_repro.py` |

互換の修正（velocyto.py 0.17.17 と numpy 1.26.4）
- `velocyto/analysis.py` の `estimate_transition_prob`（`knn_random=True`）が `np.stack` に generator を渡し、numpy 1.24 以降で `TypeError` になる。
- `src/rnavelocity/velocyto_repro.py` の `install_np_stack_compat` が、`velocyto.analysis` の中の `np` だけを、`stack` を差し替えた numpy の代理にする（generator を list にしてから渡す）。numpy 本体と velocyto.py のソースは変えない。計算の中身は同じ。
- 詳細は [containers/velocyto/README.md](../containers/velocyto/README.md) の「互換の修正」。

手順（リポジトリの最上位で。入力のファイルは「データの取得」で S3 に置いたもの。run には料金がかかる。見込みは 1 回 1〜2 USD、最悪 4 USD 前後）：

```sh
# 1. イメージ（velocyto0.17.17-1）のビルドと push
scripts/build_push.sh velocyto
# 2. 構文チェックと登録（config/workflows.yaml の velocyto_repro の version）
docker run --rm -v "$PWD/workflows":/wf:ro -w /wf python:3.12-slim sh -c \
  'pip install -q miniwdl==1.16.0 && miniwdl check --strict velocyto_repro/main.wdl'
scripts/register_workflow.sh velocyto_repro
# 3. run の入力 JSON（scvelo イメージで。解析条件は datasets.yaml の repro_velocyto から作り、リポジトリの src で確かめる）
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work \
  rnavelocity/scvelo:scvelo0.3.4-4 \
  python scripts/make_run_inputs.py velocyto_repro --geo-id GSE103633 --out local/run_inputs/velocyto_repro.json
# 4. run の開始（版、イメージとダイジェスト、入力、タスクごとの vCPU・メモリ・打ち切り時間とインスタンスの見込みを表示し、確認を求める）
scripts/start_run.sh velocyto_repro local/run_inputs/velocyto_repro.json --cache
# 5. 終了後の要約
python3 scripts/collect_run.py <run ID>
# 6. 著者の図（ノートブックの出力）を取り出して並べる（local/ の下。著者の図はコミットしない）
mkdir -p local/notebooks/planarian_lineages-f778d76
curl -sSfL -o local/notebooks/planarian_lineages-f778d76/PlanariaVelocytoAnalysis.ipynb \
  https://raw.githubusercontent.com/rajewsky-lab/planarian_lineages/f778d76887f557764cd16aae441550caa4a0f23b/PlanariaVelocytoAnalysis.ipynb
python3 -I scripts/extract_notebook_figures.py local/notebooks/planarian_lineages-f778d76/PlanariaVelocytoAnalysis.ipynb \
  --out local/notebooks/planarian_lineages-f778d76/figures
```

- 出力：図 `GSE103633.velocyto.tsne.{clusters,arrows,grid,markov_start,markov_end}.png`、`GSE103633.velocyto.npz`、`GSE103633.velocyto_fit.info.json`、`GSE103633.velocyto.metrics.json`、`GSE103633.velocyto.run_info.json`。
- テスト（合成データ）は docs/methods.md 3.6。

## B の参照の準備：STAR のインデックス（star_index、HealthOmics）

参照（FASTA・GTF）は `config/references.yaml` の取得元から取得し、`s3_key` の場所に置いておく（run の外。sha256 を記録する）。
1参照につき1回だけ実行する（docs/architecture.md 2.2節、8節の2・4）。

```sh
# 1. 構文チェックと登録（版は config/workflows.yaml）
docker run --rm -v "$PWD/workflows":/wf:ro -w /wf python:3.12-slim sh -c \
  'pip install -q miniwdl==1.16.0 && miniwdl check --strict star_index/main.wdl'
scripts/register_workflow.sh star_index
# 2. run の入力 JSON（references.yaml の references.<参照>、containers.yaml の fastq イメージから。S3 に置くファイルは無い）
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work \
  rnavelocity/scvelo:scvelo0.3.4-4 \
  python scripts/make_run_inputs.py star_index --reference ensembl84 --out local/run_inputs/star_index-ensembl84.json
# 3. run の開始（--label で run 名に参照の名前を入れる）
scripts/start_run.sh star_index local/run_inputs/star_index-ensembl84.json --cache --cache-behavior CACHE_ON_FAILURE --label ensembl84
# 4. 終了後の要約
python3 scripts/collect_run.py <run ID>
```

- 出力：`<参照>.star_index.tar`（インデックス。圧縮しない）、`<参照>.filtered.gtf`、`<参照>.filter_summary.tsv`（絞る前後の遺伝子数と期待値との比較）、`<参照>.star_index.Log.out`。
- テスト：`tests/test_make_run_inputs.py`（scvelo イメージで `python -m unittest tests.test_make_run_inputs`）。
- テスト（合成ゲノム）：`python3 -I tests/test_star_index_synthetic.py -v`（Mac で。fastq イメージで filter_gtf → genomeGenerate → tar を、WDL のコマンドをそのまま使って通す。10 kb・5 遺伝子で数秒）。
- `<参照>.star_index.Log.out` は見やすくするための写しで、無くても run は止めない（警告だけ。tar の中にも Log.out が入る）。
- 版3：ヒト・マウス以外の GTF は gene_biotype で絞らない（`references.yaml` の `filter_gene_biotypes: false`。WDL の `filter_biotypes`）。
  遺伝子数は exon の行の gene_id の種類の数で `expected_genes` と照合する。小さいゲノムは `star_genome_sa_index_nbases`
  （min(14, log2(ゲノム長)/2 − 1)。住血吸虫の SM_V10〔391 Mb〕は 13）を書くと `--genomeSAindexNbases` に渡る。
- 版4：10x の GRCh38-2020-A と同じ絞り方（`references.yaml` の `gtf_filter_method: 10x_2020`。WDL の `filter_method`）。GENCODE の GTF の
  transcript で、`gene_type` と `transcript_type` の両方が `gene_biotypes` にあり、`tag "readthrough_transcript"`・`tag "PAR"` の無いものを持つ遺伝子の
  全ての行を残し、gene_id・transcript_id・exon_id の版の番号を除く。GSE229578 の参照（`gencode_v32_grch38_10x2020a`。著者の 36,601 遺伝子と一致）。

## B の SRA → FASTQ（copy_sra.sh、sra_to_fastq、HealthOmics）

SRA 形式のファイルを AWS の公開データから東京の S3 に写し（run の外。S3→S3 でデータは Mac を通らない）、HealthOmics で FASTQ（gz）にする。
1試料につき1回（版2。1試料の複数の run〔レーン〕を scatter で1つずつ処理する）。対象は `config/datasets.yaml` の `fastq_input` があるデータ
（練習 B の GSE132188 の SRR9201794、本番の GSE146736 の SRR11281996〜SRR11281999）。
`fastq_input` は1 run の形（`sra_file`・`expected_spots`・`r1_file`・`r2_file`）か、複数の run の形（`sample_id` と `runs`）で書く。
spot の中のリードの並びは `read_lengths`、R1・R2 が何本目かは `r1_read`・`r2_read`（省略時は 1・2）。
版3から、タスクの vCPU を run の spot 数で変える（5 千万未満 4 vCPU・8 GiB、2 億未満 8 vCPU・16 GiB、それ以上 16 vCPU・32 GiB。
入力 `small_max_spots`・`medium_max_spots`・`cpu_small`・`cpu_medium`・`cpu_large` で変えられる）。`scripts/start_run.sh` の資源の表示は
式を読まないので、タスクの既定（16 vCPU・32 GiB）になる。テスト `tests/test_sra_to_fastq_synthetic.py` の `TestCpuBySpots` で式を miniwdl で評価する。

```sh
# 1. コピー（s3://sra-pub-run-odp/sra/<SRR>/<SRR>〔us-east-1〕→ s3://$S3_BUCKET/raw/sra/<SRR>/<SRR>）。
#    大きさと費用の見込みを表示 → 確認 → コピー → 大きさの照合。--check-only は表示だけ
scripts/copy_sra.sh SRR9201794
#    表示された大きさと CRC64NVME を、datasets.yaml の files（name: SRR9201794）の size・s3_checksum_crc64nvme に書き写す
#    （SRR9201794 の東京の写しは、FASTQ に変換した後に削除した〔2026-11-20、s3_deleted〕。写し直したら s3_deleted を消す）
# 2. 構文チェックと登録（版は config/workflows.yaml）
docker run --rm -v "$PWD/workflows":/wf:ro -w /wf python:3.12-slim sh -c \
  'pip install -q miniwdl==1.16.0 && miniwdl check --strict sra_to_fastq/main.wdl'
scripts/register_workflow.sh sra_to_fastq
# 3. run の入力 JSON（datasets.yaml の fastq_input と files、containers.yaml の fastq イメージから。S3 に置くファイルは無い）
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work \
  rnavelocity/scvelo:scvelo0.3.4-4 \
  python scripts/make_run_inputs.py sra_to_fastq --geo-id GSE132188 --out local/run_inputs/sra_to_fastq-SRR9201794.json
# 4. run の開始（新しいデータを流すので、キャッシュは失敗したときの再実行だけに使う。11節）
scripts/start_run.sh sra_to_fastq local/run_inputs/sra_to_fastq-SRR9201794.json --cache --cache-behavior CACHE_ON_FAILURE --label SRR9201794
# 5. 終了後の要約
python3 scripts/collect_run.py <run ID>
```

- 処理（1タスク `fasterq_dump`。16 vCPU・32 GiB〔omics.c.4xlarge〕・打ち切り 10 時間）
  1. SRA の spot 数（`vdb-dump --info`）と先頭の spot のリードの長さを、期待値（`fastq_input` の `expected_spots`・`read_lengths`）と比べる。違えば止める。
  2. `fasterq-dump --split-files --include-technical`（一時ファイルは作業ディレクトリの下）。出力の数がリードの本数と違えば止める。
     R1・R2 以外のリード（GSE146736 の I1）は大きさを記録して消す。
  3. pigz で圧縮（R2 から。圧縮した後に展開したものを消す）。
  4. 圧縮したものを読み直して、リードの数・塩基数・長さごとの数と sha256 を集計する。R1・R2・spot 数のリードの数が違えば止める（長さの違いは記録だけ）。
- 出力（run ごと）：`<SRR>_<r1_read>.fastq.gz`（R1：バーコード＋UMI）、`<SRR>_<r2_read>.fastq.gz`（R2：cDNA）、`<SRR>.read_stats.tsv`
  （集計。各段階の秒数と作業ディレクトリの使用量の最大も入る）。GSE132188 は `_1`・`_2`、GSE146736 は `_2`・`_3`（fasterq-dump のリードの番号のまま）。
- リードの構成は、SRR9201794 の先頭 5,000 spot で確かめた（2026-11-19。`vdb-dump -R 1-3 -C READ_TYPE,READ_LEN` と `fastq-dump -X 5000 --split-files`）：
  R1 26 bp・R2 151 bp、READ_TYPE は2本とも BIOLOGICAL（`--skip-technical` を付けても同じ出力）。`--include-technical` は念のため付けている。
- テスト：`tests/test_make_run_inputs.py`（scvelo イメージで `python -m unittest tests.test_make_run_inputs`）。
- GSE146736 のリードの構成は、4 run の先頭 5,000 spot で確かめた（2026-11-21）：I1 8 bp・R1 26 bp が technical、R2 58 bp が biological。
  ENA の FASTQ には R2 しか無いので、SRA から `--include-technical` で取る。
- テスト（合成の SRA）：`python3 -I tests/test_sra_to_fastq_synthetic.py -v`（Mac で。fastq イメージの latf-load・kar で 2,000 spot の SRA を作り、
  WDL のコマンドをそのまま、ネットワーク無し・200 文字を超える作業ディレクトリで通す。GSE146736 と同じ3本のリード〔I1・R1 が technical〕の SRA も
  fastq-load で作って通す。数十秒）。

## 1細胞 = 1 run の SRA → 10x の形の FASTQ（sra_cells_to_fastq、HealthOmics。本番 GSE98664）

Smart-seq 型（RamDA-seq の GSE98664。1細胞 = 1 run、片側のリード、UMI 無し、鎖の区別無し）は、STAR 2.7.11b の SmartSeq モード
（`--soloType SmartSeq`）では Velocyto を数えられない（docs/architecture.md 12節の20）。そこで、細胞ごとの仮の細胞バーコード（16 塩基）と
リードごとに違う仮の UMI（12 塩基）を R1 として作り、10x と同じ形で fastq_counts（版6、`solo_strand: Unstranded`）に渡す（案 A）。
UMI がリードごとに違うので、重複は除かれずリードの数を数える（PCR の重複も数える）。10x（鎖を区別し、UMI で分子を数える）とはこの2点が違う。
UMI の重複除きは必ず `Exact`・絞り込みは `-`（fastq_counts 版7。chemistries.yaml の pseudo10x_smartseq_unstranded）。STAR の既定の `1MM_All` では
1塩基違いの仮の UMI がまとめられてリードの数より少なくなる。5時点まとめて1回の STARsolo では集計が6時間を超えても終わらなかったので、
fastq_counts・fastq_compare は時点ごとに5つの run を並べて流す（`fastq_input.count_by_group: true`、`--sample GSE98664_TC_<時点>`。
docs/architecture.md 12節の21）。

```sh
# 0. 細胞の表（config/cells/GSE98664_TC.cells.tsv、421 細胞）・ホワイトリスト（許可リスト）・細胞型アノテーションの CSV（local/inputs/GSE98664/）を作る
python3 -I scripts/gse98664_cells.py docs/reports/GSE98664/GSE98664_timecourse_runs.tsv local/inputs/GSE98664
# 1. SRA のコピー（421 run、約 47 GB）。照合した大きさと CRC64NVME を TSV に足す（8 本に分けて並行に流してよい）
awk -F '\t' 'NR > 1 { print $4 }' config/cells/GSE98664_TC.cells.tsv > local/inputs/GSE98664/runs421.txt
scripts/copy_sra.sh --yes --record local/inputs/GSE98664/sra_record.tsv --runs-file local/inputs/GSE98664/runs421.txt
#    細胞の表に写しの記録を書く（sra_size・sra_crc64nvme。make_run_inputs.py は全細胞に記録があるときだけ入力を作る）
python3 -I scripts/gse98664_cells.py docs/reports/GSE98664/GSE98664_timecourse_runs.tsv local/inputs/GSE98664 \
  --sra-record local/inputs/GSE98664/sra_record.tsv
# 2. 構文チェックと登録
docker run --rm -v "$PWD/workflows":/wf:ro -w /wf python:3.12-slim sh -c \
  'pip install -q miniwdl==1.16.0 && miniwdl check --strict sra_cells_to_fastq/main.wdl'
scripts/register_workflow.sh sra_cells_to_fastq
# 3. run の入力 JSON と run の開始
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work rnavelocity/scvelo:scvelo0.3.4-11 \
  python scripts/make_run_inputs.py sra_cells_to_fastq --geo-id GSE98664 --out local/run_inputs/sra_cells_to_fastq-GSE98664.json
scripts/start_run.sh sra_cells_to_fastq local/run_inputs/sra_cells_to_fastq-GSE98664.json --cache --cache-behavior CACHE_ON_FAILURE --label GSE98664
# 4. 出力の R1・R2 を s3://$S3_BUCKET/raw/fastq/GSE98664_TC/ に写し、datasets.yaml の files（mode: fastq）に sha256・size・CRC64NVME を書く。
#    その後は fastq_counts → fastq_compare（時点ごと）→ fastq_annotated_input（5時点をまとめる）→ velocity_batch --main
#    時点ごとのホワイトリスト（GSE98664_TC_<時点>.barcodes.tsv）と試料・バーコード → 細胞 ID の表（GSE98664_TC.cell_id_map.tsv）は、
#    手順 0 で作ったものを s3://$S3_BUCKET/inputs/GSE98664/ に置き、datasets.yaml の files に sha256・size を書く
for g in 00h 12h 24h 48h 72h; do
  docker run --rm --platform linux/amd64 --env-file config/aws.env \
    -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work rnavelocity/scvelo:scvelo0.3.4-11 \
    python scripts/make_run_inputs.py fastq_counts --geo-id GSE98664 --sample GSE98664_TC_$g --out local/run_inputs/fastq_counts-GSE98664_TC_$g.json
  scripts/start_run.sh fastq_counts local/run_inputs/fastq_counts-GSE98664_TC_$g.json --cache --cache-behavior CACHE_ON_FAILURE --label GSE98664_TC_$g
done
#    fastq_compare も時点ごとに（--sample GSE98664_TC_<時点> --fastq-counts-run <その時点の run ID>）。fastq_annotated_input は
#    --fastq-compare-run GSE98664_TC_<時点>=<run ID> を5時点分
```

- 処理（グループ〔時点〕ごとに1タスク `cells_to_pseudo10x`。16 vCPU・32 GiB〔omics.c.4xlarge〕・打ち切り 6 時間。細胞を 8 個ずつ並行に）
  1. 細胞ごとに、SRA の spot 数を期待値（ENA の read_count）と比べ、`fasterq-dump --split-files` で片側の FASTQ にする（出力が1つでなければ止める）。
  2. 仮の R1（バーコード ＋ UMI〔細胞の中のリードの番号を 4 進の 12 桁。同じ塩基だけになる番号は飛ばす〕、品質は全て I）と R2（元のリード）を作り、
     リードの数が spot 数と違えば止める。
  3. 細胞の順に gz をつなげ、読み直してリードの数を確かめる（sha256 も取る）。
- 出力（グループごと）：`<sample_id>_<グループ>_R1.fastq.gz`・`_R2.fastq.gz`、`<sample_id>_<グループ>.cells.tsv`（細胞ごとのリードの数など）、`.group_stats.tsv`。
- テスト（合成の SRA）：`python3 -I tests/test_sra_cells_to_fastq_synthetic.py -v`（Mac で。6 細胞の片側の SRA を作り、このタスクと
  fastq_counts の starsolo を通して、Gene・Velocyto の数が期待どおりであること、Forward では少なく数えられること、UMI の番号の飛ばしと桁あふれを確かめる）。

## B の FASTQ → spliced/unspliced（fastq_counts、HealthOmics）

STARsolo（STAR 2.7.11b）で、Gene・GeneFull・Velocyto（spliced/unspliced/ambiguous）の行列を作る（docs/architecture.md 2.2節、8節の1）。
1試料につき1回。入力は、`star_index` のインデックスの tar、ホワイトリスト、`sra_to_fastq` の fastq.gz を S3 に写したもの。
版3：R1・R2 は1試料の全レーンの並びで渡し、STAR の `--readFilesIn` にカンマ区切りで渡す（GSE146736 は4レーン）。出力の名前の先頭は試料の名前
（`fastq_input.sample_id`。1 run の形では `sra_file`）。

- ホワイトリスト（10x v2 の `737K-august-2016.txt`、10x v3 の `3M-february-2018_TRU.txt`）は 10x の使用許諾により再配布できない。
  各自で Cell Ranger を取得して取り出し（v3 は gzip を展開する）、`config/references.yaml` の `10x_v2_whitelist`・`10x_v3_whitelist` の
  `s3_key` に置く（sha256 を照合する）。どちらを使うかは `config/chemistries.yaml`（GSE146736 は v3 の R1 を 26 bp に切った `10x_v3_r1_26`）。
- FASTQ は `sra_to_fastq` の run の出力から `s3://$S3_BUCKET/raw/fastq/<SRR>/` に S3→S3 で写し、大きさ・sha256（run の集計）・
  CRC64NVME を `config/datasets.yaml` の files に記録する（`make_run_inputs.py fastq_counts` は記録済みのものだけ使う）。

```sh
# 1. 構文チェックと登録（版は config/workflows.yaml）
docker run --rm -v "$PWD/workflows":/wf:ro -w /wf python:3.12-slim sh -c \
  'pip install -q miniwdl==1.16.0 && miniwdl check --strict fastq_counts/main.wdl'
scripts/register_workflow.sh fastq_counts
# 2. run の入力 JSON（datasets.yaml の fastq_input と files、references.yaml、chemistries.yaml、containers.yaml の fastq イメージから）
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work \
  rnavelocity/scvelo:scvelo0.3.4-4 \
  python scripts/make_run_inputs.py fastq_counts --geo-id GSE132188 --out local/run_inputs/fastq_counts-SRR9201794.json
# 3. run の開始（新しいデータを流すので、キャッシュは失敗したときの再実行だけに使う。11節）
scripts/start_run.sh fastq_counts local/run_inputs/fastq_counts-SRR9201794.json --cache --cache-behavior CACHE_ON_FAILURE --label SRR9201794
# 4. 終了後の要約
python3 scripts/collect_run.py <run ID>
```

- 処理
  1. `starsolo`（16 vCPU・64 GiB〔omics.m.4xlarge〕・打ち切り 12 時間。版2。版1は 128 GiB。版4からメモリは入力 `starsolo_memory` で変えられ、小さいゲノムは `config/references.yaml` の `star_index.starsolo_memory` で 32 GiB〔omics.c.4xlarge〕にする）：インデックスの tar を作業ディレクトリに展開 →
     `STAR --soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 10 --soloCBwhitelist <ホワイトリスト>
     --soloFeatures Gene GeneFull Velocyto --soloCellFilter CellRanger2.2 3000 0.99 10 --outSAMtype None --readFilesCommand zcat`
     （リードは R2 を先、R1 を後。UMI の重複除去・バーコードの照合などは STAR の既定）→ 展開したインデックスを消す → Solo.out を tar.gz に。
     バーコード・UMI の位置は `config/chemistries.yaml`（`fastq_input.chemistry`）から渡す。
     版5から、バーコードの照合（`--soloCBmatchWLtype`）と UMI の重複の除き方（`--soloUMIdedup`）も渡せる（既定は STAR の既定。
     MARS-seq の `mars_seq_reformatted` は著者に合わせて `1MM`・`Exact`、ホワイトリストは試料ごと〔`fastq_input.samples[].cb_whitelist`〕）。
  2. `cell_filter`（2 vCPU・4 GiB・1 時間。版3までは 16 GiB）：Gene の raw の行列から `STAR --runMode soloCellFiltering` で
     `CellRanger2.2 <expected_cells> 0.99 10` の判定をやり直す（`fastq_input.expected_cells`。GSE132188 は 10,000）。
- 出力：`<SRR>.Solo.out.tar.gz`（Gene・GeneFull・Velocyto の raw と filtered）、`<SRR>.Log.final.out`、
  `<SRR>.{Gene,GeneFull,Velocyto}.Summary.csv`、`<SRR>.starsolo_stats.tsv`（filtered の細胞数、各段階の秒数、作業ディレクトリの使用量の最大）、
  `<SRR>.Log.out`、`<SRR>.Gene.refiltered_<想定細胞数>.{tar.gz,barcodes.tsv}`、`<SRR>.cell_filter_stats.tsv`。
- 注意：STAR 2.7.11b の `soloCellFiltering` は、raw の行列の最後の列（`barcodes.tsv` の最後の行）のバーコードを判定から落とす
  （合成データで確認。STARsolo の本体の判定〔filtered〕は落とさない）。`cell_filter_stats.tsv` の `last_raw_barcode_umis` で影響を確かめる。
- 1データに試料が複数あるとき（`fastq_input.samples`。GSE288441 の MARS-seq の pool）は、`--sample <sample_id>` で1つ選ぶ
  （sra_to_fastq・fastq_counts・fastq_compare）。run によりリードの長さが違うとき（run の `read_lengths`）は、sra_to_fastq を
  `--read-lengths 66,19` のように長さごとに作る（`--sample` を省くと全試料の run）。GSE288441 の準備は docs/reports/GSE288441/summary.md。
- テスト：`tests/test_make_run_inputs.py`（scvelo イメージで `python -m unittest tests.test_make_run_inputs`）。
- テスト（合成データ）：`python3 -I tests/test_fastq_counts_synthetic.py -v`（Mac で。合成ゲノム〔28 kb・3 遺伝子〕のインデックスを
  star_index のコマンドで作り、合成のホワイトリストの一部のバーコードを持つリードで、starsolo・cell_filter の WDL のコマンドをそのまま、
  ネットワーク無し・200 文字を超える作業ディレクトリで通す。Gene・GeneFull・Velocyto の数を、合成したリードの種類と突き合わせる。数秒）。
  MARS-seq の形（CB 11・UMI 8、`1MM`・`Exact`。UMI が1塩基違いのリードを別の分子と数えること）も同じ確認をする。

## B の STARsolo の出力 → h5ad と公開 h5ad との突き合わせ（fastq_compare、HealthOmics）

練習 B（GSE132188）で、`fastq_counts` の出力を h5ad にし、集計の品質を出し、公開 h5ad（scVelo 版 `endocrinogenesis_day15.h5ad`）と
共通の細胞・共通の遺伝子で比べる（docs/architecture.md 2.2節・2.3節）。scvelo イメージ（解析コードは `src/rnavelocity/starsolo.py`）。
版3：本番のデータ（`selected_main: true`）では公開 h5ad と GTF を渡さない。`qc` は公開の細胞に関わる値を書かず、`compare_published` は流さない
（to_anndata の h5ad を下の「本番」の `fastq_annotated_input` に渡す）。

- 入力：`fastq_counts` の run の出力（`s3://$S3_BUCKET/healthomics-runs/<run ID>/out/` の Solo.out の tar.gz、cell_filter の判定のバーコード、
  Log.final.out、Gene・Velocyto の Summary.csv）、公開 h5ad（`inputs/<GEO_ID>/`）、参照の GTF（`config/references.yaml` の gtf と gene_biotypes）。
  fastq_counts の run ID は環境固有なので、コミットせずにコマンドの引数で渡す。

```sh
# 1. 構文チェックと登録（版は config/workflows.yaml）
docker run --rm -v "$PWD/workflows":/wf:ro -w /wf python:3.12-slim sh -c \
  'pip install -q miniwdl==1.16.0 && miniwdl check --strict fastq_compare/main.wdl'
scripts/register_workflow.sh fastq_compare
# 2. run の入力 JSON（datasets.yaml の fastq_input・downstream_input・files、references.yaml、containers.yaml の scvelo イメージから）
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work \
  rnavelocity/scvelo:scvelo0.3.4-5 \
  python scripts/make_run_inputs.py fastq_compare --geo-id GSE132188 --fastq-counts-run <fastq_counts の run ID> \
    --out local/run_inputs/fastq_compare-SRR9201794.json
# 3. run の開始（キャッシュは失敗したときの再実行だけに使う）
scripts/start_run.sh fastq_compare local/run_inputs/fastq_compare-SRR9201794.json --cache --cache-behavior CACHE_ON_FAILURE --label SRR9201794
# 4. 終了後の要約
python3 scripts/collect_run.py <run ID>
```

- 処理
  1. `to_anndata`（2 vCPU・8 GiB・1 時間。版5。版2〜4は 16 GiB、版1は 4 vCPU・32 GiB）：tar.gz から Gene の raw と Velocyto の raw（と filtered のバーコード）を取り出し、
     細胞セットごとに h5ad を作る。X = Gene の raw の行列、layers = Velocyto の spliced・unspliced・ambiguous（どちらも raw から同じ方法で切り出す。float32）。
     細胞セットは `expected_3000`（STARsolo の filtered。`CellRanger2.2 3000 0.99 10`）と `expected_<expected_cells>`（cell_filter の判定）。
     細胞名（obs_names）はバーコードの先頭16文字、遺伝子（var_names）は遺伝子 ID、遺伝子名は var の `gene_symbols`。
  2. `qc`（2 vCPU・4 GiB・30 分。版4までは 8 GiB）：公開 h5ad の細胞が各細胞セットの判定に入った数、raw で Gene の UMI が1以上の数、
     spliced・unspliced・ambiguous の合計と割合（raw の全バーコード、各細胞セット、公開の細胞）、STAR の Log.final.out と Summary.csv の値。
  3. `compare_published`（2 vCPU・16 GiB・30 分）：細胞の重なり（16文字のバーコード）、遺伝子の重なり（遺伝子 ID）、
     unspliced の割合（u / (s + u)。全体と細胞ごとの中央値）、細胞ごと・遺伝子ごとの spliced・unspliced の合計の相関（Pearson・Spearman。参考に log1p の Pearson）、散布図。
     公開 h5ad には遺伝子 ID が無いので、GTF を gene_biotypes で絞った遺伝子の並び（GTF に現れる順）で遺伝子名を `var_names_make_unique` と同じ方法で一意にし、
     公開 h5ad の名前と照らして ID を付ける。
- 出力：`<SRR>.starsolo.<細胞セット>.h5ad`（2つ。S3 に置いたまま）、`<SRR>.raw_barcodes.tsv.gz`、`<SRR>.to_anndata.json`、`<SRR>.qc.json`、
  `<SRR>.compare.json`（指標）、`<SRR>.compare.tsv`（比較の表）、`<SRR>.compare.genes_only.tsv`、細胞セットごとの散布図と unspliced の割合の図（PNG）、
  細胞セットごとの細胞ごと・遺伝子ごとの合計の表（tsv.gz）。報告書用の小さいものは `docs/reports/GSE132188/practiceB/` に取り込む。
- テスト：`tests/test_starsolo.py`、`tests/test_make_run_inputs.py`（scvelo イメージで `python -m unittest`）。
- テスト（合成データ）：`python3 -I tests/test_fastq_compare_synthetic.py -v`（Mac で。fastq_counts の合成テストと同じデータで
  インデックス → starsolo → cell_filter を fastq イメージで流し、合成の公開 h5ad を作って、fastq_compare の3つのタスクの WDL のコマンドを
  そのまま scvelo イメージで、ネットワーク無し・200 文字を超える作業ディレクトリで通す。h5ad と集計の値を、Solo.out の raw の行列から計算した値と突き合わせる。数十秒）。
  イメージを作り直す前に確かめるときは `SCVELO_IMAGE=rnavelocity/scvelo:<前のタグ> RNAVELOCITY_SRC=1` を付ける（リポジトリの src/ を重ねる）。

## B の velocity：自分のカウントで A と同じ下流解析（fastq_velocity_input → velocity_batch、HealthOmics）

練習 B（GSE132188）で、`fastq_compare` の h5ad（想定 `expected_cells` の細胞セット）から公開 h5ad と同じ細胞・遺伝子を取り出し、
公開 h5ad の `clusters`・`X_umap`・色を付けた入力を作って、A と同じ条件（`datasets.yaml` の `analysis`・`expected_transitions`）で
`velocity_batch` を流す（docs/architecture.md 2.2節）。A（公開 h5ad）の結果と並べて比べる。

- 入力の場所：`s3://$S3_BUCKET/inputs/<name>/<matrix>`（`datasets.yaml` の `practice_b_input`。GSE132188 は `GSE132188_B/GSE132188_B.h5ad`）。
  `fastq_velocity_input` の run の出力から S3→S3 で写し、`<name>.velocity_input.json` の `h5ad_sha256`・`h5ad_size` と照らしてから、
  `practice_b_input` の `sha256`・`size` に記録する（記録が無いと `velocity_batch --practice-b` の入力 JSON は作れない）。

```sh
# 1. 構文チェックと登録
docker run --rm -v "$PWD/workflows":/wf:ro -w /wf python:3.12-slim sh -c \
  'pip install -q miniwdl==1.16.0 && miniwdl check --strict fastq_velocity_input/main.wdl'
scripts/register_workflow.sh fastq_velocity_input
# 2. 入力を作る run（fastq_compare の run ID は引数で渡す。コミットしない）
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work \
  rnavelocity/scvelo:scvelo0.3.4-7 \
  python scripts/make_run_inputs.py fastq_velocity_input --geo-id GSE132188 --fastq-compare-run <fastq_compare の run ID> \
    --out local/run_inputs/fastq_velocity_input-GSE132188_B.json
scripts/start_run.sh fastq_velocity_input local/run_inputs/fastq_velocity_input-GSE132188_B.json --cache --cache-behavior CACHE_ON_FAILURE --label GSE132188_B
# 3. 出力の h5ad を inputs/ に写し、sha256 と大きさを照らして datasets.yaml の practice_b_input に記録する
set -a; source config/aws.env; set +a
aws s3 cp "s3://$S3_BUCKET/healthomics-runs/<run ID>/out/h5ad/GSE132188_B.h5ad" "s3://$S3_BUCKET/inputs/GSE132188_B/GSE132188_B.h5ad" \
  --checksum-algorithm CRC64NVME --profile "$AWS_PROFILE"
# 4. velocity_batch（A と同じ版・同じ解析条件。DatasetSpec の geo_id は GSE132188_B）
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work \
  rnavelocity/scvelo:scvelo0.3.4-7 \
  python scripts/make_run_inputs.py velocity_batch --practice-b --geo-id GSE132188 --out local/run_inputs/velocity_batch-GSE132188_B.json
scripts/start_run.sh velocity_batch local/run_inputs/velocity_batch-GSE132188_B.json --cache --cache-behavior CACHE_ON_FAILURE --label GSE132188_B
```

- `velocity_input`（2 vCPU・16 GiB・30 分）：
  - 細胞：公開 h5ad の細胞（16文字のバーコード）を公開 h5ad の並びで取り出す。遺伝子：公開 h5ad の遺伝子を、`compare_published` と同じ方法で
    遺伝子 ID に対応づけて公開 h5ad の並びで取り出す（var_names は公開 h5ad の遺伝子名、ID は var の `gene_ids`）。どちらかが欠けると止まる。
  - X = STARsolo の spliced（既定。公開 h5ad の X は spliced と同じで、前処理〔遺伝子の選択・正規化〕は X を使うため、A と条件をそろえる。
    入力 `x_source` を `gene` にすると Gene）。layers = STARsolo の spliced・unspliced・ambiguous と gene（Gene。値は変えない）。obs（`clusters` など）・obsm（`X_umap`）・
    色（uns の `<列>_colors`）は公開 h5ad から写す。STARsolo の集計の列は obs に `starsolo_` を付けて足す。
  - あわせて、clusters ごとの unspliced の割合（公開と STARsolo）の表と図、細胞ごとの割合の差が下に外れる細胞（Q1 − 1.5 × IQR より下）の内訳を書く。
- テスト（合成データ）：`tests/test_fastq_compare_synthetic.py` に、velocity_input の WDL のコマンドをそのまま通し、
  その出力を `velocity_downstream` の `prepare` のコマンドに通すテストがある。

## 本番：ラベルの取り出しと velocity の入力（seurat_labels・fastq_annotated_input → velocity_batch --main、HealthOmics）

本番のデータ（`config/datasets.yaml` の `selected_main: true`。今は GSE146736）には公開 h5ad が無いので、STARsolo の自分のカウントに、
著者の解析のラベル・埋め込みを細胞のバーコードで付けて velocity の入力を作る（docs/architecture.md 2.3節、docs/survey/production_candidates.md 4.2節）。
流れ：`seurat_labels`（rds → 細胞型アノテーションの CSV）、`copy_sra.sh` → `sra_to_fastq` → `fastq_counts` → `fastq_compare`（公開 h5ad 無し）
→ `fastq_annotated_input` → S3 の `inputs/<name>/` → `velocity_batch --main`。

```sh
# 1. ラベルの取り出し（rds は GEO から取得して s3://$S3_BUCKET/inputs/<GEO_ID>/ に置き、datasets.yaml の files〔mode: labels〕に sha256 を書く）
scripts/register_workflow.sh seurat_labels
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work rnavelocity/scvelo:scvelo0.3.4-10 \
  python scripts/make_run_inputs.py seurat_labels --geo-id GSE146736 --out local/run_inputs/seurat_labels-GSE146736.json
scripts/start_run.sh seurat_labels local/run_inputs/seurat_labels-GSE146736.json --cache --cache-behavior CACHE_ON_FAILURE --label GSE146736
#    出力の <prefix>.labels.csv を inputs/<GEO_ID>/ に写し、files（mode: labels）に sha256 を書く。<prefix>.seurat_summary.txt の
#    細胞名の形・meta.data の列を見て、main_input の cell_id_regex・sample_filter・label_column・embedding_columns と、fastq_input.expected_cells を決める
# 2. SRA → FASTQ → STARsolo → h5ad（上の B の節と同じコマンドで、--geo-id GSE146736）
# 3. 本番の velocity の入力（fastq_compare の run ID は引数で渡す。コミットしない）
scripts/register_workflow.sh fastq_annotated_input
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work rnavelocity/scvelo:scvelo0.3.4-10 \
  python scripts/make_run_inputs.py fastq_annotated_input --geo-id GSE146736 --fastq-compare-run <fastq_compare の run ID> \
    --out local/run_inputs/fastq_annotated_input-GSE146736_Female3.json
scripts/start_run.sh fastq_annotated_input local/run_inputs/fastq_annotated_input-GSE146736_Female3.json --cache --cache-behavior CACHE_ON_FAILURE --label GSE146736_Female3
#    出力の h5ad を inputs/<name>/ に写し、<name>.annotated_input.json の h5ad_sha256・h5ad_size と照らして main_input の sha256・size に書く
# 4. velocity_batch（解析条件は datasets.yaml の analysis・expected_transitions。DatasetSpec の geo_id は main_input.name）
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work rnavelocity/scvelo:scvelo0.3.4-10 \
  python scripts/make_run_inputs.py velocity_batch --main --geo-id GSE146736 --out local/run_inputs/velocity_batch-GSE146736_Female3.json
scripts/start_run.sh velocity_batch local/run_inputs/velocity_batch-GSE146736_Female3.json --cache --cache-behavior CACHE_ON_FAILURE --label GSE146736_Female3
```

- `seurat_labels` の `extract_labels`（8 vCPU・64 GiB・2 時間。seuratobject イメージ）：rds.gz を展開し、R の `readRDS` で読み、
  `attr()` で meta.data・active.ident（v2 は ident）・reductions（v2 は dr）を読む。出力は `<prefix>.labels.csv`（cell・active_ident・
  meta.data の全列・各 reduction の先頭2次元〔`umap_1`・`umap_2` など〕）、`<prefix>.idents.tsv`、`<prefix>.ident_by_sample.tsv`、
  `<prefix>.seurat_summary.txt`。
- `fastq_annotated_input` の `annotated_input`（版3。2 vCPU・8 GiB・30 分。版1は 16 GiB。scvelo イメージ）：
  - 細胞型アノテーションの CSV を `sample_filter`（「列=値」）で1試料に絞り、細胞 ID から `cell_id_regex`（名前付きグループ `barcode`）で16文字のバーコードを取り出して、
    to_anndata の h5ad（細胞名はバーコードの先頭16文字）と対応づける。合わない ID・重複があれば止まる。
  - STARsolo の細胞セットに無い細胞は除いて数を記録し、その割合が `max_missing_fraction`（既定 0.05）を超えたら止まる。
  - 細胞セットは著者の細胞にする（docs/architecture.md 8節の13）。`fastq_input.cell_set` に著者の細胞のバーコードのファイル（files の mode: labels）を書くと、
    `make_run_inputs.py fastq_compare` がそれを `refiltered_barcodes` に、`cell_set.label`（例：author_cells）を `cell_set_label` に渡し（fastq_compare 版4）、
    `fastq_annotated_input` はその細胞セットの h5ad を読む。STARsolo の判定（CellRanger2.2）は参考で、GSE146736 では著者の細胞の 47% しか入らなかった。
  - X = STARsolo の spliced（練習 B と同じ）。layers = spliced・unspliced・ambiguous・gene。遺伝子は STARsolo の全遺伝子。
    obs = 細胞型アノテーションの CSV の列（ラベルの列はカテゴリ）、obsm の `X_umap` = 埋め込みの2列。
  - 試料を分けて STARsolo を流したデータ（`fastq_input.samples`。GSE288441 の pool ごとの3試料）は、試料ごとの h5ad（`starsolo_h5ads`・
    `starsolo_samples`）と、試料・バーコード → 細胞 ID の表（`main_input.cell_id_map`・`cell_id_map_column`）を渡す。試料ごとに細胞名を細胞 ID
    （Well_ID）にしてから縦にまとめ、細胞型アノテーションの CSV の細胞 ID とそのまま対応づける（`cell_id_regex` は使わない）。pool の間で同じバーコードが別の細胞になる。
    表に無いバーコードや、まとめた後の細胞 ID の重複があれば止まる。`make_run_inputs.py fastq_annotated_input` には
    `--fastq-compare-run <試料>=<run ID>` を全試料分渡す（例：`--fastq-compare-run SoxC_SB34=<ID> --fastq-compare-run SoxC_SB40=<ID> ...`）。
  - 著者の埋め込みが公開されていないデータ（GSE229578）は、`main_input.embedding_columns` を書かない（`analysis.embeddings` が全て
    `from: recompute` のときだけ省ける）。obsm に埋め込みを入れず、velocity_batch で作り直す（scvelo0.3.4-10 から。WDL は版3のまま、空の配列を渡す）。
    GSE229578 は時点（Day4・6・8）を試料にし、細胞 ID = `<バーコード>-<1|2|3>`（cellranger aggr の順）の表でまとめる（`scripts/gse229578_annotation.py`）。
- 評価の追加（`analysis.color_check`。省けば計算しない）：velocity_batch の summarize で、クラスタごとの「列 `column` が `value` の細胞の割合」
  （分母は `exclude_values` を除いた細胞）と latent time の中央値の Spearman の順位相関を、系列（expected_transitions に出てくるクラスタ）と
  全クラスタで出す（`<name>.metrics.json` の models.dynamical.color_check。stochastic は latent time が無いので飛ばす）。
  GSE288441 では光変換の色（green = 印を付けた後に発現を始めた新しい細胞）で、負になるはず。
- テスト（合成）：`tests/test_seurat_labels_synthetic.py`（seuratobject イメージ）、`tests/test_fastq_compare_synthetic.py`
  （qc を公開 h5ad 無しで、annotated_input を Seurat の形の細胞型アノテーションの CSV で通し、その出力を velocity_downstream の prepare に通す。
  版3の複数の試料をまとめる経路も、同じ h5ad を2つの pool として渡して通す）、`tests/test_metrics.py`・`tests/test_pipeline.py`（color_check）、
  `tests/test_make_run_inputs.py` の `TestMainGse146736`。

