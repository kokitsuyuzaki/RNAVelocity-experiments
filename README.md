# RNAVelocity-experiments

多様な単一細胞 RNA-seq の公開データに RNA velocity（velocyto・scVelo）を適用し、結果を比べるためのコード・ワークフロー・設定・環境定義。
計算はすべて AWS HealthOmics（WDL のワークフロー、版を固定したコンテナ）で行う。手元の端末で行うのは、コードの作成、コンテナのビルドと push、
構文の確かめ、コンテナの簡単な起動の確かめ、報告書の作成だけである。

この README は、初めて使う人が上から順に実行できるように書いた。

| 読むもの | 中身 |
|---|---|
| この README | 準備 → 設定 → イメージ → ワークフローの登録 → データの追加 → run → 代表データの再実行の例 → 費用 → 片付け |
| [docs/architecture.md](docs/architecture.md) | 構成と決定事項（8節）、処理の流れ、課題の一覧 |
| [docs/methods.md](docs/methods.md) | 解析の方法（前処理、2つのモデル、CBDir・ICVCoh） |
| [docs/workflows.md](docs/workflows.md) | ワークフロー・スクリプトごとの詳しい説明（入力・出力・資源・テスト） |
| [docs/report/](docs/report/README.md) | 報告書（`report.md`）と、PDF・Word の作り方 |
| [docs/deliverables.md](docs/deliverables.md) | 主要な解析オブジェクト（h5ad・Solo.out など）の S3 の置き場所と、図の一覧 |
| `docs/reports/<GEO>/summary.md` | データごとの結果のまとめ（範囲、条件、run の結果、判定、片付け） |
| `docs/status.tsv` | 候補 20 件の実施状況 |

## 1. 前提

**手元の端末**（Mac で確かめた。Linux でも同じ手順で動く見込み）

| もの | 版・メモ |
|---|---|
| AWS CLI | v2。IAM Identity Center（SSO）のプロファイルを1つ作っておく（`aws configure sso`） |
| Docker | `--platform linux/amd64` でビルド・起動できること（Apple Silicon では Docker Desktop の Rosetta などのエミュレーション） |
| Python 3 | 標準ライブラリだけを使うスクリプト（`collect_run.py`、`check_numbers.py`、`list_deliverables.py`）を手元で動かす。PyYAML などが要るスクリプトは scvelo イメージの中で動かす |
| bash・curl・shasum | `fetch_inputs.sh`・`copy_sra.sh` などで使う |
| GitHub CLI（任意） | なくてよい |

**AWS（管理者に用意してもらうもの）**

- HealthOmics を使えるリージョン（本案件は東京 `ap-northeast-1`）。
- S3 のバケット1つ（入力・中間ファイル・結果・run の出力）。
- HealthOmics のサービスロール：バケットへの `s3:GetObject`・`s3:PutObject`・`s3:ListBucket`、ECR からの pull、CloudWatch Logs への書き込み。
- 作業する人（SSO のロール）の権限：
  - `omics:*` のうち、ワークフローの作成・版の追加・run の開始と参照・run キャッシュ（`CreateWorkflow`、`CreateWorkflowVersion`、`StartRun`、`GetRun`、`ListRunTasks`、`GetRunTask` など）
  - サービスロールの `iam:PassRole`
  - ECR のリポジトリの作成・リポジトリポリシーの設定・push（`build_push.sh` がリポジトリを作る）
  - S3 のバケットの読み書き、CloudWatch Logs（`/aws/omics/WorkflowLog`）の読み取り
- 権限が足りないエラーが出たら、回避策を探さずに管理者に相談する。

## 2. 設定

```sh
cp config/aws.env.example config/aws.env      # Git 管理外。<...> を実際の値に置き換える
aws sso login --profile <AWS_PROFILE>          # ブラウザで認証する。期限が切れたらもう一度
aws sts get-caller-identity --profile <AWS_PROFILE>   # つながることを確かめる
```

| 変数（config/aws.env） | 中身 |
|---|---|
| `AWS_PROFILE`・`AWS_REGION` | SSO のプロファイル名とリージョン |
| `AWS_ACCOUNT_ID` | アカウント ID（`<ACCOUNT_ID>`） |
| `S3_BUCKET` | バケット名（`<S3_BUCKET>`）。以下、`s3://<S3_BUCKET>/` の下の相対パスで書く |
| `OMICS_ROLE_ARN` | HealthOmics のサービスロールの ARN |
| `ECR_REGISTRY` | `<ACCOUNT_ID>.dkr.ecr.<AWS_REGION>.amazonaws.com` |
| `RESOURCE_TAG_KEY`・`RESOURCE_TAG_VALUE` | 作る資源に付けるタグ（本案件は `Project=rnavelocity`） |
| `OMICS_RUN_CACHE_ID` | run キャッシュの ID（任意。使うときだけ。`aws omics create-run-cache` で作る。docs/architecture.md 8節の9） |

- アカウント ID・バケット名・ロールの ARN・ECR の URI・run ID は、リポジトリにも報告書にも書かない（公開リポジトリのため）。
- コミットの前に `scripts/check_before_commit.sh` を動かす。単体テストと、`config/aws.env` の値が `git grep` で見つからないことを確かめる。
  結果を確かめてからコミットする（`scripts/check_before_commit.sh | tail` のようにパイプでつなぐと、失敗しても次に進んでしまう）。

## 3. コンテナ（ビルドと push）

イメージの名前・タグ・Dockerfile の場所は `config/containers.yaml`。conda の環境は `env.yaml`（版を固定）を解いた `env.lock` からビルドし、
土台のイメージもダイジェストで固定している。各イメージのソフトの版は、それぞれの README と報告書の付録 D にある。

| イメージ | タグ | 中身 |
|---|---|---|
| `scvelo` | `scvelo0.3.4-11` | scVelo 0.3.4、scanpy 1.11.5、下流の解析コード（`src/rnavelocity`）、補助スクリプト（[containers/scvelo/](containers/scvelo/README.md)） |
| `fastq` | `fastq2.7.11b-1` | STAR 2.7.11b（STARsolo）、sra-tools（[containers/fastq/](containers/fastq/README.md)） |
| `velocyto` | `velocyto0.17.17-1` | velocyto.py 0.17.17（プラナリアの論文結果の再現だけ。[containers/velocyto/](containers/velocyto/README.md)） |
| `seuratobject` | `seuratobject5.4.0-1` | R・SeuratObject（著者の rds からラベルを取り出す。[containers/seuratobject/](containers/seuratobject/README.md)） |
| `report` | `pandoc3.14-2` | pandoc・WeasyPrint・Noto CJK・matplotlib（報告書と概要図。手元だけで使い、push しない） |

```sh
# ビルド（linux/amd64）→ env.lock の照合 → ECR のリポジトリの用意（無ければ作る。タグは上書き不可、
# HealthOmics だけが pull できるリポジトリポリシー）→ push → アーキテクチャの確かめ
scripts/build_push.sh scvelo
scripts/build_push.sh fastq
scripts/build_push.sh seuratobject      # 本番で著者の rds を使うときだけ
scripts/build_push.sh velocyto          # プラナリアの再現をするときだけ
scripts/build_push.sh report --build-only
```

- 未コミットの変更があるとビルドしない（イメージにコミットを記録するため）。同じタグが ECR にあれば止まる（タグの連番を上げる）。
- run には、ECR から引いたダイジェストを渡す（`start_run.sh` が自動で引く）。

## 4. ワークフローの登録

ワークフローは `workflows/<名前>/main.wdl`（WDL 1.1）。HealthOmics での名前は `rnavelocity-<名前>`、使う版は `config/workflows.yaml` の `version` で、
run は必ずこの版を明示して行う（既定の版は使わない）。

```sh
# 構文の確かめ（miniwdl を一時的なコンテナで動かす）
for wf in velocity_batch star_index sra_to_fastq fastq_counts fastq_compare fastq_annotated_input; do
  docker run --rm -v "$PWD/workflows":/wf:ro -w /wf python:3.12-slim sh -c \
    "pip install -q miniwdl==1.16.0 && miniwdl check --strict $wf/main.wdl" || break
done
# 登録（zip にして登録し、ACTIVE になるまで待つ。記録は local/workflows/）
for wf in velocity_batch star_index sra_to_fastq fastq_counts fastq_compare fastq_annotated_input; do
  scripts/register_workflow.sh $wf
done
```

| ワークフロー | 中身 |
|---|---|
| `velocity_batch` | 下流の解析（データ確認 → 整形 → 前処理 → stochastic・dynamical の velocity → 図と指標 → まとめ）。複数のデータを1つの run で流せる |
| `star_index` | 参照のゲノムと GTF から STAR のインデックス（tar の1ファイル）を作る |
| `sra_to_fastq` | SRA のファイルを FASTQ（gz）にする |
| `fastq_counts` | STARsolo で Gene・GeneFull・Velocyto（spliced・unspliced）を数える |
| `fastq_compare` | STARsolo の出力を h5ad にし、細胞セット（著者の細胞など）ごとに集計する |
| `fastq_annotated_input` | 著者のラベル・埋め込みを付けて、velocity の入力の h5ad を作る |
| ほか | `sra_cells_to_fastq`（1細胞 = 1 run の SRA）、`seurat_labels`（著者の rds）、`fastq_velocity_input`（練習 B）、`velocyto_repro`（プラナリア）。docs/workflows.md |

- WDL を変えたら、`config/workflows.yaml` の `version` を上げてから登録し直す（登録済みの版は変えられない）。
- WDL の `container` は入力（ECR の URI とダイジェスト）で受け取る。URI はコミットしない。

## 5. データの追加（config/datasets.yaml）

候補のデータは `config/datasets.yaml` に GEO ID ごとに書き、補助スクリプト（`make_run_inputs.py`）がそこから run の入力を作る。
1件を足すときに書くもの（例は GSE200198 の項。書き方の説明はファイルの先頭のコメント）：

| キー | 中身 |
|---|---|
| `geo_id`・`category`・`species`・`role` | GEO ID、別表の分類（1〜4）、生物種、練習・本番 |
| `files` | 入力のファイル（`name`・`url`・`mode`〔downstream・fastq・labels〕・`sha256`・`size`・`s3_checksum_crc64nvme`）。消したものには `s3_deleted` |
| `downstream_input` | 解析済みファイル（h5ad・loom）から始めるとき：行列・ラベルの列・埋め込み |
| `fastq_input` | リードから始めるとき：SRA の run・spot 数・リードの並び、ケミストリ（`config/chemistries.yaml`）、参照（`config/references.yaml`）、想定細胞数、著者の細胞セット |
| `main_input` | 本番：細胞型アノテーションの CSV（著者の細胞 ID・ラベル・埋め込み）と、velocity の入力の h5ad の記録 |
| `analysis` | 前処理の条件（`min_shared_counts`・`n_top_genes`・`n_pcs`・`n_neighbors`）、埋め込み、latent time の始点、出典 |
| `expected_transitions` | 既知の分化方向の遷移ペア（`pairs`）と、注意が要る遷移ペア（`caution`）。出典を `source` に書く |

```sh
# 書いた後に、datasets.yaml と docs/status.tsv の整合を確かめる（scvelo イメージで。PyYAML を手元に入れない）
docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work \
  rnavelocity/scvelo:scvelo0.3.4-11 python scripts/validate_datasets.py
```

- 公開の解析済みファイル（GEO・著者のポータルなど）は `scripts/fetch_inputs.sh <GEO ID>` で取得し、sha256 を記録して S3 の `inputs/<GEO ID>/` に置く
  （run はインターネットに出られないので、取得は run の外で行う）。
- SRA のリードは `scripts/copy_sra.sh <SRR>...` で、AWS の公開の SRA（us-east-1）から `raw/sra/<SRR>/` に S3→S3 で写す（データは手元を通らない）。
- 10x のホワイトリスト（ホワイトリスト（許可リスト））は再配布できないので、各自で Cell Ranger から取り出して `config/references.yaml` の場所に置く（docs/workflows.md）。

## 6. run の流し方と結果の集め方

どのワークフローも、同じ3段で流す。

```sh
# (1) 入力の JSON を作る（scvelo イメージで。出力は Git 管理外の local/）
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work rnavelocity/scvelo:scvelo0.3.4-11 \
  python scripts/make_run_inputs.py <ワークフロー> --geo-id <GEO ID> [オプション] --out local/run_inputs/<名前>.json
# (2) run を始める。入力のファイルと大きさ、タスクごとの資源の見込みを表示し、確認（y）を求める（--yes で省く）。
#     版は config/workflows.yaml から、イメージのダイジェストは ECR から引いて渡す。ストレージは DYNAMIC。
#     run キャッシュは --cache を付けたときだけ使う
scripts/start_run.sh <ワークフロー> local/run_inputs/<名前>.json --label <run 名に入れる文字>
# (3) 終わった後に、結果と問題点を集める（状態・タスクの資源・CloudWatch Logs・S3 の出力。local/runs/<run ID>/summary.md）
python3 scripts/collect_run.py <run ID>
# （任意）タスクの資源の見直しと費用の概算（AWS の Run Analyzer をコンテナで動かす）
scripts/run_analyzer.sh <run ID>
```

- run の出力は `s3://<S3_BUCKET>/healthomics-runs/<run ID>/out/` に置かれる。run は短い処理でも全体で 7〜15 分ほどかかる（環境の用意・イメージの取得・入出力の受け渡し）。
- run の状態は `aws omics get-run --profile <AWS_PROFILE> --id <run ID> --query status` で見られる。
- velocity_batch の主な出力：`velocity_h5ad/`（stochastic・dynamical の h5ad）、`metrics/<名前>.metrics.json`（velocity 遺伝子の数、遷移ペアごとの CBDir と境界の細胞の数、クラスタごとの ICVCoh）、`figures/`（流線・矢印・latent time）、`run_info/`（版と条件）。
- run ID は実行記録なので、リポジトリには書かず、作業記録に残す。

## 7. 代表データの再実行の例

### 7.1 短い例：練習 A の膵臓（GSE132188。解析済みファイルから velocity_batch）

scVelo 版の公開 h5ad（`endocrinogenesis_day15.h5ad`）から、下流の解析だけを流す。所要は 15 分ほど、計算料は 0.1 USD 未満（前回は約 0.05 USD）。

```sh
# 公開 h5ad を取得して S3 の inputs/GSE132188/ に置く（sha256 を datasets.yaml の値と照合する。置いてあれば飛ばしてよい）
scripts/fetch_inputs.sh GSE132188
# 入力の JSON（解析条件は datasets.yaml の analysis・expected_transitions）
docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work rnavelocity/scvelo:scvelo0.3.4-11 \
  python scripts/make_run_inputs.py velocity_batch --geo-id GSE132188 --out local/run_inputs/velocity_batch-GSE132188.json
# run（キャッシュを使わない）→ 結果の要約
scripts/start_run.sh velocity_batch local/run_inputs/velocity_batch-GSE132188.json --label GSE132188
python3 scripts/collect_run.py <run ID>
```

確かめること（前回の値は `docs/reports/GSE132188/summary.md` の 4節、`docs/reports/GSE132188/GSE132188.metrics.json`）：

| 値 | 前回 |
|---|---|
| 前処理の後の遺伝子 | 7,197 |
| velocity 遺伝子（stochastic／dynamical） | 1,036／1,023 |
| CBDir の平均（stochastic／dynamical） | 0.519／0.480 |
| ICVCoh の平均（stochastic／dynamical） | 0.792／0.859 |

```sh
# 前回の metrics.json と比べる（新しい方は collect_run.py が local/runs/<run ID>/outputs/ に取得する）。
# velocity 遺伝子の数、遷移ペアごとの CBDir と境界の細胞の数、クラスタごとの ICVCoh と平均を並べ、違えば印を付ける
python3 scripts/compare_metrics.py docs/reports/GSE132188/GSE132188.metrics.json \
  $(find local/runs/<run ID>/outputs -name GSE132188.metrics.json)
```

### 7.2 一連の例：④ GSE200198（SRA → FASTQ → STARsolo → h5ad → アノテーション → velocity → 評価）

イソギンチャクの 2 日目のプラヌラ（planula2d、10x 3' v3、4 run・spot 6,494 万）を、リードから velocity まで流す。
所要は run を順に流して 1.5 時間ほど、計算料は約 0.3 USD（前回 0.32 USD）。参照の STAR のインデックスは ③ GSE288441 のものを使う
（無ければ先に `make_run_inputs.py star_index --reference janemvect1_1_kikgr_ercc` → `start_run.sh star_index`。約 0.1 USD）。

```sh
IMG=rnavelocity/scvelo:scvelo0.3.4-11
RUNIN() { docker run --rm --platform linux/amd64 --env-file config/aws.env \
  -v "$PWD":/work:ro -v "$PWD/local":/work/local -w /work $IMG python scripts/make_run_inputs.py "$@"; }

# 1. SRA を東京の S3 に写す（S3→S3、3.7 GB、2分ほど）。大きさと CRC64NVME が datasets.yaml の値と合うことを確かめる
scripts/copy_sra.sh SRR18643549 SRR18643550 SRR18643551 SRR18643552
#    写したら、datasets.yaml の4つの SRA の行から s3_deleted を消す（消した記録があると make_run_inputs.py が止まる）

# 2. SRA → FASTQ（15分ほど）
RUNIN sra_to_fastq --geo-id GSE200198 --out local/run_inputs/sra_to_fastq-GSE200198.json
scripts/start_run.sh sra_to_fastq local/run_inputs/sra_to_fastq-GSE200198.json --label GSE200198
#    出力の FASTQ 8 本を raw/fastq/<SRR>/ に写し、FASTQ の8行の sha256（run の read_stats.tsv）・CRC64NVME を新しい値に書き直して、
#    s3_deleted を消す。gz の頭には圧縮した時刻が入るので、作り直すと sha256・CRC64NVME は前と変わる（大きさは同じ）。
#    中身が同じかは、read_stats.tsv のリードの数・塩基数・長さ・展開後の大きさ（*_reads・*_bases・*_fastq_bytes）を前の run と比べて確かめる
source config/aws.env
for f in $(aws s3 ls --profile $AWS_PROFILE --recursive s3://$S3_BUCKET/healthomics-runs/<sra_to_fastq の run ID>/out/ | awk '{print $4}' | grep 'fastq.gz$'); do
  b=$(basename $f); srr=${b%%_*}
  aws s3 cp --profile $AWS_PROFILE --checksum-algorithm CRC64NVME s3://$S3_BUCKET/$f s3://$S3_BUCKET/raw/fastq/$srr/$b
done

# 3. STARsolo（20分ほど）
RUNIN fastq_counts --geo-id GSE200198 --out local/run_inputs/fastq_counts-GSE200198.json
scripts/start_run.sh fastq_counts local/run_inputs/fastq_counts-GSE200198.json --label GSE200198

# 4. h5ad にして、著者の細胞セット（2,323 細胞）で集計（10分ほど）
RUNIN fastq_compare --geo-id GSE200198 --fastq-counts-run <fastq_counts の run ID> --out local/run_inputs/fastq_compare-GSE200198.json
scripts/start_run.sh fastq_compare local/run_inputs/fastq_compare-GSE200198.json --label GSE200198

# 5. 著者のラベル・UMAP を付けて velocity の入力を作る（10分ほど）
RUNIN fastq_annotated_input --geo-id GSE200198 --fastq-compare-run <fastq_compare の run ID> \
  --out local/run_inputs/fastq_annotated_input-GSE200198.json
scripts/start_run.sh fastq_annotated_input local/run_inputs/fastq_annotated_input-GSE200198.json --label GSE200198
#    出力の h5ad の sha256（<name>.annotated_input.json の h5ad_sha256）を、datasets.yaml の main_input の sha256 と比べる。
#    同じなら inputs/GSE200198_planula2d/ の h5ad をそのまま使う。違えば、出力の h5ad を inputs/GSE200198_planula2d/ に写し、
#    main_input の sha256・size を書き直す（上書きする前に、前の h5ad を残すかを決める）

# 6. velocity と評価（20分ほど）
RUNIN velocity_batch --main --geo-id GSE200198 --out local/run_inputs/velocity_batch-GSE200198_planula2d.json
scripts/start_run.sh velocity_batch local/run_inputs/velocity_batch-GSE200198_planula2d.json --label GSE200198_planula2d
python3 scripts/collect_run.py <run ID>    # どの段階の run でも、終わったら要約する
```

- **FASTQ の比べ方**：作り直した FASTQ の gz の sha256（と CRC64NVME）は、前回の値と一致しない。gz の頭に圧縮した時刻が入るためで、
  中身の違いを表すものではない。FASTQ は、sra_to_fastq の `read_stats.tsv` のリードの数と塩基数（`r1_reads`・`r1_bases`・`r2_reads`・`r2_bases`）で前の run と比べる
  （あわせて、リードの長さと展開後の大きさ `*_fastq_bytes` も同じになる）。
- 著者の細胞セットとラベル・UMAP（UCSC Cell Browser の sea-anemone-atlas の neurosec-subsets/dev から作った細胞型アノテーションの CSV）は、S3 の `inputs/GSE200198/` に置いてある
  （作り方は `scripts/gse200198_annotation.py` と `docs/reports/GSE200198/summary.md` の 4節）。
- `datasets.yaml` を書き換えたくないときは、写し（例：`local/repro/datasets.yaml`）から `s3_deleted` を消し、`make_run_inputs.py` に
  `--datasets local/repro/datasets.yaml` を付けてもよい（2026-12-09 の再実行はこの方法で行った）。

確かめること（前回の値は `docs/reports/GSE200198/summary.md` の 6〜8節）：

| 値 | 前回 |
|---|---|
| fastq_counts のリード・有効なバーコード | 64,939,313・97.7% |
| 著者の細胞の対応 | 2,323 細胞（欠け 0） |
| unspliced の割合（著者の細胞） | 0.042 |
| 前処理の後の遺伝子 | 4,847 |
| velocity 遺伝子（stochastic／dynamical） | 796／821 |
| ICVCoh の平均（stochastic／dynamical） | 0.756／0.678 |
| CBDir（遷移ペアごと） | `docs/reports/GSE200198/GSE200198_planula2d.metrics.json` |

```sh
python3 scripts/compare_metrics.py docs/reports/GSE200198/GSE200198_planula2d.metrics.json \
  $(find local/runs/<velocity_batch の run ID>/outputs -name GSE200198_planula2d.metrics.json)
```

### 7.3 再実行した結果（2026-12-09）

この README の 7.1・7.2 の手順で、run キャッシュを使わずに流し直した（run ID と所要時間は作業記録）。

**7.1 膵臓（GSE132188）**：前回（2026-11-17 の velocity_batch 版7）と同じ結果になった。

- `compare_metrics.py` の 52 項目（細胞の数、velocity 遺伝子の数、遷移ペアごとの CBDir と境界の細胞の数、クラスタごとの ICVCoh と平均）が、すべて差 0（許す差 1e-6）。
- 図は5枚のうち4枚がバイト列まで同じ。dynamical の流線の図だけ、61 万画素のうち 4 画素が違った（色の差は最大 0.06）。
  流線の描画の細かい揺れと考えられる（数値はすべて同じ。原因は確かめていない）。

**7.2 GSE200198**：SRA から velocity まで流し直し、集計までは前回（2026-12-04）と同じ、velocity の指標はごく小さい差で同じになった（2026-12-09〜12-10）。

| 段階 | 前回との比較 |
|---|---|
| sra_to_fastq | FASTQ 8 本のリードの数・塩基数・リードの長さ・展開後の大きさが同じ。gz の sha256 は違う（圧縮した時刻が入るため。7.2 の「FASTQ の比べ方」） |
| fastq_counts | リード 64,939,313、有効なバーコード 97.7%、ゲノムに一意 88.2%、STARsolo の判定 1,333 細胞、cell_filter（想定 7,000）1,784 細胞で同じ |
| fastq_compare | 集計の品質（qc.json）が、STAR のログの時刻と速さを除いて同じ。著者の 2,323 細胞は全て見つかった |
| fastq_annotated_input | velocity の入力の h5ad の sha256 が `main_input` の値と同じ（2,323 細胞 × 38,094 遺伝子）。`inputs/` の h5ad はそのまま使った |
| velocity_batch | 前処理の後の遺伝子 4,847、velocity 遺伝子 796／821、unspliced の割合 0.042、境界の細胞の数は同じ。CBDir・ICVCoh は 58 項目のうち 23 項目で差があったが、差の最大は stochastic で 0.000013、dynamical で 0.000688。平均は CBDir −0.149／−0.361 → −0.149／−0.360（dynamical は −0.3606 → −0.3604）、ICVCoh 0.756／0.678 で同じ |

- velocity_batch は、前回と同じイメージ（ダイジェストも同じ）・同じワークフローの版・同じ入力（sha256 が同じ）・同じ条件・同じ資源（インスタンスの種類）で流した。
  それでも小さな差が出た。並列の計算などで計算の順序が変わり、浮動小数点の丸めが違った可能性があるが、原因は確かめていない。
  膵臓（7.1）では差が出なかったので、データによって出ることがある。報告書と `docs/reports/GSE200198/summary.md` に載せた値のうち、遷移ペアごとの CBDir（小数第2位）と ICVCoh の平均（第3位）は変わらない。
  dynamical の CBDir の平均だけ、第3位が 1 変わる（−0.361 → −0.360）。判定（向きの符号と強さ）には影響しない。
- 図は5枚ともバイト列が違い、違う画素は 0.4〜3.9%。dynamical の流線の図を目で並べて見ると、流れの形と向きは前回と同じだった（ほかの4枚は目では比べていない）。
- 計算料は、Run Analyzer の概算で計 約 0.31 USD（sra_to_fastq 0.10、fastq_counts 0.16、fastq_compare 0.005、fastq_annotated_input 0.003、velocity_batch 0.04）。

## 8. 費用の目安

HealthOmics の計算料（run の中の一時ストレージを含む）の、Run Analyzer（aws-healthomics-tools 0.15.0）による概算と実績。AWS の請求額ではない。

| 処理 | 1回の目安 |
|---|---|
| velocity_batch（解析済みファイルからの1データ） | 0.04〜0.06 USD（細胞 3 千〜1 万。動的モデルのタスクが大半） |
| star_index | 0.1 USD（小さいゲノム）〜 1.1 USD（ヒト） |
| sra_to_fastq | 0.1 USD（spot 6 千万）〜 1 USD 前後（数億） |
| fastq_counts | 0.16 USD（spot 6 千万）〜 数 USD（数億、10x の1試料） |
| fastq_compare・fastq_annotated_input | 0.01 USD 未満 |
| リードから velocity までの1件（本番） | 0.3〜2.6 USD（GSE200198 約 0.32、GSE229578 約 2.6） |

- 本案件の合計（10 の解析）は約 34.1 USD（報告書の 2.4 節・付録 C）。一番大きかったのは、終わらずに止めた集計の run（約 10.5 USD）。
- 保存料（S3 標準、東京）は約 0.025 USD/GB 月。FASTQ・SRA は判定の後に消し、作り直せる形にしている。
- データの転送料（S3→S3 の同じリージョンの中は無料。us-east-1 の公開 SRA から東京への写しは、リージョン間の転送として課金されうる）は含めていない。

## 9. 片付け

資源は自動では消えない。消す前に一覧を出して確かめ、消した後にもう一度一覧で確かめる。

| もの | 消し方 | メモ |
|---|---|---|
| SRA・FASTQ（`raw/sra/`・`raw/fastq/`、sra_to_fastq の run の出力） | `aws s3 rm`（一覧を見てから） | `datasets.yaml` の該当の行に `s3_deleted: "<日付>"` を書く。`copy_sra.sh` → `sra_to_fastq` で作り直せる |
| run の出力（`healthomics-runs/<run ID>/`） | `aws s3 rm --recursive` | 主要なファイル（h5ad・指標・Solo.out など）は `deliverables/` に写してある（docs/deliverables.md）。写した元を消すかは依頼者と決める |
| run キャッシュ（`run-cache/` と、HealthOmics の run キャッシュ） | `aws omics delete-run-cache --id <ID>` と S3 の削除 | 使わなくなったら |
| ワークフローの版 | `aws omics delete-workflow-version`・`delete-workflow` | 案件の終わりに |
| ECR のイメージ | `aws ecr batch-delete-image` | 案件の終わりに |
| 参照の STAR のインデックス（`references/star/`） | `aws s3 rm` | 同じ生物種のデータを足すなら残す |

## 10. 報告書（PDF・Word）

```sh
scripts/build_report.sh --preview        # docs/report/build/ に PDF・.docx・HTML を作り、ページの画像も作る
python3 scripts/report/check_numbers.py  # 本文の数値が、結果のまとめにそのまま載っているかを確かめる
```

書き方の決まりと確かめていることは [docs/report/README.md](docs/report/README.md)。

## 11. 入力データの入手先

- 候補 20 件の GEO ID・分類・実施状況：`docs/status.tsv`（報告書の付録 A）。
- データごとの入手先（GEO、SRA、著者のポータル、Zenodo、UCSC Cell Browser など）・sha256・大きさ：`config/datasets.yaml` の `files`。
- 参照のゲノムと GTF（Ensembl 84、GENCODE v32、WormBase ParaSite WBPS19、jaNemVect1.1）：`config/references.yaml`。
- 練習 A の公開ファイル（`fetch_inputs.sh` で取得するもの）：docs/workflows.md の「データの取得」の表。
