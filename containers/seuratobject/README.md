# seuratobject イメージ

本番のデータで、著者の Seurat の rds から細胞のバーコード・クラスタ・埋め込みを CSV に取り出す（`workflows/seurat_labels`。docs/architecture.md 5節）。
取り出しの R のコードは WDL のコマンドに書いてある（イメージには入れない）。解析コード（`src/`）も入れない。

## 中身

| 項目 | 内容 |
|---|---|
| ベースイメージ | `mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198`（Docker Hub。scvelo・fastq イメージと同じ） |
| プラットフォーム | linux/amd64（HealthOmics は x86_64 のみ） |
| 環境定義 | `env.yaml`（主なパッケージを `=` で固定。チャネル conda-forge） |
| 展開済みの一覧 | `env.lock`（`micromamba env export --explicit --md5`。110 パッケージ）。Dockerfile はこの一覧から入れる。ビルドのたびに `scripts/build_push.sh` が照合する |
| OS のパッケージ | ビルドのときに `apt-get upgrade` で、ベースイメージの取得先の最新版にする（fastq と同じ）。版は固定されない |
| conda のキャッシュ | `/opt/conda/pkgs` を同じ RUN の中で消す |
| ENTRYPOINT | 書かない（ベースイメージのものを継承）。`PATH` に `/opt/conda/bin` を入れてある |
| タグ | `seuratobject5.4.0-1`（`config/containers.yaml`。版は SeuratObject の版） |
| ビルド時の Git のコミット | LABEL `org.opencontainers.image.revision` と環境変数 `RNAVELOCITY_REVISION` |

固定した版（`env.yaml`。2026-11-21）

| パッケージ | 版 | チャネル | ライセンス | 選んだ理由 |
|---|---|---|---|---|
| r-seuratobject | 5.4.0 | conda-forge | MIT | conda-forge の最新。Seurat v3 以降の rds の `Seurat` クラスを定義する |
| r-base | 4.4.3 | conda-forge | GPL-2.0-or-later | r-seuratobject 5.4.0 が対応する R 4.4 系の最新 |
| r-matrix | 1.7_5 | conda-forge | GPL-2.0-or-later | SeuratObject 5.4.0 のビルドに使われた版（1.7_6 では読み込み時に Matrix の ABI の警告が出た） |
| pigz | 2.8 | conda-forge | Zlib | rds.gz の展開（fastq イメージと同じ版） |

Seurat 本体（解析の関数）は入れない。メタデータと埋め込みを読むだけで、スロットは `attr()` で読む（`UpdateSeuratObject` もしない）。

## ビルドと push

```sh
scripts/build_push.sh seuratobject --update-lock  # env.yaml を変えたとき：env.lock を書き直す（ビルド・push しない。コミットしてから下を実行）
scripts/build_push.sh seuratobject                # ビルド → env.lock の照合 → ECR リポジトリの用意 → push → 確認
```

ECR リポジトリ `rnavelocity/seuratobject` の設定は scvelo・fastq と同じ（`scripts/build_push.sh` が作る）：タグ `Project=rnavelocity`、scanOnPush 有効、タグ IMMUTABLE、
リポジトリポリシーで `omics.amazonaws.com` に pull を許可し、`aws:SourceAccount` で自アカウントに限定。

## 起動確認

```sh
docker run --rm --platform linux/amd64 rnavelocity/seuratobject:seuratobject5.4.0-1 \
  Rscript -e 'suppressPackageStartupMessages(library(SeuratObject)); cat(as.character(packageVersion("SeuratObject")), as.character(packageVersion("Matrix")), "\n")'
```

テスト（合成の rds）：`python3 -I tests/test_seurat_labels_synthetic.py -v`（Mac で。SeuratObject で 30 細胞の Seurat オブジェクトを作り、
`seurat_labels` の WDL のコマンドをそのまま、ネットワーク無しで通す）。
