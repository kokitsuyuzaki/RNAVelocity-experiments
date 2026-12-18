# fastq イメージ

B（FASTQ からの処理）の参照の準備（`star_index`）、SRA → FASTQ（`sra_to_fastq`）、STARsolo（`starsolo`）で使う環境（docs/architecture.md 5節）。
解析コード（`src/`）は入れない。

## 中身

| 項目 | 内容 |
|---|---|
| ベースイメージ | `mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198`（Docker Hub。scvelo イメージと同じ） |
| プラットフォーム | linux/amd64（HealthOmics は x86_64 のみ） |
| 環境定義 | `env.yaml`（主なパッケージを `=` で固定。チャネル conda-forge、bioconda） |
| 展開済みの一覧 | `env.lock`（`micromamba env export --explicit --md5`。62 パッケージ）。Dockerfile はこの一覧から入れる（scvelo0.3.4-4 と同じ形）。ビルドのたびに `scripts/build_push.sh` が照合する |
| OS のパッケージ | ビルドのときに `apt-get upgrade` で、ベースイメージの取得先の最新版にする（scvelo0.3.4-4 と同じ）。版は固定されない |
| conda のキャッシュ | `/opt/conda/pkgs` を同じ RUN の中で消す |
| ENTRYPOINT | 書かない（ベースイメージのものを継承）。`PATH` に `/opt/conda/bin` を入れてある |
| タグ | `fastq2.7.11b-1`（`config/containers.yaml`。版は STAR の版） |
| ビルド時の Git のコミット | LABEL `org.opencontainers.image.revision` と環境変数 `RNAVELOCITY_REVISION` |
| ビルドのコンテキスト | リポジトリ直下（`.dockerignore` で、使うディレクトリ以外を除く） |

固定した版（`env.yaml`。2026-11-17、受託者判断）

| パッケージ | 版 | チャネル | ライセンス | 選んだ理由 |
|---|---|---|---|---|
| sra-tools | 3.4.1 | bioconda | Public Domain | bioconda の最新 |
| star | 2.7.11b | bioconda | GPLv3 | STAR の最新リリース（2024-01-26） |
| samtools | 1.24 | bioconda | MIT | 最新の 1.25（2026-10-27 公開）は日が浅いので、1つ前 |
| pigz | 2.8 | conda-forge | Zlib | bioconda には無い |

依存で入るもの（`env.lock`）：htslib 1.24、perl 5.32.1 など。

## ビルドと push

```sh
scripts/build_push.sh fastq --update-lock  # env.yaml を変えたとき：env.lock を書き直す（ビルド・push しない。コミットしてから下を実行）
scripts/build_push.sh fastq                # ビルド → env.lock の照合 → ECR リポジトリの用意 → push → 確認
```

ECR リポジトリ `rnavelocity/fastq` の設定は scvelo と同じ（`scripts/build_push.sh` が作る）：タグ `Project=rnavelocity`、scanOnPush 有効、タグ IMMUTABLE、
リポジトリポリシーで `omics.amazonaws.com` に pull を許可し、`aws:SourceAccount` で自アカウントに限定。

## ECR のスキャン（fastq2.7.11b-1、拡張スキャン、2026-11-17）

HIGH 2・MEDIUM 11・LOW 3。すべて OS のパッケージで、修正版はまだ出ていない（`apt-get upgrade` 済み）。conda のパッケージには出ていない。
- HIGH：glibc 2.41 の CVE-2026-19499・CVE-2026-5435（scvelo0.3.4-4 と同じ）。
- MEDIUM：glibc 2.41（9件）、gcc-14 14.2.0（CVE-2026-125709）、dpkg 1.22.22（CVE-2026-91094）。
- LOW：glibc 2.41（3件）。

push したイメージ：ECR 上の大きさ 212,564,194 B、イメージの revision 28c294a。
