# fastq イメージ：B の参照の準備（star_index）、SRA → FASTQ（sra_to_fastq）、STARsolo（starsolo）用（docs/architecture.md 5節）
# 中身：sra-tools、STAR、samtools、pigz（版は env.yaml、展開した一覧は env.lock）。解析コード（src/）は入れない。
# ビルドは scripts/build_push.sh から行う（linux/amd64 固定）。
# ビルドのコンテキストはリポジトリ直下。.dockerignore で containers/fastq 以外（src など）を除く。
# REVISION（Git のコミット）は build_push.sh が渡す。作業ツリーに未コミットの変更が無いときだけビルドする。
# ENTRYPOINT は書かない（HealthOmics がコマンドを上書きするため）。
# ベースイメージは scvelo イメージと同じもの（タグとダイジェストの両方で指定）。
FROM mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

# OS のパッケージを修正版にする（scvelo0.3.4-4 と同じ。docs/architecture.md 12節の7）。
# 版は固定されないので、入った版は containers/fastq/README.md に記録し、ECR のスキャンで確かめる。
USER root
RUN apt-get update \
    && apt-get upgrade --yes --no-install-recommends \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER

# conda の環境は env.lock（版とビルドと md5 で固定した一覧）から入れる（scvelo0.3.4-4 と同じ形）。env.yaml は記録として一緒に置く。
# /tmp は HealthOmics でマウントにより上書きされるため、環境定義は /opt に置く。
# micromamba clean の後も /opt/conda/pkgs に展開済みのパッケージが残るので、同じ RUN の中で消す（12節の8）。
COPY --chown=$MAMBA_USER:$MAMBA_USER containers/fastq/env.yaml containers/fastq/env.lock /opt/fastq/
RUN micromamba install --yes --name base --file /opt/fastq/env.lock \
    && micromamba clean --all --yes \
    && rm -rf /opt/conda/pkgs/*

# 環境を有効化しなくても STAR などが見つかるようにする（コマンドが上書きされても動くように）
ENV PATH=/opt/conda/bin:$PATH

ARG REVISION
RUN test -n "$REVISION" || { echo "REVISION（Git のコミット）が渡されていません。scripts/build_push.sh でビルドしてください" >&2; exit 1; }
ENV RNAVELOCITY_REVISION=$REVISION

LABEL org.opencontainers.image.title="fastq" \
      org.opencontainers.image.description="sra-tools / STAR / samtools / pigz（RNAVelocity-experiments の B：参照の準備、SRA → FASTQ、STARsolo）" \
      org.opencontainers.image.revision=$REVISION
