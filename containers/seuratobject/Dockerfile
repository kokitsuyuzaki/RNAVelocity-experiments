# seuratobject イメージ：本番の Seurat の rds から、細胞のバーコード・クラスタ・埋め込みを CSV に出す（workflows/seurat_labels。
# docs/architecture.md 5節）。中身：R、SeuratObject、pigz（版は env.yaml、展開した一覧は env.lock）。解析コード（src/）は入れない。
# 取り出しの R のコードは WDL のコマンドに書く（tests/test_seurat_labels_synthetic.py が同じコマンドで確かめる）。
# ビルドは scripts/build_push.sh から行う（linux/amd64 固定）。ビルドのコンテキストはリポジトリ直下（.dockerignore で使うもの以外を除く）。
# REVISION（Git のコミット）は build_push.sh が渡す。作業ツリーに未コミットの変更が無いときだけビルドする。
# ENTRYPOINT は書かない（HealthOmics がコマンドを上書きするため）。
# ベースイメージは scvelo・fastq イメージと同じもの（タグとダイジェストの両方で指定）。
FROM mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

# OS のパッケージを修正版にする（scvelo0.3.4-4・fastq と同じ。docs/architecture.md 12節の7）。
USER root
RUN apt-get update \
    && apt-get upgrade --yes --no-install-recommends \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER

# conda の環境は env.lock から入れる（fastq と同じ形）。/tmp は HealthOmics でマウントにより上書きされるため、環境定義は /opt に置く。
COPY --chown=$MAMBA_USER:$MAMBA_USER containers/seuratobject/env.yaml containers/seuratobject/env.lock /opt/seuratobject/
RUN micromamba install --yes --name base --file /opt/seuratobject/env.lock \
    && micromamba clean --all --yes \
    && rm -rf /opt/conda/pkgs/*

ENV PATH=/opt/conda/bin:$PATH

ARG REVISION
RUN test -n "$REVISION" || { echo "REVISION（Git のコミット）が渡されていません。scripts/build_push.sh でビルドしてください" >&2; exit 1; }
ENV RNAVELOCITY_REVISION=$REVISION

LABEL org.opencontainers.image.title="seuratobject" \
      org.opencontainers.image.description="R / SeuratObject / pigz（RNAVelocity-experiments の本番：Seurat の rds からラベルを取り出す）" \
      org.opencontainers.image.revision=$REVISION
