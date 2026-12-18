# report イメージ：報告書（docs/report/report.md）から PDF と Word（.docx）を作る（scripts/build_report.sh。containers/report/README.md）。
# 中身：pandoc、WeasyPrint（HTML → PDF）、poppler（pdfinfo・pdftoppm。出来上がりの確認用）、python-docx（Word の書式の調整・確認用）、
#   日本語のフォント Noto Sans CJK JP・Noto Serif CJK JP（Debian の fonts-noto-cjk）。
#   報告書の概要図（scripts/report/fig_overview.py）を描く matplotlib（pandoc3.14-2 から）。
# Mac の上で docker run して使う（HealthOmics では使わないので ECR には push しない。scripts/build_push.sh report --build-only でビルドする）。
# ビルドのコンテキストはリポジトリ直下（.dockerignore で使うもの以外を除く）。REVISION（Git のコミット）は build_push.sh が渡す。
# ベースイメージは他のイメージと同じもの（タグとダイジェストの両方で指定）。
FROM mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

# OS のパッケージを修正版にし、日本語のフォントを版を指定して入れる（Debian 13 trixie の版）
USER root
RUN apt-get update \
    && apt-get upgrade --yes --no-install-recommends \
    && apt-get install --yes --no-install-recommends fonts-noto-cjk=1:20240730+repack1-1 \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER

# conda の環境は env.lock から入れる（他のイメージと同じ形）
COPY --chown=$MAMBA_USER:$MAMBA_USER containers/report/env.yaml containers/report/env.lock /opt/report/
RUN micromamba install --yes --name base --file /opt/report/env.lock \
    && micromamba clean --all --yes \
    && rm -rf /opt/conda/pkgs/*

ENV PATH=/opt/conda/bin:$PATH
# conda の fontconfig（WeasyPrint が使う）に /usr/share/fonts の Noto CJK を見せる。見つからなければビルドを止める
RUN fc-cache -f && fc-list :lang=ja family | grep -q 'Noto Sans CJK JP' && fc-list :lang=ja family | grep -q 'Noto Serif CJK JP'

ARG REVISION
RUN test -n "$REVISION" || { echo "REVISION（Git のコミット）が渡されていません。scripts/build_push.sh でビルドしてください" >&2; exit 1; }
ENV RNAVELOCITY_REVISION=$REVISION

LABEL org.opencontainers.image.title="report" \
      org.opencontainers.image.description="pandoc / WeasyPrint / Noto CJK（RNAVelocity-experiments の報告書の PDF・Word を作る）" \
      org.opencontainers.image.revision=$REVISION
