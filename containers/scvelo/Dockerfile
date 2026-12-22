# scvelo イメージ：A の下流解析と、B の to_anndata・compare_published 用（docs/architecture.md 5節）
# ビルドは scripts/build_push.sh から行う（linux/amd64 固定）。
# ビルドのコンテキストはリポジトリ直下。.dockerignore で containers/scvelo と src 以外を除く。
# 解析コード（src/rnavelocity）を入れ、PYTHONPATH で import できるようにする。
# REVISION（Git のコミット）は build_push.sh が渡す。作業ツリーに未コミットの変更が無いときだけビルドする。
# ENTRYPOINT は書かない（HealthOmics がコマンドを上書きするため）。
# ベースイメージはタグとダイジェスト（マルチアーキのインデックス）の両方で指定する。
FROM mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

# OS のパッケージを修正版にする（ECR のスキャンで、zlib・apt に修正版のある脆弱性が出たため。docs/architecture.md 12節の7）。
# ベースイメージの apt の取得先（deb.debian.org の trixie・trixie-updates・trixie-security）から、ビルドの時点の最新版を入れる。
# 版は固定されないので、入った版は containers/scvelo/README.md に記録し、ECR のスキャンで確かめる。
USER root
RUN apt-get update \
    && apt-get upgrade --yes --no-install-recommends \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER

# /tmp は HealthOmics でマウントにより上書きされるため、環境定義は /opt に置く
# conda の環境は env.lock（版とビルドと md5 で固定した一覧）から入れる（0.3.4-4 から。docs/architecture.md 5節）。
#   env.yaml から入れると、env.yaml で固定していない依存パッケージがビルドのたびに解き直され、版が変わる
#   （0.3.4-4 を env.yaml から作ったとき、195 件のうち 32 件が変わった。2026-11-17）。env.yaml は記録として一緒に置く。
# micromamba clean --all の後も /opt/conda/pkgs の下に展開済みのパッケージ（約1.8 GB）が残っていたので、
# 同じ RUN の中で消す（docs/architecture.md 12節の8。イメージも小さくなる）
COPY --chown=$MAMBA_USER:$MAMBA_USER containers/scvelo/env.yaml containers/scvelo/env.lock /opt/scvelo/
RUN micromamba install --yes --name base --file /opt/scvelo/env.lock \
    && micromamba clean --all --yes \
    && rm -rf /opt/conda/pkgs/*

# 環境を有効化しなくても python が見つかるようにする（コマンドが上書きされても動くように）
ENV PATH=/opt/conda/bin:$PATH \
    MPLBACKEND=Agg \
    MPLCONFIGDIR=/tmp/matplotlib \
    NUMBA_CACHE_DIR=/tmp/numba_cache \
    PYTHONDONTWRITEBYTECODE=1

# 解析コード（変更が多いので最後の層に置く。直してもこの層だけが作り直される）
COPY --chown=$MAMBA_USER:$MAMBA_USER src /opt/rnavelocity/src
ARG REVISION
RUN test -n "$REVISION" || { echo "REVISION（Git のコミット）が渡されていません。scripts/build_push.sh でビルドしてください" >&2; exit 1; }
ENV PYTHONPATH=/opt/rnavelocity/src \
    RNAVELOCITY_REVISION=$REVISION

LABEL org.opencontainers.image.title="scvelo" \
      org.opencontainers.image.description="scVelo / scanpy / anndata / loompy の解析環境と解析コード src/rnavelocity（RNAVelocity-experiments）" \
      org.opencontainers.image.revision=$REVISION
