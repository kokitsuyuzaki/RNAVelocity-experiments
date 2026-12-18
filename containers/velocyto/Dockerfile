# velocyto イメージ：プラナリア（GSE103633）の「論文結果の再現」専用（docs/architecture.md 5節、8節の8）
# 現行版の velocyto.py（0.17.17）で、著者のノートブックの関数とパラメータをなぞる。
# ビルドは scripts/build_push.sh から行う（linux/amd64 固定）。
# ビルドのコンテキストはリポジトリ直下。.dockerignore で containers/velocyto と src 以外を除く。
# 解析コード（src/rnavelocity）を入れ、PYTHONPATH で import できるようにする（scvelo イメージと同じ形）。
# REVISION（Git のコミット）は build_push.sh が渡す。作業ツリーに未コミットの変更が無いときだけビルドする。
# ENTRYPOINT は書かない（HealthOmics がコマンドを上書きするため）。
# ベースイメージは scvelo イメージと同じもの（タグとダイジェストの両方で指定）。
FROM mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

# /tmp は HealthOmics でマウントにより上書きされるため、環境定義は /opt に置く
COPY --chown=$MAMBA_USER:$MAMBA_USER containers/velocyto/env.yaml /opt/velocyto/env.yaml
RUN micromamba install --yes --name base --file /opt/velocyto/env.yaml \
    && micromamba clean --all --yes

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

LABEL org.opencontainers.image.title="velocyto" \
      org.opencontainers.image.description="velocyto.py 0.17.17 の解析環境（プラナリアの論文結果の再現用。RNAVelocity-experiments）" \
      org.opencontainers.image.revision=$REVISION
