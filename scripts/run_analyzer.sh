#!/usr/bin/env bash
# 公式の Run Analyzer（aws-healthomics-tools）で、run のタスクごとの資源の推奨値と概算の料金を CSV に出す
# （docs/architecture.md 6節・8節の11）。資源（CPU・メモリ）の割り当ての見直しに使う。
#
# 使い方
#   scripts/run_analyzer.sh <run ID> [<run ID> ...]
#
# 出力：local/runs/<run ID>/run_analyzer/run_<run ID>.csv（Git 管理外。同じタスクが複数ある run〔scatter〕では、ツールがタスク名ごとにまとめた *.batch.csv も作る）
# 動かし方：Mac にパッケージを入れないため、一時的なコンテナ（python の slim イメージ。版とダイジェストで固定）に
#   PyPI の aws-healthomics-tools（版を固定）を入れて実行する。コンテナは実行のたびに作り、終わったら消す（--rm）。
# 認証：aws configure export-credentials で得た一時的な値を、このスクリプトの中だけで export し、
#   docker run -e AWS_ACCESS_KEY_ID -e AWS_SECRET_ACCESS_KEY -e AWS_SESSION_TOKEN -e AWS_REGION -e AWS_DEFAULT_REGION
#   （値を書かずに引き継ぐ）で渡す。
#   ~/.aws はコンテナに渡さない。値はファイルにもログにも書かない（set -x を使わない）。
# AWS の値（AWS_PROFILE、AWS_REGION）は config/aws.env から読む。SSO が切れていれば aws sso login が要る。
# 必要なもの：bash、AWS CLI v2、Docker
set -euo pipefail

# ツールとベースイメージの版（変えるときはここを直してコミットする）
TOOLS_VERSION="0.15.0"
BASE_IMAGE="python:3.12.12-slim-trixie@sha256:f3fa41d74a768c2fce8016b98c191ae8c1bacd8f1152870a3f9f87d350920b7c"

REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
AWS_ENV="$REPO_ROOT/config/aws.env"

die() { echo "エラー: $*" >&2; exit 1; }

[[ $# -ge 1 ]] || die "使い方: scripts/run_analyzer.sh <run ID> [<run ID> ...]"
for id in "$@"; do
  [[ "$id" =~ ^[0-9]+$ ]] || die "run ID は数字です: ${id}"
done

[[ -f "$AWS_ENV" ]] || die "config/aws.env がありません（config/aws.env.example をコピーして値を入れてください）"
set -a
# shellcheck disable=SC1090
source "$AWS_ENV"
set +a
for v in AWS_PROFILE AWS_REGION; do
  [[ -n "${!v:-}" && "${!v}" != \<* ]] || die "config/aws.env の $v が未設定です"
done

# 一時的な認証情報（値は表示しない）。export-credentials の出力は export 文なので、eval で取り込む
creds="$(aws configure export-credentials --profile "$AWS_PROFILE" --format env)" \
  || die "認証情報を取れません（aws sso login --profile ${AWS_PROFILE} が必要かもしれません）"
eval "$creds"
unset creds
[[ -n "${AWS_ACCESS_KEY_ID:-}" && -n "${AWS_SECRET_ACCESS_KEY:-}" ]] || die "認証情報を取れませんでした"
# boto3 は AWS_DEFAULT_REGION を読む（AWS_REGION だけでは「You must specify a region」で止まった。2026-11-16）
export AWS_REGION AWS_DEFAULT_REGION="$AWS_REGION"

for id in "$@"; do
  out="$REPO_ROOT/local/runs/$id/run_analyzer"
  mkdir -p "$out"
  echo "== Run Analyzer: run ${id}（aws-healthomics-tools ${TOOLS_VERSION}） → ${out#"$REPO_ROOT/"}/"
  docker run --rm --platform linux/amd64 \
    -e AWS_ACCESS_KEY_ID -e AWS_SECRET_ACCESS_KEY -e AWS_SESSION_TOKEN -e AWS_REGION -e AWS_DEFAULT_REGION \
    -v "$out":/out -w /out \
    "$BASE_IMAGE" \
    sh -c "pip install --quiet --disable-pip-version-check --root-user-action=ignore aws-healthomics-tools==${TOOLS_VERSION} \
      && aws-healthomics-tools run_analyzer ${id} -o /out/run_${id}.csv"
  ls -1 "$out"
done
