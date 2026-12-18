#!/usr/bin/env bash
# WDL ワークフローを zip にまとめて HealthOmics に登録する（docs/architecture.md 1節・6節）。
#
# 使い方
#   scripts/register_workflow.sh <ワークフロー名>
#
# 登録する版は config/workflows.yaml の version（run は常にこの版で行い、既定の版は使わない。11節）。
#   - 未登録なら、ワークフローを作り（このとき既定の版もできる）、続けて version の版を足す。
#   - 登録済みなら、version の版を足す。その版が既にあれば止める（登録済みの版の中身は変えられない）。
#   WDL を変えたら、config/workflows.yaml の version を上げてから実行する。
# <ワークフロー名> は workflows/ の下のディレクトリ名（velocity_batch、velocity_downstream など）。
# HealthOmics での名前は rnavelocity-<ワークフロー名>。エンジンは WDL（WDL_LENIENT は使わない。8節の5）。
# import で使う共通部分も入るように、workflows/ の下の *.wdl を（smoketest を除いて）まとめて zip にし、
# main は <ワークフロー名>/main.wdl にする。
# 登録後、状態が ACTIVE になるまで待つ。ワークフロー ID などの記録は local/workflows/ に置く（Git 管理外）。
# AWS の値は config/aws.env から読む。
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
AWS_ENV="$REPO_ROOT/config/aws.env"
WF_ROOT="$REPO_ROOT/workflows"
LOCAL_DIR="$REPO_ROOT/local/workflows"

die() { echo "エラー: $*" >&2; exit 1; }

[[ $# -ge 1 ]] || die "ワークフロー名を指定してください（例：scripts/register_workflow.sh velocity_batch）"
NAME="$1"
shift
[[ $# -eq 0 ]] || die "不明な引数です: $*（版は config/workflows.yaml の version で指定します）"
[[ -f "$WF_ROOT/$NAME/main.wdl" ]] || die "workflows/$NAME/main.wdl がありません"
[[ "$NAME" != "smoketest" ]] || die "smoketest は対象外です"
OMICS_NAME="rnavelocity-$NAME"

# config/workflows.yaml から登録する版を読む（1ワークフロー = 1ブロックの簡易な読み方。start_run.sh と同じ）
WORKFLOWS_YAML="$REPO_ROOT/config/workflows.yaml"
[[ -f "$WORKFLOWS_YAML" ]] || die "config/workflows.yaml がありません"
VERSION_NAME="$(awk -v name="$NAME" '
  /^  [A-Za-z0-9_]+:[[:space:]]*$/ { cur = $1; sub(/:$/, "", cur); next }
  cur == name && /^    version:/ { v = $0; sub(/^    version:[[:space:]]*/, "", v); gsub(/["'"'"']/, "", v); print v; exit }
' "$WORKFLOWS_YAML")"
[[ -n "$VERSION_NAME" ]] || die "config/workflows.yaml に ${NAME} の version がありません（ブロックを足してください）"

[[ -f "$AWS_ENV" ]] || die "config/aws.env がありません（config/aws.env.example をコピーして値を入れてください）"
set -a
# shellcheck disable=SC1090
source "$AWS_ENV"
set +a
for v in AWS_PROFILE AWS_REGION RESOURCE_TAG_KEY RESOURCE_TAG_VALUE; do
  [[ -n "${!v:-}" && "${!v}" != \<* ]] || die "config/aws.env の $v が未設定です"
done
AWS=(aws --profile "$AWS_PROFILE" --region "$AWS_REGION")
TAGS="${RESOURCE_TAG_KEY}=${RESOURCE_TAG_VALUE},Workflow=${NAME}"

# 1. zip にまとめる（workflows/ を最上位にした相対パス。import "../common/structs.wdl" がそのまま解決できる）
mkdir -p "$LOCAL_DIR"
ZIP="$LOCAL_DIR/$NAME.zip"
rm -f "$ZIP"
(
  cd "$WF_ROOT"
  find . -name '*.wdl' -not -path './smoketest/*' | sed 's|^\./||' | sort | zip -q -X "$ZIP" -@
)
echo "== zip: ${ZIP#"$REPO_ROOT/"}"
unzip -Z1 "$ZIP" | sed 's/^/  /'

# 2. 登録（未登録ならワークフローを作る）と版の追加
# 状態が ACTIVE などになるまで待つ（最大10分）。$1 以降は状態を調べるコマンド
wait_active() {
  local st=""
  for _ in $(seq 1 60); do
    st="$("$@" --query status --output text)"
    case "$st" in
      ACTIVE|FAILED|INACTIVE|DELETED) break ;;
    esac
    sleep 10
  done
  echo "$st"
}

WF_ID="$("${AWS[@]}" omics list-workflows --type PRIVATE --name "$OMICS_NAME" \
  --query "items[?name=='${OMICS_NAME}'].id | [0]" --output text)"
[[ "$WF_ID" == "None" ]] && WF_ID=""

if [[ -n "$WF_ID" ]]; then
  if "${AWS[@]}" omics get-workflow-version --workflow-id "$WF_ID" --version-name "$VERSION_NAME" >/dev/null 2>&1; then
    die "${OMICS_NAME} の版 ${VERSION_NAME} は登録済みです。WDL を変えたなら config/workflows.yaml の version を上げてください"
  fi
else
  echo "== 登録: ${OMICS_NAME}（engine WDL、main ${NAME}/main.wdl。既定の版は使わない）"
  WF_ID="$("${AWS[@]}" omics create-workflow \
    --name "$OMICS_NAME" \
    --engine WDL \
    --main "$NAME/main.wdl" \
    --definition-zip "fileb://$ZIP" \
    --tags "$TAGS" \
    --query id --output text)"
  STATUS="$(wait_active "${AWS[@]}" omics get-workflow --id "$WF_ID")"
  "${AWS[@]}" omics get-workflow --id "$WF_ID" --output json > "$LOCAL_DIR/$NAME.json"
  if [[ "$STATUS" != "ACTIVE" ]]; then
    "${AWS[@]}" omics get-workflow --id "$WF_ID" --query statusMessage --output text >&2
    die "${OMICS_NAME} の登録が ACTIVE になりませんでした（${STATUS}）"
  fi
fi

echo "== 版の追加: ${OMICS_NAME} / ${VERSION_NAME}"
"${AWS[@]}" omics create-workflow-version \
  --workflow-id "$WF_ID" \
  --version-name "$VERSION_NAME" \
  --engine WDL \
  --main "$NAME/main.wdl" \
  --definition-zip "fileb://$ZIP" \
  --tags "$TAGS" >/dev/null
STATUS_CMD=("${AWS[@]}" omics get-workflow-version --workflow-id "$WF_ID" --version-name "$VERSION_NAME")
STATUS="$(wait_active "${STATUS_CMD[@]}")"
"${STATUS_CMD[@]}" --output json > "$LOCAL_DIR/$NAME.$VERSION_NAME.json"
echo "状態: $STATUS"
if [[ "$STATUS" != "ACTIVE" ]]; then
  "${STATUS_CMD[@]}" --query statusMessage --output text >&2
  die "${OMICS_NAME} の版 ${VERSION_NAME} が ACTIVE になりませんでした（${STATUS}）"
fi
echo "入力（HealthOmics が WDL から作ったパラメータの定義）:"
"${STATUS_CMD[@]}" --query parameterTemplate --output json
echo "完了: ${OMICS_NAME} の版 ${VERSION_NAME}（記録は local/workflows/ に保存）"
