#!/usr/bin/env bash
# HealthOmics の run を開始する（docs/architecture.md 6節）。
#
# 使い方
#   scripts/start_run.sh <ワークフロー名> <入力JSON> [--cache | --cache-id <ID>] [--cache-behavior <動き>] [--label <名前の一部>] [--yes]
#
# <ワークフロー名> は workflows/ の下のディレクトリ名。HealthOmics の rnavelocity-<ワークフロー名> の ID を
#   list-workflows で引く（ID はコミットしない）。
# 使う版は config/workflows.yaml の version で、必ず --workflow-version-name で明示する（既定の版は使わない）。
#   版が未登録か ACTIVE でなければ止める。
# <入力JSON> は scripts/make_run_inputs.py が作ったもの（コンテナの URI を含む。local/ の下に置く）。
# 開始前に、入力 JSON 内の S3 のファイルがあることとサイズを表示し、確認を求める（料金がかかるため）。--yes で省略する。
# start-run には --storage-type DYNAMIC、--output-uri s3://$S3_BUCKET/healthomics-runs/、--log-level ALL、
#   タグ（Project など）、run 名（<ワークフロー名>-<ラベル>-<日時>）を付ける。
# run キャッシュ（docs/architecture.md 8節の9）は、指定したときだけ使う。
#   --cache            config/aws.env の OMICS_RUN_CACHE_ID のキャッシュを使う
#   --cache-id <ID>    指定した ID のキャッシュを使う
#   --cache-behavior   CACHE_ALWAYS か CACHE_ON_FAILURE。この run だけキャッシュの既定の動きを上書きする
#                      （省略するとキャッシュ作成時の既定。本案件のキャッシュは CACHE_ALWAYS）
#   開始前に、キャッシュが ACTIVE であることと、使う動きを表示する。
# 入力 JSON に container_<名前>_digest があれば（値は置き換え記号）、container_<名前> のタグのダイジェストを
#   ECR から引いて入れた JSON（<入力JSON>.resolved.json。local/ の下）で start-run する。run_info.json に記録するため。
# <入力JSON の .json を除いた名前>.uploads.tsv（make_run_inputs.py が作る。解析条件のファイル）があれば、
#   そこに書かれたファイルを S3（s3://$S3_BUCKET/run-inputs/...）に置いてから start-run する。
#   - 開始前の表示に、置くファイルと場所を出す。置くのは確認で y の後だけ（n なら何も置かない）。
#   - 名前は中身の sha256 の先頭12桁なので、同じ条件なら同じ URI になる（run キャッシュが当たる）。
#   - 手元のファイルの sha256 が一覧と違えば止める。S3 に同じキーが既にあれば置き直さない
#     （メタデータの sha256 を比べ、違えば止める）。置くときも上書きしない（put-object --if-none-match "*"）。
# run ID と開始時の応答は local/runs/<run ID>/ に保存する（Git 管理外）。AWS の値は config/aws.env から読む。
# 開始前の表示には、タスクごとの vCPU・メモリ・打ち切り時間（omicsTimeout）とインスタンスの見込みも出す（scripts/wdl_resources.py）。
# 必要なもの：bash、AWS CLI v2、python3（標準ライブラリのみ。入力 JSON と WDL を読むため）、shasum
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
AWS_ENV="$REPO_ROOT/config/aws.env"
RUNS_DIR="$REPO_ROOT/local/runs"

die() { echo "エラー: $*" >&2; exit 1; }

[[ $# -ge 2 ]] || die "使い方: scripts/start_run.sh <ワークフロー名> <入力JSON> [--cache | --cache-id <ID>] [--cache-behavior <動き>] [--label <名前の一部>] [--yes]"
NAME="$1"
INPUT_JSON="$2"
shift 2
CACHE_ID=""
USE_CONFIG_CACHE=0
CACHE_BEHAVIOR=""
LABEL=""
YES=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --cache) USE_CONFIG_CACHE=1; shift ;;
    --cache-id) [[ -n "${2:-}" ]] || die "--cache-id に ID がありません"; CACHE_ID="$2"; shift 2 ;;
    --cache-behavior) CACHE_BEHAVIOR="${2:-}"; shift 2 ;;
    --label) LABEL="${2:-}"; shift 2 ;;
    --yes) YES=1; shift ;;
    *) die "不明な引数です: $1" ;;
  esac
done
[[ -f "$INPUT_JSON" ]] || die "入力 JSON がありません: $INPUT_JSON"
[[ $USE_CONFIG_CACHE -eq 0 || -z "$CACHE_ID" ]] || die "--cache と --cache-id は同時に指定できません"
case "$CACHE_BEHAVIOR" in
  ""|CACHE_ALWAYS|CACHE_ON_FAILURE) ;;
  *) die "--cache-behavior は CACHE_ALWAYS か CACHE_ON_FAILURE です: $CACHE_BEHAVIOR" ;;
esac
OMICS_NAME="rnavelocity-$NAME"

# config/workflows.yaml から使う版を読む（1ワークフロー = 1ブロックの簡易な読み方）
WORKFLOWS_YAML="$REPO_ROOT/config/workflows.yaml"
[[ -f "$WORKFLOWS_YAML" ]] || die "config/workflows.yaml がありません"
VERSION="$(awk -v name="$NAME" '
  /^  [A-Za-z0-9_]+:[[:space:]]*$/ { cur = $1; sub(/:$/, "", cur); next }
  cur == name && /^    version:/ { v = $0; sub(/^    version:[[:space:]]*/, "", v); gsub(/["'"'"']/, "", v); print v; exit }
' "$WORKFLOWS_YAML")"
[[ -n "$VERSION" ]] || die "config/workflows.yaml に ${NAME} の version がありません"

[[ -f "$AWS_ENV" ]] || die "config/aws.env がありません（config/aws.env.example をコピーして値を入れてください）"
set -a
# shellcheck disable=SC1090
source "$AWS_ENV"
set +a
for v in AWS_PROFILE AWS_REGION S3_BUCKET OMICS_ROLE_ARN RESOURCE_TAG_KEY RESOURCE_TAG_VALUE; do
  [[ -n "${!v:-}" && "${!v}" != \<* ]] || die "config/aws.env の $v が未設定です"
done
AWS=(aws --profile "$AWS_PROFILE" --region "$AWS_REGION")
if [[ $USE_CONFIG_CACHE -eq 1 ]]; then
  [[ -n "${OMICS_RUN_CACHE_ID:-}" && "$OMICS_RUN_CACHE_ID" != \<* ]] \
    || die "config/aws.env の OMICS_RUN_CACHE_ID が未設定です"
  CACHE_ID="$OMICS_RUN_CACHE_ID"
fi
[[ -z "$CACHE_BEHAVIOR" || -n "$CACHE_ID" ]] || die "--cache-behavior は --cache か --cache-id と一緒に指定してください"

# 1. ワークフロー ID を引く
WF_ID="$("${AWS[@]}" omics list-workflows --type PRIVATE --name "$OMICS_NAME" \
  --query "items[?name=='${OMICS_NAME}'].id | [0]" --output text)"
[[ -n "$WF_ID" && "$WF_ID" != "None" ]] || die "$OMICS_NAME が登録されていません（scripts/register_workflow.sh ${NAME}）"
VSTATUS="$("${AWS[@]}" omics get-workflow-version --workflow-id "$WF_ID" --version-name "$VERSION" \
  --query status --output text 2>/dev/null)" \
  || die "${OMICS_NAME} の版 ${VERSION} が登録されていません（scripts/register_workflow.sh ${NAME}）"
[[ "$VSTATUS" == "ACTIVE" ]] || die "${OMICS_NAME} の版 ${VERSION} が ACTIVE ではありません（${VSTATUS}）"

# 2. run キャッシュの確認（使う場合）
CACHE_DESC="使わない"
if [[ -n "$CACHE_ID" ]]; then
  CINFO="$("${AWS[@]}" omics get-run-cache --id "$CACHE_ID" --query '[status, cacheBehavior]' --output text 2>/dev/null)" \
    || die "run キャッシュ ${CACHE_ID} が見つかりません"
  read -r CSTATUS CDEFAULT <<<"$CINFO"
  [[ "$CSTATUS" == "ACTIVE" ]] || die "run キャッシュ ${CACHE_ID} が ACTIVE ではありません（${CSTATUS}）"
  if [[ -n "$CACHE_BEHAVIOR" ]]; then
    CACHE_DESC="ID ${CACHE_ID}、${CACHE_BEHAVIOR}（この run だけ上書き。既定は ${CDEFAULT}）"
  else
    CACHE_DESC="ID ${CACHE_ID}、${CDEFAULT}（キャッシュの既定）"
  fi
fi

# 3. 入力 JSON の確認（コンテナの URI と、S3 のファイル）
read_json() {
  python3 -I -c '
import json, sys
d = json.load(open(sys.argv[1]))
mode = sys.argv[2]
def walk(x):
    if isinstance(x, dict):
        for v in x.values(): yield from walk(v)
    elif isinstance(x, list):
        for v in x: yield from walk(v)
    elif isinstance(x, str):
        yield x
if mode == "containers":
    for k, v in d.items():
        if k.startswith("container_") and not k.endswith("_digest"): print(f"{k}\t{v}")
elif mode == "digest_keys":
    for k in d:
        if k.startswith("container_") and k.endswith("_digest"): print(k)
elif mode == "s3":
    for s in walk(d):
        if s.startswith("s3://"): print(s)
elif mode == "label":
    ds = d.get("datasets") or ([d["spec"]] if "spec" in d else []) or ([d] if "geo_id" in d else [])
    ids = [x["geo_id"] for x in ds]
    print(ids[0] if len(ids) == 1 else f"{len(ids)}datasets")
' "$INPUT_JSON" "$1"
}

CONTAINERS="$(read_json containers)"
[[ -n "$CONTAINERS" ]] || die "入力 JSON に container_* がありません（scripts/make_run_inputs.py で作ってください）"

# コンテナのダイジェストを ECR から引いて、container_<名前>_digest に入れる
DIGEST_KEYS="$(read_json digest_keys)"
DIGESTS=()
while read -r dkey; do
  [[ -n "$dkey" ]] || continue
  ckey="${dkey%_digest}"
  uri="$(awk -F'\t' -v k="$ckey" '$1 == k { print $2 }' <<<"$CONTAINERS")"
  [[ -n "$uri" ]] || die "${dkey} に対応する ${ckey} がありません"
  repo_tag="${uri#*/}"
  [[ "$repo_tag" == *:* && "$repo_tag" != *@* ]] || die "${ckey} はタグ付きの URI にしてください: ${uri##*/}"
  digest="$("${AWS[@]}" ecr describe-images --repository-name "${repo_tag%%:*}" --image-ids "imageTag=${repo_tag##*:}" \
    --query 'imageDetails[0].imageDigest' --output text 2>/dev/null)" \
    || die "ECR に ${repo_tag} がありません"
  [[ "$digest" == sha256:* ]] || die "${repo_tag} のダイジェストを取れません（${digest}）"
  DIGESTS+=("${dkey}=${digest}")
done <<<"$DIGEST_KEYS"
RUN_INPUT_JSON="$INPUT_JSON"
if [[ ${#DIGESTS[@]} -gt 0 ]]; then
  RUN_INPUT_JSON="${INPUT_JSON%.json}.resolved.json"
  python3 -I -c '
import json, sys
src, dst, *pairs = sys.argv[1:]
d = json.load(open(src))
for p in pairs:
    k, v = p.split("=", 1)
    d[k] = v
json.dump(d, open(dst, "w"), ensure_ascii=False, indent=2)
' "$INPUT_JSON" "$RUN_INPUT_JSON" "${DIGESTS[@]}"
fi

# 解析条件のファイル（S3 に置くもの）を確かめる。置くのは確認の後
UPLOADS_TSV="${INPUT_JSON%.json}.uploads.tsv"
UP_LOCAL=()
UP_KEY=()
UP_SHA=()
UP_TODO=()
UP_KEYS_LIST=""
if [[ -f "$UPLOADS_TSV" ]]; then
  while IFS=$'\t' read -r lpath key sha; do
    [[ -n "$lpath" ]] || continue
    [[ "$key" == run-inputs/* ]] || die "uploads.tsv の S3 のキーは run-inputs/ の下にしてください: ${key}"
    [[ "${key##*/}" == "${sha:0:12}.json" ]] || die "uploads.tsv のキーの名前が sha256 の先頭12桁と合いません: ${key}"
    lfile="$REPO_ROOT/$lpath"
    [[ -f "$lfile" ]] || die "置くファイルがありません: ${lpath}（scripts/make_run_inputs.py で作り直してください）"
    actual="$(shasum -a 256 "$lfile" | awk '{print $1}')"
    [[ "$actual" == "$sha" ]] || die "${lpath} の sha256 が uploads.tsv と違います（作り直してください）"
    grep -qF "s3://$S3_BUCKET/$key" "$INPUT_JSON" || die "${key} が入力 JSON にありません（uploads.tsv と入力 JSON を作り直してください）"
    # 既にあれば、メタデータの sha256 を比べる（違えば止める。上書きしない）
    if remote="$("${AWS[@]}" s3api head-object --bucket "$S3_BUCKET" --key "$key" \
        --query 'Metadata.sha256' --output text 2>/dev/null)"; then
      [[ "$remote" == "$sha" ]] \
        || die "S3 の ${key} は既にあり、中身（メタデータの sha256）が違います。上書きしないので止めます"
      UP_TODO+=(0)
    else
      UP_TODO+=(1)
    fi
    UP_LOCAL+=("$lpath")
    UP_KEY+=("$key")
    UP_SHA+=("$sha")
    UP_KEYS_LIST="${UP_KEYS_LIST}s3://$S3_BUCKET/${key}"$'\n'
  done < "$UPLOADS_TSV"
fi

echo "== run の見込み"
echo "ワークフロー: ${OMICS_NAME}（版 ${VERSION}。config/workflows.yaml）"
echo "コンテナ:"
while IFS=$'\t' read -r key uri; do
  echo "  $key: ${uri##*/}"
done <<<"$CONTAINERS"
# bash 3.2 では空の配列を set -u で展開できないので、${配列[@]+...} の形にする
for kv in ${DIGESTS[@]+"${DIGESTS[@]}"}; do
  echo "  ${kv%%=*}: ${kv#*=}"
done
echo "入力ファイル（S3）:"
total=0
n=0
while read -r uri; do
  [[ -n "$uri" ]] || continue
  # S3 に置くファイル（解析条件）は下の「S3 に置くファイル」に出す
  if [[ -n "$UP_KEYS_LIST" ]] && grep -qxF "$uri" <<<"$UP_KEYS_LIST"; then continue; fi
  rest="${uri#s3://}"
  bucket="${rest%%/*}"
  key="${rest#*/}"
  size="$("${AWS[@]}" s3api head-object --bucket "$bucket" --key "$key" --query ContentLength --output text 2>/dev/null)" \
    || die "S3 にファイルがありません: $key"
  echo "  $key  $size bytes"
  total=$((total + size))
  n=$((n + 1))
done < <(read_json s3)
echo "  計 $n ファイル、$total bytes"
if [[ ${#UP_KEY[@]} -gt 0 ]]; then
  echo "S3 に置くファイル（解析条件。確認で y の後に置く。場所は s3://<S3_BUCKET>/ から）:"
  for i in "${!UP_KEY[@]}"; do
    if [[ ${UP_TODO[$i]} -eq 1 ]]; then state="新しく置く"; else state="既にある（同じ中身。置き直さない）"; fi
    echo "  ${UP_LOCAL[$i]} → ${UP_KEY[$i]}  $(wc -c < "$REPO_ROOT/${UP_LOCAL[$i]}" | tr -d ' ') bytes  ${state}"
  done
fi
echo "ストレージ: DYNAMIC、ログ: ALL"
echo "run キャッシュ: ${CACHE_DESC}"
echo "タスク（WDL の既定値と call での指定。インスタンスは見込みで、実際は HealthOmics が選ぶ。scripts/wdl_resources.py）:"
RES="$(python3 -I "$REPO_ROOT/scripts/wdl_resources.py" "$REPO_ROOT/workflows/$NAME/main.wdl")" \
  || die "workflows/${NAME}/main.wdl からタスクの資源を読めませんでした"
printf '  %-36s %5s  %-8s  %-10s  %s\n' "call" "vCPU" "メモリ" "打ち切り" "インスタンスの見込み"
while IFS=$'\t' read -r rcall _rtask rcpu rmem rtimeout rinst; do
  printf '  %-36s %5s  %-8s  %-10s  %s\n' "$rcall" "$rcpu" "$rmem" "$rtimeout" "$rinst"
done <<<"$RES"

if [[ $YES -eq 0 ]]; then
  read -r -p "料金がかかります。run を開始しますか？ [y/N] " ans
  [[ "$ans" == "y" || "$ans" == "Y" ]] || die "中止しました"
fi

# 4. 解析条件のファイルを S3 に置く（確認の後だけ。既にあるものは置き直さず、上書きもしない）
for i in ${UP_KEY[@]+"${!UP_KEY[@]}"}; do
  [[ ${UP_TODO[$i]} -eq 1 ]] || continue
  "${AWS[@]}" s3api put-object --bucket "$S3_BUCKET" --key "${UP_KEY[$i]}" --body "$REPO_ROOT/${UP_LOCAL[$i]}" \
    --content-type application/json --metadata "sha256=${UP_SHA[$i]}" --checksum-algorithm SHA256 \
    --if-none-match '*' --output text >/dev/null \
    || die "S3 に置けませんでした: ${UP_KEY[$i]}（同じキーが先にできた場合も、上書きしないので止めます）"
  got="$("${AWS[@]}" s3api head-object --bucket "$S3_BUCKET" --key "${UP_KEY[$i]}" --query 'Metadata.sha256' --output text)"
  [[ "$got" == "${UP_SHA[$i]}" ]] || die "置いたファイルの sha256 が合いません: ${UP_KEY[$i]}"
  echo "置きました: ${UP_KEY[$i]}"
done

# 5. start-run
[[ -n "$LABEL" ]] || LABEL="$(read_json label)"
RUN_NAME="${NAME}-${LABEL}-$(date +%Y%m%d-%H%M%S)"
ARGS=(
  --workflow-id "$WF_ID"
  --workflow-type PRIVATE
  --role-arn "$OMICS_ROLE_ARN"
  --name "$RUN_NAME"
  --parameters "file://$RUN_INPUT_JSON"
  --storage-type DYNAMIC
  --output-uri "s3://$S3_BUCKET/healthomics-runs/"
  --log-level ALL
  --workflow-version-name "$VERSION"
  --tags "${RESOURCE_TAG_KEY}=${RESOURCE_TAG_VALUE},Workflow=${NAME}"
)
if [[ -n "$CACHE_ID" ]]; then
  ARGS+=(--cache-id "$CACHE_ID")
  [[ -z "$CACHE_BEHAVIOR" ]] || ARGS+=(--cache-behavior "$CACHE_BEHAVIOR")
fi

RESP="$("${AWS[@]}" omics start-run "${ARGS[@]}" --output json)"
RUN_ID="$(python3 -I -c 'import json,sys; print(json.load(sys.stdin)["id"])' <<<"$RESP")"
mkdir -p "$RUNS_DIR/$RUN_ID"
printf '%s\n' "$RESP" > "$RUNS_DIR/$RUN_ID/start_run.json"
cp "$RUN_INPUT_JSON" "$RUNS_DIR/$RUN_ID/inputs.json"
echo "開始: run 名 ${RUN_NAME}、run ID ${RUN_ID}（記録は local/runs/${RUN_ID}/）"
echo "要約: python3 scripts/collect_run.py $RUN_ID"
