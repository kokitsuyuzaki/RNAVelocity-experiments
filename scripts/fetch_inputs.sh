#!/usr/bin/env bash
# A（下流の再現）の解析済みファイルを取得し、sha256 を記録して S3 に置く（docs/architecture.md 1節・2節）。
# HealthOmics の run はインターネットに出られないので、取得は run の外（手元の端末）で行う。
#
# 使い方
#   scripts/fetch_inputs.sh --check-only <GEO_ID>...   各ファイルのサイズを表示するだけ（ダウンロードしない）
#   scripts/fetch_inputs.sh <GEO_ID>...                サイズの確認 → 取得 → sha256 の記録 → S3 へ置く → サイズの照合
#   scripts/fetch_inputs.sh --allow-large <GEO_ID>...  1GB を超えるファイル（またはサイズ不明のファイル）があっても進める
#
# 対象：config/datasets.yaml で selected_practice: true かつ practice_mode に downstream を含むデータの、
#       files のうち mode: downstream のもの（B の FASTQ・SRA は対象外）。
# 取得先：local/inputs/<GEO_ID>/<name>（Git 管理外）
# sha256：config/datasets.yaml の files の sha256 に書き込む。既に値があれば照合し、違えば止める。
# S3：s3://$S3_BUCKET/inputs/<GEO_ID>/<name>（S3_BUCKET などの AWS の値は config/aws.env から読む）
# 必要なもの：bash 3.2 以上、curl、shasum、aws CLI v2
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DATASETS_YAML="$REPO_ROOT/config/datasets.yaml"
AWS_ENV="$REPO_ROOT/config/aws.env"
LOCAL_ROOT="$REPO_ROOT/local/inputs"
LARGE_BYTES=$((1024 * 1024 * 1024))  # 1GiB

die() { echo "エラー: $*" >&2; exit 1; }

CHECK_ONLY=0
ALLOW_LARGE=0
GEO_IDS=()
for a in "$@"; do
  case "$a" in
    --check-only) CHECK_ONLY=1 ;;
    --allow-large) ALLOW_LARGE=1 ;;
    GSE[0-9]*) GEO_IDS+=("$a") ;;
    *) die "不明な引数です: $a" ;;
  esac
done
[[ ${#GEO_IDS[@]} -ge 1 ]] || die "GEO ID を指定してください（例：scripts/fetch_inputs.sh GSE95315）"

# --- datasets.yaml を読む（PyYAML を手元に入れないため、決まった字下げを前提に awk で読む） ---

# <GEO_ID> のブロック（"  - geo_id: <GEO_ID>" から次の "  - geo_id:" の手前まで）を出す
dataset_block() {
  awk -v gid="$1" '
    /^  - geo_id:/ { in_block = ($3 == gid) }
    in_block { print }
  ' "$DATASETS_YAML"
}

# ブロック直下（4字下げ）のキーの値を出す
block_get() {
  awk -v key="$1" '
    $0 ~ "^    " key ":" { sub(/^[^:]*:[[:space:]]*/, ""); sub(/[[:space:]]+#.*$/, ""); print; exit }
  '
}

# files の各要素を「name<TAB>url<TAB>mode」で出す
block_files() {
  awk '
    function flush() { if (name != "") print name "\t" url "\t" mode; name = url = mode = "" }
    /^    files:/ { in_files = 1; next }
    in_files && /^    [^ ]/ { flush(); in_files = 0 }
    !in_files { next }
    /^      - name:/ { flush(); name = $3; next }
    /^        url:/  { url = $2; next }
    /^        mode:/ { mode = $2; next }
    END { flush() }
  '
}

# datasets.yaml の <GEO_ID> / <name> の sha256 を書き換える（他の行は変えない）
write_sha256() {
  local gid="$1" name="$2" sha="$3" tmp
  tmp="$(mktemp "$DATASETS_YAML.XXXXXX")"
  awk -v gid="$gid" -v name="$name" -v sha="$sha" '
    /^  - geo_id:/ { in_block = ($3 == gid) }
    in_block && /^      - name:/ { target = ($3 == name) }
    in_block && target && /^        sha256:/ { sub(/sha256:.*/, "sha256: " sha); target = 0; done++ }
    { print }
    END { if (done != 1) exit 3 }
  ' "$DATASETS_YAML" > "$tmp" || { rm -f "$tmp"; die "$gid / $name の sha256 の行が見つかりません"; }
  mv "$tmp" "$DATASETS_YAML"
}

# 現在の sha256 の値（null または64桁）を出す
read_sha256() {
  awk -v gid="$1" -v name="$2" '
    /^  - geo_id:/ { in_block = ($3 == gid) }
    in_block && /^      - name:/ { target = ($3 == name) }
    in_block && target && /^        sha256:/ { print $2; exit }
  ' "$DATASETS_YAML"
}

# リダイレクトをたどった最終応答の Content-Length（不明なら空）
remote_size() {
  curl -sSIL --retry 3 "$1" | tr -d '\r' \
    | awk 'tolower($1) == "content-length:" { n = $2 } /^HTTP\// { n = "" } END { print n }'
}

local_size() { stat -f %z "$1"; }

human() { awk -v b="$1" 'BEGIN { split("B KB MB GB TB", u); i = 1; while (b >= 1024 && i < 5) { b /= 1024; i++ } printf "%.1f %s", b, u[i] }'; }

# --- 1. 対象ファイルの一覧とサイズ ---

LIST="$(mktemp)"
trap 'rm -f "$LIST"' EXIT
for gid in "${GEO_IDS[@]}"; do
  block="$(dataset_block "$gid")"
  [[ -n "$block" ]] || die "$gid は config/datasets.yaml にありません"
  [[ "$(block_get selected_practice <<<"$block")" == "true" ]] || die "$gid は selected_practice: true ではありません"
  [[ "$(block_get practice_mode <<<"$block")" == *downstream* ]] || die "$gid の practice_mode に downstream がありません"
  n=0
  while IFS=$'\t' read -r name url mode; do
    [[ -n "$mode" ]] || die "$gid / $name に mode がありません"
    [[ "$mode" == "downstream" ]] || continue
    [[ -n "$url" ]] || die "$gid / $name に url がありません"
    printf '%s\t%s\t%s\t%s\n' "$gid" "$name" "$url" "$(remote_size "$url")" >> "$LIST"
    n=$((n + 1))
  done < <(block_files <<<"$block")
  [[ $n -ge 1 ]] || die "$gid に mode: downstream のファイルがありません"
done

echo "== 対象ファイルとサイズ（入手先の Content-Length）"
need_confirm=0
while IFS=$'\t' read -r gid name url size; do
  if [[ -z "$size" ]]; then
    echo "  $gid  $name  サイズ不明（要確認）"
    need_confirm=1
  else
    flag=""
    if [[ $size -gt $LARGE_BYTES ]]; then flag="  ← 1GB 超（要確認）"; need_confirm=1; fi
    echo "  $gid  $name  $size bytes（$(human "$size")）$flag"
  fi
done < "$LIST"

if [[ $CHECK_ONLY -eq 1 ]]; then
  echo "--check-only のためダウンロードしません"
  exit 0
fi
if [[ $need_confirm -eq 1 && $ALLOW_LARGE -eq 0 ]]; then
  die "1GB を超える、またはサイズ不明のファイルがあります。確認のうえ --allow-large を付けて実行してください"
fi

# --- 2. AWS の値を読む ---

[[ -f "$AWS_ENV" ]] || die "config/aws.env がありません（config/aws.env.example をコピーして値を入れてください）"
set -a
# shellcheck disable=SC1090
source "$AWS_ENV"
set +a
for v in AWS_PROFILE AWS_REGION S3_BUCKET; do
  [[ -n "${!v:-}" && "${!v}" != \<* ]] || die "config/aws.env の $v が未設定です"
done
AWS=(aws --profile "$AWS_PROFILE" --region "$AWS_REGION")

# --- 3. 取得 → sha256 → S3 → サイズの照合 ---

while IFS=$'\t' read -r gid name url size; do
  dir="$LOCAL_ROOT/$gid"
  dest="$dir/$name"
  key="inputs/$gid/$name"
  mkdir -p "$dir"
  echo "== $gid / $name"

  if [[ -f "$dest" && -n "$size" && "$(local_size "$dest")" == "$size" ]]; then
    echo "  取得済み（サイズ一致）のため再取得しません"
  else
    curl -fL --retry 3 --silent --show-error -o "$dest.part" "$url"
    mv "$dest.part" "$dest"
  fi
  lsize="$(local_size "$dest")"
  if [[ -n "$size" && "$lsize" != "$size" ]]; then
    die "$name のサイズが入手先と違います（手元 $lsize / 入手先 ${size}）"
  fi

  sha="$(shasum -a 256 "$dest" | awk '{ print $1 }')"
  old="$(read_sha256 "$gid" "$name")"
  if [[ "$old" == "null" || -z "$old" ]]; then
    write_sha256 "$gid" "$name" "$sha"
    echo "  sha256: ${sha}（datasets.yaml に記録）"
  elif [[ "$old" == "$sha" ]]; then
    echo "  sha256: ${sha}（datasets.yaml の値と一致）"
  else
    die "$name の sha256 が datasets.yaml の値と違います（記録 $old / 今回 ${sha}）"
  fi

  "${AWS[@]}" s3 cp --only-show-errors "$dest" "s3://$S3_BUCKET/$key"
  ssize="$("${AWS[@]}" s3api head-object --bucket "$S3_BUCKET" --key "$key" --query ContentLength --output text)"
  [[ "$ssize" == "$lsize" ]] || die "$key のサイズが一致しません（手元 $lsize / S3 ${ssize}）"
  echo "  S3: inputs/$gid/$name  $ssize bytes（手元と一致）"
done < "$LIST"

echo "完了"
