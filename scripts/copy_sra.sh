#!/usr/bin/env bash
# B・本番：SRA 形式のファイルを AWS の公開データ（NCBI SRA の Open Data）から自分の S3 へ写す（docs/architecture.md 1節・2節）。
# S3→S3 のコピー（サーバー側）。データは Mac を通らない。HealthOmics の run はインターネットに出られないので、run の外で行う（8節の10）。
#
# 使い方
#   scripts/copy_sra.sh --check-only <SRR>...   コピー元の大きさと費用の見込みを表示するだけ（コピーしない）
#   scripts/copy_sra.sh <SRR>...                見込みを表示 → 確認（y）→ コピー → コピー先の大きさの照合
#   scripts/copy_sra.sh --yes <SRR>...          確認を省く
#   scripts/copy_sra.sh --record <TSV> ...      照合の後に「run・大きさ・CRC64NVME」の1行を TSV に足す（多数の run を写すとき。GSE98664 の 421 run）
#   scripts/copy_sra.sh --runs-file <ファイル> ...  run を1行に1つ書いたファイルから読む（引数の SRR に足す）
#   scripts/copy_sra.sh --submitted <バケット> <SRR>/<ファイル名>...
#                                               SRA に投稿された元のファイル（Cell Ranger の BAM など）を写す（本番 ② GSE122662。2026-12-05）。
#                                               コピー元は s3://<バケット>/<SRR>/<ファイル名>（NCBI の sra-pub-src-1 など。us-east-1。
#                                               どのバケットにあるかは aws s3 ls --no-sign-request s3://sra-pub-src-1/<SRR>/ で探す）、
#                                               コピー先は s3://$S3_BUCKET/raw/submitted/<SRR>/<ファイル名>。照合と費用の見込みは SRA と同じ
#
# コピー元：s3://sra-pub-run-odp/sra/<SRR>/<SRR>（us-east-1。Requester Pays ではない。https://registry.opendata.aws/ncbi-sra/ ）
# コピー先：s3://$S3_BUCKET/raw/sra/<SRR>/<SRR>（S3_BUCKET などの AWS の値は config/aws.env から読む）
# - コピー先に同じ大きさのものが既にあれば、コピーし直さない（照合だけ行う）。大きさが違えば止める（上書きしない）。
# - コピーでは、コピー先に CRC64NVME（ファイル全体の値、FULL_OBJECT）を付ける（--checksum-algorithm CRC64NVME）。
#   コピー元に同じ種類のチェックサムがあれば照合する（無ければ大きさだけで照合する）。
# - 照合の後、コピー先の大きさと CRC64NVME を表示する。config/datasets.yaml の files（mode: fastq）の size と
#   s3_checksum_crc64nvme に、手で書き写す（make_run_inputs.py sra_to_fastq は、s3_checksum_crc64nvme が記録済みのものだけ使う）。
# 費用の見込み（表示する。単価は 2026-11 時点の公開価格で、変わることがある）
# - 転送料：コピー元のバケットの所有者が払う見込みで、こちらにはかからない見込み（推測。未確認）。
#   かかった場合はリージョン間の転送 0.02 USD/GB。
# - 保存料：東京の S3 Standard 0.025 USD/GB・月。
# - リクエスト料：部分コピー（8 MiB ごと）の PUT が 0.0047 USD/1,000 件。わずか。
# 必要なもの：bash 3.2 以上、aws CLI v2（CRC64NVME に対応した版）
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
AWS_ENV="$REPO_ROOT/config/aws.env"
SRC_BUCKET="sra-pub-run-odp"
SRC_REGION="us-east-1"
PART_BYTES=$((8 * 1024 * 1024))  # aws s3 cp の既定の部分の大きさ
SUBMITTED=0

die() { echo "エラー: $*" >&2; exit 1; }

CHECK_ONLY=0
YES=0
RECORD=""
RUNS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --check-only) CHECK_ONLY=1 ;;
    --yes) YES=1 ;;
    --record) [[ $# -ge 2 ]] || die "--record には TSV のパスが要ります"; RECORD="$2"; shift ;;
    --submitted)
      [[ $# -ge 2 && "$2" =~ ^sra-pub-src-[0-9]+$ ]] || die "--submitted には sra-pub-src-<番号> のバケット名が要ります: ${2:-}"
      SUBMITTED=1; SRC_BUCKET="$2"; shift ;;
    [SED]RR[0-9]*/*)
      [[ "$1" =~ ^[SED]RR[0-9]+/[A-Za-z0-9._-]+$ ]] || die "<SRR>/<ファイル名> の形にしてください: $1"
      RUNS+=("$1") ;;
    --runs-file)
      [[ $# -ge 2 && -f "$2" ]] || die "--runs-file のファイルがありません: ${2:-}"
      while read -r x; do
        [[ -z "$x" ]] && continue
        [[ "$x" =~ ^[SED]RR[0-9]+$ ]] || die "--runs-file に run でない行があります: $x"
        RUNS+=("$x")
      done < "$2"
      shift ;;
    [SED]RR[0-9]*) RUNS+=("$1") ;;
    *) die "不明な引数です: $1" ;;
  esac
  shift
done
[[ ${#RUNS[@]} -ge 1 ]] || die "SRA の run を指定してください（例：scripts/copy_sra.sh SRR9201794）"
for r in "${RUNS[@]}"; do
  if [[ $SUBMITTED -eq 1 ]]; then
    [[ "$r" == */* ]] || die "--submitted では <SRR>/<ファイル名> の形で指定してください: $r"
  else
    [[ "$r" != */* ]] || die "<SRR>/<ファイル名> の形は --submitted <バケット> と一緒に使ってください: $r"
  fi
done
# コピー元・コピー先のキー（SRA：sra/<SRR>/<SRR> → raw/sra/<SRR>/<SRR>、投稿されたファイル：<SRR>/<名前> → raw/submitted/<SRR>/<名前>）
src_key() { if [[ $SUBMITTED -eq 1 ]]; then echo "$1"; else echo "sra/$1/$1"; fi; }
dst_key() { if [[ $SUBMITTED -eq 1 ]]; then echo "raw/submitted/$1"; else echo "raw/sra/$1/$1"; fi; }

[[ -f "$AWS_ENV" ]] || die "config/aws.env がありません（config/aws.env.example を写して値を入れてください）"
set -a
# shellcheck disable=SC1090
source "$AWS_ENV"
set +a
for v in AWS_PROFILE AWS_REGION S3_BUCKET; do
  val="${!v:-}"
  [[ -n "$val" && "$val" != \<* ]] || die "config/aws.env の ${v} が未設定です"
done
AWS=(aws --profile "$AWS_PROFILE")

# コピー元の大きさと CRC64NVME（無ければ None）。公開データなので署名なしで読む
src_info() {
  aws s3api head-object --no-sign-request --region "$SRC_REGION" --bucket "$SRC_BUCKET" --key "$(src_key "$1")" \
    --checksum-mode ENABLED --query '[ContentLength, ChecksumCRC64NVME]' --output text
}

# コピー先の大きさと CRC64NVME。無ければ空
dst_info() {
  "${AWS[@]}" s3api head-object --region "$AWS_REGION" --bucket "$S3_BUCKET" --key "$(dst_key "$1")" \
    --checksum-mode ENABLED --query '[ContentLength, ChecksumCRC64NVME, ChecksumType]' --output text 2>/dev/null || true
}

# --- 見込みの表示 ---
TOTAL=0
SIZES=()
SRC_CRCS=()
echo "コピー元 → コピー先"
for r in "${RUNS[@]}"; do
  info="$(src_info "$r")" || die "${r}: コピー元（s3://${SRC_BUCKET}/$(src_key "$r")）が見つかりません"
  size="${info%%[[:space:]]*}"
  crc="${info##*[[:space:]]}"
  [[ "$size" =~ ^[0-9]+$ ]] || die "${r}: コピー元の大きさを読めません（${info}）"
  SIZES+=("$size")
  SRC_CRCS+=("$crc")
  TOTAL=$((TOTAL + size))
  d="$(dst_info "$r")"
  if [[ -n "$d" ]]; then
    state="コピー先に既にある（${d}）"
  else
    state="コピー先に無い"
  fi
  printf '  s3://%s/%s → s3://%s/%s\n' "$SRC_BUCKET" "$(src_key "$r")" "$S3_BUCKET" "$(dst_key "$r")"
  printf '    大きさ %s B（%s GB）、コピー元の CRC64NVME %s、%s\n' "$size" \
    "$(awk -v b="$size" 'BEGIN { printf "%.1f", b / 1e9 }')" "$crc" "$state"
done
awk -v b="$TOTAL" -v part="$PART_BYTES" 'BEGIN {
  gb = b / 1e9
  printf "合計 %.1f GB\n", gb
  printf "費用の見込み：保存料 %.2f USD/月（0.025 USD/GB・月）、", gb * 0.025
  printf "転送料 0 USD の見込み（かかった場合 %.2f USD。0.02 USD/GB）、", gb * 0.02
  printf "リクエスト料 %.3f USD（部分 %d 件）\n", int(b / part + 1) * 0.0047 / 1000, int(b / part + 1)
}'
[[ $CHECK_ONLY -eq 0 ]] || exit 0

if [[ $YES -eq 0 ]]; then
  read -r -p "コピーしますか？ [y/N] " ans
  [[ "$ans" == "y" || "$ans" == "Y" ]] || { echo "中止しました"; exit 1; }
fi

# --- コピーと照合 ---
i=0
for r in "${RUNS[@]}"; do
  size="${SIZES[$i]}"
  src_crc="${SRC_CRCS[$i]}"
  i=$((i + 1))
  dst="s3://$S3_BUCKET/$(dst_key "$r")"
  d="$(dst_info "$r")"
  if [[ -n "$d" ]]; then
    dsize="${d%%[[:space:]]*}"
    [[ "$dsize" == "$size" ]] || die "${r}: コピー先に大きさの違うもの（${dsize} B）が既にあります。上書きしません"
    echo "${r}: コピー先に同じ大きさのものが既にあるので、コピーしません"
  else
    echo "${r}: コピー中（${size} B）"
    start=$(date +%s)
    "${AWS[@]}" s3 cp "s3://$SRC_BUCKET/$(src_key "$r")" "$dst" \
      --source-region "$SRC_REGION" --region "$AWS_REGION" --checksum-algorithm CRC64NVME --only-show-errors
    echo "${r}: コピーが終わりました（$(( $(date +%s) - start )) 秒）"
  fi
  d="$(dst_info "$r")"
  [[ -n "$d" ]] || die "${r}: コピー先が見つかりません"
  read -r dsize dcrc dtype <<<"$d"
  [[ "$dsize" == "$size" ]] || die "${r}: 大きさが一致しません（コピー元 ${size} B、コピー先 ${dsize} B）"
  if [[ "$src_crc" != "None" && "$dcrc" != "None" ]]; then
    [[ "$src_crc" == "$dcrc" ]] || die "${r}: CRC64NVME が一致しません（コピー元 ${src_crc}、コピー先 ${dcrc}）"
    crc_note="コピー元と一致"
  else
    crc_note="コピー元に値が無いので大きさだけで照合"
  fi
  echo "${r}: 照合 OK：大きさ ${dsize} B（一致）、CRC64NVME ${dcrc}（${dtype}。${crc_note}）"
  if [[ -n "$RECORD" ]]; then
    printf '%s\t%s\t%s\n' "$r" "$dsize" "$dcrc" >> "$RECORD"
  else
    echo "  config/datasets.yaml の files（name: ${r}）に、size: ${dsize} と s3_checksum_crc64nvme: \"${dcrc}\" を書き写してください"
  fi
done
