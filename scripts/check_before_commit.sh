#!/bin/bash
# コミットの前の確認：テスト（1件でも失敗・エラーがあれば止める）と、環境固有の値が入っていないかの git grep。
# 使い方（リポジトリの最上位で）：
#   scripts/check_before_commit.sh [--synthetic <tests/test_*_synthetic.py> ...] [--grep <追加で探す文字列（run ID など）> ...]
#   scripts/check_before_commit.sh && git commit ...   # 失敗すると 0 以外で終わり、コミットに進まない
# - 単体テスト：scvelo イメージで python -m unittest discover -s tests（作業ツリーの src/ を重ねる。合成データのテストは、イメージの中では飛ばされる）
# - 合成データのテスト：--synthetic で指定したものを Mac で python3 -I で動かす（中で docker を使う。RNAVELOCITY_SRC=1 で src/ を重ねる）
# - datasets.yaml の検査：scripts/validate_datasets.py
# - git grep：config/aws.env のアカウント ID・バケット名・ロール ARN・ECR・run キャッシュ ID と、--grep の文字列を、
#   追跡中のファイル・ステージ済みの内容・未追跡の（無視されない）ファイルから探す。見つかれば止める
set -euo pipefail

# イメージは config/containers.yaml の scvelo のタグ（手元にビルドしたもの）。新しいタグをビルドする前（ビルドはコミットの後）は、
# 環境変数 CHECK_IMAGE で前のタグを指定する（テストは /work の src/ を使うので、イメージの版は環境〔パッケージ〕だけに関係する）
TAG="$(awk '/^  scvelo:/{f=1} f && /^    tag:/{print $2; exit}' config/containers.yaml)"
IMAGE="${CHECK_IMAGE:-rnavelocity/scvelo:${TAG}}"
docker image inspect "$IMAGE" >/dev/null 2>&1 || { echo "${IMAGE} が手元にありません（CHECK_IMAGE で手元のタグを指定する）" >&2; exit 2; }
SYNTH=()
EXTRA=()
while [ $# -gt 0 ]; do
  case "$1" in
    --synthetic) SYNTH+=("$2"); shift 2 ;;
    --grep) EXTRA+=("$2"); shift 2 ;;
    *) echo "知らない引数：$1" >&2; exit 2 ;;
  esac
done

[ -f config/aws.env ] || { echo "config/aws.env がありません（リポジトリの最上位で動かす）" >&2; exit 2; }

echo "== 単体テスト（${IMAGE}）" >&2
LOG="$(mktemp)"
trap 'rm -f "$LOG"' EXIT
# unittest は失敗・エラーがあると 0 以外で終わる。終わりの状態を受け取り、要約を出してから止める
st=0
# 作業ツリーの src/ をイメージの /opt/rnavelocity/src に重ねる（イメージの中のコードではなく、今のコードを試す）
docker run --rm --platform linux/amd64 -v "$PWD":/work -v "$PWD/src":/opt/rnavelocity/src:ro -w /work "$IMAGE" \
  python -m unittest discover -s tests >"$LOG" 2>&1 || st=$?
grep -E '^(FAIL|ERROR): |^Ran |^OK|^FAILED' "$LOG" >&2 || true
# 終わりの状態と、結果の行（OK で終わっているか）の両方で確かめる
if [ "$st" != 0 ] || ! grep -Eq '^OK( |$)' "$LOG"; then
  echo "単体テストが通っていません（終わりの状態 ${st}）。コミットしない" >&2; exit 1
fi

if [ ${#SYNTH[@]} -gt 0 ]; then
  for t in "${SYNTH[@]}"; do
    echo "== 合成データのテスト：${t}" >&2
    st=0
    RNAVELOCITY_SRC=1 python3 -I "$t" >"$LOG" 2>&1 || st=$?
    grep -E '^(FAIL|ERROR): |^Ran |^OK|^FAILED' "$LOG" >&2 || true
    [ "$st" = 0 ] || { echo "${t} が通っていません（終わりの状態 ${st}）。コミットしない" >&2; exit 1; }
    # 全て飛ばされた（イメージが手元に無いなど）ときも止める（Ran の数と skipped の数が同じ）
    ran=$(sed -n 's/^Ran \([0-9][0-9]*\) test.*/\1/p' "$LOG" | tail -1)
    skipped=$(sed -n 's/^OK (.*skipped=\([0-9][0-9]*\).*/\1/p' "$LOG" | tail -1)
    if [ -z "$ran" ] || [ "$ran" = 0 ] || [ "$ran" = "${skipped:-x}" ]; then
      echo "${t} のテストが1件も動いていません（Ran ${ran:-?}、skipped ${skipped:-0}）。コミットしない" >&2; exit 1
    fi
  done
fi

echo "== datasets.yaml の検査" >&2
docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work "$IMAGE" \
  python scripts/validate_datasets.py 2>&1 | tail -2 >&2

echo "== git grep（環境固有の値）" >&2
PATS=()
for k in AWS_ACCOUNT_ID S3_BUCKET OMICS_ROLE_ARN ECR_REGISTRY OMICS_RUN_CACHE_ID; do
  v="$(sed -n "s/^${k}=//p" config/aws.env | head -1)"
  [ -n "$v" ] && PATS+=("$v")
done
if [ ${#EXTRA[@]} -gt 0 ]; then
  PATS+=("${EXTRA[@]}")
fi
found=0
for v in "${PATS[@]}"; do
  # 値そのものは画面に出さない（ファイル名だけ）
  if git grep -q -F --untracked -e "$v" -- . ':!config/aws.env' 2>/dev/null \
     || git grep -q -F --cached -e "$v" -- . 2>/dev/null; then
    echo "環境固有の値が見つかりました（${#v} 文字の値）：" >&2
    { git grep -l -F --untracked -e "$v" -- . ':!config/aws.env'; git grep -l -F --cached -e "$v" -- .; } 2>/dev/null | sort -u >&2
    found=1
  fi
done
[ "$found" = 0 ] || exit 1
echo "確認を通りました（単体テスト・検査・git grep ${#PATS[@]} 件）" >&2
