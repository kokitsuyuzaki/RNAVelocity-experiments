#!/bin/bash
# 報告書 docs/report/report.md から、PDF と Word（.docx）を docs/report/build/ に作る（docs/report/README.md）。
# 作る環境は report イメージ（containers/report。pandoc・WeasyPrint・Noto CJK の版を固定）。Mac には pandoc などを入れない。
#
# 使い方（リポジトリの最上位で）
#   scripts/build_report.sh              PDF・.docx・HTML を作り、出来上がりを確かめる（scripts/report/check_outputs.py）
#   scripts/build_report.sh --preview    あわせて PDF の各ページを PNG にする（docs/report/build/preview/。目で見る用）
# イメージは config/containers.yaml の report のタグ（scripts/build_push.sh report --build-only でビルドしたもの）。
#   別のタグを使うときは、環境変数 REPORT_IMAGE で指定する。
#
# 中の流れ（--inside。イメージの中で動く）
#   0. 要旨の後の概要図1〜3 と、3.3・3.4 節の模式図（図1・図2）・6.3 節の指標の図（図22）を材料から描く
#      （scripts/report/fig_overview.py・fig_methods.py。材料どうしが合わなければ止まる）
#   1. Word の書式の見本（reference.docx）を pandoc の既定から作る（scripts/report/reference_docx.py）
#   2. Markdown → HTML（pandoc。付録 A の表は scripts/report/status_table.lua が docs/status.tsv から作る。画像と CSS は埋め込む）
#   3. HTML → PDF（WeasyPrint）
#   4. Markdown → .docx（pandoc。同じ Lua フィルタと reference.docx）
#   5. 確かめ（ページ数・フォント・表と図の数・表の幅など）
set -euo pipefail

SRC=docs/report/report.md
OUT=docs/report/build
PANDOC_COMMON=(--from markdown --lua-filter scripts/report/status_table.lua --resource-path docs/report
               --toc --toc-depth 2 --standalone)

if [ "${1:-}" = "--inside" ]; then
  shift
  mkdir -p "$OUT"
  echo "== 概要図（docs/report/figures/fig_overview*.png）" >&2
  python scripts/report/fig_overview.py
  echo "== 模式図と指標の図（docs/report/figures/fig_method_*.png・fig_metrics_all.png）" >&2
  python scripts/report/fig_methods.py
  echo "== Word の書式の見本" >&2
  python scripts/report/reference_docx.py "$OUT/reference.docx"
  echo "== HTML（pandoc $(pandoc --version | head -1 | cut -d' ' -f2)）" >&2
  pandoc "$SRC" "${PANDOC_COMMON[@]}" --to html5 --embed-resources --css docs/report/style.css -o "$OUT/report.html"
  echo "== PDF（WeasyPrint $(weasyprint --version | awk '{print $NF}')）" >&2
  weasyprint "$OUT/report.html" "$OUT/report.pdf"
  echo "== Word（.docx）" >&2
  pandoc "$SRC" "${PANDOC_COMMON[@]}" --to docx --reference-doc "$OUT/reference.docx" -o "$OUT/report.docx"
  rm -f "$OUT/reference.docx"
  echo "== 確かめ" >&2
  if [ "${1:-}" = "--preview" ]; then
    python scripts/report/check_outputs.py "$OUT" --preview 60
  else
    python scripts/report/check_outputs.py "$OUT"
  fi
  exit 0
fi

cd "$(dirname "$0")/.."
case "${1:-}" in
  ""|--preview) ;;
  *) echo "知らない引数：$1（--preview だけ）" >&2; exit 2 ;;
esac
TAG="$(awk '/^  report:/{f=1} f && /^    tag:/{print $2; exit}' config/containers.yaml)"
IMAGE="${REPORT_IMAGE:-rnavelocity/report:${TAG}}"
docker image inspect "$IMAGE" >/dev/null 2>&1 \
  || { echo "${IMAGE} が手元にありません（scripts/build_push.sh report --build-only でビルドする）" >&2; exit 2; }
echo "== イメージ：${IMAGE}" >&2
# リポジトリを /work に載せて、その中で同じスクリプトを --inside で動かす（書き出すのは docs/report/build/ だけ）
docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work "$IMAGE" bash scripts/build_report.sh --inside "$@"
echo "== 出来上がり：${OUT}/report.pdf、${OUT}/report.docx（HTML は ${OUT}/report.html）" >&2
