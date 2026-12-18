# report イメージ

報告書（`docs/report/report.md`）から PDF と Word（.docx）を作る（`scripts/build_report.sh`。docs/report/README.md）。
報告書の概要図（日本語の文字が入る図。`scripts/report/fig_overview.py`）もこのイメージで描く。
Mac の上で `docker run` して使う。HealthOmics では使わないので、ECR には push しない。

## 中身

| 項目 | 内容 |
|---|---|
| ベースイメージ | `mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198`（Docker Hub。他のイメージと同じ） |
| プラットフォーム | linux/amd64（他のイメージと同じ。`scripts/build_push.sh` が linux/amd64 でビルドし、確かめる） |
| 環境定義 | `env.yaml`（主なパッケージを `=` で固定。チャネル conda-forge） |
| 展開済みの一覧 | `env.lock`（`micromamba env export --explicit --md5`。130 パッケージ）。Dockerfile はこの一覧から入れる。ビルドのたびに `scripts/build_push.sh` が照合する |
| 日本語のフォント | Debian 13（trixie）の `fonts-noto-cjk`（版 `1:20240730+repack1-1` を指定）。Noto Sans CJK JP・Noto Serif CJK JP・Noto Sans Mono CJK JP。conda-forge に無いため apt で入れる。ビルドの最後に、conda の fontconfig から見えることを確かめる（見えなければビルドが止まる） |
| OS のパッケージ | ビルドのときに `apt-get upgrade` で、ベースイメージの取得先の最新版にする（他のイメージと同じ）。フォント以外の版は固定されない |
| ENTRYPOINT | 書かない（ベースイメージのものを継承）。`PATH` に `/opt/conda/bin` を入れてある |
| タグ | `pandoc3.14-2`（`config/containers.yaml`。版は pandoc の版。`-1` に matplotlib などを足して `-2` にした。下の「版の履歴」） |
| 大きさ | 約 0.98 GB（pandoc3.14-2。-1 は約 0.85 GB） |
| ビルド時の Git のコミット | LABEL `org.opencontainers.image.revision` と環境変数 `RNAVELOCITY_REVISION` |

固定した版（`env.yaml`。2026-12-03）

| パッケージ | 版 | 取得先 | ライセンス | 用途 |
|---|---|---|---|---|
| pandoc | 3.14 | conda-forge | GPL-2.0-or-later | Markdown → HTML・.docx。付録 A の表を作る Lua フィルタも pandoc の中で動く |
| weasyprint | 70.0 | conda-forge | BSD-3-Clause | HTML → PDF（CSS の段組み・ページ番号・目次のページ番号） |
| poppler | 26.11.0 | conda-forge | GPL-2.0-or-later | 出来上がりの確かめ（pdfinfo・pdffonts・pdfimages・pdftotext・pdftoppm） |
| python-docx | 1.2.0 | conda-forge | MIT | Word の書式の見本（reference.docx）を作る、.docx の表・図の確かめ |
| matplotlib-base | 3.10.8 | conda-forge | PSF ベース（Matplotlib License） | 報告書の概要図を描く（`scripts/report/fig_overview.py`）。版は scvelo イメージと同じ |
| numpy | 2.3.5 | conda-forge | BSD-3-Clause | matplotlib が使う。版は scvelo イメージと同じ |
| pyyaml | 6.0.3 | conda-forge | MIT | 概要図の材料（`config/datasets.yaml`）を読む。版は scvelo イメージと同じ |
| python | 3.13 | conda-forge | Python-2.0 | 上の Python のパッケージを動かす |
| fonts-noto-cjk | 1:20240730+repack1-1 | Debian trixie | SIL OFL 1.1 | 日本語のフォント |

## 版の履歴

| タグ | 日付 | 変えたこと |
|---|---|---|
| `pandoc3.14-1` | 2026-12-03 | 初版 |
| `pandoc3.14-2` | 2026-12-11 | 報告書の概要図を描くために、matplotlib-base 3.10.8・numpy 2.3.5・pyyaml 6.0.3 を足した。日本語のフォント（Noto CJK）が入っているのはこのイメージだけなので、図もここで描く（scvelo イメージにはフォントが無い）。env.yaml の主な版は変えていないが、env.lock を解き直したので、固定していない依存先の一部が新しいビルドになった（pango 1.58.2 → 1.58.3、cairo・harfbuzz のビルド番号など） |

## ビルド

```sh
# env.yaml を変えたとき：env.lock を書き直す（ビルドはしない）
scripts/build_push.sh report --update-lock
# ビルドと env.lock の照合だけ（push しない。作業ツリーに未コミットの変更が無いときだけ）
scripts/build_push.sh report --build-only
```

## PDF の作り方を HTML 経由（WeasyPrint）にした理由

- 案は2つ：(1) pandoc → LaTeX → PDF（LuaLaTeX ＋ luatexja）、(2) pandoc → HTML → PDF（WeasyPrint。Chromium の印刷と同じ考え方）。
- (2) を選んだ。日本語の表と図がきれいに出るのは (2) と判断した。
  - 表：付録 A の実施状況一覧のように、セルに長い日本語の文が入る表がある。HTML の表は、列の幅（pandoc が書く相対幅）の中で日本語を自然に折り返し、
    ページをまたぐときは見出しの行をくり返す（CSS の `thead`）。LaTeX では、pandoc の表は列の幅を指定しないと折り返さず、
    幅を指定しても長いパスや英数字の続く文字列があふれやすい（luatexja の行分割の調整が要る）。
  - 図：HTML では図をその場所に置き、`width=70%` などの指定が PDF と .docx で同じ意味になる。LaTeX では図が浮動体になり、本文と離れることがある。
  - 書式（フォント・余白・ページ番号・目次のページ番号）は CSS の1ファイル（`docs/report/style.css`）で済み、HTML の出力でも同じ見た目を確かめられる。
  - イメージが小さい（約 0.85 GB。TeX Live に日本語の組版を入れると数 GB になる見込み〔推測〕）。
- Chromium ではなく WeasyPrint にした理由：pandoc が PDF の作り方として直接使える。ブラウザを入れずに済み、イメージが小さい。
  CSS の印刷用の機能（`@page` のページ番号、`target-counter` による目次のページ番号）に対応している。
- 気をつける点：Noto CJK には斜体が無いので、斜体（学名など）は PDF では立体のまま出る（Word では斜体になる）。
