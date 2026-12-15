# 報告書

納品する報告書の本文と、PDF・Word（.docx）を作る仕組み。

| ファイル | 中身 |
|---|---|
| `report.md` | 報告書の本文（日本語、pandoc の Markdown）。章立てと、各章に書くことのメモ |
| `style.css` | PDF と HTML の書式（A4、フォント、表・図、ページ番号、目次） |
| `build/` | 出来上がり（`report.pdf`、`report.docx`、`report.html`、確かめ用のページの画像 `preview/`）。Git 管理外 |
| `../../scripts/build_report.sh` | 作る（report イメージの中で pandoc・WeasyPrint を動かす） |
| `../../scripts/report/status_table.lua` | 付録 A の実施状況一覧を `docs/status.tsv` から作る pandoc の Lua フィルタ |
| `../../scripts/report/reference_docx.py` | Word の書式の見本（日本語のフォント、表の罫線、ページ番号）をビルドのたびに作る |
| `../../scripts/report/fig_overview.py` | 要旨の後の概要図1〜3（`figures/fig_overview*.png`）を、`docs/status.tsv`・`config/datasets.yaml`・`figures/unspliced_vs_velocity.tsv`・`docs/reports/production_summary.md`・`report.md`（表7-1）・`client_provided_20261215.md`（ウニの値）から描く。値が材料どうしで合わなければ図を作らずに止まる。ビルドのたびに動く（日本語のフォントが要るので report イメージの中で） |
| `../../scripts/report/fig_methods.py` | 3.3・3.4 節の模式図（図1 `figures/fig_method_cbdir.png`、図2 `figures/fig_method_judge.png`）と、6.3 節の10の解析の指標の図（図22 `figures/fig_metrics_all.png`）を描く。図22 の値は各データの `metrics.json` から読み、表3-2・表6-2〜6-4 と合わなければ図を作らずに止まる。ビルドのたびに動く（report イメージの中で） |
| `../../scripts/report/check_outputs.py` | 出来上がりの確かめ（ページ数、フォント、表・図の数、表の幅など） |
| `../../scripts/report/check_numbers.py` | 本文の数値が、出典に書いた結果のまとめ（summary.md）にそのまま載っているかの確かめ。出典の行に「依頼者の提供（2026-12-15）」と書いた範囲は `client_provided_20261215.md` でも探す |
| `client_provided_20261215.md` | 依頼者から提供された値（ウニの unspliced の割合など。本業務で測ったものではない）と、その受け取りの記録 |
| `../../containers/report/` | 作る環境のコンテナ（pandoc 3.14、WeasyPrint 70.0、matplotlib 3.10.8、Noto CJK。版を固定。PDF の作り方を選んだ理由もここ） |

## 作り方

```sh
# 初めてのとき（またはタグを上げたとき）：report イメージをビルドする（ECR には push しない）
scripts/build_push.sh report --build-only
# PDF・.docx・HTML を docs/report/build/ に作り、確かめる
scripts/build_report.sh
# あわせて PDF の各ページを PNG にする（docs/report/build/preview/page-NN.png）
scripts/build_report.sh --preview
```

確かめ（`check_outputs.py`）は、問題があると 0 以外で終わる。見ていること：

- PDF：ページ数と用紙の大きさ、フォントが全部埋め込まれていて Noto CJK が使われていること、図の数、決まった日本語の文字列が文字として取り出せること（豆腐になっていないかの目安）
- HTML：表と図の数
- .docx：表・図・見出しの数、表と図の幅が本文の幅を超えないこと

本文の数値の出どころは、別に確かめる（Mac の python3 で動く。標準ライブラリだけ）。

```sh
python3 scripts/report/check_numbers.py   # 見つからない数値があれば 0 以外で終わる
```

目で見るときは、`--preview` のページの画像と、`report.docx` を Word で開いた見た目（目次は Word で開いたときに「フィールドを更新」で作られる）を確かめる。

## 書き方の決まり

- 本文は日本語。環境固有の値（AWS のアカウント ID、バケット名、ロール ARN、ECR の URI、run ID など）は書かない。
- **図は、リポジトリにある自作の図（`docs/reports/` など）だけ**を入れる。論文・チュートリアル・著者のノートブックの図は入れず、出典のリンクだけを書く。
- 画像は `report.md` からの相対パスで書く（例：`![図1 …](../reports/GSE132188/GSE132188.dynamical.umap.stream.png){width=70%}`）。幅は本文の幅に対する割合で、PDF と .docx で同じ意味になる。
- 付録 A の実施状況一覧は、`::: {#status-table}` の囲みに `docs/status.tsv` から自動で入る。手で写さない（status.tsv を直してから作り直す）。
- 各章の `::: {custom-style="Memo"}` の囲みは、書くことのメモ（PDF では灰色の囲み、Word では「Memo」の段落スタイル）。本文を書いたら消す。
- 要旨は report.md の先頭の `abstract`（YAML）に書く。表紙の次のページに入る（style.css の `header .abstract`）。要旨の後の「この報告書で使う言葉」（表0-1）と概要図の3ページも `abstract` の中に置く（pandoc は目次を要旨と本文のあいだに入れるので、要旨の直後に置くにはここに書く）。見出しにしないので目次には出ない。改ページは PDF では `::: {.overview-page}`（style.css）、Word では `{=openxml}` のページ区切り。図の番号は本文の図1〜22 と別の「概要図1〜3」。数値の出典の行は字下げしてよい（check_numbers.py は字下げした「数値の出典」の行も区切りに使う）。
- 数式は pandoc の HTML では崩れるので、LaTeX ではなく普通の文字（∈、∩、÷ など）で書く。
- 図と表の番号は手で書く（図1、表4-1、表 A-1 など）。
- **数値は結果のまとめ（`docs/reports/<GEO>/summary.md`、`production_summary.md`）から丸めずに写す**。各項の終わりに「数値の出典：<ファイル> の <節>」の行を書き、
  表の題に出典のファイルを書いた表（例：「表5-1　本番4件の概要（docs/reports/production_summary.md 1節）」）は題のファイルで確かめる。`check_numbers.py` はこの行と題で照合する。

## build/ をコミットするかの案

今の大きさ（骨組み、図1枚）：PDF 約 1.0 MB、.docx 約 0.4 MB、HTML 約 0.5 MB。本文に図を20〜30枚入れると、それぞれ 5〜15 MB 程度になる見込み（推測。図は 1 枚 0.1〜0.5 MB）。

| 案 | 良い点 | 気になる点 |
|---|---|---|
| A：コミットしない（今の設定。`.gitignore` に `docs/report/build/`） | リポジトリが重くならない。本文（report.md）の差分だけを見ればよい | GitHub の上で PDF をそのまま見られない。納品のときは別に渡す |
| B：納品の版だけ `report.pdf` と `report.docx` をコミットする（途中の版はコミットしない） | GitHub の上で PDF を見られる。納品物がリポジトリにそろう | バイナリなので差分が読めない。版を重ねると履歴が重くなる（1回 10〜30 MB 程度） |
| C：GitHub の Release に PDF と .docx を添付する | リポジトリの履歴が重くならない。納品の版がタグと結び付く | Release を作る手間。fork と upstream のどちらに置くかを決める必要がある |

おすすめは、書いている間は A、納品のときに B（最終版の1回だけ）か C。

## 出典の確認（2026-12-09）

報告書（`report.md`）と各データの結果のまとめ（`docs/reports/**/summary.md`）にある DOI・URL を、すべて開いて確かめた（30 件の URL と、本文の doi: の表記 9 件）。
書誌（題・著者・年・誌名・巻・頁）は Crossref の記録（`https://api.crossref.org/works/<DOI>`）で、行き先は HTTP の応答（リダイレクトをたどった後）で確かめた。
出版社のページが自動の取得を拒否したもの（403）は、PubMed・PMC・bioRxiv の記録で書誌を確かめた。

**論文（書誌は本文の記載とすべて一致）**

| 出典 | 本文の書誌 | 確かめた入口 | 結果 |
|---|---|---|---|
| doi:10.1016/j.cell.2019.01.006 | Schiebinger ほか、Cell 2019;176(4):928-943 | doi.org（200）、Crossref、PMC6402800 | 一致（頁は 928-943.e22） |
| doi:10.1016/j.celrep.2022.111370 | Steger J, Cole AG ほか、Cell Rep 2022;40(12):111370 | doi.org（200。出版社のリンクのページ）、Crossref、Europe PMC（PMID 36130520、PMC に本文なし） | 書誌は一致。**本文は今回も読めなかった** |
| doi:10.1101/2022.05.11.491463 | Steger 2022 の前刷り | doi.org は 403。bioRxiv の API（v1、2022-05-11、ライセンス cc_no） | 書誌は一致（題は「neurosecretory lineages」で、出版版の「neuroglandular lineages」と違う）。本文は読めない |
| doi:10.1038/s41467-018-02866-0 | Hayashi ほか、Nat Commun 2018;9:619 | doi.org（200）、Crossref、PMC5809388 | 一致 |
| doi:10.1038/s41467-026-68802-9 | Plessier・Marlow、Nat Commun 2026;17:2611 | doi.org（200）、Crossref、PMC13003132 | 一致 |
| doi:10.1038/s41586-023-06604-5 | Oldak ほか、Nature 2023 | doi.org（200）、Crossref（622:562-573）、PMC10584686 | 一致 |
| doi:10.1038/s44318-025-00613-y | Bernadskaya ほか、EMBO J 2025 | doi.org（200）、Crossref（44(24):7649-7676）、PMC12705688 | 書誌は一致。**記述も本文で確かめた**（下） |
| doi:10.1073/pnas.2105859118 | Qiao・Huang、PNAS 2021 | doi.org は 403。PubMed（PMID 34873054）、PMC8670433 | 書誌は一致。**式も本文で確かめた**（下） |
| doi:10.1126/science.aaq1723 | Plass ほか、Science 2018;360:eaaq1723 | doi.org は 403。PubMed（PMID 29674432）、Crossref。著者の所属のポータルの PDF（push-zb.helmholtz-munich.de、200、ファイル名が同じ論文） | 一致 |
| doi:10.1126/science.abb7709 | Wendt ほか、Science 2020;369:1644 | doi.org は 403。PubMed（PMID 32973030）、PMC7875187 | 一致（頁は 1644-1649） |
| doi:10.1186/s12983-024-00529-z | Cole ほか、Front Zool 2024;21:8 | doi.org（200）、Crossref、PMC10946136 | 一致 |
| doi:10.7554/eLife.95628 | ミラシジウムでの scVelo（eLife 2024） | Crossref（Attenborough ほか、eLife 13:RP95628）、PMC11349301 | 書誌は一致。本文に RNA velocity（Bergen 2020 の scVelo）の解析がある |
| www.biorxiv.org/content/10.1101/820936v1.full | Bergen ほか、bioRxiv 版 | ページは 403。Crossref・bioRxiv の API（v1、2019-10-29） | 書誌は一致。Fig. 2a の記述は今回は開き直せていない（以前に読んだ記録のまま） |

**記述の確認（本文を開いて確かめたもの）**

- Bernadskaya 2025（PMC12705688 の Methods「RNA velocity」）：velocyto 0.17 で loom を作り、dynamo 1.4.2 で推定。
  「the predicted flow of RNA velocities was partially inverted」「Ciona has a compact genome with many single-exon genes」「Only 6% of the reads were classified as unspliced」とある。
  報告書 7.1 節の記述と合う。理由は「少なくとも一部は〜と推測する」という書き方なので、7.1 節もその書き方に直した。
  「同じ研究室の後続研究」は、最終著者が Christiaen であることを Crossref で確かめた（GSE99844 の論文の著者は今回は確かめていない）。
- Qiao・Huang 2021（PMC8670433 の Methods「Evaluation Metrics」）：境界の細胞・CBDir・ICVCoh の式は、報告書 3.3 節と同じ。
  8.5 節の「PNAS 版で式が変わっていないかは確かめていない」を消した。

**リポジトリ・ページ（すべて開けた）**

| URL | 結果 |
|---|---|
| github.com/technau/CellReports2022（コミット 44d9aec） | 200。コミットのページも 200 |
| github.com/rajewsky-lab/planarian_lineages（ノートブックのコミット f778d76） | 200。コミットのページも 200 |
| github.com/theislab/scvelo_notebooks の 2425e7f の3つのノートブック | 200 |
| github.com/theislab/scvelo の v0.2.0・v0.3.4 のファイル、github.com/scverse/scanpy の 1.5.1・1.11.5 のファイル | 200 |
| github.com/hannalab/Human_SEM_scAnalysis | 200 |
| scvelo.readthedocs.io/en/stable/VelocityBasics.html | 200 |
| cells.ucsc.edu/sea-anemone-atlas/ | 200 |

**確かめられなかったもの（本文から消すかは依頼者が決める）**

| 出典 | 確かめられなかったこと | 確かめたこと |
|---|---|---|
| Steger 2022（Cell Rep）・その前刷り | 本文（出版社は購読制、bioRxiv は 403、PMC に無い） | 書誌（Crossref・Europe PMC・bioRxiv の API）。報告書でも「本文は読めず、要旨と著者のコードを使った」と書いている |
| Bergen 2019（bioRxiv 版） | ページを開き直せなかった（403） | 書誌（Crossref・bioRxiv の API）。Fig. 2a の記述は、練習 A の時点（2026-11-13）に読んだ記録による |

**直したもの（2026-12-09）**

- `report.md` 3.3 節：式が PNAS 版と同じことを書き足した。
- `report.md` 7.1 節：ホヤの論文の記述を本文で確かめた書き方に直した（「調査文書のまま」を消した）。
- `report.md` 8.5 節：PNAS 版の式とホヤの論文を「確かめた」に直し、403 の資料の扱いを書いた。
- 7章にはウニのゲノム・アノテーションについての事実は書いていない（リポジトリの材料に無いため）。書き足す場合は、出典を付けてこの一覧に足す。
