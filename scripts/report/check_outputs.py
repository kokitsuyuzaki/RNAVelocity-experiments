"""出来上がった報告書（PDF・.docx・HTML）の見た目の確かめの材料を出す。

- PDF：ページ数・用紙の大きさ（pdfinfo）、埋め込まれたフォント（pdffonts。埋め込まれていないものがあれば止める）、
  画像の数（pdfimages）、決まった文字列が文字として取り出せるか（pdftotext。日本語が豆腐になっていないかの目安）
- HTML：表と図の数（WeasyPrint に渡したもの）
- .docx：表・図・見出しの数、表ごとの列の幅の合計が本文の幅に収まるか（python-docx）
- --preview <dpi>：PDF の各ページを PNG にする（build/preview/。目で見るため）

使い方：python scripts/report/check_outputs.py <build ディレクトリ> [--preview <dpi>]
問題があれば 0 以外で終わる。
"""
import glob
import os
import re
import subprocess
import sys

from docx import Document
from docx.oxml.ns import qn

# 文字として取り出せることを確かめる文字列（見出しと付録の表から）
EXPECT_TEXT = ["目的と範囲", "計算環境", "実施状況一覧", "GSE132188", "情報不足で見送り", "ウニなど参照ゲノム"]


def run(cmd):
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout


def check_pdf(pdf, problems):
    info = run(["pdfinfo", pdf])
    pages = int(re.search(r"^Pages:\s+(\d+)", info, re.M).group(1))
    size = re.search(r"^Page size:\s+(.+)$", info, re.M).group(1)
    print(f"PDF：{pages} ページ（{size}）、{os.path.getsize(pdf) / 1e6:.2f} MB")
    fonts = run(["pdffonts", pdf]).splitlines()[2:]
    names = sorted({line.split()[0].split("+")[-1] for line in fonts if line.strip()})
    not_emb = [line for line in fonts if line.split()[-5:-4] == ["no"]]
    print(f"  フォント：{', '.join(names)}")
    if not_emb:
        problems.append(f"PDF に埋め込まれていないフォントがあります：{not_emb}")
    if not any(n.replace("-", "").startswith(("NotoSerifCJK", "NotoSansCJK")) for n in names):
        problems.append("PDF に Noto CJK のフォントがありません（日本語が別のフォントで出ている）")
    # 透明度のマスク（smask）は図の一部なので数えない
    imgs = [l for l in run(["pdfimages", "-list", pdf]).splitlines()[2:] if l.strip() and l.split()[2] == "image"]
    print(f"  画像：{len(imgs)} 枚")
    text = run(["pdftotext", "-layout", pdf, "-"])
    missing = [t for t in EXPECT_TEXT if t not in re.sub(r"\s+", "", text) and t not in text]
    if missing:
        problems.append(f"PDF の文字として取り出せない文字列：{missing}")
    else:
        print(f"  文字の取り出し：{len(EXPECT_TEXT)} 個の文字列をすべて確認")
    if "�" in text or "□" in text:
        problems.append("PDF の文字に置き換え文字（豆腐の可能性）があります")
    return pages


def check_html(html):
    s = open(html, encoding="utf-8").read()
    print(f"HTML：表 {s.count('<table')} 個、図 {s.count('<figure')} 個、{os.path.getsize(html) / 1e6:.2f} MB")


def check_docx(path, problems):
    doc = Document(path)
    sec = doc.sections[0]
    text_width = sec.page_width - sec.left_margin - sec.right_margin
    n_img = len(doc.inline_shapes)
    heads = [p for p in doc.paragraphs if p.style.name.startswith("Heading")]
    print(f".docx：表 {len(doc.tables)} 個、図 {n_img} 個、見出し {len(heads)} 個、{os.path.getsize(path) / 1e6:.2f} MB")
    for i, t in enumerate(doc.tables, 1):
        cols = len(t.columns)
        note = f"列 {cols}・行 {len(t.rows)}"
        # pandoc は表の幅を本文の幅に対する割合（w:tblW の pct。5000 = 100%）で書き、列の幅は w:gridCol の比で決まる
        tblw = t._tbl.tblPr.find(qn("w:tblW"))
        grid = [int(g.get(qn("w:w"))) for g in t._tbl.tblGrid.findall(qn("w:gridCol"))]
        if tblw is not None and tblw.get(qn("w:type")) == "pct":
            pct = int(tblw.get(qn("w:w"))) / 50
            note += f"・表の幅 {pct:.0f}%（本文の幅に対して）・列の比 " + "：".join(f"{g / sum(grid) * 100:.0f}" for g in grid)
            if pct > 100:
                problems.append(f".docx の表 {i} の幅が本文の幅を超えています（{pct:.0f}%）")
        else:
            total = sum(c.width for c in t.columns if c.width is not None)
            note += f"・列の幅の合計 {total / text_width * 100:.0f}%（本文の幅に対して）"
            if total > text_width * 1.01:
                problems.append(f".docx の表 {i} の幅が本文の幅を超えています")
        print(f"  表 {i}：{note}")
    for i, shp in enumerate(doc.inline_shapes, 1):
        w = shp.width / text_width * 100
        print(f"  図 {i}：幅 {w:.0f}%（本文の幅に対して）")
        if shp.width > text_width * 1.01:
            problems.append(f".docx の図 {i} の幅が本文の幅を超えています")


def main(build, preview_dpi=None):
    problems = []
    pages = check_pdf(os.path.join(build, "report.pdf"), problems)
    check_html(os.path.join(build, "report.html"))
    check_docx(os.path.join(build, "report.docx"), problems)
    if preview_dpi:
        out = os.path.join(build, "preview")
        os.makedirs(out, exist_ok=True)
        for f in glob.glob(os.path.join(out, "page-*.png")):
            os.remove(f)
        run(["pdftoppm", "-r", str(preview_dpi), "-png", os.path.join(build, "report.pdf"), os.path.join(out, "page")])
        print(f"ページの画像：{out}/page-*.png（{pages} 枚、{preview_dpi} dpi）")
    if problems:
        print("問題：", *problems, sep="\n  ", file=sys.stderr)
        sys.exit(1)
    print("確認：問題なし")


if __name__ == "__main__":
    args = sys.argv[1:]
    dpi = None
    if "--preview" in args:
        i = args.index("--preview")
        dpi = int(args[i + 1])
        del args[i:i + 2]
    if len(args) != 1:
        sys.exit(__doc__)
    main(args[0], dpi)
