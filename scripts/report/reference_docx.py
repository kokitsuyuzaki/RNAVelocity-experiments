"""Word（.docx）の書式の見本（pandoc の --reference-doc）を作る。

pandoc の既定の reference.docx を元に、日本語のフォントと表の罫線などを足す（バイナリをコミットしないため、ビルドのたびに作る）。
report イメージの中で scripts/build_report.sh から呼ぶ。

使い方：python scripts/report/reference_docx.py <出力の .docx>
"""
import subprocess
import sys

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Mm, Pt, RGBColor

# Word を開く側の環境（Windows・Mac の Office）に標準で入っている日本語のフォント
BODY_FONT = "游明朝"
HEAD_FONT = "游ゴシック"


def set_fonts(style, font):
    """ascii・hAnsi・eastAsia の全部を同じフォントにする（日本語と英数字で書体が混ざらないように）。"""
    rpr = style.element.get_or_add_rPr()
    rfonts = rpr.find(qn("w:rFonts"))
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts")
        rpr.insert(0, rfonts)
    for attr in ("w:ascii", "w:hAnsi", "w:eastAsia", "w:cs"):
        rfonts.set(qn(attr), font)
    # テーマのフォントの指定が残っていると、そちらが優先されるので消す
    for attr in ("w:asciiTheme", "w:hAnsiTheme", "w:eastAsiaTheme", "w:cstheme"):
        if rfonts.get(qn(attr)) is not None:
            del rfonts.attrib[qn(attr)]


def table_borders(style):
    """表のスタイルに細い罫線を付ける（pandoc の既定の Table は罫線が見出しの下だけ）。"""
    tblpr = style.element.find(qn("w:tblPr"))
    if tblpr is None:
        tblpr = OxmlElement("w:tblPr")
        style.element.append(tblpr)
    old = tblpr.find(qn("w:tblBorders"))
    if old is not None:
        tblpr.remove(old)
    borders = OxmlElement("w:tblBorders")
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        e = OxmlElement(f"w:{edge}")
        e.set(qn("w:val"), "single")
        e.set(qn("w:sz"), "4")
        e.set(qn("w:space"), "0")
        e.set(qn("w:color"), "808080")
        borders.append(e)
    tblpr.append(borders)


def main(out):
    data = subprocess.run(["pandoc", "--print-default-data-file", "reference.docx"],
                          check=True, capture_output=True).stdout
    with open(out, "wb") as f:
        f.write(data)
    doc = Document(out)

    # 用紙：A4、余白 20 mm。下の余白の中央にページ番号（PAGE フィールド。Word が開いたときに数える）
    for sec in doc.sections:
        sec.page_width, sec.page_height = Mm(210), Mm(297)
        sec.left_margin = sec.right_margin = Mm(20)
        sec.top_margin = sec.bottom_margin = Mm(20)
        para = sec.footer.paragraphs[0]
        para.alignment = WD_ALIGN_PARAGRAPH.CENTER
        run = para.add_run()
        for kind, text in (("begin", None), (None, " PAGE "), ("end", None)):
            if kind:
                el = OxmlElement("w:fldChar")
                el.set(qn("w:fldCharType"), kind)
            else:
                el = OxmlElement("w:instrText")
                el.set(qn("xml:space"), "preserve")
                el.text = text
            run._r.append(el)

    styles = doc.styles
    # 名前で引く（styles[...] は名前が無いと style_id で引き直し、警告を出すため、名前の表を作っておく）
    by_name = {s.name: s for s in styles}
    for name in ("Normal", "Body Text", "First Paragraph", "Compact", "Block Text", "Definition", "Definition Term"):
        if name in by_name:
            set_fonts(by_name[name], BODY_FONT)
    styles["Normal"].font.size = Pt(10.5)
    # Compact は pandoc が表のセルと詰めた箇条書きに使う段落。表の文字を小さくするため 9 pt にする
    styles["Compact"].font.size = Pt(9)
    for name in ("Title", "Subtitle", "Date", "Heading 1", "Heading 2", "Heading 3", "Heading 4", "Caption",
                 "Image Caption", "Table Caption", "TOC Heading"):
        if name in by_name:
            st = by_name[name]
            set_fonts(st, HEAD_FONT)
            st.font.color.rgb = RGBColor(0x20, 0x20, 0x20)
            st.font.italic = False
    # 章（見出し1）は新しいページから（PDF と同じ）
    styles["Heading 1"].paragraph_format.page_break_before = True
    for name, size in (("Title", 18), ("Subtitle", 13), ("Heading 1", 15), ("Heading 2", 12.5), ("Heading 3", 11)):
        styles[name].font.size = Pt(size)
    for name in ("Image Caption", "Table Caption"):
        styles[name].font.size = Pt(9)
    styles["Image Caption"].paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER

    # 表：罫線を付ける
    table_borders(styles["Table"])

    # 各章のメモ（report.md の ::: {custom-style="Memo"}）：灰色の字で左に字下げ
    from docx.enum.style import WD_STYLE_TYPE
    memo = styles.add_style("Memo", WD_STYLE_TYPE.PARAGRAPH)
    memo.base_style = styles["Body Text"]
    set_fonts(memo, HEAD_FONT)
    memo.font.size = Pt(9.5)
    memo.font.color.rgb = RGBColor(0x55, 0x55, 0x55)
    memo.paragraph_format.left_indent = Mm(6)

    doc.save(out)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
