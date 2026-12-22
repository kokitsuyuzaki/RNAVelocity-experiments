"""報告書（docs/report/report.md）の数値が、出典に書いた結果のまとめ（summary.md など）にそのまま載っているかを確かめる。

本文は「数値の出典：docs/reports/…/summary.md の …」の行で区切る。その行より前（1つ前の出典の行の後から）にある数値を、
その行に書いたファイルの中から探す。表の題に「（docs/reports/….md …）」と書いた表は、その表だけを題のファイルで確かめる。
- 数値：2桁以上の整数・小数（3桁区切りのカンマ、マイナス〔−〕を含む）。1桁の数は数えない（節の番号などと区別できないため）。
- 除くもの：リンクの先（URL）、図の幅などの属性（{width=…}）、GEO・SRA・PMC の ID、日付（2026-11-30 など）、見出しと節への参照（3.3 節など）、仕様書の項への参照（仕様書4.3 など）。
- 除くもの（続き）：コードの書式（`min_r2=0.01` など。ソフトの引数・既定値で、結果の数値ではない）。
- 依頼者から提供された値：出典の行に「依頼者の提供（2026-12-15）」と書くと、docs/report/client_provided_20261215.md でも探す
  （本業務で測った値ではないので、結果のまとめには無い。PROVIDED に日付ごとのファイルを足す）。
- 見つからない数値は、丸めた値・計算した値・写し間違いのどれか。人が見て直す（丸めずに写すのが決まり）。

使い方：python3 scripts/report/check_numbers.py [report.md]（リポジトリの最上位で。標準ライブラリだけを使う）
見つからない数値があれば 0 以外で終わる。出典の行の無い章は確かめない。
"""
import re
import sys

NUM = re.compile(r"[−-]?\d[\d,]*(?:\.\d+)?")
PATH = re.compile(r"docs/reports/[\w./-]+\.md")
SOURCE_LINE = re.compile(r"^[ \t]*数値の出典：.*$", re.M)   # 要旨（YAML の abstract）の中の字下げした行も
PROVIDED = {"依頼者の提供（2026-12-15）": "docs/report/client_provided_20261215.md"}
TABLE_CAPTION = re.compile(r"^(表\S+)\s.*（(docs/reports/[\w./-]+\.md)[^）]*）\n\n((?:\|.*\n)+)", re.M)


def strip(text):
    text = re.sub(r"\]\([^)]*\)", "]", text)          # リンクの先
    text = re.sub(r"\{[^}]*\}", "", text)              # 属性
    text = re.sub(r"`[^`\n]*`", "", text)             # コードの書式（引数・既定値）
    text = re.sub(r"GSE\d+|GSM\d+|SRR\d+|PMC\d+", "", text)   # ID（PMC を含む）
    text = re.sub(r"\d{4}-\d{2}-\d{2}", "", text)      # 日付
    text = re.sub(r"^#.*$", "", text, flags=re.M)      # 見出し（節の番号）
    text = re.sub(r"\d+(?:\.\d+)+ ?節", "", text)       # 節への参照（3.3 節など）
    text = re.sub(r"仕様書の?\d+(?:\.\d+)*", "", text)  # 仕様書の項への参照（仕様書4.3 など）
    return text.replace("−", "-")


def missing(text, files):
    src = " ".join(open(f, encoding="utf-8").read() for f in files).replace("−", "-")
    out = []
    for m in sorted(set(NUM.findall(strip(text)))):
        v = m.lstrip("-")
        if len(v.replace(",", "").replace(".", "")) <= 1:
            continue
        if v not in src:
            out.append(m)
    return out


def main(path):
    body = open(path, encoding="utf-8").read()
    problems = 0
    # 1. 題に出典を書いた表
    for cap, src, table in TABLE_CAPTION.findall(body):
        miss = missing(table, [src])
        print(f"{cap}（{src}）：{'見つからない ' + '、'.join(miss) if miss else 'すべて確認'}")
        problems += len(miss)
        body = body.replace(table, "")
    # 2. 「数値の出典」の行で区切った範囲
    start = 0
    for m in SOURCE_LINE.finditer(body):
        files = sorted(set(PATH.findall(m.group(0))) | {f for k, f in PROVIDED.items() if k in m.group(0)})
        seg = body[start:m.start()]
        # 範囲の名前：直前の見出し
        heads = re.findall(r"^#{2,4} (.+?)(?: \{.*\})?$", body[:m.start()], re.M)
        name = heads[-1] if heads else "?"
        miss = missing(seg, files)
        print(f"{name}（{'、'.join(files)}）：{'見つからない ' + '、'.join(miss) if miss else 'すべて確認'}")
        problems += len(miss)
        start = m.end()
    if problems:
        print(f"見つからない数値：{problems} 個", file=sys.stderr)
        sys.exit(1)
    print("確認：問題なし")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "docs/report/report.md")
