#!/usr/bin/env python3
"""著者のノートブック（.ipynb）に埋め込まれている出力の図（PNG）を取り出す（docs/methods.md 3.5）。

プラナリアの「論文結果の再現」で、run の図と著者の図を並べて比べるために使う。論文の PDF ではなく、
ノートブック（rajewsky-lab/planarian_lineages の PlanariaVelocytoAnalysis.ipynb、コミット f778d76）の出力と比べる。
Python の標準ライブラリだけで書く。ノートブックは run の外で取得し、local/ の下に置く（Git 管理外）。
取り出した図は著者のもので、リポジトリにはコミットしない（報告書の作業用。local/ の下に置く）。

使い方（リポジトリの最上位で）
  mkdir -p local/notebooks/planarian_lineages-f778d76
  curl -sSfL -o local/notebooks/planarian_lineages-f778d76/PlanariaVelocytoAnalysis.ipynb \\
    https://raw.githubusercontent.com/rajewsky-lab/planarian_lineages/f778d76887f557764cd16aae441550caa4a0f23b/PlanariaVelocytoAnalysis.ipynb
  python3 -I scripts/extract_notebook_figures.py local/notebooks/planarian_lineages-f778d76/PlanariaVelocytoAnalysis.ipynb \\
    --out local/notebooks/planarian_lineages-f778d76/figures
出力：<out>/cell<番号>_<出力の順>.png と、図の一覧（index.tsv：セルの番号、ファイル、セルのソースの1行目）
"""

import argparse
import base64
import hashlib
import json
import sys
from pathlib import Path

# 比べる図のセル（コミット f778d76 のセルの番号。0 から数える）。docs/methods.md 3.5
CELLS = {
    6: "tSNE（クラスタの色）",
    22: "tSNE 上の個々の矢印（Fig. 3E 相当）",
    24: "tSNE 上の格子の矢印（Fig. 3E 相当）",
    27: "forward の Markov 過程＝終点（Fig. 3G 相当）",
    28: "backwards の Markov 過程＝始点（Fig. 3F 相当）",
}


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("notebook", type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--all", action="store_true", help="CELLS 以外のセルの図も取り出す")
    a = p.parse_args(argv)

    nb = json.loads(a.notebook.read_text(encoding="utf-8"))
    a.out.mkdir(parents=True, exist_ok=True)
    rows = []
    for i, cell in enumerate(nb.get("cells", [])):
        if not a.all and i not in CELLS:
            continue
        n = 0
        for o in cell.get("outputs", []):
            png = (o.get("data") or {}).get("image/png")
            if not png:
                continue
            data = base64.b64decode("".join(png) if isinstance(png, list) else png)
            name = f"cell{i:02d}_{n}.png"
            (a.out / name).write_bytes(data)
            first = "".join(cell.get("source", [])).splitlines()[:1]
            rows.append((str(i), name, CELLS.get(i, ""), hashlib.sha256(data).hexdigest()[:12], first[0] if first else ""))
            n += 1
    with open(a.out / "index.tsv", "w", encoding="utf-8") as f:
        f.write("cell\tfile\t内容\tsha256_12\tsource_first_line\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    missing = sorted(set(CELLS) - {int(r[0]) for r in rows})
    for r in rows:
        print("\t".join(r[:3]))
    if missing and not a.all:
        print(f"図が見つからないセル: {missing}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
