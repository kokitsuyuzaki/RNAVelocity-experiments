#!/usr/bin/env python3
"""WDL の call ごとの資源（cpu・memory・打ち切り時間）と、HealthOmics のインスタンスの見込みを一覧にする（docs/architecture.md 6節）。

scripts/start_run.sh が、run を開始する前の表示に使う。Python の標準ライブラリだけで書く（Mac に新しいパッケージを入れないため）。

読み方（本リポジトリの WDL の書き方に合わせた簡易なもの。WDL の完全な構文解析はしない）
  - タスクの input の既定値 `Int cpu = N`、`String memory = "..."`、`String timeout = "..."` を読む。
  - runtime の `cpu:`・`memory:`・`omicsTimeout:` が数値・文字列の値なら、それを使う。
  - call の input で cpu・memory・timeout に値（数値・文字列）を渡していれば、それで上書きする。
    式（変数や ~{...} の入った文字列）は読まず、タスクの既定のままにする（sra_to_fastq 版3 は spot 数で決まるので、上の端の既定が出る）。
  - `import "..." as 名前` のサブワークフローの call は、その中の call を展開する（scatter の中の call も同じ）。
インスタンスの見込み：要求した vCPU とメモリを満たすもののうち、最も小さいもの（vCPU の数 × 系列の重み〔c 1、m 1.2、r 1.5〕が
最小のもの）を選ぶ。HealthOmics の説明（「要求を満たす最小のインスタンスが選ばれる」[16]）に合わせた見込みで、実際の値は
run の後に collect_run.py（list-run-tasks）で確かめる。重みは料金の比の目安（推測）で、料金の計算には使わない。

使い方：python3 scripts/wdl_resources.py workflows/<ワークフロー名>/main.wdl
出力：タブ区切り（call、タスク、cpu、memory、打ち切り時間、インスタンスの見込み）
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

# HealthOmics のインスタンス（omics.<系列>.<大きさ>）。系列ごとの 1 vCPU あたりのメモリ（GiB）と、大きさごとの vCPU
FAMILIES = (("c", 2, 1.0), ("m", 4, 1.2), ("r", 8, 1.5))
SIZES = (("large", 2), ("xlarge", 4), ("2xlarge", 8), ("4xlarge", 16), ("8xlarge", 32),
         ("12xlarge", 48), ("16xlarge", 64), ("24xlarge", 96))
# 指定が無いときの HealthOmics の既定（1 vCPU、1 GiB）
DEFAULT = {"cpu": "1", "memory": "1 GiB", "timeout": "（指定なし）"}


def strip(text: str) -> str:
    """command の中身とコメントを除く（command の中の Python のコメントや波かっこを読まないため）。"""
    text = re.sub(r"command\s*<<<.*?>>>", "command <<< >>>", text, flags=re.S)
    return re.sub(r"#[^\n]*", "", text)


def block(text: str, start: int) -> str:
    """text[start] の「{」から、対応する「}」までの中身。"""
    depth = 0
    for i in range(start, len(text)):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                return text[start + 1:i]
    raise ValueError("波かっこが閉じていません")


def literal(v: str):
    v = v.strip().rstrip(",").strip()
    if re.fullmatch(r"\d+", v):
        return v
    m = re.fullmatch(r'"([^"]*)"', v)
    # 「"~{run_cpu * 2} GiB"」のような式の入った文字列は値として読まない（sra_to_fastq 版3。タスクの既定を使う）
    return m.group(1) if m and "~{" not in m.group(1) else None


def parse(path: Path) -> dict:
    text = strip(path.read_text(encoding="utf-8"))
    imports = {}
    for m in re.finditer(r'import\s+"([^"]+)"(?:\s+as\s+(\w+))?', text):
        alias = m.group(2) or Path(m.group(1)).stem
        imports[alias] = (path.parent / m.group(1)).resolve()
    tasks = {}
    for m in re.finditer(r"\btask\s+(\w+)\s*\{", text):
        body = block(text, m.end() - 1)
        res = {}
        im = re.search(r"\binput\s*\{", body)
        inputs = block(body, im.end() - 1) if im else ""
        for key, pat in (("cpu", r"Int\s+cpu\s*=\s*(\S+)"), ("memory", r"String\s+memory\s*=\s*(\"[^\"]*\")"),
                         ("timeout", r"String\s+timeout\s*=\s*(\"[^\"]*\")")):
            mm = re.search(pat, inputs)
            if mm and literal(mm.group(1)) is not None:
                res[key] = literal(mm.group(1))
        rm = re.search(r"\bruntime\s*\{", body)
        runtime = block(body, rm.end() - 1) if rm else ""
        for key, attr in (("cpu", "cpu"), ("memory", "memory"), ("timeout", "omicsTimeout")):
            mm = re.search(rf"\b{attr}\s*:\s*([^\n]+)", runtime)
            if mm and literal(mm.group(1)) is not None:
                res[key] = literal(mm.group(1))
        tasks[m.group(1)] = res
    workflows = {}
    for m in re.finditer(r"\bworkflow\s+(\w+)\s*\{", text):
        body = block(text, m.end() - 1)
        calls = []
        for cm in re.finditer(r"\bcall\s+([\w.]+)(?:\s+as\s+(\w+))?\s*(\{)?", body):
            target, alias = cm.group(1), cm.group(2)
            over = {}
            if cm.group(3):
                cbody = block(body, cm.end() - 1)
                for key in ("cpu", "memory", "timeout"):
                    mm = re.search(rf"\b{key}\s*=\s*([^,\n]+)", cbody)
                    if mm and literal(mm.group(1)) is not None:
                        over[key] = literal(mm.group(1))
            calls.append((target, alias or target.split(".")[-1], over))
        workflows[m.group(1)] = calls
    return {"path": path, "imports": imports, "tasks": tasks, "workflows": workflows}


def expand(doc: dict, workflow: str | None = None, prefix: str = "") -> list[dict]:
    """ワークフローの call を、タスクの単位まで展開する。"""
    if workflow is None:
        if len(doc["workflows"]) != 1:
            raise ValueError(f"{doc['path']}: workflow がちょうど1つではありません")
        workflow = next(iter(doc["workflows"]))
    rows = []
    for target, alias, over in doc["workflows"][workflow]:
        name = f"{prefix}{alias}"
        if "." in target:
            ns, tname = target.split(".", 1)
            sub = parse(doc["imports"][ns])
            if tname in sub["workflows"]:
                rows += expand(sub, tname, prefix=f"{name}/")
                continue
            res = sub["tasks"][tname]
        elif target in doc["tasks"]:
            res, tname = doc["tasks"][target], target
        else:
            raise ValueError(f"{doc['path']}: call {target} のタスクが見つかりません")
        r = {**DEFAULT, **res, **over}
        rows.append({"call": name, "task": tname, **r, "instance": instance(r["cpu"], r["memory"])})
    return rows


def gib(memory: str) -> float:
    m = re.fullmatch(r"\s*([\d.]+)\s*(GiB|GB|G|MiB|MB|M|TiB|TB)?\s*", memory)
    if not m:
        raise ValueError(f"memory が読めません: {memory}")
    v, unit = float(m.group(1)), (m.group(2) or "GiB")
    return v * {"GiB": 1, "GB": 1e9 / 2**30, "G": 1, "MiB": 1 / 1024, "MB": 1e6 / 2**30, "M": 1 / 1024,
                "TiB": 1024, "TB": 1e12 / 2**30}[unit]


def instance(cpu: str, memory: str) -> str:
    need_cpu, need_mem = int(cpu), gib(memory)
    best = None
    for fam, per_cpu, weight in FAMILIES:
        for size, vcpu in SIZES:
            if vcpu >= need_cpu and vcpu * per_cpu >= need_mem:
                cost = vcpu * weight
                if best is None or cost < best[0]:
                    best = (cost, f"omics.{fam}.{size}（{vcpu} vCPU・{vcpu * per_cpu} GiB）")
                break
    return best[1] if best else "（該当なし）"


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        print("使い方: python3 scripts/wdl_resources.py workflows/<ワークフロー名>/main.wdl", file=sys.stderr)
        return 1
    for r in expand(parse(Path(argv[0]).resolve())):
        print("\t".join([r["call"], r["task"], r["cpu"], r["memory"], r["timeout"], r["instance"]]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
