#!/usr/bin/env python3
"""候補データの設定（config/datasets.yaml）と実施状況一覧（docs/status.tsv）を確認する。

確認内容
  - datasets.yaml の各候補に必須の項目があり、値が決められた形になっている
    （geo_id は GSE+数字、category は 1〜4、velocity_in_paper は done / not_confirmed、
      role は velocity_in_paper に対応する値）
  - 練習データの選定の項目
      selected_practice は true / false（role が practice_candidate なら必須。true にできるのは practice_candidate だけ）
      practice_mode は downstream / fastq のリスト（selected_practice が true なら必須）
      selected_practice が true なら scope も必須（空でない文字列）
      selected_practice が true なら、practice_mode の各種類について、その mode の files が1つ以上ある
  - 既知の分化方向（expected_transitions。docs/architecture.md 8節の7）
      selected_practice が true なら必須。mapping で、label_column（空でない文字列）と pairs がある
      label_column は downstream_input の label_column と同じ（downstream_input があるとき）
      pairs は1つ以上のリストで、各遷移ペアは [起点, 終点] の2要素（空でない文字列、起点と終点は別）。同じ遷移ペアの重複は不可
      source は空でない文字列（必須）、notes は文字列か null
      caution（省略可）は {pair, reason} の並びで、pair は pairs の1つ、reason は空でない文字列
      selected_practice が true でないデータに書いても、同じ形かを確かめる
  - A の解析条件（analysis。docs/methods.md 2節）
      selected_practice が true で practice_mode に downstream を含むなら必須
      preprocess の4項目が正の整数、preprocess_source・embeddings_source が空でない文字列
      embeddings は basis が重複せず、from は obsm（key）/ annotation（columns の2列）/ recompute（umap のみ）、
        role は primary / reference で、primary はちょうど1つ
      subset は null か {column, values}（values は空でない文字列の並び）。column が downstream_input の
        label_column と同じなら、values は expected_transitions の遷移ペアに出てくるクラスタを全部含む
      label_palette は data / scanpy のどちらか、latent_time_root は null か空でない文字列（クラスタ名）
  - 本番の選定
      selected_main は true / false（true にできるのは main_candidate と、練習に採用しなかった practice_candidate〔selected_practice: false〕）。true なら scope・fastq_input・main_input・
      expected_transitions・analysis が必須。main_input は name（<GEO_ID>_<名前>）・matrix（<name>.h5ad）・label_column
      （expected_transitions の label_column と同じ）を持つ。analysis の埋め込みは obsm から（main_input の h5ad の obsm）
  - files の各要素に name / url / mode / sha256 があり、mode は downstream / fastq / labels（本番のラベルの元の rds・細胞型アノテーションの CSV）のどれか、
    sha256 は null か 64桁の16進数
  - status.tsv の列名が決められたとおりで、各行の列数がそろい、status が4つの値のどれかである
  - 件数がどちらも20件、分類ごとに 5/5/4/6 件
  - GEO ID に重複がなく、2つのファイルで一致する
  - category / species / role が2つのファイルでそろっている

使い方
  python scripts/validate_datasets.py [--datasets config/datasets.yaml] [--status docs/status.tsv]
問題がなければ "OK" を出して終了コード 0、問題があれば内容を出して終了コード 1 で終わる。
必要なパッケージ: PyYAML
"""

import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent

REQUIRED_KEYS = [
    "geo_id", "category", "species", "target", "velocity_in_paper",
    "role", "notes", "scope", "source_url", "files",
]
STATUS_COLUMNS = ["geo_id", "category", "species", "role", "scope", "status", "summary", "reason"]
STATUS_VALUES = {"未着手", "情報不足で見送り", "実行上の問題で未完了", "解析完了"}
VELOCITY_VALUES = {"done", "not_confirmed"}
ROLE_BY_VELOCITY = {"done": "practice_candidate", "not_confirmed": "main_candidate"}
ROLE_LABEL = {"practice_candidate": "練習", "main_candidate": "本番"}
EXPECTED_TOTAL = 20
EXPECTED_PER_CATEGORY = {1: 5, 2: 5, 3: 4, 4: 6}
GEO_ID_PATTERN = re.compile(r"GSE\d+")
PRACTICE_MODES = {"downstream", "fastq"}
FILE_KEYS = ["name", "url", "mode", "sha256"]
FILE_MODES = PRACTICE_MODES | {"labels"}
MAIN_INPUT_REQUIRED = ("name", "matrix", "label_column")
SHA256_PATTERN = re.compile(r"[0-9a-f]{64}")
TRANSITION_KEYS = {"label_column", "pairs", "source", "notes", "caution"}
ANALYSIS_KEYS = {"preprocess", "preprocess_source", "subset", "embeddings", "embeddings_source", "label_color_column",
                 "label_palette", "latent_time_root"}
# 省けるキー：color_check（色と latent time の順位相関。src/rnavelocity/pipeline.py の color_check）
ANALYSIS_OPTIONAL_KEYS = {"color_check"}
COLOR_CHECK_KEYS = {"column", "value", "exclude_values", "min_cells", "expected_sign", "source"}
LABEL_PALETTES = {"data", "scanpy"}
PREPROCESS_KEYS = ("min_shared_counts", "n_top_genes", "n_pcs", "n_neighbors")
EMBED_FROM = {"obsm", "annotation", "recompute"}
EMBED_ROLES = {"primary", "reference"}


def check_datasets(datasets, errors):
    for d in datasets:
        gid = d.get("geo_id")
        missing = [k for k in REQUIRED_KEYS if k not in d]
        if missing:
            errors.append(f"{gid}: missing keys {missing}")
        if not isinstance(gid, str) or not GEO_ID_PATTERN.fullmatch(gid):
            errors.append(f"{gid}: bad geo_id format")
        cat = d.get("category")
        if not (isinstance(cat, int) and not isinstance(cat, bool) and 1 <= cat <= 4):
            errors.append(f"{gid}: bad category {cat}")
        vel = d.get("velocity_in_paper")
        if vel not in VELOCITY_VALUES:
            errors.append(f"{gid}: bad velocity_in_paper {vel}")
        expect_role = ROLE_BY_VELOCITY.get(vel, "main_candidate")
        if d.get("role") != expect_role:
            errors.append(f"{gid}: role {d.get('role')} != {expect_role}")
        check_practice_selection(d, errors)
        check_main_selection(d, errors)
        check_expected_transitions(d, errors)
        check_analysis(d, errors)
        check_files(d, errors)


def check_practice_selection(d, errors):
    gid = d.get("geo_id")
    role = d.get("role")
    if "selected_practice" not in d:
        if role == "practice_candidate":
            errors.append(f"{gid}: practice_candidate needs selected_practice")
        if "practice_mode" in d:
            errors.append(f"{gid}: practice_mode without selected_practice")
        return
    selected = d["selected_practice"]
    if not isinstance(selected, bool):
        errors.append(f"{gid}: selected_practice must be true/false, got {selected!r}")
        return
    if selected and role != "practice_candidate":
        errors.append(f"{gid}: selected_practice is true but role is {role}")
    if not selected:
        if "practice_mode" in d:
            errors.append(f"{gid}: practice_mode given but selected_practice is false")
        return
    # selected_practice: true -> practice_mode と scope が必須
    modes = d.get("practice_mode")
    if not isinstance(modes, list) or not modes:
        errors.append(f"{gid}: selected_practice is true but practice_mode is missing or empty")
    else:
        bad = [m for m in modes if m not in PRACTICE_MODES]
        if bad:
            errors.append(f"{gid}: bad practice_mode {bad} (allowed: {sorted(PRACTICE_MODES)})")
        if len(set(map(str, modes))) != len(modes):
            errors.append(f"{gid}: duplicated practice_mode {modes}")
        # practice_mode の各種類について、その mode の files が1つ以上あること
        files = d.get("files")
        file_modes = {f.get("mode") for f in files if isinstance(f, dict)} if isinstance(files, list) else set()
        for m in modes:
            if m in PRACTICE_MODES and m not in file_modes:
                errors.append(f"{gid}: practice_mode has {m} but no files with mode {m}")
    scope = d.get("scope")
    if not isinstance(scope, str) or not scope.strip():
        errors.append(f"{gid}: selected_practice is true but scope is missing or empty")


def check_main_selection(d, errors):
    gid = d.get("geo_id")
    if "selected_main" not in d:
        if "main_input" in d:
            errors.append(f"{gid}: main_input without selected_main")
        return
    selected = d["selected_main"]
    if not isinstance(selected, bool):
        errors.append(f"{gid}: selected_main must be true/false, got {selected!r}")
        return
    if not selected:
        return
    # 本番に使えるのは main_candidate と、練習に採用しなかった practice_candidate（selected_practice: false。GSE122662。
    # role は別表の分類のまま変えない。2026-12-05）
    if not (d.get("role") == "main_candidate"
            or (d.get("role") == "practice_candidate" and d.get("selected_practice") is False)):
        errors.append(f"{gid}: selected_main is true but role is {d.get('role')}")
    if not nonempty_str(d.get("scope")):
        errors.append(f"{gid}: selected_main is true but scope is missing or empty")
    for k in ("fastq_input", "main_input", "analysis", "expected_transitions"):
        if not isinstance(d.get(k), dict):
            errors.append(f"{gid}: selected_main is true but {k} is missing")
    mi = d.get("main_input")
    if isinstance(mi, dict):
        miss = [k for k in MAIN_INPUT_REQUIRED if not nonempty_str(mi.get(k))]
        if miss:
            errors.append(f"{gid}: main_input missing {miss}")
        name = mi.get("name")
        if isinstance(name, str) and not name.startswith(f"{gid}_"):
            errors.append(f"{gid}: main_input.name must be {gid}_<名前>, got {name!r}")
        if isinstance(name, str) and mi.get("matrix") != f"{name}.h5ad":
            errors.append(f"{gid}: main_input.matrix must be {name}.h5ad")
        et = d.get("expected_transitions") or {}
        if isinstance(et, dict) and et.get("label_column") != mi.get("label_column"):
            errors.append(f"{gid}: expected_transitions.label_column {et.get('label_column')!r} != main_input.label_column {mi.get('label_column')!r}")
    an = d.get("analysis") or {}
    for i, e in enumerate(an.get("embeddings") or []):
        if isinstance(e, dict) and e.get("from") == "annotation":
            errors.append(f"{gid}: analysis.embeddings[{i}] from annotation is not supported for main (use obsm of main_input)")


def nonempty_str(x):
    return isinstance(x, str) and bool(x.strip())


def check_expected_transitions(d, errors):
    gid = d.get("geo_id")
    if "expected_transitions" not in d:
        if d.get("selected_practice") is True:
            errors.append(f"{gid}: selected_practice is true but expected_transitions is missing")
        return  # selected_main の必須は check_main_selection で見る
    et = d["expected_transitions"]
    if not isinstance(et, dict):
        errors.append(f"{gid}: expected_transitions must be a mapping, got {type(et).__name__}")
        return
    unknown = sorted(set(et) - TRANSITION_KEYS)
    if unknown:
        errors.append(f"{gid}: expected_transitions has unknown keys {unknown}")
    label = et.get("label_column")
    if not nonempty_str(label):
        errors.append(f"{gid}: expected_transitions.label_column is missing or empty")
    else:
        di = d.get("downstream_input")
        di_label = di.get("label_column") if isinstance(di, dict) else None
        if di_label is not None and di_label != label:
            errors.append(f"{gid}: expected_transitions.label_column {label!r} != downstream_input.label_column {di_label!r}")
    if not nonempty_str(et.get("source")):
        errors.append(f"{gid}: expected_transitions.source is missing or empty")
    if "notes" in et and et["notes"] is not None and not isinstance(et["notes"], str):
        errors.append(f"{gid}: expected_transitions.notes must be a string or null")
    pairs = et.get("pairs")
    if not isinstance(pairs, list) or not pairs:
        errors.append(f"{gid}: expected_transitions.pairs is missing or empty")
        return
    seen = set()
    for i, p in enumerate(pairs):
        if not (isinstance(p, list) and len(p) == 2):
            errors.append(f"{gid}: expected_transitions.pairs[{i}] must be [from, to] (2 items), got {p!r}")
            continue
        if not all(nonempty_str(x) for x in p):
            errors.append(f"{gid}: expected_transitions.pairs[{i}] items must be non-empty strings, got {p!r}")
            continue
        if p[0] == p[1]:
            errors.append(f"{gid}: expected_transitions.pairs[{i}] has the same from and to {p!r}")
        key = tuple(p)
        if key in seen:
            errors.append(f"{gid}: expected_transitions.pairs[{i}] duplicated {p!r}")
        seen.add(key)
    caution = et.get("caution")
    if caution is None:
        return
    if not isinstance(caution, list) or not caution:
        errors.append(f"{gid}: expected_transitions.caution must be a non-empty list (or omitted)")
        return
    for i, c in enumerate(caution):
        if not isinstance(c, dict) or set(c) != {"pair", "reason"}:
            errors.append(f"{gid}: expected_transitions.caution[{i}] must be {{pair, reason}}, got {c!r}")
            continue
        if not (isinstance(c["pair"], list) and tuple(c["pair"]) in seen):
            errors.append(f"{gid}: expected_transitions.caution[{i}].pair {c['pair']!r} is not in pairs")
        if not nonempty_str(c["reason"]):
            errors.append(f"{gid}: expected_transitions.caution[{i}].reason is missing or empty")


def is_pos_int(x):
    return isinstance(x, int) and not isinstance(x, bool) and x > 0


def check_analysis(d, errors):
    gid = d.get("geo_id")
    needed = d.get("selected_practice") is True and "downstream" in (d.get("practice_mode") or [])
    needed = needed or d.get("selected_main") is True
    if "analysis" not in d:
        if needed:
            errors.append(f"{gid}: downstream practice needs analysis")
        return
    an = d["analysis"]
    if not isinstance(an, dict):
        errors.append(f"{gid}: analysis must be a mapping")
        return
    if not (ANALYSIS_KEYS <= set(an) <= ANALYSIS_KEYS | ANALYSIS_OPTIONAL_KEYS):
        errors.append(f"{gid}: analysis keys {sorted(an)} != {sorted(ANALYSIS_KEYS)} (+ optional {sorted(ANALYSIS_OPTIONAL_KEYS)})")
    cc = an.get("color_check")
    if cc is not None:
        if not isinstance(cc, dict) or not ({"column", "value", "source"} <= set(cc) <= COLOR_CHECK_KEYS):
            errors.append(f"{gid}: analysis.color_check must have column, value, source (allowed: {sorted(COLOR_CHECK_KEYS)})")
        else:
            if not (nonempty_str(cc["column"]) and nonempty_str(cc["value"]) and nonempty_str(cc["source"])):
                errors.append(f"{gid}: analysis.color_check column/value/source must be non-empty strings")
            if not all(isinstance(x, str) for x in cc.get("exclude_values") or []):
                errors.append(f"{gid}: analysis.color_check.exclude_values must be strings")
            if "min_cells" in cc and not is_pos_int(cc["min_cells"]):
                errors.append(f"{gid}: analysis.color_check.min_cells must be a positive integer")
            if cc.get("expected_sign", "negative") not in ("negative", "positive"):
                errors.append(f"{gid}: analysis.color_check.expected_sign must be negative or positive")
    pp = an.get("preprocess")
    if not isinstance(pp, dict) or set(pp) != set(PREPROCESS_KEYS):
        errors.append(f"{gid}: analysis.preprocess must have exactly {list(PREPROCESS_KEYS)}")
    else:
        bad = [k for k in PREPROCESS_KEYS if not is_pos_int(pp[k])]
        if bad:
            errors.append(f"{gid}: analysis.preprocess {bad} must be positive integers")
    for k in ("preprocess_source", "embeddings_source"):
        if not nonempty_str(an.get(k)):
            errors.append(f"{gid}: analysis.{k} is missing or empty")
    lcc = an.get("label_color_column")
    if lcc is not None and not nonempty_str(lcc):
        errors.append(f"{gid}: analysis.label_color_column must be a string or null")
    if an.get("label_palette") not in LABEL_PALETTES:
        errors.append(f"{gid}: analysis.label_palette {an.get('label_palette')!r} (allowed: {sorted(LABEL_PALETTES)})")
    root = an.get("latent_time_root")
    if root is not None and not nonempty_str(root):
        errors.append(f"{gid}: analysis.latent_time_root must be a cluster name or null")
    embs = an.get("embeddings")
    if not isinstance(embs, list) or not embs:
        errors.append(f"{gid}: analysis.embeddings is missing or empty")
    else:
        bases = []
        for i, e in enumerate(embs):
            if not isinstance(e, dict):
                errors.append(f"{gid}: analysis.embeddings[{i}] must be a mapping")
                continue
            b, frm, role = e.get("basis"), e.get("from"), e.get("role")
            bases.append(b)
            if not nonempty_str(b):
                errors.append(f"{gid}: analysis.embeddings[{i}].basis is missing")
            if frm not in EMBED_FROM:
                errors.append(f"{gid}: analysis.embeddings[{i}].from {frm!r} (allowed: {sorted(EMBED_FROM)})")
            if role not in EMBED_ROLES:
                errors.append(f"{gid}: analysis.embeddings[{i}].role {role!r} (allowed: {sorted(EMBED_ROLES)})")
            allowed = {"basis", "from", "role"} | ({"key"} if frm == "obsm" else {"columns"} if frm == "annotation" else set())
            if set(e) != allowed:
                errors.append(f"{gid}: analysis.embeddings[{i}] keys {sorted(e)} != {sorted(allowed)}")
            if frm == "obsm" and not nonempty_str(e.get("key")):
                errors.append(f"{gid}: analysis.embeddings[{i}].key is missing")
            if frm == "annotation" and not (isinstance(e.get("columns"), list) and len(e["columns"]) == 2
                                            and all(nonempty_str(c) for c in e["columns"])):
                errors.append(f"{gid}: analysis.embeddings[{i}].columns must be 2 column names")
            if frm == "annotation" and not (d.get("downstream_input") or {}).get("annotation"):
                errors.append(f"{gid}: analysis.embeddings[{i}] uses annotation but downstream_input.annotation is null")
            if frm == "recompute" and b != "umap":
                errors.append(f"{gid}: analysis.embeddings[{i}] recompute supports only umap")
        if len(set(map(str, bases))) != len(bases):
            errors.append(f"{gid}: analysis.embeddings duplicated basis {bases}")
        if sum(isinstance(e, dict) and e.get("role") == "primary" for e in embs) != 1:
            errors.append(f"{gid}: analysis.embeddings needs exactly one role: primary")
    sub = an.get("subset")
    if sub is not None:
        if not (isinstance(sub, dict) and set(sub) == {"column", "values"} and nonempty_str(sub["column"])
                and isinstance(sub["values"], list) and sub["values"] and all(nonempty_str(v) for v in sub["values"])):
            errors.append(f"{gid}: analysis.subset must be null or {{column, values}}")
        else:
            label = (d.get("downstream_input") or {}).get("label_column")
            et = d.get("expected_transitions") or {}
            in_pairs = {c for p in et.get("pairs") or [] if isinstance(p, list) for c in p}
            if sub["column"] == label and not in_pairs <= set(sub["values"]):
                errors.append(f"{gid}: analysis.subset.values lacks clusters used in pairs {sorted(in_pairs - set(sub['values']))}")


def check_files(d, errors):
    gid = d.get("geo_id")
    files = d.get("files")
    if files is None:
        return
    if not isinstance(files, list):
        errors.append(f"{gid}: files must be a list")
        return
    for i, f in enumerate(files):
        if not isinstance(f, dict):
            errors.append(f"{gid}: files[{i}] must be a mapping")
            continue
        missing = [k for k in FILE_KEYS if k not in f]
        if missing:
            errors.append(f"{gid}: files[{i}] missing keys {missing}")
        if "mode" in f and f.get("mode") not in FILE_MODES:
            errors.append(f"{gid}: files[{i}] bad mode {f.get('mode')!r} (allowed: {sorted(FILE_MODES)})")
        sha = f.get("sha256")
        if sha is not None and not (isinstance(sha, str) and SHA256_PATTERN.fullmatch(sha)):
            errors.append(f"{gid}: files[{i}] bad sha256 {sha!r}")


def read_status(path, errors):
    with open(path, encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        if header != STATUS_COLUMNS:
            errors.append(f"tsv header {header} != {STATUS_COLUMNS}")
        rows = []
        for line in reader:
            if len(line) != len(header):
                errors.append(f"{line[0] if line else '?'}: tsv has {len(line)} cols (expected {len(header)})")
            rows.append(dict(zip(header, line)))
    for r in rows:
        if r.get("status") not in STATUS_VALUES:
            errors.append(f"{r.get('geo_id')}: bad status {r.get('status')}")
    return rows


def duplicates(ids):
    return sorted(k for k, v in Counter(ids).items() if v > 1)


def per_category(values):
    counts = Counter()
    for v in values:
        try:
            counts[int(v)] += 1
        except (TypeError, ValueError):
            counts[v] += 1
    return dict(sorted(counts.items(), key=lambda kv: str(kv[0])))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--datasets", default=REPO_ROOT / "config" / "datasets.yaml", type=Path)
    parser.add_argument("--status", default=REPO_ROOT / "docs" / "status.tsv", type=Path)
    args = parser.parse_args()

    errors = []

    with open(args.datasets, encoding="utf-8") as f:
        datasets = yaml.safe_load(f)["datasets"]
    check_datasets(datasets, errors)
    rows = read_status(args.status, errors)

    yid = [d.get("geo_id") for d in datasets]
    tid = [r.get("geo_id") for r in rows]
    if len(yid) != EXPECTED_TOTAL:
        errors.append(f"yaml count {len(yid)} != {EXPECTED_TOTAL}")
    if len(tid) != EXPECTED_TOTAL:
        errors.append(f"tsv count {len(tid)} != {EXPECTED_TOTAL}")
    if duplicates(yid):
        errors.append(f"yaml duplicates {duplicates(yid)}")
    if duplicates(tid):
        errors.append(f"tsv duplicates {duplicates(tid)}")
    only_yaml = [g for g in yid if g not in set(tid)]
    only_tsv = [g for g in tid if g not in set(yid)]
    if only_yaml:
        errors.append(f"only in yaml: {only_yaml}")
    if only_tsv:
        errors.append(f"only in tsv: {only_tsv}")

    ycat = per_category(d.get("category") for d in datasets)
    tcat = per_category(r.get("category") for r in rows)
    if ycat != EXPECTED_PER_CATEGORY:
        errors.append(f"yaml per-category {ycat} != {EXPECTED_PER_CATEGORY}")
    if tcat != EXPECTED_PER_CATEGORY:
        errors.append(f"tsv per-category {tcat} != {EXPECTED_PER_CATEGORY}")

    tmap = {r.get("geo_id"): r for r in rows}
    for d in datasets:
        gid = d.get("geo_id")
        r = tmap.get(gid)
        if r is None:
            continue
        if str(r.get("category")) != str(d.get("category")):
            errors.append(f"{gid}: category mismatch")
        if r.get("species") != d.get("species"):
            errors.append(f"{gid}: species mismatch")
        if r.get("role") != ROLE_LABEL.get(d.get("role")):
            errors.append(f"{gid}: role mismatch")

    print(f"yaml: {len(yid)} datasets, per category {ycat}")
    print(f"tsv : {len(tid)} rows, per category {tcat}, status {dict(Counter(r.get('status') for r in rows))}")
    print(f"roles: {dict(Counter(d.get('role') for d in datasets))}")
    selected = [d.get("geo_id") for d in datasets if d.get("selected_practice") is True]
    print(f"selected practice: {selected}")
    print(f"selected main: {[d.get('geo_id') for d in datasets if d.get('selected_main') is True]}")
    for d in datasets:
        et = d.get("expected_transitions")
        if isinstance(et, dict) and isinstance(et.get("pairs"), list):
            print(f"expected_transitions: {d.get('geo_id')} {et.get('label_column')} {len(et['pairs'])} pairs")
    if errors:
        for e in errors:
            print(e)
        return 1
    print("OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
