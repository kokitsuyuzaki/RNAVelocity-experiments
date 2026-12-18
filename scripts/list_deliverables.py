"""主要な解析オブジェクトの一覧（docs/deliverables.md）を、S3 の中身から作る（仕様書5項の「主要な解析オブジェクトと図」）。

使い方（リポジトリの最上位で。AWS CLI と config/aws.env を使う。読むだけで、S3 には書かない）：
    python3 scripts/list_deliverables.py local/deliverables_runs.tsv --copy-plan local/deliverables_copy_plan.tsv --out docs/deliverables.md

- 入力の TSV（Git 管理外の local/ に置く）は、1行に「解析・ワークフロー・run ID・データ名」をタブ区切りで書く。
  例：GSE200198<TAB>velocity_batch<TAB>1234567<TAB>GSE200198_planula2d（5列目の見分けの文字〔例：-psc1〕は、今は写す先のパスに入っているので使わない）
  データ名は、1つの run に複数のデータが入っているとき（練習 A の velocity_batch）にファイル名の先頭で絞るためのもの。
- run の出力（s3://<S3_BUCKET>/healthomics-runs/<run ID>/out/）の主要なファイルは、run ID を含まない
  deliverables/<GEO>/<ワークフロー>/<ファイル名> に写してある（2026-12-18）。一覧には写した先のパスを書き、大きさと CRC64NVME も写した先から読む。
  写す元と写す先の対応は --copy-plan の TSV（Git 管理外の local/ に置く。1行に「写す元・写す先・大きさ・解析」をタブ区切り）で引く。
  run の出力のうち、対応表に無い主要なファイルがあれば止める（写し漏れ）。
- inputs/<データ名>/ のファイル（velocity の入力の h5ad、著者のラベルなど）は、run ID を含まないのでそのまま書く。
- 大きさと CRC64NVME は head-object（--checksum-mode ENABLED）で読む。sha256 は config/datasets.yaml に記録のあるものだけ書く。
- 図はリポジトリの docs/reports/<GEO>/ の PNG（run の出力の図を写したもの）。
"""
import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

# ワークフローごとに、主要なファイルとみなす出力のフォルダ（out/ の下）と説明
PICK = {
    "velocity_batch": [("velocity_h5ad", "velocity の h5ad（stochastic・dynamical）"),
                       ("metrics", "指標（CBDir・ICVCoh など）"), ("run_info", "版と条件の記録")],
    "velocyto_repro": [("fit_npz", "velocyto.py の推定の結果（npz）"), ("metrics", "指標"), ("run_info", "版と条件の記録")],
    "fastq_counts": [("solo_out_tar", "STARsolo の出力（Solo.out の tar.gz）")],
    "fastq_compare": [("h5ad_refiltered", "STARsolo の行列の h5ad（著者の細胞セット）"),
                      ("h5ad_filtered", "STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考）"), ("qc_json", "集計の品質")],
}


def env():
    vals = {}
    for line in (REPO / "config" / "aws.env").read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            k, v = line.split("=", 1)
            vals[k.strip()] = v.strip()
    return vals


def aws(args, profile):
    out = subprocess.run(["aws", *args, "--profile", profile, "--output", "json"], check=True,
                         capture_output=True, text=True).stdout
    return json.loads(out) if out.strip() else {}


def list_keys(bucket, prefix, profile):
    keys, token = [], None
    while True:
        a = ["s3api", "list-objects-v2", "--bucket", bucket, "--prefix", prefix]
        if token:
            a += ["--continuation-token", token]
        r = aws(a, profile)
        keys += [o["Key"] for o in r.get("Contents", [])]
        token = r.get("NextContinuationToken")
        if not token:
            return keys


def head(bucket, key, profile):
    r = aws(["s3api", "head-object", "--bucket", bucket, "--key", key, "--checksum-mode", "ENABLED"], profile)
    return r["ContentLength"], r.get("ChecksumCRC64NVME", "")


def recorded_sha256():
    """datasets.yaml の files・main_input などに書いた sha256 を、ファイル名ごとに拾う（簡易に正規表現で読む）。"""
    text = (REPO / "config" / "datasets.yaml").read_text(encoding="utf-8")
    out = {}
    for m in re.finditer(r"name: ([^,\s}]+)[^\n]*?sha256: ([0-9a-f]{64})", text):
        out[m.group(1)] = m.group(2)
    # main_input・practice_b_input の形（matrix: <ファイル名> の後、20 行以内に sha256: がある）
    lines = text.splitlines()
    for k, line in enumerate(lines):
        m = re.match(r"\s+matrix: (\S+)", line)
        if not m:
            continue
        for nxt in lines[k + 1:k + 21]:
            h = re.match(r"\s+sha256: ([0-9a-f]{64})", nxt)
            if h:
                out.setdefault(m.group(1), h.group(1))
                break
    return out


def human(n):
    for unit in ["B", "KB", "MB", "GB"]:
        if n < 1024 or unit == "GB":
            return f"{n:.1f} {unit}" if unit != "B" else f"{n} B"
        n /= 1024


def main():
    p = argparse.ArgumentParser()
    p.add_argument("runs_tsv", type=Path)
    p.add_argument("--copy-plan", type=Path, required=True, help="写す元と写す先の対応表（local/deliverables_copy_plan.tsv）")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    copied = {}
    for line in a.copy_plan.read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.startswith("#"):
            f = line.split("\t")
            copied[f[0]] = f[1]
    missing = []
    e = env()
    bucket, profile = e["S3_BUCKET"], e["AWS_PROFILE"]
    sha = recorded_sha256()
    rows = {}
    order = []
    inputs_done = set()
    for line in a.runs_tsv.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split("\t")
        analysis, wf, run_id, name = f[:4]
        if analysis not in rows:
            rows[analysis] = []
            order.append(analysis)
        for folder, desc in PICK.get(wf, []):
            prefix = f"healthomics-runs/{run_id}/out/{folder}/"
            for key in sorted(list_keys(bucket, prefix, profile)):
                fname = key.rsplit("/", 1)[1]
                if wf in ("velocity_batch", "velocyto_repro") and not fname.startswith(name + "."):
                    continue
                if key not in copied:
                    missing.append(key)
                    continue
                dst = copied[key]
                size, crc = head(bucket, dst, profile)
                rows[analysis].append((desc, dst, size, crc, sha.get(fname, "")))
        geo = re.search(r"GSE\d+", analysis)
        for folder in [name] + ([geo.group(0)] if geo else []):
            if folder in inputs_done:
                continue
            inputs_done.add(folder)
            for key in sorted(list_keys(bucket, f"inputs/{folder}/", profile)):
                    fname = key.rsplit("/", 1)[1]
                    if not fname:
                        continue
                    size, crc = head(bucket, key, profile)
                    desc = "h5ad・loom（velocity の入力、または公開ファイル）" if fname.endswith((".h5ad", ".loom", ".loom.gz")) else "入力（ラベル・アノテーションなど）"
                    rows[analysis].append((desc, key, size, crc, sha.get(fname, "")))

    if missing:
        print(f"写す先の無い run の出力が {len(missing)} 件あります（--copy-plan に足して写す）：", file=sys.stderr)
        for k in missing:
            print("  " + k.split("/out/", 1)[1], file=sys.stderr)   # run ID は画面に出さない
        return 1
    lines = []
    for analysis in order:
        lines.append(f"### {analysis}\n")
        lines.append("| 中身 | S3 のパス（s3://<BUCKET>/ の下） | 大きさ | CRC64NVME | sha256（datasets.yaml に記録のあるもの） |")
        lines.append("|---|---|---|---|---|")
        for desc, key, size, crc, s in rows[analysis]:
            lines.append(f"| {desc} | `{key}` | {human(size)}（{size:,} B） | `{crc}` | {('`' + s + '`') if s else '—'} |")
        lines.append("")
    body = "\n".join(lines)
    text = a.out.read_text(encoding="utf-8") if a.out.exists() else ""
    begin, end = "<!-- list_deliverables.py: begin -->", "<!-- list_deliverables.py: end -->"
    if begin in text and end in text:
        text = text.split(begin)[0] + begin + "\n\n" + body + "\n" + end + text.split(end)[1]
    else:
        text = text + "\n" + begin + "\n\n" + body + "\n" + end + "\n"
    a.out.write_text(text, encoding="utf-8")
    print(f"{a.out}：{sum(len(v) for v in rows.values())} 件")


if __name__ == "__main__":
    sys.exit(main())
