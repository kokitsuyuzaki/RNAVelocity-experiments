#!/usr/bin/env python3
"""HealthOmics の run の結果と問題点を集めて要約する（ログ解析。docs/architecture.md 6節）。

集める情報
  - get-run：状態、失敗の理由、時刻、ストレージの使用量
  - list-run-tasks と get-run-task：タスクごとの状態、CPU・メモリ、インスタンス、キャッシュ、イメージ
  - タスクとデータ（GEO ID）の対応：タスクのログにある作業ディレクトリ
    （/mnt/workflow/<run ID>/call-run_one-<番号>-.../call-<タスク>/work）から scatter の番号を取り、
    get-run の parameters の datasets[番号].geo_id を引く。scatter でなければ spec.geo_id を使う
  - CloudWatch Logs /aws/omics/WorkflowLog：run/<id>、run/<id>/engine、run/<id>/task/<taskID>、manifest/run/<id>/...
  - S3 の出力（s3://$S3_BUCKET/healthomics-runs/<id>/）の一覧。小さいファイルは手元に取得する
出力（すべて Git 管理外の local/runs/<id>/ に置く）
  - summary.md：要約（状態、所要時間、タスクごとの資源と使用量、失敗タスクのログ末尾、出力の一覧）
  - raw/：get-run・タスク・manifest の JSON、logs/：ログ、outputs/：取得した出力ファイル

使い方（リポジトリの最上位で。Python の標準ライブラリと AWS CLI だけを使う）
  python3 scripts/collect_run.py <run ID> [--max-download-bytes 10000000]
AWS の値（AWS_PROFILE、AWS_REGION、S3_BUCKET）は config/aws.env から読む。
料金は計算しない（料金表を持たないため）。タスクのインスタンスの種類と時間を集計するので、料金表と照らし合わせる。
"""

import argparse
import json
import re
import subprocess
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
LOG_GROUP = "/aws/omics/WorkflowLog"
TAIL_LINES = 40


def die(msg):
    print(f"エラー: {msg}", file=sys.stderr)
    sys.exit(1)


def read_env(path):
    if not path.exists():
        die("config/aws.env がありません（config/aws.env.example をコピーして値を入れてください）")
    env = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        env[k.strip()] = v.strip().strip('"').strip("'")
    for k in ("AWS_PROFILE", "AWS_REGION", "S3_BUCKET"):
        if not env.get(k) or env[k].startswith("<"):
            die(f"config/aws.env の {k} が未設定です")
    return env


class Aws:
    def __init__(self, env):
        self.base = ["aws", "--profile", env["AWS_PROFILE"], "--region", env["AWS_REGION"]]

    def json(self, *args, check=True):
        r = subprocess.run(self.base + list(args) + ["--output", "json"], capture_output=True, text=True)
        if r.returncode != 0:
            if check:
                die(f"aws {' '.join(args[:2])} が失敗しました: {r.stderr.strip()}")
            return None
        return json.loads(r.stdout) if r.stdout.strip() else {}

    def run(self, *args):
        return subprocess.run(self.base + list(args), capture_output=True, text=True)


def parse_time(s):
    if not s:
        return None
    return datetime.fromisoformat(s.replace("Z", "+00:00"))


def duration(a, b):
    ta, tb = parse_time(a), parse_time(b)
    if not ta or not tb:
        return None
    return (tb - ta).total_seconds()


def fmt_sec(sec):
    if sec is None:
        return "-"
    sec = int(round(sec))
    return f"{sec // 60}分{sec % 60:02d}秒"


def safe_name(stream):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", stream)


def collect_logs(aws, run_id, out_dir):
    """run/<id> と manifest/run/<id>/ のログを取得する。{ストリーム名: [メッセージ]} を返す"""
    streams = []
    for prefix in (f"run/{run_id}", f"manifest/run/{run_id}/"):
        d = aws.json("logs", "describe-log-streams", "--log-group-name", LOG_GROUP,
                     "--log-stream-name-prefix", prefix, check=False) or {}
        for s in d.get("logStreams", []):
            name = s["logStreamName"]
            # run/123 の prefix は run/1234 にも当たるので、完全一致か run/<id>/ の下だけにする
            if name == f"run/{run_id}" or name.startswith(f"run/{run_id}/") or name.startswith(f"manifest/run/{run_id}/"):
                streams.append(name)
    logs = {}
    (out_dir / "logs").mkdir(parents=True, exist_ok=True)
    for name in sorted(set(streams)):
        d = aws.json("logs", "filter-log-events", "--log-group-name", LOG_GROUP,
                     "--log-stream-names", name, check=False) or {}
        msgs = [e["message"] for e in sorted(d.get("events", []), key=lambda e: (e["timestamp"], e.get("eventId", "")))]
        logs[name] = msgs
        (out_dir / "logs" / f"{safe_name(name)}.log").write_text("\n".join(msgs) + "\n", encoding="utf-8")
    return logs


def parse_manifest(logs):
    """manifest のログ（1行1つの JSON）から、run とタスクの記録を取り出す"""
    records = []
    for name, msgs in logs.items():
        if not name.startswith("manifest/"):
            continue
        for m in msgs:
            try:
                records.append(json.loads(m))
            except json.JSONDecodeError:
                pass
    return records


def collect_outputs(aws, bucket, run_id, out_dir, max_bytes):
    prefix = f"healthomics-runs/{run_id}/"
    d = aws.json("s3api", "list-objects-v2", "--bucket", bucket, "--prefix", prefix, check=False) or {}
    objs = d.get("Contents", [])
    rows = []
    for o in objs:
        rel = o["Key"][len(prefix):]
        # 接頭辞そのもの（healthomics-runs/<id>/、0バイト）や「フォルダ」のオブジェクトは飛ばす
        if not rel or rel.endswith("/"):
            continue
        got = False
        if o["Size"] <= max_bytes:
            dest = out_dir / "outputs" / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            r = aws.run("s3", "cp", "--only-show-errors", f"s3://{bucket}/{o['Key']}", str(dest))
            got = r.returncode == 0
        rows.append({"path": rel, "size": o["Size"], "downloaded": got})
    return rows


WORKDIR_RE = re.compile(r"/mnt/workflow/[^/\s]+/(\S+?)/work(?:\s|$)")
CALL_RE = re.compile(r"^call-(?P<name>[A-Za-z0-9_]+?)(?:-(?P<idx>\d+)(?:-.*)?)?$")


def task_origin(msgs, params):
    """タスクのログから、呼び出しの経路（例：run_one[2]/inspect_input）と GEO ID を求める。分からなければ "-" """
    path = None
    for m in msgs[:50]:
        mo = WORKDIR_RE.search(m)
        if mo:
            path = mo.group(1)
            break
    if not path:
        return "-", "-"
    parts, idx = [], None
    for seg in path.split("/"):
        mo = CALL_RE.match(seg)
        if not mo:
            parts.append(seg)
            continue
        parts.append(mo.group("name") + (f"[{mo.group('idx')}]" if mo.group("idx") else ""))
        if mo.group("idx") and idx is None:
            idx = int(mo.group("idx"))
    datasets = params.get("datasets") if isinstance(params, dict) else None
    if isinstance(datasets, list) and idx is not None and idx < len(datasets):
        geo = datasets[idx].get("geo_id", "-")
    elif isinstance(params, dict) and isinstance(params.get("spec"), dict):
        geo = params["spec"].get("geo_id", "-")
    else:
        # parameters から引けないときは、ディレクトリ名に入っている GEO ID（例：...geo_idGSE95315）を使う
        mo = re.search(r"GSE\d+", path)
        geo = mo.group(0) if mo else "-"
    return "/".join(parts), geo


def metric_items(rec):
    """manifest のタスクの記録から、資源の予約・使用量らしい数値を取り出す"""
    m = rec.get("metrics")
    if isinstance(m, dict):
        return {k: v for k, v in m.items() if isinstance(v, (int, float))}
    return {k: v for k, v in rec.items()
            if isinstance(v, (int, float)) and re.search(r"(cpu|memory|gpu|storage)", k, re.I)}


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("run_id")
    p.add_argument("--max-download-bytes", type=int, default=10_000_000,
                   help="この大きさ以下の出力ファイルを手元に取得する（既定 10MB）")
    a = p.parse_args()

    env = read_env(REPO_ROOT / "config" / "aws.env")
    aws = Aws(env)
    out_dir = REPO_ROOT / "local" / "runs" / a.run_id
    raw = out_dir / "raw"
    raw.mkdir(parents=True, exist_ok=True)

    # 1. run とタスク
    run = aws.json("omics", "get-run", "--id", a.run_id)
    (raw / "get-run.json").write_text(json.dumps(run, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    task_list = (aws.json("omics", "list-run-tasks", "--id", a.run_id) or {}).get("items", [])
    tasks = []
    for t in task_list:
        d = aws.json("omics", "get-run-task", "--id", a.run_id, "--task-id", t["taskId"], check=False) or t
        tasks.append(d)
    (raw / "tasks.json").write_text(json.dumps(tasks, ensure_ascii=False, indent=2, default=str), encoding="utf-8")

    # 2. ログと manifest
    logs = collect_logs(aws, a.run_id, out_dir)
    manifest = parse_manifest(logs)
    (raw / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2, default=str), encoding="utf-8")

    # 3. S3 の出力
    outputs = collect_outputs(aws, env["S3_BUCKET"], a.run_id, out_dir, a.max_download_bytes)

    # 3.5 タスクとデータ（GEO ID）の対応
    params = run.get("parameters") or {}
    for t in tasks:
        t["_call"], t["_geo"] = task_origin(logs.get(f"run/{a.run_id}/task/{t.get('taskId')}", []), params)
    tasks.sort(key=lambda t: (t["_call"], t.get("creationTime") or ""))
    origin = {str(t.get("taskId")): (t["_geo"], t["_call"]) for t in tasks}

    # 4. 要約
    L = []
    L.append(f"# run {a.run_id} の要約")
    L.append("")
    L.append(f"- 収集日時：{datetime.now().astimezone().isoformat(timespec='seconds')}")
    L.append(f"- run 名：{run.get('name')}")
    L.append(f"- ワークフロー：{run.get('workflowId')}{('（版 ' + run['workflowVersionName'] + '）') if run.get('workflowVersionName') else ''}")
    L.append(f"- 状態：**{run.get('status')}**")
    if run.get("failureReason") or run.get("statusMessage"):
        L.append(f"- 失敗の理由：{run.get('failureReason') or ''} {run.get('statusMessage') or ''}".rstrip())
    L.append(f"- 時刻：作成 {run.get('creationTime')}／開始 {run.get('startTime')}／終了 {run.get('stopTime')}")
    L.append(f"- 所要時間：全体（作成→終了）{fmt_sec(duration(run.get('creationTime'), run.get('stopTime')))}、"
             f"実行（開始→終了）{fmt_sec(duration(run.get('startTime'), run.get('stopTime')))}")
    # DYNAMIC の最大使用量は get-run に無いことがあるので、manifest の run の記録（下の「run 全体」）も見る
    L.append(f"- ストレージ：{run.get('storageType')}"
             + (f"、容量 {run.get('storageCapacity')} GiB" if run.get('storageCapacity') else ""))
    for k in ("logLevel", "retentionMode", "networkingMode", "cacheId", "engineVersion"):
        if run.get(k):
            L.append(f"- {k}：{run.get(k)}")
    L.append("")

    L.append("## タスク")
    L.append("")
    L.append("| データ | 呼び出し | タスク ID | 状態 | CPU | メモリ(GiB) | インスタンス | 実行時間 | キャッシュ | イメージ（ダイジェスト） |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    inst_hours = defaultdict(float)
    for t in tasks:
        sec = duration(t.get("startTime"), t.get("stopTime"))
        if sec and t.get("instanceType"):
            inst_hours[t["instanceType"]] += sec / 3600
        img = t.get("imageDetails") or {}
        # レジストリ部分を除き、「リポジトリ:タグ」とダイジェストの先頭だけを出す
        image = (img.get("image") or "").rsplit("/", 1)[-1].split("@", 1)[0]
        digest = img.get("imageDigest") or ""
        L.append(f"| {t['_geo']} | {t['_call']} | {t.get('taskId')} | {t.get('status')} | {t.get('cpus')} | {t.get('memory')} | {t.get('instanceType') or '-'} | "
                 f"{fmt_sec(sec)} | {t.get('cacheHit')} | {image} {digest[:19]}{'…' if digest else ''} |")
    L.append("")
    if inst_hours:
        L.append("インスタンスごとの実行時間の合計（料金表と照らし合わせる）：" +
                 "、".join(f"{k} {v * 60:.1f}分" for k, v in sorted(inst_hours.items())))
        L.append("")

    task_records = [r for r in manifest if "task" in str(r.get("arn", "")) or r.get("taskId")]
    run_records = [r for r in manifest if r not in task_records]
    if task_records:
        L.append("## 資源の予約と使用量（run manifest）")
        L.append("")
        def rec_origin(r):
            tid = str(r.get("taskId") or str(r.get("arn", "")).rsplit("/", 1)[-1])
            geo, call = origin.get(tid, ("-", r.get("name") or "-"))
            return geo, call, tid
        for r in sorted(task_records, key=lambda r: rec_origin(r)[1]):
            geo, call, tid = rec_origin(r)
            mi = metric_items(r)
            L.append(f"- {geo} {call}（タスク {tid}、{r.get('instanceType', '-')}）："
                     + ("、".join(f"{k}={v:.3g}" if isinstance(v, float) else f"{k}={v}" for k, v in mi.items()) or "数値なし"))
        L.append("")
    if run_records:
        for r in run_records:
            mi = metric_items(r)
            if mi:
                L.append("run 全体（manifest）：" + "、".join(f"{k}={v}" for k, v in mi.items()))
        L.append("")

    failed = [t for t in tasks if t.get("status") not in ("COMPLETED",)]
    if failed or run.get("status") != "COMPLETED":
        L.append("## 失敗・未完了の手がかり")
        L.append("")
        for t in failed:
            L.append(f"### タスク {t['_geo']} {t['_call']}（タスク {t.get('taskId')}、{t.get('status')}）")
            if t.get("statusMessage") or t.get("failureReason"):
                L.append(f"- 理由：{t.get('failureReason') or ''} {t.get('statusMessage') or ''}".rstrip())
            msgs = logs.get(f"run/{a.run_id}/task/{t.get('taskId')}", [])
            L.append(f"- ログ末尾（{min(len(msgs), TAIL_LINES)} 行）：")
            L.append("```")
            L.extend(msgs[-TAIL_LINES:])
            L.append("```")
        for stream in (f"run/{a.run_id}/engine", f"run/{a.run_id}"):
            msgs = logs.get(stream, [])
            errs = [m for m in msgs if re.search(r"error|fail|exception", m, re.I)]
            if errs:
                L.append(f"### {stream} の error / fail を含む行（末尾 {min(len(errs), TAIL_LINES)} 行）")
                L.append("```")
                L.extend(errs[-TAIL_LINES:])
                L.append("```")
        L.append("")

    L.append("## ログ")
    L.append("")
    for name, msgs in sorted(logs.items()):
        L.append(f"- {name}：{len(msgs)} 行（logs/{safe_name(name)}.log）")
    L.append("")

    L.append("## S3 の出力（healthomics-runs/<run ID>/ からの相対パス）")
    L.append("")
    for o in outputs:
        L.append(f"- {o['path']}（{o['size']} bytes）{' → outputs/ に取得' if o['downloaded'] else ''}")
    if not outputs:
        L.append("- なし")
    L.append("")

    (out_dir / "summary.md").write_text("\n".join(L), encoding="utf-8")
    print("\n".join(L))
    print(f"\n保存先: {out_dir.relative_to(REPO_ROOT)}/", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
