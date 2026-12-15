version 1.1

# B・本番：SRA 形式のファイルを FASTQ（gz）にする（docs/architecture.md 1節・2節）。1試料の run（SRR）を scatter で1つずつ処理する。
# 入力の SRA は、run の外で scripts/copy_sra.sh が東京の S3 に写したもの（run はインターネットに出られない。8節の10）。
# 1つのタスク（fasterq_dump）で、spot 数の確認 → fasterq-dump → pigz で圧縮 → 圧縮したものを読み直してリードの数と長さを集計。
#   展開した FASTQ（SRR9201794 で約 270 GB の見込み）をタスクの間で受け渡さないため、1つのタスクにまとめた。
# 10x Chromium 3'（R1 = 細胞バーコード＋UMI、R2 = cDNA）を前提にする。SRA の spot の中のリードの並び（read_lengths）と、
#   そのうちどれが R1・R2 か（r1_read・r2_read。1 始まり）を入力で受け取る。R1・R2 以外のリード（I1 など）は圧縮せずに消す。
#   - GSE132188（SRR9201794）：リードは2本（26 + 151）。r1_read = 1、r2_read = 2（版1と同じ）
#   - GSE146736：リードは3本（I1 8 + R1 26 + R2 58。I1・R1 は technical）。r1_read = 2、r2_read = 3
#   出力のファイル名は fasterq-dump のリードの番号のまま（<run>_<r1_read>.fastq.gz・<run>_<r2_read>.fastq.gz）。
# fasterq-dump の指定（2026-11-19 で SRR9201794 の先頭 5,000 spot を vdb-dump・fastq-dump で確かめた）
#   - --split-files：リードごとに別のファイルに。長さ0のリードでリードの対応がずれないことは、集計で R1・R2・spot 数の一致を確かめ、違えば止める。
#   - --include-technical：technical と登録されたリード（GSE146736 の I1・R1）も出す。無いとバーコードのリードが消える。
#   - -t（一時ファイル）：作業ディレクトリの下の fasterq_tmp。ソケットは使わないので、パスの長さの上限（AF_UNIX の 107 文字）は関係しない
#     （tests/test_sra_to_fastq_synthetic.py で、200 文字を超える作業ディレクトリで通ることを確かめる）。
#   - --size-check off：DYNAMIC ストレージは使った分だけ増えるので、開始時の空き容量で止めない（df は記録する）。
# コンテナ（fastq イメージ）の URI は入力で受け取る。ECR の URI はコミットしない。
# 資源（2026-11-19）：16 vCPU・32 GiB（omics.c.4xlarge）・打ち切り 10 時間（run ごと）。
# 版2（2026-11-21）：1試料の複数の run（レーン）を受け取る形（Array と scatter）にし、リードの並びを入力にした。
# 版3（2026-11-25）：タスクの vCPU を run の spot 数（expected_spots）で変える。GSE288441 の小さい run（0.3〜3 千万 spot）でも
#   16 vCPU のインスタンスを1つずつ使い、費用の 76% を占めた（メモリの最大は 3.3 GiB）。
#   spot 数 < small_max_spots（既定 5 千万）→ cpu_small（既定 4）、< medium_max_spots（既定 2 億）→ cpu_medium（既定 8）、それ以上 → cpu_large（既定 16）。
#   メモリは 1 vCPU あたり 2 GiB（c 系列の大きさ。4 vCPU で 8 GiB）。spot 数は開始の前に分かる値なので、ファイルの大きさ（size()）は使わない。
#   scripts/wdl_resources.py は式の値を読まないので、run の前の表示はタスクの既定（16 vCPU・32 GiB。上の端）になる。

workflow sra_to_fastq {
  input {
    Array[String] run_accessions
    Array[File] sras
    Array[Int] expected_spots
    Array[Int] read_lengths = [26, 151]
    Int r1_read = 1
    Int r2_read = 2
    String container_fastq
    Int small_max_spots = 50000000
    Int medium_max_spots = 200000000
    Int cpu_small = 4
    Int cpu_medium = 8
    Int cpu_large = 16
  }

  parameter_meta {
    run_accessions: "SRA の run（例：[\"SRR9201794\"]）。1試料の全レーン。出力のファイル名の先頭に付ける"
    sras: "SRA 形式のファイル（run_accessions と同じ順。scripts/copy_sra.sh が s3://<S3_BUCKET>/raw/sra/<SRR>/<SRR> に写したもの）"
    expected_spots: "run ごとの spot 数の期待値（ENA の read_count。run_accessions と同じ順）。SRA の spot 数と違えば、fasterq-dump の前に止める"
    read_lengths: "spot の中のリードの長さ（SRA の並び。例：10x v2 は [26, 151]、I1 を含む GSE146736 は [8, 26, 58]）。先頭の spot で違えば止め、全体の集計では記録だけする"
    r1_read: "R1（細胞バーコード＋UMI）が何本目のリードか（1 始まり）"
    r2_read: "R2（cDNA）が何本目のリードか（1 始まり）"
    container_fastq: "fastq イメージの URI（ECR、タグ付き）"
    small_max_spots: "spot 数がこれ未満の run は cpu_small の vCPU（版3）"
    medium_max_spots: "spot 数がこれ未満の run は cpu_medium の vCPU。それ以上は cpu_large（版3）"
    cpu_small: "小さい run の vCPU（メモリは 1 vCPU あたり 2 GiB）"
    cpu_medium: "中くらいの run の vCPU"
    cpu_large: "大きい run の vCPU"
  }

  # リードの長さを文字列の並びにする（コマンドの中で「8,26,58」の形に並べるため。sep() は文字列の並びを取る）
  scatter (n in read_lengths) {
    String read_length_text = "~{n}"
  }

  scatter (i in range(length(run_accessions))) {
    # run の spot 数で vCPU を決める（版3）
    Int run_cpu = if expected_spots[i] < small_max_spots then cpu_small
                  else if expected_spots[i] < medium_max_spots then cpu_medium
                  else cpu_large
    call fasterq_dump {
      input:
        run_accession = run_accessions[i],
        sra = sras[i],
        expected_spots = expected_spots[i],
        read_lengths = read_length_text,
        r1_read = r1_read,
        r2_read = r2_read,
        container_fastq = container_fastq,
        cpu = run_cpu,
        memory = "~{run_cpu * 2} GiB"
    }
  }

  output {
    Array[File] r1_fastq_gz = fasterq_dump.r1_fastq_gz
    Array[File] r2_fastq_gz = fasterq_dump.r2_fastq_gz
    Array[File] read_stats = fasterq_dump.read_stats
  }
}

# 出力：<run_accession>_<r1_read>.fastq.gz（R1）、<run_accession>_<r2_read>.fastq.gz（R2）、<run_accession>.read_stats.tsv（集計）。
# 集計（key と value の2列）：spot 数（SRA と期待値）、R1・R2 のリードの数・塩基数・最短・最長・長さごとの数、
#   期待した長さと一致したか、gz の大きさと sha256、各段階の秒数、作業ディレクトリの使用量の最大（30 秒ごとに du で測る）。
# リードの数が R1・R2・spot 数で一致しなければ、集計をログに出してから止める（STARsolo は R1・R2 の対応を前提にするため）。
task fasterq_dump {
  input {
    String run_accession
    File sra
    Int expected_spots
    Array[String] read_lengths
    Int r1_read
    Int r2_read
    String container_fastq
    Int cpu = 16
    String memory = "32 GiB"
    String timeout = "10h"
  }

  Int n_reads = length(read_lengths)
  String expected_r1_length = read_lengths[r1_read - 1]
  String expected_r2_length = read_lengths[r2_read - 1]

  command <<<
    set -euo pipefail
    acc="~{run_accession}"
    r1i=~{r1_read}
    r2i=~{r2_read}
    if [ "$r1i" -lt 1 ] || [ "$r2i" -lt 1 ] || [ "$r1i" -gt ~{n_reads} ] || [ "$r2i" -gt ~{n_reads} ] || [ "$r1i" -eq "$r2i" ]; then
      echo "エラー: r1_read（${r1i}）・r2_read（${r2i}）は 1〜~{n_reads} の違う番号にしてください" >&2
      exit 1
    fi
    stats="${acc}.read_stats.tsv"
    fasterq-dump --version
    pigz --version
    # sra-tools の設定（~/.ncbi）を作業ディレクトリの下に置く（コンテナの HOME に書けない場合に備える）
    export HOME="$PWD/home"
    mkdir -p "$HOME"
    # 手元のファイルとして読ませる（/ を含まない名前だと、アクセッションとして取りに行こうとする。run はインターネットに出られない）
    sra_path="~{sra}"
    case "$sra_path" in */*) ;; *) sra_path="./$sra_path" ;; esac
    ls -l "$sra_path"
    df -h . || true

    # 作業ディレクトリの使用量の最大を 30 秒ごとに記録する（ストレージの見積もり用。失敗しても止めない）
    echo 0 > peak_work_bytes.txt
    (
      set +e
      while true; do
        b=$(du -sb . 2>/dev/null | cut -f1)
        b=${b:-0}
        if [ "$b" -gt "$(cat peak_work_bytes.txt)" ]; then echo "$b" > peak_work_bytes.txt; fi
        sleep 30
      done
    ) &
    monitor_pid=$!
    trap 'kill "$monitor_pid" 2>/dev/null || true' EXIT

    # 1. spot 数と先頭の spot のリードの長さを確かめる（違えば、時間のかかる fasterq-dump の前に止める）
    n_spots_sra=$(vdb-dump --info "$sra_path" | awk -F ':' '$1 ~ /^SEQ[[:space:]]*$/ { gsub(/[^0-9]/, "", $2); print $2 }')
    first_len=$(vdb-dump -R 1 -C READ_LEN "$sra_path" | awk -F ':' '/READ_LEN/ { gsub(/[[:space:]]/, "", $2); print $2 }')
    echo "SRA の spot 数: ${n_spots_sra:-不明}（期待値 ~{expected_spots}）、先頭の spot のリードの長さ: ${first_len:-不明}"
    if [ "${n_spots_sra:-}" != "~{expected_spots}" ]; then
      echo "エラー: SRA の spot 数（${n_spots_sra:-不明}）が期待値（~{expected_spots}）と違います" >&2
      exit 1
    fi
    if [ "${first_len:-}" != "~{sep(",", read_lengths)}" ]; then
      echo "エラー: 先頭の spot のリードの長さ（${first_len:-不明}）が期待（~{sep(",", read_lengths)}）と違います" >&2
      exit 1
    fi

    # 2. fasterq-dump（展開した FASTQ を fq/ に。一時ファイルは作業ディレクトリの下の fasterq_tmp）
    mkdir -p fq fasterq_tmp
    t0=$(date +%s)
    fasterq-dump "$sra_path" --split-files --include-technical --size-check off \
      -O fq -o "${acc}.fastq" -t "$PWD/fasterq_tmp" -e ~{cpu}
    t1=$(date +%s)
    ls -l fq
    du -sb fq fasterq_tmp || true
    rm -rf fasterq_tmp || echo "警告: fasterq_tmp を消せませんでした" >&2
    # 出力はリードの本数（~{n_reads}）と同じ数のファイルのはず（対にならないリードのファイルなどがあれば止める）
    found=$(cd fq && ls | LC_ALL=C sort | tr '\n' ' ')
    expected_files=$(for i in $(seq 1 ~{n_reads}); do echo "${acc}_${i}.fastq"; done | LC_ALL=C sort | tr '\n' ' ')
    if [ "$found" != "$expected_files" ]; then
      echo "エラー: fasterq-dump の出力がリードの本数（~{n_reads}）と合いません: ${found}（期待: ${expected_files}）" >&2
      exit 1
    fi
    fq_bytes_1=$(stat -c %s "fq/${acc}_${r1i}.fastq")
    fq_bytes_2=$(stat -c %s "fq/${acc}_${r2i}.fastq")
    # R1・R2 以外のリード（I1 など）は使わないので、大きさだけ記録して消す
    other_reads=""
    for i in $(seq 1 ~{n_reads}); do
      if [ "$i" != "$r1i" ] && [ "$i" != "$r2i" ]; then
        other_reads="${other_reads}${i}:$(stat -c %s "fq/${acc}_${i}.fastq") "
        rm -f "fq/${acc}_${i}.fastq"
      fi
    done

    # 3. 圧縮（大きい R2 から。圧縮した後に展開したものを消し、ストレージの最大を抑える）
    for i in "$r2i" "$r1i"; do
      pigz -p ~{cpu} -c "fq/${acc}_${i}.fastq" > "${acc}_${i}.fastq.gz"
      rm -f "fq/${acc}_${i}.fastq"
    done
    t2=$(date +%s)

    # 4. 圧縮したものを読み直して集計する（gz が壊れていないことの確かめも兼ねる）。R1・R2 と sha256 を並行に
    # （wait は使用量の記録の背景処理を待たないよう、pid を指定する）
    pids=""
    for k in 1 2; do
      if [ "$k" = 1 ]; then i="$r1i"; else i="$r2i"; fi
      pigz -dc "${acc}_${i}.fastq.gz" | awk -v r="r${k}" '
        NR % 4 == 2 { n++; len = length($0); b += len; c[len]++; if (n == 1 || len < mn) mn = len; if (len > mx) mx = len }
        END {
          printf "%s_reads\t%d\n%s_bases\t%d\n%s_min_length\t%d\n%s_max_length\t%d\n", r, n, r, b, r, mn + 0, r, mx + 0
          for (k in c) printf "%s_length:%d\t%d\n", r, k, c[k]
        }' > "stats_r${k}.tsv" &
      pids="$pids $!"
      sha256sum "${acc}_${i}.fastq.gz" | cut -d ' ' -f 1 > "sha256_r${k}.txt" &
      pids="$pids $!"
    done
    for p in $pids; do wait "$p"; done
    t3=$(date +%s)

    v() { awk -F '\t' -v k="$1" '$1 == k { print $2 }' "$2"; }
    r1_reads=$(v r1_reads stats_r1.tsv)
    r2_reads=$(v r2_reads stats_r2.tsv)
    yn() { if [ "$1" = "$2" ]; then echo yes; else echo no; fi; }
    r1_len_ok=$(yn "$(v r1_min_length stats_r1.tsv),$(v r1_max_length stats_r1.tsv)" "~{expected_r1_length},~{expected_r1_length}")
    r2_len_ok=$(yn "$(v r2_min_length stats_r2.tsv),$(v r2_max_length stats_r2.tsv)" "~{expected_r2_length},~{expected_r2_length}")
    reads_ok=$(yn "${r1_reads},${r2_reads}" "${n_spots_sra},${n_spots_sra}")
    kill "$monitor_pid" 2>/dev/null || true
    {
      printf 'key\tvalue\n'
      printf 'run_accession\t%s\n' "$acc"
      printf 'n_spots_sra\t%s\n' "$n_spots_sra"
      printf 'expected_spots\t%s\n' "~{expected_spots}"
      printf 'read_lengths_expected\t%s\n' "~{sep(",", read_lengths)}"
      printf 'r1_read\t%s\n' "$r1i"
      printf 'r2_read\t%s\n' "$r2i"
      printf 'other_reads_deleted\t%s\n' "${other_reads:-none}"
      printf 'reads_match_spots\t%s\n' "$reads_ok"
      printf 'expected_r1_length\t%s\n' "~{expected_r1_length}"
      printf 'r1_length_matches\t%s\n' "$r1_len_ok"
      printf 'expected_r2_length\t%s\n' "~{expected_r2_length}"
      printf 'r2_length_matches\t%s\n' "$r2_len_ok"
      awk -F '\t' '!/_length:/' stats_r1.tsv stats_r2.tsv
      awk -F '\t' '/_length:/' stats_r1.tsv stats_r2.tsv | LC_ALL=C sort -t ':' -k1,1 -k2,2n
      printf 'r1_fastq_bytes\t%s\n' "$fq_bytes_1"
      printf 'r2_fastq_bytes\t%s\n' "$fq_bytes_2"
      printf 'r1_fastq_gz_bytes\t%s\n' "$(stat -c %s "${acc}_${r1i}.fastq.gz")"
      printf 'r2_fastq_gz_bytes\t%s\n' "$(stat -c %s "${acc}_${r2i}.fastq.gz")"
      printf 'r1_fastq_gz_sha256\t%s\n' "$(cat sha256_r1.txt)"
      printf 'r2_fastq_gz_sha256\t%s\n' "$(cat sha256_r2.txt)"
      printf 'seconds_fasterq_dump\t%s\n' "$((t1 - t0))"
      printf 'seconds_compress\t%s\n' "$((t2 - t1))"
      printf 'seconds_verify\t%s\n' "$((t3 - t2))"
      printf 'peak_work_bytes\t%s\n' "$(cat peak_work_bytes.txt)"
      printf 'fasterq_dump_version\t%s\n' "$(fasterq-dump --version 2>&1 | awk 'NF { print $NF; exit }')"
    } > "$stats"
    cat "$stats"
    rm -rf fq stats_r1.tsv stats_r2.tsv sha256_r1.txt sha256_r2.txt peak_work_bytes.txt home || true
    if [ "$reads_ok" != yes ]; then
      echo "エラー: リードの数が R1（${r1_reads}）・R2（${r2_reads}）・spot 数（${n_spots_sra}）で一致しません" >&2
      exit 1
    fi
  >>>

  runtime {
    container: container_fastq
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File r1_fastq_gz = "~{run_accession}_~{r1_read}.fastq.gz"
    File r2_fastq_gz = "~{run_accession}_~{r2_read}.fastq.gz"
    File read_stats = "~{run_accession}.read_stats.tsv"
  }
}
