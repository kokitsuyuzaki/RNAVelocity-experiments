version 1.1

# 本番：1細胞 = 1 run の SRA（Smart-seq 型。RamDA-seq の GSE98664）を、細胞のグループ（時点）ごとに、10x と同じ形の R1・R2 の fastq.gz にまとめる
# （docs/architecture.md 12節の20、docs/reports/GSE98664/summary.md 3節・7節）。
# STAR 2.7.11b は --soloType SmartSeq と --soloFeatures Velocyto を同時に使えない。そこで、細胞ごとに仮の細胞バーコード（16 塩基）、
#   リードごとに違う仮の UMI（12 塩基）を R1 として作り、fastq_counts（CB_UMI_Simple、照合 Exact・UMI Exact・鎖 Unstranded）で数える（案 A）。
#   UMI がリードごとに違うので、重複の除去は起きず、リードの数を数える（PCR の重複も数える。2026-11-29 受託者判断）。
# 入力の SRA は、run の外で scripts/copy_sra.sh が東京の S3 に写したもの（run はインターネットに出られない。8節の10）。
# 細胞の情報（細胞 ID・グループ・仮のバーコード・run・spot 数）は同じ長さの並びで受け取る。グループごとに1タスク（scatter）で、
#   そのグループの細胞だけを選んで渡す（入れ子の並び Array[Array[File]] は使わない）。
# 1つのタスク（cells_to_pseudo10x）で、細胞ごとに（並行に）spot 数の確認 → fasterq-dump → 仮の R1・R2 を作って圧縮 → 集計し、
#   細胞の順に gz をつなげる（gzip は複数のメンバーをつなげたものも1つのファイルとして読める。STAR の --readFilesCommand zcat も同じ）。
# 仮の UMI：細胞の中のリードの番号 k（1 から）を 4 進の 12 桁（A=0・C=1・G=2・T=3）にしたもの。前半 6 桁と後半 6 桁が同じ塩基だけ
#   （AAAAAA AAAAAA など）になる番号は飛ばす（STARsolo は同じ塩基だけの UMI を数えない。tests/test_starsolo_smartseq_synthetic.py）。
#   12 桁で 16,777,215 リードまで（GSE98664 の最大は約 770 万）。超えたら止める。
#   タスクの入力 umi_start_index（既定 0）は番号の始まりで、テスト（飛ばす番号・桁あふれの確かめ）のためだけに変える。
# 仮の R1 の品質は全て I（Phred 40）。リードの名前は <バーコード>_<k>（R1・R2 で同じ）。R2 は SRA のリードのまま（長さはそのまま。著者が切った後）。
# コンテナ（fastq イメージ）の URI は入力で受け取る。ECR の URI はコミットしない。
# 資源：16 vCPU・32 GiB（omics.c.4xlarge）・打ち切り 6 時間（グループごと）。細胞を parallel_cells 個ずつ並行に処理する（各 fasterq-dump は 2 スレッド）。

workflow sra_cells_to_fastq {
  input {
    String sample_id
    Array[String] group_ids
    Array[String] cell_groups
    Array[String] cell_ids
    Array[String] cell_barcodes
    Array[String] run_accessions
    Array[File] sras
    Array[Int] expected_spots
    String container_fastq
    Int parallel_cells = 8
  }

  parameter_meta {
    sample_id: "出力のファイル名の先頭に付ける名前（例：GSE98664_TC）。fastq_counts の sample_id と同じ"
    group_ids: "細胞のグループ（時点。例：[\"00h\", \"12h\", ...]）。グループごとに1タスクで、出力はグループごとの R1・R2"
    cell_groups: "細胞ごとのグループ（group_ids のどれか。以下の cell_* と同じ長さ・同じ順）"
    cell_ids: "細胞 ID（例：RamDA_mESC_00h_A04）"
    cell_barcodes: "細胞ごとの仮の細胞バーコード（ACGT の 16 塩基。fastq_counts のホワイトリストと同じ）"
    run_accessions: "細胞ごとの SRA の run（1細胞 = 1 run）"
    sras: "SRA 形式のファイル（run_accessions と同じ順。s3://<S3_BUCKET>/raw/sra/<SRR>/<SRR>）か、登録者の FASTQ（gz。raw/fastq_src/<SRR>/<SRR>.fastq.gz）"
    expected_spots: "run ごとの spot 数の期待値（ENA の read_count）。違えば止める"
    container_fastq: "fastq イメージの URI（ECR、タグ付き）"
    parallel_cells: "1タスクの中で並行に処理する細胞の数"
  }

  scatter (g in group_ids) {
    # グループ g の細胞だけを選ぶ
    scatter (i in range(length(cell_ids))) {
      if (cell_groups[i] == g) {
        String sel_cell = cell_ids[i]
        String sel_barcode = cell_barcodes[i]
        String sel_run = run_accessions[i]
        File sel_sra = sras[i]
        String sel_spots = "~{expected_spots[i]}"   # タスクのコマンドで sep() に渡すため文字列にする
      }
    }
    call cells_to_pseudo10x {
      input:
        sample_id = sample_id,
        group_id = g,
        cell_ids = select_all(sel_cell),
        cell_barcodes = select_all(sel_barcode),
        run_accessions = select_all(sel_run),
        sras = select_all(sel_sra),
        expected_spots = select_all(sel_spots),
        parallel_cells = parallel_cells,
        container_fastq = container_fastq
    }
  }

  output {
    Array[File] r1_fastq_gz = cells_to_pseudo10x.r1_fastq_gz
    Array[File] r2_fastq_gz = cells_to_pseudo10x.r2_fastq_gz
    Array[File] cell_stats = cells_to_pseudo10x.cell_stats
    Array[File] group_stats = cells_to_pseudo10x.group_stats
  }
}

# 出力：<sample_id>_<group_id>_R1.fastq.gz（仮のバーコード 16 ＋ 仮の UMI 12 = 28 bp）、<sample_id>_<group_id>_R2.fastq.gz（cDNA）、
#   <sample_id>_<group_id>.cells.tsv（細胞ごと：細胞 ID・バーコード・run・入力の形〔sra か fastq_gz〕・spot 数の期待値・リードの数・塩基数・最短・最長・最後の UMI の番号）、
#   <sample_id>_<group_id>.group_stats.tsv（key と value：細胞数・リードの数・gz の大きさと sha256・読み直したリードの数・秒数・作業ディレクトリの最大）。
# 入力は SRA 形式のほか、登録者の FASTQ（gz。先頭の2バイトで見分ける）も受け付ける（版2。GSE98664 の SRR5516740・SRR5517136 は
#   公開の S3〔sra-pub-run-odp〕に SRA の正規化したファイルが無く、登録者の FASTQ〔sra-pub-src-1〕だけがある）。FASTQ のときは spot 数の確認の代わりに、
#   リードの数を期待値（ENA の read_count）と比べる。
# 次のときは止める：グループに細胞が無い、並びの長さが違う、バーコードが ACGT の 16 塩基でない・重複、SRA の spot 数が期待値と違う、
#   fasterq-dump の出力のファイルが1つでない（片側のリードのはず）、リードの数が spot 数と違う、UMI の番号が 12 桁を超える、
#   つなげた gz を読み直したリードの数が細胞の合計と違う。
task cells_to_pseudo10x {
  input {
    String sample_id
    String group_id
    Array[String] cell_ids
    Array[String] cell_barcodes
    Array[String] run_accessions
    Array[File] sras
    Array[String] expected_spots
    Int parallel_cells = 8
    Int umi_start_index = 0
    String container_fastq
    Int cpu = 16
    String memory = "32 GiB"
    String timeout = "6h"
  }

  String prefix = "~{sample_id}_~{group_id}"

  command <<<
    set -euo pipefail
    prefix="~{prefix}"
    fasterq-dump --version
    pigz --version
    export HOME="$PWD/home"
    mkdir -p "$HOME" cells
    cells=(~{sep(" ", cell_ids)})
    bcs=(~{sep(" ", cell_barcodes)})
    runs=(~{sep(" ", run_accessions)})
    sras=(~{sep(" ", sras)})
    spots=(~{sep(" ", expected_spots)})
    n=${#cells[@]}
    if [ "$n" -lt 1 ]; then echo "エラー: グループ ~{group_id} に細胞がありません" >&2; exit 1; fi
    for a in "${#bcs[@]}" "${#runs[@]}" "${#sras[@]}" "${#spots[@]}"; do
      if [ "$a" != "$n" ]; then echo "エラー: 細胞の並びの長さが違います（細胞 ${n}、他 ${a}）" >&2; exit 1; fi
    done
    for b in "${bcs[@]}"; do
      if ! echo "$b" | grep -Eq '^[ACGT]{16}$'; then echo "エラー: バーコードが ACGT の 16 塩基ではありません: ${b}" >&2; exit 1; fi
    done
    if [ "$(printf '%s\n' "${bcs[@]}" | sort | uniq -d | wc -l)" != 0 ]; then echo "エラー: バーコードに重複があります" >&2; exit 1; fi
    # 細胞の一覧（番号・細胞 ID・バーコード・run・SRA・spot 数）
    : > manifest.tsv
    for i in $(seq 0 $((n - 1))); do
      p="${sras[$i]}"
      case "$p" in */*) ;; *) p="./$p" ;; esac
      printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$i" "${cells[$i]}" "${bcs[$i]}" "${runs[$i]}" "$p" "${spots[$i]}" >> manifest.tsv
    done
    df -h . || true

    # 作業ディレクトリの使用量の最大を 30 秒ごとに記録する（失敗しても止めない）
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

    # 1細胞の処理（cells/<番号>/ に r1.fastq.gz・r2.fastq.gz・stats.tsv を作る。失敗したら cells/<番号>/error に理由を書いて 1 を返す）
    one_cell() {
      set -euo pipefail
      local idx="$1" cell="$2" bc="$3" acc="$4" sra="$5" exp="$6"
      local d="cells/${idx}"
      mkdir -p "$d/fq" "$d/tmp"
      fail() { echo "$*" > "$d/error"; echo "エラー: ${cell}（${acc}）: $*" >&2; return 1; }
      local ns fmt
      if [ "$(head -c 2 "$sra" | od -An -tx1 | tr -d ' \n')" = 1f8b ]; then
        # 登録者の FASTQ（gz）：SRA の正規化したファイルが公開の S3 に無い run（GSE98664 の2細胞）。リードの数は最後に期待値と比べる
        fmt=fastq_gz
        ns="$exp"
        pigz -dc "$sra" > "$d/fq/${acc}.fastq" || { fail "FASTQ（gz）を展開できませんでした"; return 1; }
      else
        fmt=sra
        ns=$(vdb-dump --info "$sra" | awk -F ':' '$1 ~ /^SEQ[[:space:]]*$/ { gsub(/[^0-9]/, "", $2); print $2 }')
        [ "${ns:-}" = "$exp" ] || { fail "SRA の spot 数（${ns:-不明}）が期待値（${exp}）と違います"; return 1; }
        fasterq-dump "$sra" --split-files --size-check off -O "$d/fq" -o "${acc}.fastq" -t "$PWD/$d/tmp" -e 2 > "$d/fasterq.log" 2>&1 \
          || { fail "fasterq-dump が失敗しました: $(tail -n 3 "$d/fasterq.log" | tr '\n' ' ')"; return 1; }
      fi
      rm -rf "$d/tmp"
      local fq
      fq=$(ls "$d/fq")
      [ "$(echo "$fq" | wc -l | tr -d ' ')" = 1 ] || { fail "fasterq-dump の出力が1つではありません: $(echo "$fq" | tr '\n' ' ')"; return 1; }
      # 仮の R1（バーコード ＋ UMI）と R2（元のリード）を作る。awk の出力を pigz に流す
      awk -v k0=~{umi_start_index} -v bc="$bc" -v r1="pigz -p 1 -c > $d/r1.fastq.gz" -v r2="pigz -p 1 -c > $d/r2.fastq.gz" -v st="$d/stats.tsv" \
          -v cell="$cell" -v acc="$acc" -v ns="$ns" -v fmt="$fmt" '
        BEGIN {
          split("A C G T", B, " ")
          for (x = 0; x < 4096; x++) { s = ""; y = x; for (j = 0; j < 6; j++) { s = B[y % 4 + 1] s; y = int(y / 4) }; T[x] = s }
          q = "IIIIIIIIIIIIIIIIIIIIIIIIIIII"
          k = k0
        }
        NR % 4 == 1 {
          k++
          hi = int(k / 4096); lo = k % 4096
          if (hi == lo && (lo == 0 || lo == 1365 || lo == 2730 || lo == 4095)) { k++; hi = int(k / 4096); lo = k % 4096 }
          if (hi >= 4096) { print "UMI の番号が 12 桁を超えました" > "/dev/stderr"; bad = 1; exit 3 }
          name = "@" bc "_" k
          print name | r1; print bc T[hi] T[lo] | r1; print "+" | r1; print q | r1
          print name | r2
          next
        }
        NR % 4 == 2 { n++; len = length($0); b += len; if (n == 1 || len < mn) mn = len; if (len > mx) mx = len; print | r2; next }
        NR % 4 == 3 { print "+" | r2; next }
        { print | r2 }
        END {
          if (bad) exit 3
          close(r1); close(r2)
          printf "%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\n", cell, bc, acc, fmt, ns, n, b, mn + 0, mx + 0, k > st
        }' "$d/fq/$fq" || { fail "仮の R1・R2 を作れませんでした"; return 1; }
      rm -rf "$d/fq"
      local nr
      nr=$(cut -f 6 "$d/stats.tsv")
      [ "$nr" = "$ns" ] || { fail "リードの数（${nr}）が spot 数の期待値（${ns}）と違います"; return 1; }
    }
    export -f one_cell

    # 2. 細胞ごとの処理（parallel_cells 個ずつ並行に）。1つでも失敗したら、全部終わってから止める
    t0=$(date +%s)
    set +e
    tr '\t' '\n' < manifest.tsv | xargs -d '\n' -n 6 -P ~{parallel_cells} bash -c 'one_cell "$@"' _
    rc=$?
    set -e
    t1=$(date +%s)
    if [ "$rc" != 0 ] || ls cells/*/error > /dev/null 2>&1; then
      echo "エラー: 細胞の処理に失敗しました（xargs の終了コード ${rc}）:" >&2
      for e in cells/*/error; do [ -f "$e" ] && echo "  ${e}: $(cat "$e")" >&2; done
      exit 1
    fi

    # 3. 細胞の順に gz をつなげる（つなげた細胞の分は消す）
    : > "${prefix}_R1.fastq.gz"
    : > "${prefix}_R2.fastq.gz"
    {
      printf 'cell_id\tbarcode\trun_accession\tinput_format\tn_spots_expected\tn_reads\tn_bases\tmin_length\tmax_length\tlast_umi_index\n'
      for i in $(seq 0 $((n - 1))); do cat "cells/${i}/stats.tsv"; done
    } > "${prefix}.cells.tsv"
    for i in $(seq 0 $((n - 1))); do
      cat "cells/${i}/r1.fastq.gz" >> "${prefix}_R1.fastq.gz"
      cat "cells/${i}/r2.fastq.gz" >> "${prefix}_R2.fastq.gz"
      rm -rf "cells/${i}"
    done
    t2=$(date +%s)

    # 4. 読み直してリードの数を確かめる（gz が壊れていないことの確かめも兼ねる）。sha256 と並行に
    total=$(awk -F '\t' 'NR > 1 { s += $6 } END { print s + 0 }' "${prefix}.cells.tsv")
    (pigz -dc "${prefix}_R1.fastq.gz" | awk 'END { print NR / 4 }' > n_r1.txt) &
    p1=$!
    (pigz -dc "${prefix}_R2.fastq.gz" | awk 'END { print NR / 4 }' > n_r2.txt) &
    p2=$!
    (sha256sum "${prefix}_R1.fastq.gz" | cut -d ' ' -f 1 > sha_r1.txt) &
    p3=$!
    (sha256sum "${prefix}_R2.fastq.gz" | cut -d ' ' -f 1 > sha_r2.txt) &
    p4=$!
    for p in "$p1" "$p2" "$p3" "$p4"; do wait "$p"; done
    t3=$(date +%s)
    kill "$monitor_pid" 2>/dev/null || true
    {
      printf 'key\tvalue\n'
      printf 'sample_id\t%s\n' "~{sample_id}"
      printf 'group_id\t%s\n' "~{group_id}"
      printf 'n_cells\t%s\n' "$n"
      printf 'n_reads\t%s\n' "$total"
      printf 'n_bases\t%s\n' "$(awk -F '\t' 'NR > 1 { s += $7 } END { print s + 0 }' "${prefix}.cells.tsv")"
      printf 'min_length\t%s\n' "$(awk -F '\t' 'NR > 1 && (m == "" || $8 + 0 < m + 0) { m = $8 } END { print m }' "${prefix}.cells.tsv")"
      printf 'max_length\t%s\n' "$(awk -F '\t' 'NR > 1 && $9 + 0 > m + 0 { m = $9 } END { print m + 0 }' "${prefix}.cells.tsv")"
      printf 'n_cells_fastq_gz\t%s\n' "$(awk -F '\t' 'NR > 1 && $4 == "fastq_gz"' "${prefix}.cells.tsv" | wc -l | tr -d ' ')"
      printf 'r1_reads_reread\t%s\n' "$(cat n_r1.txt)"
      printf 'r2_reads_reread\t%s\n' "$(cat n_r2.txt)"
      printf 'r1_fastq_gz_bytes\t%s\n' "$(stat -c %s "${prefix}_R1.fastq.gz")"
      printf 'r2_fastq_gz_bytes\t%s\n' "$(stat -c %s "${prefix}_R2.fastq.gz")"
      printf 'r1_fastq_gz_sha256\t%s\n' "$(cat sha_r1.txt)"
      printf 'r2_fastq_gz_sha256\t%s\n' "$(cat sha_r2.txt)"
      printf 'seconds_cells\t%s\n' "$((t1 - t0))"
      printf 'seconds_concat\t%s\n' "$((t2 - t1))"
      printf 'seconds_verify\t%s\n' "$((t3 - t2))"
      printf 'peak_work_bytes\t%s\n' "$(cat peak_work_bytes.txt)"
      printf 'fasterq_dump_version\t%s\n' "$(fasterq-dump --version 2>&1 | awk 'NF { print $NF; exit }')"
    } > "${prefix}.group_stats.tsv"
    cat "${prefix}.group_stats.tsv"
    rm -rf cells home manifest.tsv n_r1.txt n_r2.txt sha_r1.txt sha_r2.txt peak_work_bytes.txt || true
    if [ "$(cat "${prefix}.group_stats.tsv" | awk -F '\t' '$1 == "r1_reads_reread" || $1 == "r2_reads_reread" { print $2 }' | sort -u)" != "$total" ]; then
      echo "エラー: 読み直したリードの数が細胞の合計（${total}）と違います" >&2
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
    File r1_fastq_gz = "~{prefix}_R1.fastq.gz"
    File r2_fastq_gz = "~{prefix}_R2.fastq.gz"
    File cell_stats = "~{prefix}.cells.tsv"
    File group_stats = "~{prefix}.group_stats.tsv"
  }
}
