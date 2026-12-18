version 1.1

# B・本番：FASTQ（gz）から STARsolo で spliced/unspliced などの行列を作る（docs/architecture.md 1節・2.2節、8節の1・4）。1試料につき1回。
# starsolo（STAR --soloFeatures Gene GeneFull Velocyto）→ cell_filter（raw の行列から、想定細胞数を変えて細胞の判定をやり直す）。
# 入力
#   - STAR のインデックス：star_index の出力の tar（圧縮しない。8節の4）。タスクの中で展開する。
#   - 細胞バーコードのホワイトリスト（10x v2 は 737K-august-2016.txt。10x の使用許諾で再配布不可。config/references.yaml）。
#   - R1（細胞バーコード＋UMI）・R2（cDNA）の fastq.gz の一覧（sra_to_fastq の出力を S3 の raw/fastq/<SRR>/ に写したもの）。
#     1試料が複数の run（レーン）に分かれているときは、全レーンを同じ順で渡す（STAR の --readFilesIn にカンマ区切りで渡す）。
# STAR の指定（2026-11-20）
#   --soloType CB_UMI_Simple、バーコード・UMI の位置と長さは入力（10x v2 は CB 1〜16、UMI 17〜26）。
#   --soloCellFilter CellRanger2.2 3000 0.99 10（STAR の既定と同じ）。--outSAMtype None（BAM を作らない）。--readFilesCommand zcat。
#   リードは R2（cDNA）を先、R1（バーコード）を後に渡す。UMI の重複除去・バーコードの照合などは STAR の既定のまま。
# 想定細胞数を変えた判定（cell_filter）：Gene の raw の行列から STAR --runMode soloCellFiltering で、
#   CellRanger2.2 <expected_cells> 0.99 10 をやり直す（GSE132188 は 10,000。STAR を流し直さずに済む）。
# コンテナ（fastq イメージ）の URI は入力で受け取る。ECR の URI はコミットしない。
# 資源：starsolo は 16 vCPU・64 GiB（omics.m.4xlarge）・打ち切り 12 時間（版2。版1は 2026-11-20 受託者指定の 128 GiB〔omics.r.4xlarge〕。
#   練習 B の run でメモリ最大 36.9 GiB だったので下げた。docs/architecture.md 12節の10）。
# 版3（2026-11-21）：R1・R2 を Array[File]（1試料の全レーン）にした。1つだけ渡せば版2と同じ。
# 版4（2026-11-24）：starsolo のメモリを入力 starsolo_memory で変えられるようにした（既定は 64 GiB のまま）。
#   小さいゲノム（住血吸虫 WBPS19：run のメモリ最大 23.6 GiB）では 32 GiB（16 vCPU で omics.c.4xlarge）を指定する。値は
#   config/references.yaml の star_index.starsolo_memory（scripts/make_run_inputs.py が渡す）。cell_filter のメモリを 16 → 4 GiB にした
#   （GSE146736 の run で最大 1.4 GiB。Run Analyzer の推奨。docs/architecture.md 12節）。タスクのコマンドは版3と同じ。
# 版5（2026-11-24）：細胞バーコードの照合（--soloCBmatchWLtype）と UMI の重複の除き方（--soloUMIdedup）を入力にした。
#   既定は STAR の既定（1MM_multi・1MM_All）で、版4と同じ結果。MARS-seq（GSE288441）は著者の設定に合わせて 1MM・Exact
#   （config/chemistries.yaml の cb_match_wl_type・umi_dedup。scripts/make_run_inputs.py が渡す）。
# 版6（2026-11-29）：リードの鎖（--soloStrand）を入力 solo_strand にした。既定は STAR の既定（Forward。10x の 3'）で、版5と同じ結果。
#   鎖の区別の無いライブラリ（GSE98664 の RamDA-seq〔Nextera XT〕を sra_cells_to_fastq で 10x の形にしたもの）は Unstranded
#   （config/chemistries.yaml の solo_strand）。Unstranded では、逆向きに重なる2つの遺伝子にかかるリードは、どちらか決められず数えない。
# 版7（2026-11-29）：UMI の絞り込み（--soloUMIfiltering）を入力 umi_filtering にし、常に明示して渡す。既定は STAR の既定
#   （-）で、版6と同じ結果。測定用に、先頭から読むリードの数（--readMapNumber）を入力 read_map_number にした（既定 -1 = 全部。STAR の既定）。
#   GSE98664 の案 A（仮の UMI がリードごとに全部違う）は、Exact・- にする（1MM_All では1塩基違いの仮の UMI がまとめられ、リードの数より少なくなる。
#   合成データのテスト tests/test_sra_cells_to_fastq_synthetic.py）。版6の5時点まとめての run は、集計（Solo counting）が6時間を超えても
#   終わらず止めた（docs/architecture.md 12節の21）。starsolo_stats に umi_filtering・read_map_number と、STAR の Log.out から取った
#   位置合わせ・集計の秒数（seconds_mapping・seconds_solo）を足した。
# 版8（2026-12-05）：FASTQ の代わりに、Cell Ranger の BAM（リードごとに CR・CY・UR・UY のタグがあるもの）を入力 bam で受け取れるようにした
#   （本番 ② GSE122662。公開されているのは Cell Ranger の BAM だけで、SRA の FASTQ は細胞バーコードが失われている）。
#   STAR に --readFilesType SAM SE で BAM を直接読ませ、--soloInputSAMattrBarcodeSeq CR UR・--soloInputSAMattrBarcodeQual CY UY で
#   補正前のバーコード・UMI（CR・UR）とその品質を渡す（FASTQ の R1 と同じ並び：バーコードの後に UMI）。--readFilesCommand は
#   samtools view -@ 4 -F 0x900（展開に 4 スレッド。二次・補助の位置合わせを除き、1つのリードを1回だけ渡す。Cell Ranger の BAM は複数の位置に合うリードを
#   二次の位置合わせとして何度も持つ。位置の合わないリード〔flag 4〕と重複の印〔flag 1024〕のリードは残す）。STAR は BAM の位置合わせを使わず、
#   リードを位置合わせし直す。r1_fastq_gz・r2_fastq_gz と bam はどちらか一方だけを渡す。FASTQ のときのコマンドは版7と同じ。
#   合成データのテスト（tests/test_fastq_counts_synthetic.py の TestFastqCountsBam）で、BAM から数えた行列が FASTQ と同じになることを確かめた。

workflow fastq_counts {
  input {
    String sample_id
    File star_index_tar
    File cb_whitelist
    Array[File] r1_fastq_gz = []
    Array[File] r2_fastq_gz = []
    Array[File] bam = []
    Int cb_start = 1
    Int cb_len = 16
    Int umi_start = 17
    Int umi_len = 10
    String solo_cell_filter = "CellRanger2.2 3000 0.99 10"
    String cb_match_wl_type = "1MM_multi"
    String umi_dedup = "1MM_All"
    String solo_strand = "Forward"
    String umi_filtering = "-"
    Int read_map_number = -1
    Int expected_cells
    String starsolo_memory = "64 GiB"
    String container_fastq
  }

  parameter_meta {
    sample_id: "出力のファイル名の先頭に付ける名前（試料。例：SRR9201794、GSM4405006）"
    star_index_tar: "STAR のインデックスの tar（star_index の出力。圧縮しない）"
    cb_whitelist: "細胞バーコードのホワイトリスト（1行に1つ。STAR の --soloCBwhitelist）"
    r1_fastq_gz: "R1（細胞バーコード＋UMI）の fastq.gz の一覧（1試料の全レーン。r2_fastq_gz と同じ順）"
    r2_fastq_gz: "R2（cDNA）の fastq.gz の一覧（1試料の全レーン）"
    bam: "Cell Ranger の BAM の一覧（CR・CY・UR・UY のタグがあるもの。r1_fastq_gz・r2_fastq_gz の代わり。版8）"
    cb_start: "--soloCBstart（R1 の中の細胞バーコードの開始位置。1 始まり）"
    cb_len: "--soloCBlen"
    umi_start: "--soloUMIstart"
    umi_len: "--soloUMIlen"
    solo_cell_filter: "STARsolo の --soloCellFilter（filtered の行列の細胞の判定）"
    cb_match_wl_type: "STARsolo の --soloCBmatchWLtype（既定は STAR の既定 1MM_multi。MARS-seq は著者に合わせて 1MM）"
    umi_dedup: "STARsolo の --soloUMIdedup（既定は STAR の既定 1MM_All。MARS-seq は著者に合わせて Exact）"
    solo_strand: "STARsolo の --soloStrand（既定は STAR の既定 Forward。鎖の区別の無いライブラリは Unstranded。版6）"
    umi_filtering: "STARsolo の --soloUMIfiltering（既定は STAR の既定 -。版7）"
    read_map_number: "STAR の --readMapNumber（先頭から読むリードの数。既定 -1 = 全部。測定用。版7）"
    expected_cells: "想定細胞数。cell_filter で CellRanger2.2 <expected_cells> 0.99 10 の判定をやり直す"
    starsolo_memory: "starsolo のメモリ（既定 64 GiB。小さいゲノムでは 32 GiB。config/references.yaml の star_index.starsolo_memory）"
    container_fastq: "fastq イメージの URI（ECR、タグ付き）"
  }

  call starsolo {
    input:
      sample_id = sample_id,
      star_index_tar = star_index_tar,
      cb_whitelist = cb_whitelist,
      r1_fastq_gz = r1_fastq_gz,
      r2_fastq_gz = r2_fastq_gz,
      bam = bam,
      cb_start = cb_start,
      cb_len = cb_len,
      umi_start = umi_start,
      umi_len = umi_len,
      solo_cell_filter = solo_cell_filter,
      cb_match_wl_type = cb_match_wl_type,
      umi_dedup = umi_dedup,
      solo_strand = solo_strand,
      umi_filtering = umi_filtering,
      read_map_number = read_map_number,
      container_fastq = container_fastq,
      memory = starsolo_memory
  }

  call cell_filter {
    input:
      sample_id = sample_id,
      solo_out_tar = starsolo.solo_out_tar,
      expected_cells = expected_cells,
      container_fastq = container_fastq
  }

  output {
    File solo_out_tar = starsolo.solo_out_tar
    File log_final = starsolo.log_final
    File gene_summary = starsolo.gene_summary
    File gene_full_summary = starsolo.gene_full_summary
    File? velocyto_summary = starsolo.velocyto_summary
    File starsolo_stats = starsolo.stats
    File? star_log = starsolo.star_log
    File refiltered_tar = cell_filter.refiltered_tar
    File refiltered_barcodes = cell_filter.barcodes
    File cell_filter_stats = cell_filter.stats
  }
}

# STARsolo。インデックスの tar を作業ディレクトリの下に展開して使い、STAR の後に消す。
# 出力
#   - <sample_id>.Solo.out.tar.gz：Solo.out の全体（Gene・GeneFull・Velocyto の raw と filtered、Barcodes.stats など）。pigz で圧縮
#   - <sample_id>.Log.final.out（リードの割り当て率など）、<sample_id>.<Gene|GeneFull|Velocyto>.Summary.csv（細胞数・リードの内訳）
#   - <sample_id>.starsolo_stats.tsv（key と value の2列）：filtered の細胞数、各段階の秒数、作業ディレクトリの使用量の最大
#     （30 秒ごとに du で測る。入力のファイルは作業ディレクトリの外なので含まない）、インデックスと Solo.out の大きさ
#   - <sample_id>.Log.out：STAR の Log.out の写し（見やすくするためだけ。無くても止めない）
task starsolo {
  input {
    String sample_id
    File star_index_tar
    File cb_whitelist
    Array[File] r1_fastq_gz = []
    Array[File] r2_fastq_gz = []
    Array[File] bam = []
    Int cb_start
    Int cb_len
    Int umi_start
    Int umi_len
    String solo_cell_filter
    String cb_match_wl_type = "1MM_multi"
    String umi_dedup = "1MM_All"
    String solo_strand = "Forward"
    String umi_filtering = "-"
    Int read_map_number = -1
    String container_fastq
    Int cpu = 16
    String memory = "64 GiB"
    String timeout = "12h"
  }

  command <<<
    set -euo pipefail
    id="~{sample_id}"
    stats="${id}.starsolo_stats.tsv"
    STAR --version
    # 入力は FASTQ（R1・R2）か BAM のどちらか一方（版8）
    n_bam=~{length(bam)}
    if [ "$n_bam" -gt 0 ]; then
      if [ ~{length(r1_fastq_gz)} -gt 0 ] || [ ~{length(r2_fastq_gz)} -gt 0 ]; then
        echo "エラー: bam と r1_fastq_gz・r2_fastq_gz を同時に渡せません" >&2
        exit 1
      fi
      bam_list="~{sep(",", bam)}"
      for f in ~{sep(" ", bam)}; do
        case "$f" in *,*) echo "エラー: ファイルのパスにカンマがあります: $f" >&2; exit 1 ;; esac
      done
      if [ "$(echo "$bam_list" | wc -w | tr -d ' ')" != 1 ]; then
        echo "エラー: ファイルのパスに空白があります" >&2
        exit 1
      fi
      n_r1=0
      samtools --version | head -1
      # BAM のリード：二次・補助の位置合わせを除いて SAM で渡す。バーコード・UMI は CR・UR のタグ（品質は CY・UY）
      read_opts=(--readFilesIn "$bam_list" --readFilesType SAM SE
                 --readFilesCommand samtools view -@ 4 -F 0x900
                 --soloInputSAMattrBarcodeSeq CR UR --soloInputSAMattrBarcodeQual CY UY)
      ls -l "~{star_index_tar}" "~{cb_whitelist}" ~{sep(" ", bam)}
    else
      # R1・R2 の一覧（STAR の --readFilesIn にはカンマ区切りで渡す。パスにカンマや空白があれば止める）
      r1_list="~{sep(",", r1_fastq_gz)}"
      r2_list="~{sep(",", r2_fastq_gz)}"
      n_r1=$(echo "$r1_list" | awk -F ',' '{ print NF }')
      n_r2=$(echo "$r2_list" | awk -F ',' '{ print NF }')
      if [ "$n_r1" != "$n_r2" ] || [ "$n_r1" -lt 1 ]; then
        echo "エラー: R1（${n_r1}）と R2（${n_r2}）のファイルの数が違います" >&2
        exit 1
      fi
      for f in ~{sep(" ", r1_fastq_gz)} ~{sep(" ", r2_fastq_gz)}; do
        case "$f" in *,*) echo "エラー: ファイルのパスにカンマがあります: $f" >&2; exit 1 ;; esac
      done
      if [ "$(echo "$r1_list $r2_list" | wc -w | tr -d ' ')" != 2 ]; then
        echo "エラー: ファイルのパスに空白があります" >&2
        exit 1
      fi
      ls -l "~{star_index_tar}" "~{cb_whitelist}" ~{sep(" ", r1_fastq_gz)} ~{sep(" ", r2_fastq_gz)}
      # リードは R2（cDNA）を先、R1（バーコード）を後。複数のレーンはカンマ区切り
      read_opts=(--readFilesIn "$r2_list" "$r1_list" --readFilesCommand zcat)
    fi
    df -h . || true

    # 作業ディレクトリの使用量の最大を 30 秒ごとに記録する（ストレージの見積もり用。失敗しても止めない）
    # （STAR の直後にも1回測る。30 秒より短いタスクでも、展開したインデックスと Solo.out が入るように）
    echo 0 > peak_work_bytes.txt
    measure() {
      local b
      b=$(du -sb . 2>/dev/null | cut -f1)
      b=${b:-0}
      if [ "$b" -gt "$(cat peak_work_bytes.txt)" ]; then echo "$b" > peak_work_bytes.txt; fi
    }
    (
      set +e
      while true; do
        measure
        sleep 30
      done
    ) &
    monitor_pid=$!
    trap 'kill "$monitor_pid" 2>/dev/null || true' EXIT

    # 1. インデックスの展開
    t0=$(date +%s)
    mkdir -p star_index
    tar -xf "~{star_index_tar}" -C star_index
    index_bytes=$(du -sb star_index | cut -f1)
    ls -l star_index
    t1=$(date +%s)

    # 2. STARsolo（リードの指定は read_opts。FASTQ は R2〔cDNA〕を先、R1〔バーコード〕を後。BAM は SAM として読む）
    STAR --runThreadN ~{cpu} \
      --genomeDir star_index \
      "${read_opts[@]}" \
      --soloType CB_UMI_Simple \
      --soloCBstart ~{cb_start} --soloCBlen ~{cb_len} \
      --soloUMIstart ~{umi_start} --soloUMIlen ~{umi_len} \
      --soloCBwhitelist "~{cb_whitelist}" \
      --soloCBmatchWLtype ~{cb_match_wl_type} \
      --soloUMIdedup ~{umi_dedup} \
      --soloStrand ~{solo_strand} \
      --soloUMIfiltering ~{umi_filtering} \
      --readMapNumber ~{read_map_number} \
      --soloFeatures Gene GeneFull Velocyto \
      --soloCellFilter ~{solo_cell_filter} \
      --outSAMtype None \
      --outFileNamePrefix ./
    t2=$(date +%s)
    measure || true
    # 展開したインデックスと一時ディレクトリは、Solo.out をまとめる前に消す（ストレージの最大を抑える）。失敗しても止めない
    rm -rf star_index _STARtmp || echo "警告: star_index・_STARtmp を消せませんでした" >&2

    # 3. 出力。Log.final.out・Gene と GeneFull の Summary.csv は必須（無ければ止める）。
    #    Velocyto の Summary.csv は STAR の版によって無いことがあるので、無くても止めない
    cp Log.final.out "${id}.Log.final.out"
    for f in Gene GeneFull; do
      cp "Solo.out/${f}/Summary.csv" "${id}.${f}.Summary.csv"
    done
    if [ -f Solo.out/Velocyto/Summary.csv ]; then
      cp Solo.out/Velocyto/Summary.csv "${id}.Velocyto.Summary.csv"
    else
      echo "警告: Solo.out/Velocyto/Summary.csv がありません（velocyto_summary は出力しません）" >&2
    fi
    if [ -f Log.out ]; then
      cp Log.out "${id}.Log.out"
    else
      echo "警告: STAR の Log.out が見つかりません（star_log は出力しません）" >&2
    fi
    # Velocyto の行列（spliced・unspliced・ambiguous）が raw にあることを確かめる（無ければ止める）
    for m in spliced unspliced ambiguous; do
      [ -s "Solo.out/Velocyto/raw/${m}.mtx" ] || { echo "エラー: Solo.out/Velocyto/raw/${m}.mtx がありません" >&2; exit 1; }
    done
    find Solo.out -type f | LC_ALL=C sort | xargs ls -l
    solo_bytes=$(du -sb Solo.out | cut -f1)
    tar -cf - Solo.out | pigz -p ~{cpu} > "${id}.Solo.out.tar.gz"
    t3=$(date +%s)

    # STAR の Log.out の時刻から、位置合わせ（Finished loading the genome → finished mapping）と集計（started Solo counting →
    # finished Solo counting）の秒数（無ければ NA）。Log.out には「..... started mapping」の行が無いので、インデックスを読み終えた時刻から数える
    log_sec() {
      local s
      s=$(grep -E "^[A-Z][a-z]{2} [ 0-9][0-9] [0-9:]{8} \.+ $1" Log.out 2>/dev/null | head -1 | grep -oE '^[A-Z][a-z]{2} [ 0-9][0-9] [0-9:]{8}' || true)
      if [ -n "$s" ]; then date -u -d "$s" +%s 2>/dev/null || echo NA; else echo NA; fi
    }
    genome_loaded=$(grep -m1 '^Finished loading the genome: ' Log.out 2>/dev/null | sed 's/^Finished loading the genome: //' || true)
    lm0=NA
    if [ -n "$genome_loaded" ]; then lm0=$(date -u -d "$genome_loaded" +%s 2>/dev/null || echo NA); fi
    lm1=$(log_sec 'finished mapping'); ls0=$(log_sec 'started Solo counting'); ls1=$(log_sec 'finished Solo counting')
    diff_sec() { if [ "$1" != NA ] && [ "$2" != NA ]; then echo $(( $2 - $1 )); else echo NA; fi; }
    n_cells() { if [ -f "$1" ]; then wc -l < "$1" | tr -d ' '; else echo NA; fi; }
    kill "$monitor_pid" 2>/dev/null || true
    {
      printf 'key\tvalue\n'
      printf 'sample_id\t%s\n' "$id"
      printf 'star_version\t%s\n' "$(STAR --version)"
      printf 'n_fastq_pairs\t%s\n' "$n_r1"
      printf 'n_bam\t%s\n' "$n_bam"
      printf 'solo_cell_filter\t%s\n' "~{solo_cell_filter}"
      printf 'cb_match_wl_type\t%s\n' "~{cb_match_wl_type}"
      printf 'umi_dedup\t%s\n' "~{umi_dedup}"
      printf 'solo_strand\t%s\n' "~{solo_strand}"
      printf 'umi_filtering\t%s\n' "~{umi_filtering}"
      printf 'read_map_number\t%s\n' "~{read_map_number}"
      printf 'n_whitelist\t%s\n' "$(wc -l < "~{cb_whitelist}" | tr -d ' ')"
      printf 'n_cells_filtered_gene\t%s\n' "$(n_cells Solo.out/Gene/filtered/barcodes.tsv)"
      printf 'n_cells_filtered_genefull\t%s\n' "$(n_cells Solo.out/GeneFull/filtered/barcodes.tsv)"
      printf 'n_cells_filtered_velocyto\t%s\n' "$(n_cells Solo.out/Velocyto/filtered/barcodes.tsv)"
      printf 'n_genes\t%s\n' "$(n_cells Solo.out/Gene/raw/features.tsv)"
      printf 'index_bytes\t%s\n' "$index_bytes"
      printf 'solo_out_bytes\t%s\n' "$solo_bytes"
      printf 'solo_out_tar_gz_bytes\t%s\n' "$(stat -c %s "${id}.Solo.out.tar.gz")"
      printf 'seconds_extract_index\t%s\n' "$((t1 - t0))"
      printf 'seconds_star\t%s\n' "$((t2 - t1))"
      printf 'seconds_tar\t%s\n' "$((t3 - t2))"
      printf 'seconds_mapping\t%s\n' "$(diff_sec "$lm0" "$lm1")"
      printf 'seconds_solo\t%s\n' "$(diff_sec "$ls0" "$ls1")"
      printf 'peak_work_bytes\t%s\n' "$(cat peak_work_bytes.txt)"
    } > "$stats"
    cat "$stats"
    cat "${id}.Log.final.out"
    # 後片付け（結果に関係しない）：まとめた Solo.out を消す。失敗しても止めない
    rm -rf Solo.out peak_work_bytes.txt || echo "警告: Solo.out を消せませんでした" >&2
  >>>

  runtime {
    container: container_fastq
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File solo_out_tar = "~{sample_id}.Solo.out.tar.gz"
    File log_final = "~{sample_id}.Log.final.out"
    File gene_summary = "~{sample_id}.Gene.Summary.csv"
    File gene_full_summary = "~{sample_id}.GeneFull.Summary.csv"
    File? velocyto_summary = "~{sample_id}.Velocyto.Summary.csv"
    File stats = "~{sample_id}.starsolo_stats.tsv"
    File? star_log = "~{sample_id}.Log.out"
  }
}

# 想定細胞数を変えて、細胞の判定をやり直す（STAR --runMode soloCellFiltering。CellRanger2.2 <expected_cells> 0.99 10）。
# 対象は Gene の raw の行列（Solo.out.tar.gz から Solo.out/Gene/raw だけを取り出す）。
# 注意（2026-11-20、tests/test_fastq_counts_synthetic.py で確認）：STAR 2.7.11b の soloCellFiltering は、raw の行列の最後の列
#   （barcodes.tsv の最後の行）のバーコードを、UMI の数に関係なく判定から落とす。回避はせず、そのバーコードと UMI の数を
#   集計（last_raw_barcode・last_raw_barcode_umis）に書く。UMI が多ければ、細胞を1つ取りこぼしている可能性がある。
# 出力
#   - <sample_id>.Gene.refiltered_<expected_cells>.tar.gz：soloCellFiltering の出力（barcodes.tsv・features.tsv・matrix.mtx）
#   - <sample_id>.Gene.refiltered_<expected_cells>.barcodes.tsv：判定した細胞のバーコード（Velocyto の raw の行列を絞るのに使う）
#   - <sample_id>.cell_filter_stats.tsv：判定の条件と細胞数
task cell_filter {
  input {
    String sample_id
    File solo_out_tar
    Int expected_cells
    String container_fastq
    Int cpu = 2
    String memory = "4 GiB"
    String timeout = "1h"
  }

  String name = "~{sample_id}.Gene.refiltered_~{expected_cells}"

  command <<<
    set -euo pipefail
    STAR --version
    pigz -dc "~{solo_out_tar}" | tar -xf - Solo.out/Gene/raw
    ls -l Solo.out/Gene/raw
    mkdir -p refiltered
    STAR --runMode soloCellFiltering Solo.out/Gene/raw/ refiltered/ \
      --soloCellFilter CellRanger2.2 ~{expected_cells} 0.99 10
    ls -l refiltered
    # raw の最後の列のバーコードと、その UMI の数（matrix.mtx の3行目以降の「行 列 値」から、列 = バーコードの数 のものを足す）
    n_raw=$(wc -l < Solo.out/Gene/raw/barcodes.tsv | tr -d ' ')
    last_bc=$(tail -n 1 Solo.out/Gene/raw/barcodes.tsv | cut -f 1)
    last_umis=$(awk -v n="$n_raw" '!/^%/ { k++; if (k > 1 && $2 == n) s += $3 } END { print s + 0 }' Solo.out/Gene/raw/matrix.mtx)
    if grep -qxF "$last_bc" refiltered/barcodes.tsv; then last_in=yes; else last_in=no; fi
    cp refiltered/barcodes.tsv "~{name}.barcodes.tsv"
    tar -cf - -C refiltered . | pigz -p ~{cpu} > "~{name}.tar.gz"
    {
      printf 'key\tvalue\n'
      printf 'sample_id\t%s\n' "~{sample_id}"
      printf 'feature\tGene\n'
      printf 'cell_filter\tCellRanger2.2 %s 0.99 10\n' "~{expected_cells}"
      printf 'n_barcodes_raw\t%s\n' "$n_raw"
      printf 'n_cells\t%s\n' "$(wc -l < refiltered/barcodes.tsv | tr -d ' ')"
      printf 'last_raw_barcode\t%s\n' "$last_bc"
      printf 'last_raw_barcode_umis\t%s\n' "$last_umis"
      printf 'last_raw_barcode_in_cells\t%s\n' "$last_in"
    } > "~{sample_id}.cell_filter_stats.tsv"
    cat "~{sample_id}.cell_filter_stats.tsv"
    rm -rf Solo.out refiltered _STARtmp || true
  >>>

  runtime {
    container: container_fastq
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File refiltered_tar = "~{name}.tar.gz"
    File barcodes = "~{name}.barcodes.tsv"
    File stats = "~{sample_id}.cell_filter_stats.tsv"
  }
}
