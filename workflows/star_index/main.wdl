version 1.1

# B（FASTQ からの処理）の参照の準備：STAR のインデックスを作る（docs/architecture.md 1節・6節、8節の2・4）。1参照につき1回。
# filter_gtf（GTF を gene_biotype で絞る。Cell Ranger の mkgtf と同じ考え方）→ genome_generate（STAR --runMode genomeGenerate）
# → インデックスを tar の1ファイルにする（WDL 1.1 のまま渡すため。8節の4）。
# 参照は Ensembl 84（GRCm38）の primary_assembly の FASTA と GTF（config/references.yaml）。S3 に置いた gz をそのまま受け取る。
# GTF の絞り方は refdata-cellranger-mm10-1.2.0 と同じ3つの biotype（protein_coding・lincRNA・antisense。2026-11-17 受託者判断）。
#   絞った後の遺伝子数を出し、著者の行列の遺伝子数（27,998）と比べる（違っても止めない。filter_summary に書く）。
# --sjdbOverhang は 150（R2 151 bp − 1。R2 は 151 bp のまま使う）。
# コンテナ（fastq イメージ）の URI は入力で受け取る。ECR の URI はコミットしない。
# 資源（2026-11-17 受託者判断）：genome_generate は omics.r.2xlarge 相当（8 vCPU・64 GiB）・打ち切り 3 時間。
# 版2（2026-11-18）：STAR 2.7.11b は genomeGenerate の最後に Log.out を --genomeDir に移すので、写す元を star_index/Log.out にした
#   （版1は作業ディレクトリの Log.out を写そうとして止まった）。ログの写しなど結果に関係しない後片付けは、無くても止めない
#   （警告だけ出す。star_log は File?）。小さいゲノム用に genome_sa_index_nbases（--genomeSAindexNbases、既定 14）を入力にした。
# 版3（2026-11-21）：「gene_biotype で絞らない」設定（filter_biotypes = false）を足した。ヒト・マウス以外の GTF は
#   gene_biotype の値が Cell Ranger の参照と対応しない（または無い）ので、全ての行を残す。遺伝子数は、絞らない場合の数
#   （exon の行の gene_id の種類の数。STARsolo の features.tsv の遺伝子数と同じ）で expected_genes と照合する。
#   filter_biotypes = true（既定）は版2と同じ（遺伝子数は gene の行の数）。
# 版4（2026-11-25）：10x の GRCh38-2020-A と同じ絞り方（filter_method = "10x_2020"。GENCODE の GTF 用）を足した。
#   transcript の行のうち、gene_type と transcript_type の両方が gene_biotypes にあり、tag "readthrough_transcript"・tag "PAR" の無いものを選び、
#   その gene_id の遺伝子の全ての行を残す。gene_id・transcript_id・exon_id の版の番号（末尾の .数字）は除く（10x の参照と同じ ID にする）。
#   GENCODE v32 で絞った 36,601 遺伝子は、GSE229578 の著者の features.tsv（cellranger 7.1.0）の 36,601 と ID まで一致した（Mac で確かめた）。
#   filter_method = "gene_biotype"（既定）は版3と同じ。

workflow star_index {
  input {
    String reference_id
    File genome_fasta_gz
    File gtf_gz
    Array[String] gene_biotypes = ["protein_coding", "lincRNA", "antisense"]
    Boolean filter_biotypes = true
    String filter_method = "gene_biotype"
    Int expected_genes = 27998
    Int sjdb_overhang = 150
    Int genome_sa_index_nbases = 14
    String container_fastq
  }

  parameter_meta {
    reference_id: "参照の名前（出力のファイル名の先頭に付ける。例：ensembl84）"
    genome_fasta_gz: "ゲノムの FASTA（gz。Ensembl の primary_assembly）"
    gtf_gz: "遺伝子のアノテーション（GTF、gz）"
    gene_biotypes: "残す gene_biotype（Cell Ranger の mkgtf の --attribute=gene_biotype:<値> と同じ）。filter_biotypes が false なら使わない"
    filter_biotypes: "true（既定）：gene_biotypes で絞る。false：絞らない（全ての行を残す。ヒト・マウス以外の GTF）"
    filter_method: "絞り方。gene_biotype（既定。各行の gene_biotype で判断）か 10x_2020（GENCODE の GTF を 10x の 2020-A と同じく transcript で判断し、ID の版の番号を除く。版4）"
    expected_genes: "遺伝子数の期待値（絞る場合は絞った後の gene の行の数、絞らない場合は exon の行の gene_id の種類の数。比べるだけで止めない）"
    sjdb_overhang: "STAR の --sjdbOverhang（cDNA のリードの長さ − 1）"
    genome_sa_index_nbases: "STAR の --genomeSAindexNbases（既定 14。小さいゲノムでは min(14, log2(ゲノム長)/2 − 1) にする）"
    container_fastq: "fastq イメージの URI（ECR、タグ付き）"
  }

  call filter_gtf {
    input:
      reference_id = reference_id,
      gtf_gz = gtf_gz,
      gene_biotypes = gene_biotypes,
      filter_biotypes = filter_biotypes,
      filter_method = filter_method,
      expected_genes = expected_genes,
      container_fastq = container_fastq
  }

  call genome_generate {
    input:
      reference_id = reference_id,
      genome_fasta_gz = genome_fasta_gz,
      filtered_gtf = filter_gtf.filtered_gtf,
      sjdb_overhang = sjdb_overhang,
      genome_sa_index_nbases = genome_sa_index_nbases,
      container_fastq = container_fastq
  }

  output {
    File index_tar = genome_generate.index_tar
    File filtered_gtf = filter_gtf.filtered_gtf
    File filter_summary = filter_gtf.summary
    File? star_log = genome_generate.star_log
  }
}

# GTF を gene_biotype で絞る。コメント行（#!）は残し、それ以外は gene_biotype の値が gene_biotypes にある行だけを残す
# （mkgtf と同じく、gene・transcript・exon などの全ての行を、各行の gene_biotype で判断する）。
# filter_biotypes が false なら絞らない（全ての行を残す）。遺伝子数は exon の行の gene_id の種類の数で照合する。
# どちらの場合も、gene の行の数と exon の行の gene_id の種類の数の両方を記録する。
# 出力：<reference_id>.filtered.gtf（展開したもの。STAR は gz を読めない）と、遺伝子数の記録（<reference_id>.filter_summary.tsv）。
task filter_gtf {
  input {
    String reference_id
    File gtf_gz
    Array[String] gene_biotypes
    Boolean filter_biotypes
    String filter_method = "gene_biotype"
    Int expected_genes
    String container_fastq
    Int cpu = 2
    String memory = "4 GiB"
    String timeout = "30m"
  }

  command <<<
    set -euo pipefail
    out="~{reference_id}.filtered.gtf"
    summary="~{reference_id}.filter_summary.tsv"
    method="~{filter_method}"
    case "$method" in
      gene_biotype) battr=gene_biotype ;;
      10x_2020) battr=gene_type ;;   # GENCODE の GTF は gene_type・transcript_type
      *) echo "エラー: filter_method は gene_biotype か 10x_2020（${method}）" >&2; exit 1 ;;
    esac
    # 絞る前の biotype ごとの遺伝子数（gene の行）
    pigz -dc "~{gtf_gz}" \
      | awk -F '\t' -v a="$battr" '$3 == "gene" && match($9, a " \"[^\"]*\"") { n[substr($9, RSTART + length(a) + 2, RLENGTH - length(a) - 3)]++ }
                     END { for (b in n) print b "\t" n[b] }' \
      | LC_ALL=C sort > biotypes_before.tsv
    filter="~{if filter_biotypes then "yes" else "no"}"
    if [ "$filter" = yes ] && [ "$method" = 10x_2020 ]; then
      # 10x の GRCh38-2020-A と同じ：transcript で許可する gene_id を集め、その遺伝子の全ての行を残し、ID の版の番号を除く
      pigz -dc "~{gtf_gz}" \
        | awk -F '\t' -v types="~{sep(",", gene_biotypes)}" '
            function attr(k,   v) { if (!match($9, k " \"[^\"]*\"")) return ""; return substr($9, RSTART + length(k) + 2, RLENGTH - length(k) - 3) }
            BEGIN { k = split(types, t, ","); for (i = 1; i <= k; i++) keep[t[i]] = 1 }
            $3 == "transcript" && (attr("gene_type") in keep) && (attr("transcript_type") in keep) \
              && $9 !~ /tag "readthrough_transcript"/ && $9 !~ /tag "PAR"/ { print attr("gene_id") }
          ' | LC_ALL=C sort -u > allowed_gene_ids.txt
      pigz -dc "~{gtf_gz}" \
        | awk -F '\t' -v OFS='\t' '
            NR == FNR { ok[$1] = 1; next }
            /^#/ { print; next }
            match($9, /gene_id "[^"]*"/) && (substr($9, RSTART + 9, RLENGTH - 10) in ok) {
              # 版の番号を除く（イメージの awk は mawk で gensub が無いので、match と substr で置き換える）
              for (i = 1; i <= 3; i++) {
                k = (i == 1 ? "gene_id" : (i == 2 ? "transcript_id" : "exon_id"))
                if (match($9, k " \"[^\"]*\"")) {
                  v = substr($9, RSTART + length(k) + 2, RLENGTH - length(k) - 3); sub(/\.[0-9]+$/, "", v)
                  $9 = substr($9, 1, RSTART - 1) k " \"" v "\"" substr($9, RSTART + RLENGTH)
                }
              }
              print
            }
          ' allowed_gene_ids.txt - > "$out"
      rm -f allowed_gene_ids.txt
    elif [ "$filter" = yes ]; then
      pigz -dc "~{gtf_gz}" \
        | awk -F '\t' -v types="~{sep(",", gene_biotypes)}" '
            BEGIN { k = split(types, t, ","); for (i = 1; i <= k; i++) keep[t[i]] = 1 }
            /^#/ { print; next }
            match($9, /gene_biotype "[^"]*"/) && (substr($9, RSTART + 14, RLENGTH - 15) in keep) { print }
          ' > "$out"
    else
      pigz -dc "~{gtf_gz}" > "$out"
    fi
    # exon の行の gene_id の種類の数（STAR の geneInfo.tab・STARsolo の features.tsv の遺伝子数と同じ数え方）
    exon_gene_ids() {
      awk -F '\t' '!/^#/ && $3 == "exon" && match($9, /gene_id "[^"]*"/) { print substr($9, RSTART + 9, RLENGTH - 10) }' "$1" \
        | LC_ALL=C sort -u | wc -l | tr -d ' '
    }
    n_gene_lines=$(awk -F '\t' '$3 == "gene"' "$out" | wc -l | tr -d ' ')
    n_gene_ids=$(exon_gene_ids "$out")
    if [ "$filter" = yes ]; then n_genes="$n_gene_lines"; else n_genes="$n_gene_ids"; fi
    n_before=$(awk -F '\t' '{ s += $2 } END { print s + 0 }' biotypes_before.tsv)
    if [ "$n_genes" -eq ~{expected_genes} ]; then match=yes; else match=no; fi
    {
      printf 'key\tvalue\n'
      printf 'filter_biotypes\t%s\n' "$filter"
      printf 'filter_method\t%s\n' "$method"
      if [ "$filter" = yes ]; then
        printf 'gene_biotypes\t%s\n' "~{sep(",", gene_biotypes)}"
        printf 'genes_counted_by\tgene_lines\n'
      else
        printf 'gene_biotypes\tnone\n'
        printf 'genes_counted_by\texon_gene_ids\n'
      fi
      printf 'n_genes_before\t%s\n' "$n_before"
      printf 'n_genes_after\t%s\n' "$n_genes"
      printf 'n_gene_lines_after\t%s\n' "$n_gene_lines"
      printf 'n_exon_gene_ids_after\t%s\n' "$n_gene_ids"
      printf 'expected_genes\t%s\n' "~{expected_genes}"
      printf 'matches_expected\t%s\n' "$match"
      printf 'n_lines_after\t%s\n' "$(awk '!/^#/' "$out" | wc -l | tr -d ' ')"
      awk -F '\t' '{ print "before_biotype:" $1 "\t" $2 }' biotypes_before.tsv
    } > "$summary"
    cat "$summary"
  >>>

  runtime {
    container: container_fastq
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File filtered_gtf = "~{reference_id}.filtered.gtf"
    File summary = "~{reference_id}.filter_summary.tsv"
  }
}

# STAR のインデックスを作る。FASTA は gz のままでは読めないので展開してから渡す（展開したものは出力にしない）。
# STAR が使ってよいメモリ（--limitGenomeGenerateRAM）は、予約したメモリから 8 GiB を引いた値にする。
# 出力は tar の1ファイル（<reference_id>.star_index.tar。圧縮しない。starsolo で展開して使う）と、STAR の Log.out の写し。
# Log.out は STAR が --genomeDir（star_index/）に移すので、tar の中にも入る。写しは見やすくするためだけのもので、無くても止めない。
task genome_generate {
  input {
    String reference_id
    File genome_fasta_gz
    File filtered_gtf
    Int sjdb_overhang
    Int genome_sa_index_nbases = 14
    String container_fastq
    Int cpu = 8
    String memory = "64 GiB"
    String timeout = "3h"
  }

  command <<<
    set -euo pipefail
    STAR --version
    # 予約したメモリ（"64 GiB" の形）から 8 GiB を引いて、STAR が使ってよいメモリ（バイト）にする
    mem_gib=$(echo "~{memory}" | sed 's/[^0-9].*//')
    ram_limit=$(( (mem_gib - 8) * 1073741824 ))
    pigz -dc -p ~{cpu} "~{genome_fasta_gz}" > genome.fa
    mkdir -p star_index
    STAR --runMode genomeGenerate \
      --runThreadN ~{cpu} \
      --genomeDir star_index \
      --genomeFastaFiles genome.fa \
      --sjdbGTFfile "~{filtered_gtf}" \
      --sjdbOverhang ~{sjdb_overhang} \
      --genomeSAindexNbases ~{genome_sa_index_nbases} \
      --limitGenomeGenerateRAM "$ram_limit" \
      --outFileNamePrefix ./
    rm -f genome.fa
    # 後片付け（結果に関係しない）：ログの写し。STAR 2.7.11b は Log.out を --genomeDir に移す。無ければ警告だけ出す
    if [ -f star_index/Log.out ]; then
      cp star_index/Log.out "~{reference_id}.star_index.Log.out"
    elif [ -f Log.out ]; then
      cp Log.out "~{reference_id}.star_index.Log.out"
    else
      echo "警告: STAR の Log.out が見つかりません（star_log は出力しません）" >&2
    fi
    tar -cf "~{reference_id}.star_index.tar" -C star_index .
    tar -tvf "~{reference_id}.star_index.tar"
    # 後片付け（結果に関係しない）：展開したインデックスと一時ディレクトリを消す。失敗しても止めない
    rm -rf star_index _STARtmp || echo "警告: star_index・_STARtmp を消せませんでした" >&2
    ls -l "~{reference_id}.star_index.tar"
  >>>

  runtime {
    container: container_fastq
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File index_tar = "~{reference_id}.star_index.tar"
    File? star_log = "~{reference_id}.star_index.Log.out"
  }
}
