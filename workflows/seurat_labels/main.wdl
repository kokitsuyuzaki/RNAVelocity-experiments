version 1.1

# 本番：論文の Seurat の rds から、細胞のバーコード（細胞名）・クラスタ（active.ident）・meta.data・埋め込み（UMAP など）を
# CSV に出す（本番 GSE146736 の GSE146736_adult_scseq_seurat.rds.gz）。出した CSV は workflows/fastq_annotated_input の
# 細胞型アノテーションの CSV にする。Mac では rds を読まない（解析の計算を Mac で行わない）。
# - rds.gz を pigz で展開してから readRDS で読む（rds の中の圧縮は readRDS が見分ける）。
# - スロットは attr() で読む（Seurat v3〜v5 の「Seurat」クラスの meta.data・active.ident・reductions、v2 の「seurat」クラスの
#   meta.data・ident・dr）。SeuratObject は読み込んでおくが、Seurat 本体（解析の関数）は使わない。UpdateSeuratObject もしない
#   （中身を変えずに値だけ取り出すため）。
# - 埋め込みは reductions のそれぞれの先頭2次元を <reduction>_1・<reduction>_2 の列にする（例：umap_1・umap_2）。
# 出力
#   - <prefix>.labels.csv：1行 = 1細胞。列は cell（細胞名）、active_ident（クラスタ名）、meta.data の全列、埋め込みの列
#   - <prefix>.idents.tsv：クラスタ（active.ident の水準の順）ごとの細胞数
#   - <prefix>.ident_by_sample.tsv：クラスタ × 試料の列（sample_column。既定 orig.ident）の細胞数（列が無ければ見出しだけ）
#   - <prefix>.seurat_summary.txt：クラス・版・細胞数・meta.data の列・reductions の次元など（記録用）。CSV の sha256 も書く
# seuratobject イメージ（R・SeuratObject・pigz）。コンテナの URI は入力で受け取る。ECR の URI はコミットしない。
# 資源：8 vCPU・64 GiB（omics.r.2xlarge）・打ち切り 2 時間（rds.gz 3.5 GiB。展開後の大きさとメモリは未確認のため多めに取る）。

workflow seurat_labels {
  input {
    String prefix
    File rds_gz
    String sample_column = "orig.ident"
    String container_seuratobject
  }

  parameter_meta {
    prefix: "出力のファイル名の先頭に付ける名前（例：GSE146736_adult）"
    rds_gz: "Seurat の rds（gz）。GEO の補足ファイルを S3 の inputs/<GEO_ID>/ に写したもの"
    sample_column: "クラスタ × 試料の表に使う meta.data の列（無ければ表は空）"
    container_seuratobject: "seuratobject イメージの URI（ECR、タグ付き）"
  }

  call extract_labels {
    input:
      prefix = prefix,
      rds_gz = rds_gz,
      sample_column = sample_column,
      container_seuratobject = container_seuratobject
  }

  output {
    File labels_csv = extract_labels.labels_csv
    File idents_tsv = extract_labels.idents_tsv
    File ident_by_sample_tsv = extract_labels.ident_by_sample_tsv
    File summary = extract_labels.summary
  }
}

task extract_labels {
  input {
    String prefix
    File rds_gz
    String sample_column
    String container_seuratobject
    Int cpu = 8
    String memory = "64 GiB"
    String timeout = "2h"
  }

  command <<<
    set -euo pipefail
    echo "revision: ${RNAVELOCITY_REVISION:-}"
    ls -l "~{rds_gz}"
    df -h . || true
    t0=$(date +%s)
    pigz -dc -p ~{cpu} "~{rds_gz}" > object.rds
    ls -l object.rds
    t1=$(date +%s)
    cat > extract.R <<'REOF'
    args <- commandArgs(trailingOnly = TRUE)
    rds <- args[1]; prefix <- args[2]; sample_column <- args[3]
    suppressPackageStartupMessages(library(SeuratObject))
    obj <- readRDS(rds)
    cl <- class(obj)
    attrs <- names(attributes(obj))
    md <- attr(obj, "meta.data")
    if (is.null(md)) stop("meta.data がありません（スロット: ", paste(attrs, collapse = ", "), "）")
    cells <- rownames(md)
    if (anyDuplicated(cells)) stop("細胞名に重複があります")
    ident <- attr(obj, "active.ident")
    ident_slot <- "active.ident"
    if (is.null(ident)) { ident <- attr(obj, "ident"); ident_slot <- "ident" }
    if (is.null(ident)) stop("active.ident（v2 は ident）がありません")
    if (is.null(names(ident)) || !all(cells %in% names(ident))) stop("クラスタの名前（細胞名）が meta.data の細胞と対応しません")
    ident <- ident[cells]
    reds <- attr(obj, "reductions")
    red_slot <- "reductions"
    if (is.null(reds)) { reds <- attr(obj, "dr"); red_slot <- "dr" }
    out <- data.frame(cell = cells, active_ident = as.character(ident), stringsAsFactors = FALSE)
    for (c in colnames(md)) {
      v <- md[[c]]
      name <- if (c %in% c("cell", "active_ident")) paste0("meta_", c) else c
      out[[name]] <- if (is.factor(v)) as.character(v) else v
    }
    red_lines <- character(0)
    for (n in names(reds)) {
      e <- attr(reds[[n]], "cell.embeddings")
      if (is.null(e) || is.null(rownames(e)) || !all(cells %in% rownames(e))) {
        red_lines <- c(red_lines, paste0(n, "\t細胞と対応しないので出さない"))
        next
      }
      e <- e[cells, , drop = FALSE]
      k <- min(2, ncol(e))
      for (j in seq_len(k)) out[[paste0(n, "_", j)]] <- unname(e[, j])
      red_lines <- c(red_lines, paste0(n, "\t", ncol(e), " 次元（列: ", paste(colnames(e)[seq_len(k)], collapse = ", "),
                                       " を ", paste0(n, "_", seq_len(k), collapse = ", "), " に）"))
    }
    write.csv(out, paste0(prefix, ".labels.csv"), row.names = FALSE)
    lev <- if (is.factor(ident)) levels(ident) else sort(unique(as.character(ident)))
    tab <- table(factor(as.character(ident), levels = lev))
    write.table(data.frame(ident = names(tab), n_cells = as.integer(tab)), paste0(prefix, ".idents.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    by_name <- paste0(prefix, ".ident_by_sample.tsv")
    if (sample_column %in% colnames(md)) {
      x <- as.data.frame.matrix(table(factor(as.character(ident), levels = lev), as.character(md[[sample_column]])))
      write.table(cbind(ident = rownames(x), x), by_name, sep = "\t", quote = FALSE, row.names = FALSE)
    } else {
      writeLines("ident", by_name)
    }
    assays <- attr(obj, "assays")
    ver <- tryCatch(as.character(attr(obj, "version")), error = function(e) "不明")
    s <- c(
      paste0("class\t", paste(cl, collapse = ","), "（package: ", paste(attr(cl, "package"), collapse = ","), "）"),
      paste0("object_version\t", if (length(ver)) ver else "不明"),
      paste0("seuratobject_version\t", as.character(packageVersion("SeuratObject"))),
      paste0("r_version\t", R.version.string),
      paste0("slots\t", paste(attrs, collapse = ", ")),
      paste0("n_cells\t", length(cells)),
      paste0("assays\t", if (is.null(assays)) "なし" else paste(names(assays), collapse = ", ")),
      paste0("active_assay\t", paste(attr(obj, "active.assay"), collapse = ",")),
      paste0("ident_slot\t", ident_slot),
      paste0("n_idents\t", length(lev)),
      paste0("meta_data_columns\t", paste(colnames(md), collapse = ", ")),
      paste0("sample_column\t", sample_column, if (sample_column %in% colnames(md)) "" else "（meta.data に無い）"),
      paste0("reductions_slot\t", red_slot),
      paste0("reduction:", red_lines),
      paste0("csv_columns\t", paste(colnames(out), collapse = ", ")),
      paste0("cell_name_examples\t", paste(head(cells, 3), collapse = ", "))
    )
    writeLines(s, paste0(prefix, ".seurat_summary.txt"))
    REOF
    Rscript extract.R object.rds "~{prefix}" "~{sample_column}"
    t2=$(date +%s)
    {
      printf 'labels_csv_sha256\t%s\n' "$(sha256sum "~{prefix}.labels.csv" | cut -d ' ' -f 1)"
      printf 'labels_csv_bytes\t%s\n' "$(stat -c %s "~{prefix}.labels.csv")"
      printf 'rds_bytes_uncompressed\t%s\n' "$(stat -c %s object.rds)"
      printf 'seconds_decompress\t%s\n' "$((t1 - t0))"
      printf 'seconds_extract\t%s\n' "$((t2 - t1))"
    } >> "~{prefix}.seurat_summary.txt"
    cat "~{prefix}.seurat_summary.txt"
    head -n 3 "~{prefix}.labels.csv"
    cat "~{prefix}.idents.tsv"
    # 後片付け（結果に関係しない）：展開した rds を消す。失敗しても止めない
    rm -f object.rds || echo "警告: object.rds を消せませんでした" >&2
  >>>

  runtime {
    container: container_seuratobject
    cpu: cpu
    memory: memory
    omicsTimeout: timeout  # !UnknownRuntimeKey（HealthOmics 独自の属性。miniwdl は知らない）
  }

  output {
    File labels_csv = "~{prefix}.labels.csv"
    File idents_tsv = "~{prefix}.idents.tsv"
    File ident_by_sample_tsv = "~{prefix}.ident_by_sample.tsv"
    File summary = "~{prefix}.seurat_summary.txt"
  }
}
