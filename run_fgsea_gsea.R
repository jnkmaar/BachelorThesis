suppressPackageStartupMessages({
  if (!requireNamespace("fgsea", quietly = TRUE)) stop("fgsea is required but is not installed.")
  library(fgsea)
})

args <- commandArgs(trailingOnly = TRUE)
deg_dir <- if (length(args) >= 1) args[[1]] else "DEG"
gene_sets_file <- if (length(args) >= 2) args[[2]] else "GeneSets.txt"
out_dir <- if (length(args) >= 3) args[[3]] else "GSEA"
resume_existing <- length(args) >= 4 && tolower(args[[4]]) %in% c("true", "1", "yes")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
unlink(file.path(out_dir, c(
  "fgsea_NES_heatmap.pdf",
  "fgsea_NES_heatmap.png"
)))
set.seed(20260710)

parse_gene_sets <- function(path) {
  lines <- trimws(readLines(path, warn = FALSE))
  lines <- lines[nzchar(lines)]
  sets <- list()
  current_name <- NULL
  for (line in lines) {
    if (!startsWith(line, "+") && !startsWith(line, "-")) {
      current_name <- line
      next
    }
    if (is.null(current_name)) stop("Gene-set genes found before a set name.")
    if (startsWith(line, "-")) next
    parts <- strsplit(line, "\\s+")[[1]]
    genes <- unique(parts[-1])
    genes <- genes[nzchar(genes)]
    if (length(genes) > 0) sets[[current_name]] <- genes
  }
  if (length(sets) == 0) stop("No gene sets parsed from ", path)
  sets
}

make_rank_vector <- function(deg_file) {
  deg <- read.csv(deg_file, check.names = FALSE, stringsAsFactors = FALSE)
  required <- c("gene_name", "stat", "log2FoldChange", "pvalue")
  missing <- setdiff(required, names(deg))
  if (length(missing) > 0) stop("Missing columns in ", deg_file, ": ", paste(missing, collapse = ", "))
  stat <- deg$stat
  fallback <- sign(deg$log2FoldChange) * -log10(deg$pvalue)
  fallback[!is.finite(fallback)] <- NA_real_
  rank_metric <- ifelse(is.finite(stat), stat, fallback)
  ranks <- rank_metric
  names(ranks) <- deg$gene_name
  ranks <- ranks[is.finite(ranks) & !is.na(names(ranks)) & nzchar(names(ranks))]
  if (anyDuplicated(names(ranks))) {
    ranks <- tapply(ranks, names(ranks), function(x) x[which.max(abs(x))])
  }
  sort(ranks, decreasing = TRUE)
}

pathways <- parse_gene_sets(gene_sets_file)
deg_files <- list.files(deg_dir, pattern = "_DESeq2\\.csv$", full.names = TRUE)
deg_files <- deg_files[!grepl("_significant_padj_0\\.05\\.csv$", deg_files)]
deg_files <- sort(deg_files)
if (length(deg_files) == 0) stop("No full DESeq2 result tables found in ", deg_dir)

contrast_order <- c(
  "I_vs_C", "PC_vs_C", "PI_vs_C",
  "E_vs_C", "EI_vs_I", "PE_vs_PC", "PEI_vs_PI", "PE1only_vs_PC",
  "EI_vs_E", "PE_vs_E", "PE1only_vs_E", "PEI_vs_EI", "PEI_vs_PE", "PEI_vs_PE1only"
)

all_results <- list()
for (deg_file in deg_files) {
  contrast <- sub("_DESeq2\\.csv$", "", basename(deg_file))
  out_file <- file.path(out_dir, paste0(contrast, "_fgsea.csv"))
  if (resume_existing && file.exists(out_file)) {
    existing <- read.csv(out_file, check.names = FALSE, stringsAsFactors = FALSE)
    required_existing <- c("contrast", "numerator", "reference", "analysis_type", "pathway", "NES", "padj")
    if (all(required_existing %in% names(existing))) {
      all_results[[contrast]] <- existing
      next
    }
  }
  deg <- read.csv(deg_file, nrows = 1, check.names = FALSE, stringsAsFactors = FALSE)
  numerator <- if ("numerator" %in% names(deg)) as.character(deg$numerator[[1]]) else sub("_vs_.*$", "", contrast)
  reference <- if ("reference" %in% names(deg)) as.character(deg$reference[[1]]) else sub("^.*_vs_", "", contrast)
  analysis_type <- if ("analysis_type" %in% names(deg)) as.character(deg$analysis_type[[1]]) else "primary_pairwise"
  ranks <- make_rank_vector(deg_file)
  res <- fgsea(pathways = pathways, stats = ranks, minSize = 5, maxSize = Inf, eps = 0)
  res <- as.data.frame(res)
  res$leadingEdge <- vapply(res$leadingEdge, paste, character(1), collapse = ";")
  res <- res[order(res$padj, res$pval, na.last = TRUE), ]
  res$contrast <- contrast
  res$numerator <- numerator
  res$reference <- reference
  res$analysis_type <- analysis_type
  res <- res[, c("contrast", "numerator", "reference", "analysis_type", setdiff(names(res), c("contrast", "numerator", "reference", "analysis_type")))]
  write.csv(res, out_file, row.names = FALSE)
  all_results[[contrast]] <- res
}

combined <- do.call(rbind, all_results)
write.csv(combined, file.path(out_dir, "fgsea_all_contrasts.csv"), row.names = FALSE)

make_matrix <- function(value_col) {
  mat <- reshape(combined[, c("pathway", "contrast", value_col)], idvar = "pathway", timevar = "contrast", direction = "wide")
  rownames(mat) <- mat$pathway
  mat$pathway <- NULL
  colnames(mat) <- sub(paste0("^", value_col, "\\."), "", colnames(mat))
  mat <- as.matrix(mat)
  present_order <- contrast_order[contrast_order %in% colnames(mat)]
  missing_order <- setdiff(colnames(mat), present_order)
  mat[sort(rownames(mat)), c(present_order, sort(missing_order)), drop = FALSE]
}

nes_mat <- make_matrix("NES")
padj_mat <- make_matrix("padj")
write.csv(data.frame(pathway = rownames(nes_mat), nes_mat, check.names = FALSE), file.path(out_dir, "fgsea_NES_matrix.csv"), row.names = FALSE)
write.csv(data.frame(pathway = rownames(padj_mat), padj_mat, check.names = FALSE), file.path(out_dir, "fgsea_FDR_matrix.csv"), row.names = FALSE)

summary_df <- data.frame(
  contrast = names(all_results),
  numerator = vapply(all_results, function(x) as.character(x$numerator[[1]]), character(1)),
  reference = vapply(all_results, function(x) as.character(x$reference[[1]]), character(1)),
  analysis_type = vapply(all_results, function(x) as.character(x$analysis_type[[1]]), character(1)),
  gene_sets_tested = vapply(all_results, nrow, integer(1)),
  significant_padj_0.05 = vapply(all_results, function(x) sum(x$padj < 0.05, na.rm = TRUE), integer(1)),
  stringsAsFactors = FALSE
)
write.csv(summary_df, file.path(out_dir, "fgsea_run_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Wrote fgsea outputs to ", normalizePath(out_dir, winslash = "/", mustWork = FALSE))
