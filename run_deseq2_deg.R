suppressPackageStartupMessages({
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("DESeq2 is required but is not installed.")
  }
  library(DESeq2)
})

args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1) args[[1]] else "gene_count.csv"
out_dir <- if (length(args) >= 2) args[[2]] else "DEG"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

counts_raw <- read.csv(input_file, check.names = FALSE, stringsAsFactors = FALSE)
gene_col <- counts_raw[[1]]
count_df <- counts_raw[-1]

count_check <- as.matrix(count_df)
storage.mode(count_check) <- "double"
if (any(!is.finite(count_check)) || any(count_check < 0) || any(count_check != floor(count_check))) {
  stop("The count matrix must contain finite, nonnegative integer values.")
}
count_df[] <- lapply(count_df, as.integer)

if (anyDuplicated(gene_col) > 0) {
  count_df <- aggregate(count_df, by = list(gene_name = gene_col), FUN = sum)
  gene_col <- count_df$gene_name
  count_df <- count_df[-1]
}

rownames(count_df) <- make.unique(gene_col)
count_mat_all <- as.matrix(count_df)
storage.mode(count_mat_all) <- "integer"

sample_names <- colnames(count_mat_all)
condition <- sub("[0-9]+$", "", sample_names)
sample_table_all <- data.frame(
  sample = sample_names,
  condition = factor(condition),
  row.names = sample_names
)

run_contrast <- function(reference, numerator, pe1_only = FALSE) {
  selected <- rownames(sample_table_all)[sample_table_all$condition %in% c(reference, numerator)]

  if (pe1_only && "PE" %in% c(reference, numerator)) {
    selected <- selected[!(sample_table_all[selected, "condition"] == "PE") | selected == "PE1"]
  }

  sample_table <- droplevels(sample_table_all[selected, , drop = FALSE])
  sample_table$condition <- relevel(sample_table$condition, ref = reference)
  count_mat <- count_mat_all[, selected, drop = FALSE]

  keep <- rowSums(count_mat >= 10) >= 3
  count_mat <- count_mat[keep, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(
    countData = count_mat,
    colData = sample_table,
    design = ~ condition
  )
  dds <- DESeq(dds, quiet = TRUE)

  res <- results(
    dds,
    contrast = c("condition", numerator, reference),
    alpha = 0.05
  )
  res_df <- as.data.frame(res)
  res_df$gene_name <- rownames(res_df)
  res_df$significant_padj_0.05 <- !is.na(res_df$padj) & res_df$padj < 0.05

  output_reference <- if (pe1_only && reference == "PE") "PE1only" else reference
  output_numerator <- if (pe1_only && numerator == "PE") "PE1only" else numerator
  contrast_id <- paste0(output_numerator, "_vs_", output_reference)
  analysis_type <- if (pe1_only) "exploratory_PE1_only_sensitivity" else "primary_pairwise"

  res_df$contrast <- contrast_id
  res_df$numerator <- output_numerator
  res_df$reference <- output_reference
  res_df$analysis_type <- analysis_type
  res_df <- res_df[, c(
    "contrast", "numerator", "reference", "analysis_type", "gene_name",
    setdiff(names(res_df), c("contrast", "numerator", "reference", "analysis_type", "gene_name"))
  )]
  res_df <- res_df[order(res_df$padj, res_df$pvalue, na.last = TRUE), ]

  write.csv(res_df, file.path(out_dir, paste0(contrast_id, "_DESeq2.csv")), row.names = FALSE)

  sig_df <- res_df[res_df$significant_padj_0.05, , drop = FALSE]
  write.csv(
    sig_df,
    file.path(out_dir, paste0(contrast_id, "_DESeq2_significant_padj_0.05.csv")),
    row.names = FALSE
  )

  data.frame(
    contrast = contrast_id,
    numerator = output_numerator,
    reference = output_reference,
    log2FoldChange_direction = paste0(output_numerator, "_over_", output_reference),
    analysis_type = analysis_type,
    samples = paste(selected, collapse = ";"),
    genes_after_count_filter = nrow(count_mat),
    significant_padj_0.05 = nrow(sig_df),
    output = paste0(contrast_id, "_DESeq2.csv"),
    stringsAsFactors = FALSE
  )
}

# Every contrast is defined as numerator (more treatment factors) versus reference (fewer factors).
primary_contrasts <- list(
  c("C", "I"),
  c("C", "PC"),
  c("C", "PI"),
  c("C", "E"),
  c("I", "EI"),
  c("E", "EI"),
  c("PC", "PE"),
  c("PI", "PEI"),
  c("PE", "PEI"),
  c("E", "PE"),
  c("EI", "PEI")
)

summary_rows <- lapply(primary_contrasts, function(x) run_contrast(x[[1]], x[[2]]))

# PE1-only comparisons are included as unreplicated exploratory sensitivity
# analyses and are not confirmatory.
pe1_contrasts <- list(
  c("PC", "PE"),
  c("PE", "PEI"),
  c("E", "PE")
)
for (x in pe1_contrasts) {
  summary_rows[[length(summary_rows) + 1]] <- run_contrast(x[[1]], x[[2]], pe1_only = TRUE)
}

summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(out_dir, "DESeq2_run_summary.csv"), row.names = FALSE)
write.csv(
  summary_df[, c("contrast", "numerator", "reference", "log2FoldChange_direction", "analysis_type", "samples")],
  file.path(out_dir, "contrast_manifest.csv"),
  row.names = FALSE
)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Wrote DESeq2 outputs to ", normalizePath(out_dir, winslash = "/", mustWork = FALSE))
