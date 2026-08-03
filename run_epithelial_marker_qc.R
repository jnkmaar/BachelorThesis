args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1) args[[1]] else "gene_count.csv"
out_dir <- if (length(args) >= 2) args[[2]] else "QC"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

raw <- read.csv(input_file, check.names = FALSE, stringsAsFactors = FALSE)
gene_col <- names(raw)[1]
sample_names <- names(raw)[-1]
pbmc_exposed <- grepl("^P", sample_names)

marker_groups <- list(
  leukocyte = c("PTPRC", "CD3D", "CD3E", "TRAC", "MS4A1", "CD79A", "NKG7", "GNLY", "LST1", "FCGR3A"),
  epithelial = c("EPCAM", "KRT8", "KRT18"),
  estrogen_receptor = c("ESR1", "ESR2", "GPER1")
)
markers <- unlist(marker_groups, use.names = FALSE)
lineage <- rep(names(marker_groups), lengths(marker_groups))
names(lineage) <- markers

selected <- raw[raw[[gene_col]] %in% markers, c(gene_col, sample_names), drop = FALSE]
missing <- setdiff(markers, selected[[gene_col]])
if (length(missing)) stop("Markers absent from count matrix: ", paste(missing, collapse = ", "))
selected <- selected[match(markers, selected[[gene_col]]), , drop = FALSE]

long_rows <- lapply(seq_len(nrow(selected)), function(i) {
  data.frame(
    gene = selected[[gene_col]][i],
    lineage = unname(lineage[selected[[gene_col]][i]]),
    sample = sample_names,
    PBMC_exposure = ifelse(pbmc_exposed, "yes", "no"),
    raw_count = as.numeric(selected[i, sample_names]),
    stringsAsFactors = FALSE
  )
})
long <- do.call(rbind, long_rows)
write.csv(long, file.path(out_dir, "epithelial_marker_qc_by_sample.csv"), row.names = FALSE)

library_sizes <- colSums(raw[, sample_names])
summary_rows <- lapply(markers, function(gene) {
  x <- long[long$gene == gene, ]
  counts <- x$raw_count
  cpm <- counts / library_sizes[match(x$sample, names(library_sizes))] * 1e6
  data.frame(
    gene = gene,
    lineage = unname(lineage[gene]),
    total_raw_count = sum(counts),
    minimum_raw_count = min(counts),
    maximum_raw_count = max(counts),
    median_raw_count = median(counts),
    samples_with_zero_counts = sum(counts == 0),
    samples_with_at_least_10_counts = sum(counts >= 10),
    maximum_CPM = max(cpm),
    PBMC_exposed_total = sum(counts[x$PBMC_exposure == "yes"]),
    no_PBMC_total = sum(counts[x$PBMC_exposure == "no"]),
    stringsAsFactors = FALSE
  )
})
summary_table <- do.call(rbind, summary_rows)
write.csv(summary_table, file.path(out_dir, "epithelial_marker_qc_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
