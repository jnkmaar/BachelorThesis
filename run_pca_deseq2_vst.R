suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1) args[[1]] else "gene_count.csv"
out_dir <- if (length(args) >= 2) args[[2]] else "PCA"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

min_count <- 10L
min_samples <- 3L
ntop <- 500L

counts_raw <- read.csv(input_file, check.names = FALSE, stringsAsFactors = FALSE)
gene_id <- counts_raw[[1]]
count_df <- counts_raw[-1]
count_check <- as.matrix(count_df)
storage.mode(count_check) <- "double"
if (any(!is.finite(count_check)) || any(count_check < 0) || any(count_check != floor(count_check))) {
  stop("The count matrix must contain finite, nonnegative integer values.")
}
count_df[] <- lapply(count_df, as.integer)

if (anyDuplicated(gene_id) > 0) {
  count_df <- aggregate(count_df, by = list(gene_id = gene_id), FUN = sum)
  gene_id <- count_df$gene_id
  count_df <- count_df[-1]
}
rownames(count_df) <- make.unique(gene_id)
count_mat <- as.matrix(count_df)
storage.mode(count_mat) <- "integer"

sample <- colnames(count_mat)
condition_code <- sub("[0-9]+$", "", sample)
condition_levels <- c("C", "E", "I", "EI", "PC", "PE", "PI", "PEI")
condition_display <- ifelse(condition_code == "PC", "P", condition_code)

meta <- data.frame(
  sample = sample,
  condition_code = condition_code,
  condition = factor(condition_display, levels = c("C", "E", "I", "EI", "P", "PE", "PI", "PEI")),
  E2_status = factor(ifelse(grepl("E", condition_code), "+E2", "-E2"), levels = c("-E2", "+E2")),
  IFNG_status = factor(ifelse(grepl("I", condition_code), "+IFN-gamma", "-IFN-gamma"), levels = c("-IFN-gamma", "+IFN-gamma")),
  PBMC_status = factor(ifelse(grepl("P", condition_code), "+PBMC", "-PBMC"), levels = c("-PBMC", "+PBMC")),
  stringsAsFactors = FALSE,
  row.names = sample
)

meta$context <- with(meta, ifelse(
  IFNG_status == "+IFN-gamma" & PBMC_status == "+PBMC", "IFN-gamma + PBMC",
  ifelse(IFNG_status == "+IFN-gamma", "IFN-gamma", ifelse(PBMC_status == "+PBMC", "PBMC", "none"))
))
meta$context <- factor(meta$context, levels = c("none", "IFN-gamma", "PBMC", "IFN-gamma + PBMC"))

dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = meta,
  design = ~ condition
)
keep <- rowSums(counts(dds) >= min_count) >= min_samples
dds <- dds[keep, ]
dds <- estimateSizeFactors(dds)
dds <- estimateDispersions(dds, quiet = TRUE)
vsd <- vst(dds, blind = FALSE)

vst_mat <- assay(vsd)
gene_variance <- apply(vst_mat, 1, var)
selected <- order(gene_variance, decreasing = TRUE)[seq_len(min(ntop, length(gene_variance)))]
pca_input <- t(vst_mat[selected, , drop = FALSE])
pca <- prcomp(pca_input, center = TRUE, scale. = FALSE)
percent_var <- 100 * (pca$sdev^2 / sum(pca$sdev^2))

scores <- cbind(meta, as.data.frame(pca$x))
loadings <- data.frame(
  gene_id = rownames(pca$rotation),
  variance_in_vst_matrix = gene_variance[rownames(pca$rotation)],
  pca$rotation,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
variance_df <- data.frame(
  PC = paste0("PC", seq_along(percent_var)),
  variance_explained = percent_var / 100,
  variance_explained_percent = percent_var,
  stringsAsFactors = FALSE
)

write.csv(scores, file.path(out_dir, "PCA_sample_scores.csv"), row.names = FALSE)
write.csv(loadings, file.path(out_dir, "PCA_top500_gene_loadings.csv"), row.names = FALSE)
write.csv(variance_df, file.path(out_dir, "PCA_variance_explained.csv"), row.names = FALSE)
write.csv(as.data.frame(vst_mat), file.path(out_dir, "DESeq2_VST_blind_FALSE_matrix.csv"), row.names = TRUE)
write.csv(
  data.frame(sample = colnames(dds), size_factor = sizeFactors(dds), row.names = NULL),
  file.path(out_dir, "DESeq2_size_factors.csv"),
  row.names = FALSE
)
write.csv(as.data.frame(colData(dds)), file.path(out_dir, "PCA_sample_metadata.csv"), row.names = FALSE)

shape_values <- c("none" = 16, "IFN-gamma" = 17, "PBMC" = 15, "IFN-gamma + PBMC" = 18)

make_factor_plot <- function(color_var, color_values, title, legend_title, stem) {
  p <- ggplot(scores, aes(x = PC1, y = PC2, color = .data[[color_var]], shape = context)) +
    geom_hline(yintercept = 0, color = "grey85", linewidth = 0.4) +
    geom_vline(xintercept = 0, color = "grey85", linewidth = 0.4) +
    geom_point(size = 3.4, alpha = 0.95) +
    geom_text(aes(label = sample), nudge_y = 0.45, size = 2.6, show.legend = FALSE, check_overlap = TRUE) +
    scale_color_manual(values = color_values, name = legend_title) +
    scale_shape_manual(values = shape_values, name = "Inflammatory context") +
    labs(
      title = title,
      subtitle = "DESeq2 variance-stabilizing transformation; 500 most variable genes",
      x = sprintf("PC1 (%.1f%%)", percent_var[[1]]),
      y = sprintf("PC2 (%.1f%%)", percent_var[[2]])
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.box = "vertical"
    )
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = 8.2, height = 6.3, dpi = 300)
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), p, width = 8.2, height = 6.3)
}

make_factor_plot(
  "E2_status",
  c("-E2" = "#4d4d4d", "+E2" = "#cc6677"),
  "PCA colored by E2 status",
  "E2",
  "Fig2_PCA_overview"
)
make_factor_plot(
  "IFNG_status",
  c("-IFN-gamma" = "#4d4d4d", "+IFN-gamma" = "#4477aa"),
  "PCA colored by IFN-gamma status",
  "IFN-gamma",
  "Fig2B_PCA_IFN_status"
)
make_factor_plot(
  "PBMC_status",
  c("-PBMC" = "#4d4d4d", "+PBMC" = "#228833"),
  "PCA colored by PBMC status",
  "PBMC",
  "Fig2C_PCA_PBMC_status"
)

condition_colors <- c(
  "C" = "#666666", "E" = "#cc6677", "I" = "#4477aa", "EI" = "#88ccee",
  "P" = "#228833", "PE" = "#ee9944", "PI" = "#44aa99", "PEI" = "#aa3377"
)
p_condition <- ggplot(scores, aes(x = PC1, y = PC2, color = condition)) +
  geom_hline(yintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_vline(xintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_point(size = 3.4) +
  geom_text(aes(label = sample), nudge_y = 0.45, size = 2.6, show.legend = FALSE, check_overlap = TRUE) +
  scale_color_manual(values = condition_colors, drop = FALSE) +
  labs(
    title = "PCA of VST-transformed bulk RNA-seq counts",
    subtitle = "Samples colored by experimental condition",
    x = sprintf("PC1 (%.1f%%)", percent_var[[1]]),
    y = sprintf("PC2 (%.1f%%)", percent_var[[2]])
  ) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave(file.path(out_dir, "PCA_VST_by_condition.png"), p_condition, width = 8.2, height = 6.3, dpi = 300)
ggsave(file.path(out_dir, "PCA_VST_by_condition.pdf"), p_condition, width = 8.2, height = 6.3)

summary_lines <- c(
  "DESeq2 VST PCA summary",
  paste0("Input: ", normalizePath(input_file, winslash = "/", mustWork = FALSE)),
  paste0("Samples: ", ncol(count_mat)),
  paste0("Genes before expression filtering: ", nrow(count_mat)),
  paste0("Filter: retain genes with at least ", min_count, " counts in at least ", min_samples, " samples."),
  paste0("Genes after expression filtering: ", nrow(dds)),
  "DESeq2 design: ~ condition",
  "Transformation: vst(dds, blind = FALSE)",
  paste0("PCA genes: ", length(selected), " genes with the highest variance after VST"),
  "PCA implementation: prcomp(center = TRUE, scale. = FALSE)",
  sprintf("PC1 variance explained: %.4f%%", percent_var[[1]]),
  sprintf("PC2 variance explained: %.4f%%", percent_var[[2]])
)
writeLines(summary_lines, file.path(out_dir, "PCA_run_summary.txt"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Wrote PCA outputs to ", normalizePath(out_dir, winslash = "/", mustWork = FALSE))
