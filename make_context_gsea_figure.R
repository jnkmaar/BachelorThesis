#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript make_context_gsea_figure.R <fgsea_all_contrasts.csv> <output_directory>")
}

gsea_file <- args[[1]]
out_dir <- args[[2]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

contrast_order <- c("I_vs_C", "PC_vs_C", "PI_vs_C")
contrast_labels <- c(
  "I vs C",
  "P vs C",
  "PI vs C"
)

pathway_order <- c(
  "IFNG_ISG_INFLAMMATORY_ACTIVATION",
  "TYPE_I_INTERFERON_ISG_RESPONSE",
  "MHC_I_ANTIGEN_PRESENTATION",
  "EPITHELIAL_CHEMOKINE_RECRUITMENT",
  "EPITHELIAL_NFKB_TNF_IL1_RESPONSE_OUTPUT"
)
pathway_labels <- c(
  "IFN-gamma inflammatory activation",
  "Type-I interferon response",
  "MHC-I antigen presentation",
  "Chemokine recruitment",
  "NF-kappaB/TNF/IL-1 output"
)

gsea <- read.csv(gsea_file, stringsAsFactors = FALSE, check.names = FALSE)
gsea <- gsea[gsea$contrast %in% contrast_order & gsea$pathway %in% pathway_order, ]
if (nrow(gsea) != length(contrast_order) * length(pathway_order)) {
  stop("The input does not contain one result for every requested contrast-by-pathway combination.")
}

gsea$contrast_label <- factor(
  gsea$contrast,
  levels = contrast_order,
  labels = contrast_labels
)
gsea$pathway_label <- factor(
  gsea$pathway,
  levels = rev(pathway_order),
  labels = rev(pathway_labels)
)
gsea$mark <- ifelse(
  gsea$padj < 0.001, "***",
  ifelse(gsea$padj < 0.01, "**", ifelse(gsea$padj < 0.05, "*", ""))
)

plot <- ggplot(gsea, aes(contrast_label, pathway_label, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = mark), size = 4) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-3, 3),
    breaks = -3:3
  ) +
  labs(x = NULL, y = NULL, fill = "NES") +
  theme_bw(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 25, hjust = 1),
    plot.margin = margin(5.5, 8, 5.5, 5.5)
  )

stem <- file.path(out_dir, "Figure6_context_GSEA_inflammatory")
ggsave(paste0(stem, ".pdf"), plot, width = 8.0, height = 3.9)
ggsave(paste0(stem, ".png"), plot, width = 8.0, height = 3.9, dpi = 300)
