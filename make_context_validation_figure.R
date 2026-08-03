#!/usr/bin/env Rscript

# Figure 5: treatment-background DEG counts and inflammatory marker expression.

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})

args <- commandArgs(trailingOnly = TRUE)
vst_file <- if (length(args) >= 1) args[[1]] else file.path("PCA", "DESeq2_VST_blind_FALSE_matrix.csv")
deg_summary_file <- if (length(args) >= 2) args[[2]] else file.path("DEG", "DESeq2_run_summary.csv")
out_base <- if (length(args) >= 3) args[[3]] else "Figure5_context_inflammation"

vst <- as.matrix(read.csv(vst_file, row.names = 1, check.names = FALSE))
storage.mode(vst) <- "double"

samples <- c(
  paste0("C", 1:3),
  paste0("I", 1:3),
  paste0("PC", 1:3),
  paste0("PI", 1:3)
)
genes <- c("IDO1", "GBP4", "CXCL9", "CXCL10", "CXCL11", "STAT1", "IRF1", "ICAM1", "TAP1", "HLA-B")
missing_genes <- setdiff(genes, rownames(vst))
missing_samples <- setdiff(samples, colnames(vst))
if (length(missing_genes)) stop("Missing VST genes: ", paste(missing_genes, collapse = ", "))
if (length(missing_samples)) stop("Missing VST samples: ", paste(missing_samples, collapse = ", "))

marker_mat <- vst[genes, samples, drop = FALSE]
marker_z <- t(scale(t(marker_mat)))
marker_z[marker_z > 2] <- 2
marker_z[marker_z < -2] <- -2

display_samples <- sub("^PC", "P", samples)
heat <- data.frame(
  gene = rep(genes, each = length(samples)),
  sample = rep(display_samples, times = length(genes)),
  z = as.vector(t(marker_z)),
  stringsAsFactors = FALSE
)
heat$gene <- factor(heat$gene, levels = rev(genes))
heat$sample <- factor(heat$sample, levels = display_samples)

p_heat <- ggplot(heat, aes(x = sample, y = gene, fill = z)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_vline(xintercept = c(3.5, 6.5, 9.5), color = "black", linewidth = 0.45) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-2, 2),
    name = "Row z-score"
  ) +
  labs(
    x = "Individual HIO sample",
    y = NULL,
    title = "B  Epithelial inflammatory marker expression"
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.ticks = element_blank(),
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 11)
  )

deg <- read.csv(deg_summary_file, stringsAsFactors = FALSE, check.names = FALSE)
contrast_order <- c("I_vs_C", "PC_vs_C", "PI_vs_C")
deg <- deg[match(contrast_order, deg$contrast), , drop = FALSE]
if (any(is.na(deg$contrast))) stop("One or more required DEG contrasts are absent.")
deg$display <- c(
  "IFN-gamma vs control (I vs C)",
  "PBMC vs control (P vs C)",
  "IFN-gamma + PBMC vs control (PI vs C)"
)
deg$display <- factor(deg$display, levels = rev(deg$display))
deg$significant <- as.numeric(deg$significant_padj_0.05)

p_bar <- ggplot(deg, aes(x = display, y = significant)) +
  geom_col(width = 0.68, fill = "#4477AA") +
  geom_text(aes(label = format(significant, big.mark = ",")), hjust = -0.12, size = 3.2) +
  coord_flip(clip = "off") +
  scale_y_continuous(
    limits = c(0, max(deg$significant) * 1.15),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = NULL,
    y = "Differentially expressed genes (adjusted p < 0.05)",
    title = "A  Extent of the IFN-gamma- and PBMC-associated responses"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    plot.margin = margin(5.5, 22, 5.5, 5.5)
  )

figure <- cowplot::plot_grid(p_bar, p_heat, ncol = 1, rel_heights = c(0.78, 1.3), align = "v")
old_base <- file.path(dirname(out_base), "Figure4_context_inflammation")
unlink(paste0(old_base, c(".png", ".pdf")))
ggsave(paste0(out_base, ".png"), figure, width = 8.2, height = 7.3, dpi = 400)
ggsave(paste0(out_base, ".pdf"), figure, width = 8.2, height = 7.3, device = cairo_pdf)

message("Wrote ", out_base, ".png and .pdf")
