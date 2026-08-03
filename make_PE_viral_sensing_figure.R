suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript make_PE_viral_sensing_figure.R <VST_matrix.csv> <output_directory>")
}

vst_file <- args[[1]]
out_dir <- args[[2]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

vst <- read.csv(vst_file, check.names = FALSE, row.names = 1)
genes <- c("DDX58", "IFIH1", "IRF7", "OASL", "OAS2", "IFIT1", "ISG15", "MX1", "RSAD2")
samples <- c(
  "C1", "C2", "C3", "E1", "E2", "E3", "PC1", "PC2", "PC3",
  "PE1", "PE2", "PE3", "I1", "I2", "I3", "EI1", "EI2", "EI3",
  "PI1", "PI2", "PI3", "PEI1", "PEI2", "PEI3"
)

missing_genes <- setdiff(genes, rownames(vst))
missing_samples <- setdiff(samples, colnames(vst))
if (length(missing_genes) > 0) stop("Missing genes: ", paste(missing_genes, collapse = ", "))
if (length(missing_samples) > 0) stop("Missing samples: ", paste(missing_samples, collapse = ", "))

mat <- as.matrix(vst[genes, samples, drop = FALSE])
z_mat <- t(scale(t(mat)))
plot_data <- as.data.frame(as.table(z_mat), stringsAsFactors = FALSE)
names(plot_data) <- c("gene", "sample", "z_score")
plot_data$gene <- factor(plot_data$gene, levels = rev(genes))
plot_data$sample <- factor(plot_data$sample, levels = samples)

plot <- ggplot(plot_data, aes(sample, gene, fill = z_score)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_rect(
    inherit.aes = FALSE,
    xmin = 10.5, xmax = 12.5, ymin = 0.5, ymax = length(genes) + 0.5,
    fill = NA, color = "black", linewidth = 0.8
  ) +
  geom_vline(xintercept = c(3.5, 6.5, 9.5, 12.5, 15.5, 18.5, 21.5), color = "grey65", linewidth = 0.35) +
  geom_vline(xintercept = 12.5, color = "grey35", linewidth = 0.8) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
    limits = c(-2.5, 2.5), oob = scales::squish, name = "Row z-score"
  ) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1),
    legend.position = "right",
    plot.margin = margin(5.5, 8, 5.5, 5.5)
  )

ggsave(file.path(out_dir, "Figure4_PE_viral_sensing.pdf"), plot, width = 8.2, height = 4.4)
ggsave(file.path(out_dir, "Figure4_PE_viral_sensing.png"), plot, width = 8.2, height = 4.4, dpi = 300)
