suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
deg_summary_file <- args[[1]]
gsea_file <- args[[2]]
interaction_summary_file <- args[[3]]
interaction_gsea_file <- args[[4]]
out_dir <- args[[5]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(out_dir, c(
  "Figure5_pairwise_GSEA.pdf",
  "Figure5_pairwise_GSEA.png",
  "Figure6_interaction_GSEA.pdf",
  "Figure6_interaction_GSEA.png"
)))

save_both <- function(plot, stem, width, height) {
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), plot, width = width, height = height)
  ggsave(file.path(out_dir, paste0(stem, ".png")), plot, width = width, height = height, dpi = 300)
}

deg <- read.csv(deg_summary_file, stringsAsFactors = FALSE)
show_contrasts <- c("I_vs_C", "PC_vs_C", "EI_vs_E", "PI_vs_C", "E_vs_C", "EI_vs_I", "PE_vs_PC", "PEI_vs_PI", "PE1only_vs_PC")
deg <- deg[match(show_contrasts, deg$contrast), ]
deg$label <- c("IFN-gamma vs control", "PBMC vs control", "IFN-gamma with E2", "IFN-gamma + PBMC vs control",
               "E2 alone", "E2 with IFN-gamma", "E2 with PBMC", "E2 with PBMC + IFN-gamma", "E2 with PBMC (PE1 only)")
deg$group <- c(rep("Context-forming stimuli", 4), rep("E2 effects", 5))
deg$label <- factor(deg$label, levels = rev(deg$label))
p_deg <- ggplot(deg, aes(significant_padj_0.05, label, fill = group)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = significant_padj_0.05), hjust = -0.15, size = 3.4) +
  scale_fill_manual(values = c("Context-forming stimuli" = "#4477AA", "E2 effects" = "#CC6677")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Genes with adjusted p < 0.05", y = NULL, fill = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "top", panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
save_both(p_deg, "DEG_counts_all_contrasts", 7.2, 5.2)

pretty_pathway <- c(
  IFNG_ISG_INFLAMMATORY_ACTIVATION = "IFN-gamma inflammatory activation",
  TYPE_I_INTERFERON_ISG_RESPONSE = "Type-I interferon response",
  MHC_I_ANTIGEN_PRESENTATION = "MHC-I antigen presentation",
  EPITHELIAL_CHEMOKINE_RECRUITMENT = "Chemokine recruitment",
  EPITHELIAL_NFKB_TNF_IL1_RESPONSE_OUTPUT = "NF-kappaB/TNF/IL-1 output",
  BARRIER_INTEGRITY_TIGHT_JUNCTIONS = "Barrier / junction-associated expression",
  MUCUS_LAYER_RELATED = "Mucus / glycocalyx",
  ECM_PROTEOLYTIC_REMODELING = "ECM proteolytic remodeling",
  BASEMENT_MEMBRANE_ADHESION = "Basement-membrane adhesion",
  FIBROTIC_ECM_DEPOSITION = "Fibrotic ECM deposition",
  EPITHELIAL_REPAIR_WOUND_HEALING = "Epithelial repair-associated expression"
)

gsea <- read.csv(gsea_file, stringsAsFactors = FALSE)
gsea$pathway[gsea$pathway == "ECM_PROTEOLYTIC_REMODELLING"] <- "ECM_PROTEOLYTIC_REMODELING"
e2_contrasts <- c("E_vs_C", "EI_vs_I", "PE_vs_PC", "PE1only_vs_PC", "PEI_vs_PI")
gsea <- gsea[gsea$contrast %in% e2_contrasts, ]
gsea$contrast_label <- factor(gsea$contrast,
  levels = e2_contrasts,
    labels = c("E vs C", "EI vs I", "PE vs P", "PE1 vs P", "PEI vs PI"))
gsea$mark <- ifelse(gsea$padj < 0.001, "***", ifelse(gsea$padj < 0.01, "**", ifelse(gsea$padj < 0.05, "*", "")))

make_gsea_heatmap <- function(dat, pathway_ids, stem, width, height) {
  dat <- dat[dat$pathway %in% pathway_ids, ]
  pathway_labels <- unname(pretty_pathway[pathway_ids])
  dat$pathway_label <- factor(pretty_pathway[dat$pathway], levels = rev(pathway_labels))
  plot <- ggplot(dat, aes(contrast_label, pathway_label, fill = NES)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = mark), size = 4) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B",
      midpoint = 0, limits = c(-3, 3), breaks = -3:3
    ) +
    labs(x = NULL, y = NULL, fill = "NES") +
    theme_bw(base_size = 9) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 30, hjust = 1),
      plot.margin = margin(5.5, 8, 5.5, 5.5)
    )
  save_both(plot, stem, width, height)
}

inflammatory_pathways <- names(pretty_pathway)[1:5]
epithelial_pathways <- names(pretty_pathway)[6:11]
make_gsea_heatmap(gsea, inflammatory_pathways, "Figure7_E2_GSEA_inflammatory", 8.0, 3.9)
make_gsea_heatmap(gsea, epithelial_pathways, "Figure8_E2_GSEA_epithelial", 8.0, 4.3)

ints <- read.csv(interaction_gsea_file, stringsAsFactors = FALSE)
ints$pathway[ints$pathway == "ECM_PROTEOLYTIC_REMODELLING"] <- "ECM_PROTEOLYTIC_REMODELING"
int_order <- c(
  "E2xIFNG_without_PBMC",
  "E2xPBMC_without_IFNG",
  "E2xIFNGxPBMC",
  "E2xPBMC_under_IFNG",
  "E2xIFNG_under_PBMC"
)
ints <- ints[ints$interaction %in% int_order, ]
ints$interaction_label <- factor(ints$interaction, levels = int_order,
  labels = c(
    "E2 x IFN-gamma\n(no PBMC)",
    "E2 x PBMC\n(no IFN-gamma)",
    "Three-way\ninteraction",
    "E2 x PBMC\n(with IFN-gamma)",
    "E2 x IFN-gamma\n(with PBMC)"
  ))
ints$pathway_label <- factor(pretty_pathway[ints$pathway], levels = rev(unname(pretty_pathway)))
ints$mark <- ifelse(ints$padj < 0.001, "***", ifelse(ints$padj < 0.01, "**", ifelse(ints$padj < 0.05, "*", "")))
p_int <- ggplot(ints, aes(interaction_label, pathway_label, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = mark), size = 4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-3, 3)) +
  labs(x = NULL, y = NULL, fill = "NES") +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 20, hjust = 1))
save_both(p_int, "Figure9_interaction_GSEA", 9.0, 5.8)
