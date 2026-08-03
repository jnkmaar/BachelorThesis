args <- commandArgs(trailingOnly = TRUE)
data_root <- if (length(args) >= 1) args[[1]] else "."
output_file <- if (length(args) >= 2) args[[2]] else "supplement_tables.tex"

read_result <- function(...) {
  read.csv(file.path(data_root, ...), check.names = FALSE, stringsAsFactors = FALSE)
}

latex_escape <- function(x) {
  x <- gsub("&", "\\\\&", x, fixed = TRUE)
  x <- gsub("%", "\\\\%", x, fixed = TRUE)
  x <- gsub("#", "\\\\#", x, fixed = TRUE)
  x <- gsub("_", "\\\\_", x, fixed = TRUE)
  x
}

fmt_effect <- function(x) sprintf("$%.6f$", as.numeric(x))

fmt_p <- function(x) {
  parts <- strsplit(sprintf("%.6e", as.numeric(x)), "e", fixed = TRUE)[[1]]
  paste0("$", parts[[1]], "\\times 10^{", as.integer(parts[[2]]), "}$")
}

contrast_labels <- c(
  I_vs_C = "IFN-$\\gamma$ vs control (I vs C)",
  PC_vs_C = "PBMC vs control (P vs C)",
  PI_vs_C = "IFN-$\\gamma$ and PBMC vs control (PI vs C)",
  E_vs_C = "E2 vs control (E vs C)",
  EI_vs_I = "E2 added to IFN-$\\gamma$ (EI vs I)",
  PE_vs_PC = "E2 added to PBMC (PE vs P)",
  PE1only_vs_PC = "E2 added to PBMC (PE1 only)",
  PEI_vs_PI = "E2 added to IFN-$\\gamma$ and PBMC (PEI vs PI)"
)

contrast_table_labels <- c(
  I_vs_C = "I vs C",
  PC_vs_C = "P vs C",
  PI_vs_C = "PI vs C",
  E_vs_C = "E vs C",
  EI_vs_I = "EI vs I",
  PE_vs_PC = "PE vs P",
  PE1only_vs_PC = "PE1-only vs P",
  PEI_vs_PI = "PEI vs PI"
)

interaction_labels <- c(
  E2xIFNG_without_PBMC = "E2-by-IFN-$\\gamma$ without PBMCs",
  E2xPBMC_without_IFNG = "E2-by-PBMC without IFN-$\\gamma$",
  E2xIFNGxPBMC = "Three-way E2-by-IFN-$\\gamma$-by-PBMC",
  E2xPBMC_under_IFNG = "E2-by-PBMC under IFN-$\\gamma$",
  E2xIFNG_under_PBMC = "E2-by-IFN-$\\gamma$ under PBMC exposure"
)

pathway_labels <- c(
  IFNG_ISG_INFLAMMATORY_ACTIVATION = "IFN-$\\gamma$ inflammatory activation",
  TYPE_I_INTERFERON_ISG_RESPONSE = "Type-I interferon response",
  MHC_I_ANTIGEN_PRESENTATION = "MHC-I antigen presentation",
  EPITHELIAL_CHEMOKINE_RECRUITMENT = "Epithelial chemokine recruitment",
  EPITHELIAL_NFKB_TNF_IL1_RESPONSE_OUTPUT = "NF-$\\kappa$B/TNF/IL-1 response output",
  BARRIER_INTEGRITY_TIGHT_JUNCTIONS = "Barrier/junction-associated expression",
  MUCUS_LAYER_RELATED = "Mucus/glycocalyx-associated expression",
  ECM_PROTEOLYTIC_REMODELLING = "ECM proteolytic remodeling",
  ECM_PROTEOLYTIC_REMODELING = "ECM proteolytic remodeling",
  BASEMENT_MEMBRANE_ADHESION = "Basement-membrane adhesion",
  FIBROTIC_ECM_DEPOSITION = "Fibrotic ECM deposition",
  EPITHELIAL_REPAIR_WOUND_HEALING = "Epithelial repair-associated expression"
)

immune_pathways <- c(
  "IFNG_ISG_INFLAMMATORY_ACTIVATION",
  "TYPE_I_INTERFERON_ISG_RESPONSE",
  "MHC_I_ANTIGEN_PRESENTATION",
  "EPITHELIAL_CHEMOKINE_RECRUITMENT",
  "EPITHELIAL_NFKB_TNF_IL1_RESPONSE_OUTPUT"
)

epithelial_pathways <- c(
  "BARRIER_INTEGRITY_TIGHT_JUNCTIONS",
  "MUCUS_LAYER_RELATED",
  "ECM_PROTEOLYTIC_REMODELLING",
  "ECM_PROTEOLYTIC_REMODELING",
  "BASEMENT_MEMBRANE_ADHESION",
  "FIBROTIC_ECM_DEPOSITION",
  "EPITHELIAL_REPAIR_WOUND_HEALING"
)

longtable_block <- function(caption, label, colspec, headers, rows, note) {
  n_columns <- length(headers)
  c(
    "{\\footnotesize",
    "\\setlength{\\tabcolsep}{4pt}",
    paste0("\\begin{longtable}{", colspec, "}"),
    paste0("\\caption{", caption, "}\\label{", label, "}\\\\"),
    "\\toprule",
    paste0(paste(headers, collapse = " & "), "\\\\"),
    "\\midrule",
    "\\endfirsthead",
    paste0("\\multicolumn{", n_columns, "}{l}{\\footnotesize\\textit{Table \\thetable{} continued}}\\\\"),
    "\\toprule",
    paste0(paste(headers, collapse = " & "), "\\\\"),
    "\\midrule",
    "\\endhead",
    rows,
    "\\bottomrule",
    "\\end{longtable}",
    "}",
    paste0("\\noindent{\\footnotesize ", note, "}\\par"),
    "\\vspace{1em}",
    ""
  )
}

context_specs <- list(
  I_vs_C = c("IDO1", "GBP4", "CXCL9", "CXCL10", "CXCL11"),
  PC_vs_C = c("IRF1", "TAP1", "HLA-B", "STAT1", "ICAM1")
)
context_rows <- character()
for (contrast in names(context_specs)) {
  tab <- read_result("DEG", paste0(contrast, "_DESeq2.csv"))
  tab <- tab[match(context_specs[[contrast]], tab$gene_name), , drop = FALSE]
  context_rows <- c(
    context_rows,
    vapply(seq_len(nrow(tab)), function(i) {
      paste0(
        contrast_labels[[contrast]], " & \\textit{", latex_escape(tab$gene_name[[i]]), "} & ",
        fmt_effect(tab$log2FoldChange[[i]]), " & ", fmt_p(tab$padj[[i]]), "\\\\"
      )
    }, character(1))
  )
}

gsea <- read_result("GSEA", "fgsea_all_contrasts.csv")
reported_contrasts <- names(contrast_labels)
gsea <- gsea[
  gsea$contrast %in% reported_contrasts & is.finite(gsea$padj) & gsea$padj < 0.05,
  , drop = FALSE
]

make_gsea_rows <- function(tab, pathway_order) {
  tab$contrast_order <- match(tab$contrast, reported_contrasts)
  tab$pathway_order <- match(tab$pathway, pathway_order)
  tab <- tab[order(tab$contrast_order, tab$pathway_order), , drop = FALSE]
  vapply(seq_len(nrow(tab)), function(i) {
    paste0(
      contrast_table_labels[[tab$contrast[[i]]]], " & ", pathway_labels[[tab$pathway[[i]]]], " & ",
      as.integer(tab$size[[i]]), " & ", fmt_effect(tab$NES[[i]]), " & ",
      fmt_p(tab$padj[[i]]), "\\\\"
    )
  }, character(1))
}

immune_gsea <- gsea[gsea$pathway %in% immune_pathways, , drop = FALSE]
epithelial_gsea <- gsea[gsea$pathway %in% epithelial_pathways, , drop = FALSE]

interaction_order <- names(interaction_labels)
interaction_gene_rows <- list()
for (interaction in interaction_order) {
  tab <- read_result("Interaction", paste0(interaction, "_DESeq2.csv"))
  tab <- tab[is.finite(tab$padj) & tab$padj < 0.05, , drop = FALSE]
  if (nrow(tab) == 0) next
  tab <- tab[order(tab$padj), , drop = FALSE]
  tab$interaction <- interaction
  interaction_gene_rows[[interaction]] <- tab
}
interaction_genes <- do.call(rbind, interaction_gene_rows)
interaction_rows <- vapply(seq_len(nrow(interaction_genes)), function(i) {
  paste0(
    interaction_labels[[interaction_genes$interaction[[i]]]], " & \\textit{",
    latex_escape(interaction_genes$gene_name[[i]]), "} & ",
    fmt_effect(interaction_genes$log2FoldChange[[i]]), " & ",
    fmt_p(interaction_genes$padj[[i]]), "\\\\"
  )
}, character(1))

interaction_gsea <- read_result("Interaction", "interaction_fgsea_all.csv")
interaction_gsea <- interaction_gsea[
  is.finite(interaction_gsea$padj) & interaction_gsea$padj < 0.05,
  , drop = FALSE
]
interaction_gsea$interaction_order <- match(interaction_gsea$interaction, interaction_order)
interaction_gsea$pathway_order <- match(interaction_gsea$pathway, c(immune_pathways, epithelial_pathways))
interaction_gsea <- interaction_gsea[
  order(interaction_gsea$interaction_order, interaction_gsea$pathway_order),
  , drop = FALSE
]
interaction_gsea_rows <- vapply(seq_len(nrow(interaction_gsea)), function(i) {
  paste0(
    interaction_labels[[interaction_gsea$interaction[[i]]]], " & ",
    pathway_labels[[interaction_gsea$pathway[[i]]]], " & ",
    as.integer(interaction_gsea$size[[i]]), " & ",
    fmt_effect(interaction_gsea$NES[[i]]), " & ",
    fmt_p(interaction_gsea$padj[[i]]), "\\\\"
  )
}, character(1))

output <- c(
  "% Generated by analysis_scripts/generate_supplement_tables.R. Do not edit manually.",
  longtable_block(
    "Exact gene-level estimates for the selected inflammatory-response markers summarized in Section~3.2.",
    "tab:supp-context-markers",
    ">{\\raggedright\\arraybackslash}p{5.0cm}>{\\raggedright\\arraybackslash}p{2.2cm}rr",
    c("Contrast", "Gene", "$\\log_2$ fold change", "Adjusted $p$"),
    context_rows,
    "Positive log$_2$ fold changes denote higher expression in the first-named condition."
  ),
  "\\clearpage",
  longtable_block(
    "Significant inflammatory and immune-response gene-set enrichment results for the pairwise contrasts summarized in Sections~3.2 and 3.4.",
    "tab:supp-pairwise-immune",
    ">{\\raggedright\\arraybackslash}p{2.3cm}>{\\raggedright\\arraybackslash}p{6.5cm}rrr",
    c("Contrast", "Signature", "Size", "NES", "Adjusted $p$"),
    make_gsea_rows(immune_gsea, immune_pathways),
    "Only results with adjusted $p<0.05$ are shown. Condition abbreviations follow Figure~1. Positive NES values indicate enrichment toward the first-named condition; negative values indicate enrichment toward the reference condition. The PE1-only contrast is an unreplicated sensitivity analysis."
  ),
  "\\clearpage",
  longtable_block(
    "Significant epithelial-maintenance and remodeling gene-set enrichment results for the pairwise contrasts summarized in Sections~3.2 and 3.5.",
    "tab:supp-pairwise-epithelial",
    ">{\\raggedright\\arraybackslash}p{2.3cm}>{\\raggedright\\arraybackslash}p{6.5cm}rrr",
    c("Contrast", "Signature", "Size", "NES", "Adjusted $p$"),
    make_gsea_rows(epithelial_gsea, epithelial_pathways),
    "Only results with adjusted $p<0.05$ are shown. Condition abbreviations follow Figure~1. Positive NES values indicate enrichment toward the first-named condition; negative values indicate enrichment toward the reference condition. The PE1-only contrast is an unreplicated sensitivity analysis."
  ),
  "\\clearpage",
  longtable_block(
    "Significant gene-level factorial-interaction estimates summarized in Section~3.6.",
    "tab:supp-interaction-genes",
    ">{\\raggedright\\arraybackslash}p{5.7cm}>{\\raggedright\\arraybackslash}p{2.0cm}rr",
    c("Interaction", "Gene", "$\\log_2$ interaction estimate", "Adjusted $p$"),
    interaction_rows,
    "Only genes with adjusted $p<0.05$ are shown. A positive estimate indicates that the first treatment increased the response to the second factor; a negative estimate indicates that it reduced that response under the stated contrast."
  ),
  "\\clearpage",
  longtable_block(
    "Significant interaction-ranked gene-set enrichment results summarized in Section~3.6.",
    "tab:supp-interaction-gsea",
    ">{\\raggedright\\arraybackslash}p{4.4cm}>{\\raggedright\\arraybackslash}p{4.5cm}rrr",
    c("Interaction", "Signature", "Size", "NES", "Adjusted $p$"),
    interaction_gsea_rows,
    "Only results with adjusted $p<0.05$ are shown. NES direction describes an interaction rather than a simple treatment difference. The E2-by-PBMC interaction under IFN-$\\gamma$ does not include the PE condition."
  )
)

writeLines(output, output_file, useBytes = TRUE)
message("Wrote ", normalizePath(output_file, winslash = "/", mustWork = FALSE))
