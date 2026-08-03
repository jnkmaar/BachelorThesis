suppressPackageStartupMessages({
  library(DESeq2)
  library(fgsea)
})

args <- commandArgs(trailingOnly = TRUE)
count_file <- args[[1]]
geneset_file <- args[[2]]
out_dir <- args[[3]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

raw <- read.csv(count_file, check.names = FALSE, stringsAsFactors = FALSE)
genes <- raw[[1]]
counts <- raw[-1]
count_check <- as.matrix(counts)
storage.mode(count_check) <- "double"
if (any(!is.finite(count_check)) || any(count_check < 0) || any(count_check != floor(count_check))) {
  stop("The count matrix must contain finite, nonnegative integer values.")
}
counts[] <- lapply(counts, as.integer)
if (anyDuplicated(genes)) {
  counts <- aggregate(counts, by = list(gene_name = genes), FUN = sum)
  genes <- counts$gene_name
  counts <- counts[-1]
}
rownames(counts) <- make.unique(genes)
count_mat <- as.matrix(counts)
storage.mode(count_mat) <- "integer"

sample <- colnames(count_mat)
condition <- sub("[0-9]+$", "", sample)
metadata <- data.frame(
  sample = sample,
  condition = condition,
  E2 = as.integer(condition %in% c("E", "EI", "PE", "PEI")),
  IFNG = as.integer(condition %in% c("I", "EI", "PI", "PEI")),
  PBMC = as.integer(condition %in% c("PC", "PE", "PI", "PEI")),
  row.names = sample,
  check.names = FALSE
)
write.csv(metadata, file.path(out_dir, "sample_metadata.csv"), row.names = FALSE)

keep <- rowSums(count_mat >= 10) >= 3
dds <- DESeqDataSetFromMatrix(count_mat[keep, ], metadata, ~ E2 * IFNG * PBMC)
dds <- DESeq(dds, quiet = TRUE)
rn <- resultsNames(dds)
writeLines(rn, file.path(out_dir, "results_names.txt"))

pick <- function(required, interaction_order = NULL) {
  hits <- rn
  for (term in required) hits <- hits[grepl(term, hits, fixed = TRUE)]
  if (!is.null(interaction_order)) {
    dots <- vapply(gregexpr("\\.", hits), function(x) if (x[1] < 0) 0L else length(x), integer(1))
    hits <- hits[dots == interaction_order]
  }
  if (length(hits) != 1) stop("Coefficient match failed for ", paste(required, collapse = "+"), ": ", paste(hits, collapse = ", "))
  hits
}

c_e2_ifng <- pick(c("E2", "IFNG"), 1)
c_e2_pbmc <- pick(c("E2", "PBMC"), 1)
c_ifng_pbmc <- pick(c("IFNG", "PBMC"), 1)
c_three <- pick(c("E2", "IFNG", "PBMC"), 2)

specs <- list(
  E2xIFNG_without_PBMC = c_e2_ifng,
  E2xPBMC_without_IFNG = c_e2_pbmc,
  E2xIFNGxPBMC = c_three,
  E2xPBMC_under_IFNG = list(c_e2_pbmc, c_three),
  E2xIFNG_under_PBMC = list(c_e2_ifng, c_three)
)

result_list <- list()
summary_rows <- list()
for (nm in names(specs)) {
  sp <- specs[[nm]]
  if (is.list(sp)) {
    contrast_vector <- setNames(rep(0, length(rn)), rn)
    contrast_vector[unlist(sp)] <- 1
    res <- results(dds, contrast = contrast_vector, alpha = 0.05)
  } else {
    res <- results(dds, name = sp, alpha = 0.05)
  }
  tab <- as.data.frame(res)
  tab$gene_name <- rownames(tab)
  tab <- tab[, c("gene_name", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
  tab <- tab[order(tab$padj, tab$pvalue, na.last = TRUE), ]
  write.csv(tab, file.path(out_dir, paste0(nm, "_DESeq2.csv")), row.names = FALSE)
  result_list[[nm]] <- tab
  summary_rows[[nm]] <- data.frame(
    interaction = nm,
    interpretation = switch(nm,
      E2xIFNG_without_PBMC = "(EI-I)-(E-C)",
      E2xPBMC_without_IFNG = "(PE-PC)-(E-C)",
      E2xIFNGxPBMC = "[(PEI-PI)-(PE-PC)]-[(EI-I)-(E-C)]",
      E2xPBMC_under_IFNG = "(PEI-PI)-(EI-I)",
      E2xIFNG_under_PBMC = "(PEI-PE)-(PI-PC)"),
    genes_tested = sum(!is.na(tab$pvalue)),
    significant_padj_0.05 = sum(!is.na(tab$padj) & tab$padj < 0.05),
    significant_padj_0.10 = sum(!is.na(tab$padj) & tab$padj < 0.10),
    stringsAsFactors = FALSE
  )
}
summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(out_dir, "interaction_summary.csv"), row.names = FALSE)

parse_sets <- function(path) {
  lines <- trimws(readLines(path, warn = FALSE))
  sets <- list(); current <- NULL
  for (line in lines) {
    if (!nzchar(line)) next
    if (!startsWith(line, "+")) {
      current <- line; sets[[current]] <- character()
    } else {
      sets[[current]] <- strsplit(trimws(sub("^\\+", "", line)), "[[:space:]]+")[[1]]
    }
  }
  sets
}
pathways <- parse_sets(geneset_file)
set.seed(20260710)
gsea_rows <- list()
for (nm in names(result_list)) {
  tab <- result_list[[nm]]
  ranks <- tab$stat; names(ranks) <- tab$gene_name
  ranks <- sort(ranks[is.finite(ranks)], decreasing = TRUE)
  ranks <- ranks[!duplicated(names(ranks))]
  fg <- fgseaMultilevel(pathways, ranks, minSize = 5, maxSize = Inf, eps = 0)
  fg$leadingEdge <- vapply(fg$leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))
  fg$interaction <- nm
  fg <- as.data.frame(fg)[, c("interaction", "pathway", "size", "NES", "pval", "padj", "leadingEdge")]
  write.csv(fg, file.path(out_dir, paste0(nm, "_fgsea.csv")), row.names = FALSE)
  gsea_rows[[nm]] <- fg
}
write.csv(do.call(rbind, gsea_rows), file.path(out_dir, "interaction_fgsea_all.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
