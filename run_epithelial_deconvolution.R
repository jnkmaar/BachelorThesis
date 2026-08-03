#!/usr/bin/env Rscript

# Reference-based epithelial-state deconvolution of the 24 bulk RNA-seq samples.
#
# Default usage from the thesisdata2 directory:
#   Rscript run_epithelial_deconvolution.R \
#     gene_count.csv \
#     Deconvolution/reference_Yu2021_4wk_HIO \
#     Deconvolution \
#     DEG \
#     GeneSets.txt

suppressPackageStartupMessages({
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("The Matrix package is required.")
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("The ggplot2 package is required.")
  }
  if (!requireNamespace("cowplot", quietly = TRUE)) {
    stop("The cowplot package is required.")
  }
  library(Matrix)
  library(ggplot2)
  library(cowplot)
})

args <- commandArgs(trailingOnly = TRUE)
bulk_file <- if (length(args) >= 1) args[[1]] else "gene_count.csv"
reference_dir <- if (length(args) >= 2) args[[2]] else file.path("Deconvolution", "reference_Yu2021_4wk_HIO")
out_dir <- if (length(args) >= 3) args[[3]] else "Deconvolution"
deg_dir <- if (length(args) >= 4) args[[4]] else "DEG"
gene_set_file <- if (length(args) >= 5) args[[5]] else "GeneSets.txt"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(20260711)

reference_files <- list(
  matrix = file.path(reference_dir, "Table_4_week_HIO_count.mtx.gz"),
  genes = file.path(reference_dir, "Table_4_week_HIO_gene_symbol.csv.gz"),
  cells = file.path(reference_dir, "Table_4_week_HIO_cell_index.csv.gz"),
  metadata = file.path(reference_dir, "Table_4_week_HIO_meta_info.csv.gz")
)
missing_reference <- names(reference_files)[!file.exists(unlist(reference_files))]
if (length(missing_reference) > 0) {
  stop("Missing reference files: ", paste(missing_reference, collapse = ", "))
}

message("Reading the Yu et al. four-week HIO reference ...")
ref_counts <- Matrix::readMM(gzfile(reference_files$matrix))
ref_counts <- as(ref_counts, "CsparseMatrix")
ref_genes <- read.csv(
  reference_files$genes,
  header = FALSE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)[[1]]
ref_cells <- read.csv(
  reference_files$cells,
  header = FALSE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)[[1]]
ref_meta <- read.csv(
  reference_files$metadata,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  row.names = 1
)

if (nrow(ref_counts) != length(ref_genes) || ncol(ref_counts) != length(ref_cells)) {
  stop("Reference matrix dimensions do not match the supplied gene and cell indexes.")
}
rownames(ref_counts) <- ref_genes
colnames(ref_counts) <- ref_cells
if (!identical(ref_cells, rownames(ref_meta))) {
  stop("Reference cell index and metadata row names are not in the same order.")
}

state_levels_raw <- c("Epithelial_precursor", "Proli_epi", "CLDN18+", "SOX2+")
state_labels <- c(
  Epithelial_precursor = "Epithelial precursor",
  Proli_epi = "Proliferating epithelium",
  `CLDN18+` = "CLDN18+ epithelium",
  `SOX2+` = "SOX2+ epithelium"
)

epi_keep <- ref_meta[["Cell_class"]] == "Epithelial" &
  ref_meta[["Cell_type"]] %in% state_levels_raw
ref_meta_epi <- ref_meta[epi_keep, , drop = FALSE]
ref_counts_epi <- ref_counts[, epi_keep, drop = FALSE]
ref_meta_epi$Cell_type <- factor(ref_meta_epi$Cell_type, levels = state_levels_raw)
reference_samples <- sort(unique(ref_meta_epi[["Sample"]]))

reference_cell_counts <- as.data.frame(
  xtabs(~ Sample + Cell_type, data = ref_meta_epi),
  stringsAsFactors = FALSE
)
reference_cell_counts <- reference_cell_counts[reference_cell_counts$Freq > 0, , drop = FALSE]
reference_cell_counts$state <- unname(state_labels[as.character(reference_cell_counts$Cell_type)])
reference_cell_counts <- reference_cell_counts[, c("Sample", "Cell_type", "state", "Freq")]
names(reference_cell_counts)[names(reference_cell_counts) == "Freq"] <- "cells"
write.csv(reference_cell_counts, file.path(out_dir, "reference_cell_counts.csv"), row.names = FALSE)

# Normalize each single cell to counts per million on the linear count scale.
reference_library_sizes <- Matrix::colSums(ref_counts_epi)
if (any(reference_library_sizes <= 0)) stop("Reference contains a zero-library cell.")
ref_cpm <- t(t(ref_counts_epi) / reference_library_sizes) * 1e6

# Produce one mean profile for every HIO reference sample x epithelial state.
# The final reference gives the two samples equal weight rather than allowing
# the sample with more captured cells to dominate the signature.
profile_list <- list()
detection_list <- list()
for (sample_id in reference_samples) {
  for (state_id in state_levels_raw) {
    idx <- ref_meta_epi[["Sample"]] == sample_id &
      as.character(ref_meta_epi[["Cell_type"]]) == state_id
    if (!any(idx)) stop("Missing state ", state_id, " in reference sample ", sample_id)
    key <- paste(sample_id, state_id, sep = "__")
    profile_list[[key]] <- Matrix::rowMeans(ref_cpm[, idx, drop = FALSE])
    detection_list[[key]] <- Matrix::rowMeans(ref_counts_epi[, idx, drop = FALSE] > 0)
  }
}

sample_profiles <- simplify2array(profile_list)
sample_detection <- simplify2array(detection_list)
rownames(sample_profiles) <- ref_genes
rownames(sample_detection) <- ref_genes

combined_profiles <- sapply(state_levels_raw, function(state_id) {
  cols <- endsWith(colnames(sample_profiles), paste0("__", state_id))
  rowMeans(sample_profiles[, cols, drop = FALSE])
})
combined_detection <- sapply(state_levels_raw, function(state_id) {
  cols <- endsWith(colnames(sample_detection), paste0("__", state_id))
  rowMeans(sample_detection[, cols, drop = FALSE])
})
rownames(combined_profiles) <- ref_genes
rownames(combined_detection) <- ref_genes
colnames(combined_profiles) <- unname(state_labels[colnames(combined_profiles)])
colnames(combined_detection) <- unname(state_labels[colnames(combined_detection)])

message("Reading bulk counts ...")
bulk_raw <- read.csv(bulk_file, stringsAsFactors = FALSE, check.names = FALSE)
bulk_genes <- bulk_raw[[1]]
bulk_df <- bulk_raw[-1]
for (nm in names(bulk_df)) bulk_df[[nm]] <- as.numeric(bulk_df[[nm]])
if (anyDuplicated(bulk_genes)) {
  bulk_df <- aggregate(bulk_df, by = list(gene_name = bulk_genes), FUN = sum)
  bulk_genes <- bulk_df$gene_name
  bulk_df <- bulk_df[-1]
}
bulk_counts <- as.matrix(bulk_df)
storage.mode(bulk_counts) <- "double"
rownames(bulk_counts) <- bulk_genes
if (any(bulk_counts < 0) || any(!is.finite(bulk_counts))) {
  stop("Bulk count matrix contains negative or non-finite values.")
}
bulk_cpm <- t(t(bulk_counts) / colSums(bulk_counts)) * 1e6

read_treatment_genes <- function(deg_directory) {
  # These contrasts capture selected IFN-gamma, PBMC and E2 responses.
  # The PE comparison is omitted from marker exclusion to preserve an independent
  # sensitivity analysis of that condition.
  contrasts <- c(
    "I_vs_C", "PC_vs_C", "PI_vs_C",
    "E_vs_C", "EI_vs_I", "PEI_vs_PI"
  )
  out <- character(0)
  for (contrast_id in contrasts) {
    f <- file.path(deg_directory, paste0(contrast_id, "_DESeq2.csv"))
    if (!file.exists(f)) next
    x <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
    needed <- c("gene_name", "log2FoldChange", "padj")
    if (!all(needed %in% names(x))) next
    hit <- !is.na(x$padj) & x$padj < 0.01 &
      !is.na(x$log2FoldChange) & abs(x$log2FoldChange) >= 1
    out <- union(out, x$gene_name[hit])
  }
  out
}

read_curated_genes <- function(path) {
  if (!file.exists(path)) return(character(0))
  lines <- trimws(readLines(path, warn = FALSE))
  lines <- lines[startsWith(lines, "+")]
  unique(unlist(strsplit(sub("^\\+\\s*", "", lines), "\\s+")))
}

treatment_genes <- read_treatment_genes(deg_dir)
curated_genes <- read_curated_genes(gene_set_file)
technical_gene <- grepl(
  "^(MT-|RPL[0-9]|RPS[0-9]|MIR[0-9]|IG[HKL][VDJC]|TR[ABDG][VDJC])",
  rownames(combined_profiles),
  ignore.case = FALSE
)

shared_genes <- intersect(rownames(combined_profiles), rownames(bulk_cpm))
base_eligible <- shared_genes[
  !technical_gene[match(shared_genes, rownames(combined_profiles))]
]
conservative_eligible <- setdiff(base_eligible, union(treatment_genes, curated_genes))

rank_state_markers <- function(eligible_genes) {
  p <- combined_profiles[eligible_genes, , drop = FALSE]
  d <- combined_detection[eligible_genes, , drop = FALSE]
  rows <- vector("list", ncol(p))
  for (k in seq_len(ncol(p))) {
    other <- setdiff(seq_len(ncol(p)), k)
    other_max <- apply(p[, other, drop = FALSE], 1, max)
    other_pct <- apply(d[, other, drop = FALSE], 1, max)
    specificity <- log2((p[, k] + 0.5) / (other_max + 0.5))
    score <- specificity * sqrt(pmax(d[, k], 0))
    x <- data.frame(
      gene = rownames(p),
      state = colnames(p)[k],
      mean_CPM_target = p[, k],
      max_mean_CPM_other = other_max,
      detection_target = d[, k],
      max_detection_other = other_pct,
      log2_specificity = specificity,
      score = score,
      stringsAsFactors = FALSE
    )
    x <- x[
      x$mean_CPM_target >= 1 &
        x$detection_target >= 0.10 &
        x$log2_specificity > 0,
      ,
      drop = FALSE
    ]
    x <- x[order(-x$score, -x$log2_specificity, -x$mean_CPM_target), , drop = FALSE]
    rows[[k]] <- x
  }
  do.call(rbind, rows)
}

marker_rank_conservative <- rank_state_markers(conservative_eligible)
marker_rank_unfiltered <- rank_state_markers(base_eligible)

select_markers <- function(ranked, n_per_state) {
  picked <- do.call(rbind, lapply(unique(ranked$state), function(state_id) {
    x <- ranked[ranked$state == state_id, , drop = FALSE]
    head(x, n_per_state)
  }))
  rownames(picked) <- NULL
  picked$rank_within_state <- ave(
    picked$score,
    picked$state,
    FUN = function(z) rank(-z, ties.method = "first")
  )
  picked
}

marker_panels <- list(
  conservative_50 = select_markers(marker_rank_conservative, 50),
  conservative_75 = select_markers(marker_rank_conservative, 75),
  conservative_100 = select_markers(marker_rank_conservative, 100),
  unfiltered_75 = select_markers(marker_rank_unfiltered, 75)
)
main_markers <- marker_panels$conservative_75
write.csv(main_markers, file.path(out_dir, "reference_marker_genes_main.csv"), row.names = FALSE)

panel_manifest <- do.call(rbind, lapply(names(marker_panels), function(panel_id) {
  x <- marker_panels[[panel_id]]
  data.frame(
    panel = panel_id,
    state = names(table(x$state)),
    marker_genes = as.integer(table(x$state)),
    stringsAsFactors = FALSE
  )
}))
write.csv(panel_manifest, file.path(out_dir, "marker_panel_manifest.csv"), row.names = FALSE)

main_signature_genes <- unique(main_markers$gene)
signature_output <- data.frame(
  gene = main_signature_genes,
  combined_profiles[main_signature_genes, , drop = FALSE],
  check.names = FALSE
)
write.csv(signature_output, file.path(out_dir, "reference_signature_matrix_CPM.csv"), row.names = FALSE)

nnls_optim <- function(A, b) {
  # With four reference states, exact non-negative least squares can be solved
  # transparently by checking every possible active set (2^4 - 1 = 15).
  # This avoids dependence on an external package or optimizer tuning.
  if (nrow(A) != length(b)) stop("NNLS dimensions do not agree.")
  p <- ncol(A)
  best_beta <- rep(0, p)
  best_sse <- Inf
  for (mask in seq_len(2^p - 1)) {
    active <- which(as.logical(intToBits(mask)[seq_len(p)]))
    coef_active <- tryCatch(
      qr.solve(A[, active, drop = FALSE], b, tol = 1e-10),
      error = function(e) NULL
    )
    if (is.null(coef_active) || any(!is.finite(coef_active)) || any(coef_active < -1e-10)) next
    beta <- rep(0, p)
    beta[active] <- pmax(coef_active, 0)
    sse <- sum((as.vector(A %*% beta) - b)^2)
    if (sse < best_sse) {
      best_sse <- sse
      best_beta <- beta
    }
  }
  beta <- best_beta
  if (!is.finite(sum(beta)) || sum(beta) <= 0) beta[] <- 1 / length(beta)
  fraction <- beta / sum(beta)
  names(fraction) <- colnames(A)
  list(fraction = fraction, raw = beta, convergence = 0L)
}

fit_bulk_panel <- function(reference_profile, marker_table, analysis_id) {
  genes <- unique(marker_table$gene)
  genes <- intersect(genes, intersect(rownames(reference_profile), rownames(bulk_cpm)))
  ref <- reference_profile[genes, , drop = FALSE]
  bulk <- bulk_cpm[genes, , drop = FALSE]
  gene_scale <- rowMeans(ref)
  keep <- is.finite(gene_scale) & gene_scale > 0.1 &
    apply(ref, 1, function(z) all(is.finite(z)))
  ref <- ref[keep, , drop = FALSE]
  bulk <- bulk[keep, , drop = FALSE]
  gene_scale <- gene_scale[keep]
  A <- ref / gene_scale

  fractions <- matrix(
    NA_real_,
    nrow = ncol(bulk),
    ncol = ncol(A),
    dimnames = list(colnames(bulk), colnames(A))
  )
  metrics <- vector("list", ncol(bulk))
  for (j in seq_len(ncol(bulk))) {
    b <- bulk[, j] / gene_scale
    fit <- nnls_optim(A, b)
    fractions[j, ] <- fit$fraction
    reconstructed <- as.vector(A %*% fit$raw)
    pearson <- suppressWarnings(cor(b, reconstructed, method = "pearson"))
    spearman <- suppressWarnings(cor(b, reconstructed, method = "spearman"))
    nrmse <- sqrt(mean((b - reconstructed)^2)) / max(mean(abs(b)), .Machine$double.eps)
    r_squared <- 1 - sum((b - reconstructed)^2) / sum((b - mean(b))^2)
    metrics[[j]] <- data.frame(
      analysis = analysis_id,
      sample = colnames(bulk)[j],
      genes = nrow(A),
      pearson_r = pearson,
      spearman_r = spearman,
      normalized_RMSE = nrmse,
      R_squared = r_squared,
      optimizer_convergence = fit$convergence,
      stringsAsFactors = FALSE
    )
  }
  long <- data.frame(
    analysis = analysis_id,
    sample = rep(rownames(fractions), each = ncol(fractions)),
    state = rep(colnames(fractions), times = nrow(fractions)),
    RNA_fraction = as.vector(t(fractions)),
    stringsAsFactors = FALSE
  )
  list(
    fractions = fractions,
    long = long,
    metrics = do.call(rbind, metrics),
    genes = rownames(A),
    scaled_reference = A,
    gene_scale = gene_scale
  )
}

message("Fitting the four-state reference to the bulk samples ...")
panel_fits <- lapply(names(marker_panels), function(panel_id) {
  fit_bulk_panel(combined_profiles, marker_panels[[panel_id]], panel_id)
})
names(panel_fits) <- names(marker_panels)
main_fit <- panel_fits$conservative_75

# Reference-sample sensitivity: fit the same main panel using each sample alone.
reference_sensitivity_fits <- list()
for (sample_id in reference_samples) {
  profile <- sapply(state_levels_raw, function(state_id) {
    sample_profiles[, paste(sample_id, state_id, sep = "__")]
  })
  rownames(profile) <- ref_genes
  colnames(profile) <- unname(state_labels[state_levels_raw])
  reference_sensitivity_fits[[sample_id]] <- fit_bulk_panel(
    profile,
    main_markers,
    paste0("reference_", sample_id)
  )
}

# Marker-resampling sensitivity: retain 80% of each state's conservative panel.
n_boot <- 200
bootstrap_array <- array(
  NA_real_,
  dim = c(nrow(main_fit$fractions), ncol(main_fit$fractions), n_boot),
  dimnames = list(rownames(main_fit$fractions), colnames(main_fit$fractions), NULL)
)
for (b in seq_len(n_boot)) {
  boot_markers <- do.call(rbind, lapply(unique(main_markers$state), function(state_id) {
    x <- main_markers[main_markers$state == state_id, , drop = FALSE]
    x[sample(seq_len(nrow(x)), max(10, floor(0.8 * nrow(x))), replace = FALSE), , drop = FALSE]
  }))
  boot_fit <- fit_bulk_panel(combined_profiles, boot_markers, paste0("marker_bootstrap_", b))
  bootstrap_array[, , b] <- boot_fit$fractions
}

bootstrap_summary <- do.call(rbind, lapply(seq_len(nrow(main_fit$fractions)), function(i) {
  do.call(rbind, lapply(seq_len(ncol(main_fit$fractions)), function(k) {
    z <- bootstrap_array[i, k, ]
    data.frame(
      sample = rownames(main_fit$fractions)[i],
      state = colnames(main_fit$fractions)[k],
      median = median(z),
      lower_2.5 = unname(quantile(z, 0.025)),
      upper_97.5 = unname(quantile(z, 0.975)),
      stringsAsFactors = FALSE
    )
  }))
}))
write.csv(bootstrap_summary, file.path(out_dir, "marker_resampling_sensitivity.csv"), row.names = FALSE)

all_fraction_results <- do.call(rbind, c(
  lapply(panel_fits, `[[`, "long"),
  lapply(reference_sensitivity_fits, `[[`, "long")
))
write.csv(all_fraction_results, file.path(out_dir, "deconvolution_all_sensitivity_estimates.csv"), row.names = FALSE)

all_fit_metrics <- do.call(rbind, c(
  lapply(panel_fits, `[[`, "metrics"),
  lapply(reference_sensitivity_fits, `[[`, "metrics")
))
write.csv(all_fit_metrics, file.path(out_dir, "deconvolution_fit_metrics.csv"), row.names = FALSE)

# Leave-one-reference-sample-out synthetic-mixture check. Random mixtures are
# generated from one HIO sample and recovered with the other sample's profile.
validate_cross_reference <- function(train_sample, test_sample, simulations = 250) {
  train_profile <- sapply(state_levels_raw, function(state_id) {
    sample_profiles[, paste(train_sample, state_id, sep = "__")]
  })
  test_profile <- sapply(state_levels_raw, function(state_id) {
    sample_profiles[, paste(test_sample, state_id, sep = "__")]
  })
  rownames(train_profile) <- rownames(test_profile) <- ref_genes
  colnames(train_profile) <- colnames(test_profile) <- unname(state_labels[state_levels_raw])
  genes <- unique(main_markers$gene)
  genes <- genes[genes %in% rownames(train_profile)]
  train <- train_profile[genes, , drop = FALSE]
  test <- test_profile[genes, , drop = FALSE]
  gene_scale <- rowMeans(train)
  keep <- is.finite(gene_scale) & gene_scale > 0.1
  train <- train[keep, , drop = FALSE]
  test <- test[keep, , drop = FALSE]
  gene_scale <- gene_scale[keep]
  A <- train / gene_scale
  rows <- vector("list", simulations)
  for (i in seq_len(simulations)) {
    truth <- rexp(ncol(test), rate = 1)
    truth <- truth / sum(truth)
    names(truth) <- colnames(test)
    synthetic <- as.vector((test %*% truth) / gene_scale)
    estimate <- nnls_optim(A, synthetic)$fraction
    rows[[i]] <- data.frame(
      train_reference = train_sample,
      test_reference = test_sample,
      simulation = i,
      state = names(truth),
      true_fraction = as.numeric(truth),
      estimated_fraction = as.numeric(estimate[names(truth)]),
      absolute_error = abs(as.numeric(estimate[names(truth)]) - as.numeric(truth)),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

cross_validation <- rbind(
  validate_cross_reference(reference_samples[[1]], reference_samples[[2]]),
  validate_cross_reference(reference_samples[[2]], reference_samples[[1]])
)
write.csv(cross_validation, file.path(out_dir, "cross_reference_mixture_validation.csv"), row.names = FALSE)
cross_validation_summary <- aggregate(
  cbind(absolute_error, true_fraction, estimated_fraction) ~ train_reference + test_reference + state,
  data = cross_validation,
  FUN = mean
)
names(cross_validation_summary)[names(cross_validation_summary) == "absolute_error"] <- "mean_absolute_error"
state_cor <- do.call(rbind, lapply(split(cross_validation, list(
  cross_validation$train_reference,
  cross_validation$test_reference,
  cross_validation$state
), drop = TRUE), function(x) {
  data.frame(
    train_reference = x$train_reference[[1]],
    test_reference = x$test_reference[[1]],
    state = x$state[[1]],
    truth_estimate_correlation = cor(x$true_fraction, x$estimated_fraction),
    stringsAsFactors = FALSE
  )
}))
cross_validation_summary <- merge(
  cross_validation_summary,
  state_cor,
  by = c("train_reference", "test_reference", "state"),
  all.x = TRUE
)
write.csv(
  cross_validation_summary,
  file.path(out_dir, "cross_reference_mixture_validation_summary.csv"),
  row.names = FALSE
)

condition_from_sample <- function(x) sub("[0-9]+$", "", x)
condition_order <- c("C", "E", "I", "EI", "PC", "PE", "PI", "PEI")
sample_metadata <- data.frame(
  sample = rownames(main_fit$fractions),
  condition = condition_from_sample(rownames(main_fit$fractions)),
  stringsAsFactors = FALSE
)
sample_metadata$condition <- factor(sample_metadata$condition, levels = condition_order)
sample_metadata$E2 <- as.integer(sample_metadata$condition %in% c("E", "EI", "PE", "PEI"))
sample_metadata$IFNG <- as.integer(sample_metadata$condition %in% c("I", "EI", "PI", "PEI"))
sample_metadata$PBMC <- as.integer(sample_metadata$condition %in% c("PC", "PE", "PI", "PEI"))

main_long <- main_fit$long
main_long$condition <- sample_metadata$condition[match(main_long$sample, sample_metadata$sample)]
main_long$E2 <- sample_metadata$E2[match(main_long$sample, sample_metadata$sample)]
main_long$IFNG <- sample_metadata$IFNG[match(main_long$sample, sample_metadata$sample)]
main_long$PBMC <- sample_metadata$PBMC[match(main_long$sample, sample_metadata$sample)]
main_long <- merge(
  main_long,
  bootstrap_summary,
  by = c("sample", "state"),
  all.x = TRUE,
  sort = FALSE
)
main_long <- main_long[order(
  match(main_long$sample, sample_metadata$sample),
  match(main_long$state, colnames(main_fit$fractions))
), ]
write.csv(main_long, file.path(out_dir, "estimated_epithelial_state_RNA_fractions.csv"), row.names = FALSE)

group_summary <- aggregate(
  RNA_fraction ~ condition + state,
  data = main_long,
  FUN = function(z) c(mean = mean(z), sd = sd(z), median = median(z), n = length(z))
)
group_values <- group_summary$RNA_fraction
if (!is.matrix(group_values)) group_values <- do.call(rbind, group_values)
group_summary <- cbind(group_summary[c("condition", "state")], group_values)
rownames(group_summary) <- NULL
write.csv(group_summary, file.path(out_dir, "estimated_fractions_group_summary.csv"), row.names = FALSE)

fit_factorial_models <- function(exclude_atypical = FALSE) {
  meta <- sample_metadata
  if (exclude_atypical) meta <- meta[!meta$sample %in% c("PE2", "PE3"), , drop = FALSE]
  rows <- list()
  coefficient_names <- c("E2", "IFNG", "PBMC", "E2:IFNG", "E2:PBMC", "IFNG:PBMC", "E2:IFNG:PBMC")
  for (state_id in colnames(main_fit$fractions)) {
    d <- meta
    d$RNA_fraction <- main_fit$fractions[d$sample, state_id]
    if (sd(d$RNA_fraction) < 1e-12) {
      rows[[length(rows) + 1]] <- data.frame(
        analysis = if (exclude_atypical) "exclude_PE2_PE3" else "all_samples",
        state = state_id,
        coefficient = coefficient_names,
        estimate_fraction = NA_real_,
        standard_error = NA_real_,
        t_value = NA_real_,
        p_value = NA_real_,
        residual_df = nrow(d) - 8,
        test_status = "not tested: boundary estimates had zero variance",
        stringsAsFactors = FALSE
      )
      next
    }
    model <- lm(RNA_fraction ~ E2 * IFNG * PBMC, data = d)
    tab <- summary(model)$coefficients
    tab <- tab[rownames(tab) != "(Intercept)", , drop = FALSE]
    rows[[length(rows) + 1]] <- data.frame(
      analysis = if (exclude_atypical) "exclude_PE2_PE3" else "all_samples",
      state = state_id,
      coefficient = rownames(tab),
      estimate_fraction = tab[, "Estimate"],
      standard_error = tab[, "Std. Error"],
      t_value = tab[, "t value"],
      p_value = tab[, "Pr(>|t|)"],
      residual_df = df.residual(model),
      test_status = "tested",
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }
  out <- do.call(rbind, rows)
  out$adjusted_p <- ave(out$p_value, out$coefficient, FUN = p.adjust, method = "BH")
  out
}

factorial_tests <- rbind(
  fit_factorial_models(FALSE),
  fit_factorial_models(TRUE)
)
write.csv(factorial_tests, file.path(out_dir, "deconvolution_factorial_tests.csv"), row.names = FALSE)

e2_contrasts <- data.frame(
  contrast = c("E_vs_C", "EI_vs_I", "PE_vs_PC", "PEI_vs_PI"),
  treated = c("E", "EI", "PE", "PEI"),
  reference = c("C", "I", "PC", "PI"),
  stringsAsFactors = FALSE
)
e2_change_rows <- list()
for (i in seq_len(nrow(e2_contrasts))) {
  for (state_id in colnames(main_fit$fractions)) {
    tr <- main_long$RNA_fraction[main_long$condition == e2_contrasts$treated[i] & main_long$state == state_id]
    rf <- main_long$RNA_fraction[main_long$condition == e2_contrasts$reference[i] & main_long$state == state_id]
    test <- tryCatch(t.test(tr, rf), error = function(e) NULL)
    e2_change_rows[[length(e2_change_rows) + 1]] <- data.frame(
      contrast = e2_contrasts$contrast[i],
      state = state_id,
      mean_treated = mean(tr),
      mean_reference = mean(rf),
      difference_fraction = mean(tr) - mean(rf),
      p_value = if (is.null(test)) NA_real_ else test$p.value,
      stringsAsFactors = FALSE
    )
  }
}
e2_changes <- do.call(rbind, e2_change_rows)
e2_changes$adjusted_p <- ave(e2_changes$p_value, e2_changes$contrast, FUN = p.adjust, method = "BH")
e2_changes$interpretation <- ifelse(
  e2_changes$contrast == "PE_vs_PC",
  "exploratory sensitivity comparison",
  "primary descriptive comparison"
)
write.csv(e2_changes, file.path(out_dir, "E2_state_fraction_changes.csv"), row.names = FALSE)

# Individual-sample RNA fractions and reference-fit diagnostics.
state_palette <- c(
  "Epithelial precursor" = "#4477AA",
  "Proliferating epithelium" = "#EE6677",
  "CLDN18+ epithelium" = "#228833",
  "SOX2+ epithelium" = "#CCBB44"
)
main_long$sample <- factor(main_long$sample, levels = sample_metadata$sample)
main_long$state <- factor(main_long$state, levels = names(state_palette))
sample_display_levels <- sub("^PC", "P", sample_metadata$sample)
main_long$display_sample <- factor(
  sub("^PC", "P", as.character(main_long$sample)),
  levels = sample_display_levels
)

p_stacked <- ggplot(main_long, aes(x = display_sample, y = RNA_fraction, fill = state)) +
  geom_col(width = 0.84, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = state_palette, drop = FALSE) +
  scale_y_continuous(
    labels = function(x) paste0(round(100 * x), "%"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = NULL,
    y = "Estimated epithelial-state RNA fraction",
    fill = "Reference state",
    title = "A  Individual bulk samples"
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 11)
  )

fit_plot_data <- main_fit$metrics
fit_plot_data$condition <- sample_metadata$condition[match(fit_plot_data$sample, sample_metadata$sample)]
fit_plot_data$sample <- factor(fit_plot_data$sample, levels = sample_metadata$sample)
fit_plot_data$display_sample <- factor(
  sub("^PC", "P", as.character(fit_plot_data$sample)),
  levels = sample_display_levels
)
p_fit <- ggplot(fit_plot_data, aes(x = display_sample, y = pearson_r, color = condition)) +
  geom_point(size = 2.2) +
  geom_hline(yintercept = median(fit_plot_data$pearson_r), linetype = "dashed", color = "grey45") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_color_brewer(palette = "Dark2", guide = "none") +
  labs(
    x = NULL,
    y = "Measured--reconstructed marker expression\n(Pearson correlation)",
    title = "B  Reference-fit diagnostic"
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    plot.title = element_text(face = "bold", size = 11)
  )

figure7 <- cowplot::plot_grid(p_stacked, p_fit, ncol = 1, rel_heights = c(1.35, 1), align = "v")
unlink(file.path(out_dir, c("Figure7_epithelial_state_deconvolution.png", "Figure7_epithelial_state_deconvolution.pdf")))
ggsave(file.path(out_dir, "Figure10_epithelial_state_deconvolution.png"), figure7, width = 8.2, height = 8.6, dpi = 400)
ggsave(file.path(out_dir, "Figure10_epithelial_state_deconvolution.pdf"), figure7, width = 8.2, height = 8.6, device = cairo_pdf)

condition_number <- kappa(main_fit$scaled_reference)
reference_only_estimates <- do.call(rbind, lapply(reference_sensitivity_fits, `[[`, "long"))
directional_validation_mae <- aggregate(
  absolute_error ~ train_reference + test_reference,
  data = cross_validation,
  FUN = mean
)
reference_spread <- aggregate(
  RNA_fraction ~ sample + state,
  data = reference_only_estimates,
  FUN = function(z) diff(range(z))
)
names(reference_spread)[names(reference_spread) == "RNA_fraction"] <- "absolute_range_between_reference_samples"
write.csv(reference_spread, file.path(out_dir, "reference_sample_sensitivity.csv"), row.names = FALSE)

summary_lines <- c(
  "Reference-based epithelial-state deconvolution summary",
  "====================================================",
  paste0("Reference: Yu et al. 2021 four-week in-vitro HIO single-cell RNA-seq (Mendeley Data 10.17632/x53tts3zfr.1)"),
  paste0("Reference epithelial cells: ", nrow(ref_meta_epi), " from ", length(reference_samples), " HIO samples"),
  paste0("Reference states: ", paste(colnames(combined_profiles), collapse = "; ")),
  paste0("Genes shared between bulk and reference: ", length(shared_genes)),
  paste0("Treatment-responsive genes excluded from the main panel: ", length(intersect(treatment_genes, shared_genes))),
  paste0("Curated pathway genes excluded from the main panel: ", length(intersect(curated_genes, shared_genes))),
  paste0("Main signature genes: ", length(main_fit$genes)),
  paste0("Main scaled signature condition number: ", format(condition_number, digits = 4)),
  paste0("Main-fit Pearson r, median (range): ",
         format(median(main_fit$metrics$pearson_r, na.rm = TRUE), digits = 3), " (",
         format(min(main_fit$metrics$pearson_r, na.rm = TRUE), digits = 3), " to ",
         format(max(main_fit$metrics$pearson_r, na.rm = TRUE), digits = 3), ")"),
  paste0("Main-fit normalized RMSE, median (range): ",
         format(median(main_fit$metrics$normalized_RMSE, na.rm = TRUE), digits = 3), " (",
         format(min(main_fit$metrics$normalized_RMSE, na.rm = TRUE), digits = 3), " to ",
         format(max(main_fit$metrics$normalized_RMSE, na.rm = TRUE), digits = 3), ")"),
  paste0("Cross-reference synthetic-mixture MAE, mean: ",
         format(mean(cross_validation$absolute_error), digits = 3)),
  paste0(
    "Directional synthetic-mixture MAE means: ",
    paste(format(directional_validation_mae$absolute_error, digits = 3), collapse = "; ")
  ),
  paste0("Median absolute range between single-sample references: ",
         format(median(reference_spread$absolute_range_between_reference_samples), digits = 3)),
  "",
  "Interpretation: coefficients are relative RNA contributions assigned to immature reference states, not direct cell percentages."
)
writeLines(summary_lines, file.path(out_dir, "deconvolution_analysis_summary.txt"))

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Deconvolution outputs written to ", normalizePath(out_dir, winslash = "/", mustWork = FALSE))
