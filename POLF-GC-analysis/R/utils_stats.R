# =============================================================================
# Statistics helpers
#
# Design principle: patients/samples - not cells - are the unit of inference.
#   * cell-type proportions and module scores are summarised per sample;
#   * RE vs NONRE (same time point) -> unpaired two-sided test;
#   * Pre vs On (same response arm)  -> paired two-sided test on patients
#     sampled at both time points;
#   * differential expression between conditions -> pseudobulk DESeq2.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

#' Two-sample p value (Wilcoxon or t test, paired or unpaired).
#' Returns NA when there are fewer than two observations per group.
compare_two_groups <- function(x, y, paired = FALSE, method = "wilcox") {
  if (paired) {
    ok <- !is.na(x) & !is.na(y)
    x <- x[ok]; y <- y[ok]
    if (length(x) < 2) return(NA_real_)
  } else {
    x <- x[!is.na(x)]; y <- y[!is.na(y)]
    if (length(x) < 2 || length(y) < 2) return(NA_real_)
  }
  tryCatch({
    if (method == "wilcox") {
      suppressWarnings(stats::wilcox.test(x, y, paired = paired)$p.value)
    } else {
      stats::t.test(x, y, paired = paired)$p.value
    }
  }, error = function(e) NA_real_)
}

#' Per-sample cell-type composition.
#' @param meta data frame of cell metadata
#' @param min_total samples with fewer cells (in `meta`) are dropped
sample_composition <- function(meta, celltype_col, sample_col = "sample",
                               sample_vars = c("patient", "tissue", "state", "response"),
                               min_total = cfg$stats$min_cells_per_sample) {
  meta <- as.data.frame(meta)
  df <- data.frame(sample = as.character(meta[[sample_col]]),
                   celltype = as.character(meta[[celltype_col]]),
                   stringsAsFactors = FALSE)
  info <- unique(data.frame(sample = as.character(meta[[sample_col]]),
                            meta[, sample_vars, drop = FALSE], stringsAsFactors = FALSE))
  if (anyDuplicated(info$sample)) stop("Sample-level variables are not constant within samples.")
  comp <- df |>
    dplyr::count(sample, celltype, name = "n") |>
    tidyr::complete(sample, celltype, fill = list(n = 0L)) |>
    dplyr::group_by(sample) |>
    dplyr::mutate(total = sum(n), prop = n / total) |>
    dplyr::ungroup() |>
    dplyr::filter(total >= min_total) |>
    dplyr::left_join(info, by = "sample")
  lv <- levels(meta[[celltype_col]])
  if (!is.null(lv)) comp$celltype <- factor(comp$celltype, levels = intersect(lv, unique(comp$celltype)))
  comp
}

#' Sample-level hypothesis tests for many features (cell types, scores, genes).
#' @param df long data frame with columns feature, value, patient, state, response
#' @return one row per feature x comparison with p and BH-adjusted p (within comparison)
sample_level_tests <- function(df, feature_col = "feature", value_col = "value",
                               patient_col = "patient", state_col = "state",
                               response_col = "response",
                               states = c("Pre", "On"), responses = c("NONRE", "RE"),
                               method = cfg$stats$method, p_adjust = cfg$stats$p_adjust) {
  d <- data.frame(feature  = as.character(df[[feature_col]]),
                  value    = as.numeric(df[[value_col]]),
                  patient  = as.character(df[[patient_col]]),
                  state    = as.character(df[[state_col]]),
                  response = as.character(df[[response_col]]),
                  stringsAsFactors = FALSE)
  # one value per patient x state x feature (mean of replicates, if any)
  if (anyDuplicated(d[, c("feature", "patient", "state")])) {
    message("Averaging replicate samples within patient x time point.")
  }
  d <- d |>
    dplyr::group_by(feature, patient, state, response) |>
    dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop")

  res <- list()
  for (f in unique(d$feature)) {
    df_f <- d[d$feature == f, ]
    # (1) between response groups, within each time point (unpaired)
    for (s in states) {
      x <- df_f$value[df_f$state == s & df_f$response == responses[2]]
      y <- df_f$value[df_f$state == s & df_f$response == responses[1]]
      res[[length(res) + 1]] <- data.frame(
        feature = f, comparison = paste0(responses[2], "_vs_", responses[1], "_", s),
        test = paste(method, "unpaired"),
        group1 = paste(responses[1], s, sep = "_"), group2 = paste(responses[2], s, sep = "_"),
        n1 = length(y), n2 = length(x),
        median1 = stats::median(y, na.rm = TRUE), median2 = stats::median(x, na.rm = TRUE),
        p = compare_two_groups(x, y, paired = FALSE, method = method))
    }
    # (2) between time points, within each response group (paired by patient)
    for (r in responses) {
      w <- df_f[df_f$response == r, ] |>
        tidyr::pivot_wider(id_cols = patient, names_from = state, values_from = value)
      if (!all(states %in% colnames(w))) {
        pre <- post <- numeric(0)
      } else {
        w <- w[stats::complete.cases(w[, states]), ]
        pre <- w[[states[1]]]; post <- w[[states[2]]]
      }
      res[[length(res) + 1]] <- data.frame(
        feature = f, comparison = paste0(states[2], "_vs_", states[1], "_", r),
        test = paste(method, "paired"),
        group1 = paste(r, states[1], sep = "_"), group2 = paste(r, states[2], sep = "_"),
        n1 = length(pre), n2 = length(post),
        median1 = if (length(pre)) stats::median(pre) else NA_real_,
        median2 = if (length(post)) stats::median(post) else NA_real_,
        p = compare_two_groups(post, pre, paired = TRUE, method = method))
    }
  }
  out <- dplyr::bind_rows(res)
  out$p_adj <- stats::ave(out$p, out$comparison,
                          FUN = function(p) stats::p.adjust(p, method = p_adjust))
  out
}

#' Unpaired two-group comparison for many features (one value per sample).
two_group_tests <- function(df, feature_col, value_col, group_col, levels,
                            method = cfg$stats$method, p_adjust = cfg$stats$p_adjust) {
  out <- lapply(split(df, df[[feature_col]]), function(d) {
    x <- d[[value_col]][d[[group_col]] == levels[2]]
    y <- d[[value_col]][d[[group_col]] == levels[1]]
    data.frame(feature = d[[feature_col]][1], group1 = levels[1], group2 = levels[2],
               n1 = length(y), n2 = length(x),
               median1 = stats::median(y), median2 = stats::median(x),
               p = compare_two_groups(x, y, paired = FALSE, method = method))
  })
  out <- dplyr::bind_rows(out)
  out$p_adj <- stats::p.adjust(out$p, method = p_adjust)
  out
}

#' Box plot of sample-level values in the four response x time-point groups,
#' with paired lines and p values from sample_level_tests().
plot_sample_level <- function(df, tests, feature_col = "feature", value_col = "value",
                              ylab = "Value", ncol = 4, show = c("p_adj", "p"),
                              hide_ns = FALSE, title = NULL,
                              states = c("Pre", "On"), responses = c("NONRE", "RE")) {
  show <- match.arg(show)
  lv <- as.vector(t(outer(responses, states, paste, sep = "_")))
  d <- data.frame(feature = df[[feature_col]], value = df[[value_col]],
                  patient = df$patient,
                  grp = factor(paste(df$response, df$state, sep = "_"), levels = lv),
                  response = df$response)
  pal <- stats::setNames(c("#9ecae1", "#3182bd", "#fcae91", "#de2d26")[seq_along(lv)], lv)
  ann <- tests |>
    dplyr::rename(!!feature_col := feature) |>
    dplyr::mutate(label = ifelse(is.na(.data[[show]]), "NA",
                                 paste0(if (show == "p_adj") "q=" else "p=",
                                        formatC(.data[[show]], format = "g", digits = 2))))
  if (hide_ns) ann <- ann[!is.na(ann[[show]]) & ann[[show]] < 0.05, ]
  rng <- d |>
    dplyr::group_by(feature) |>
    dplyr::summarise(ymax = max(value, na.rm = TRUE), yr = diff(range(value, na.rm = TRUE)),
                     .groups = "drop") |>
    dplyr::rename(!!feature_col := feature)
  ann <- ann |>
    dplyr::left_join(rng, by = feature_col) |>
    dplyr::group_by(.data[[feature_col]]) |>
    dplyr::mutate(y.position = ymax + ifelse(yr > 0, yr, 1) * 0.12 * dplyr::row_number()) |>
    dplyr::ungroup()
  names(d)[1] <- feature_col

  p <- ggplot(d, aes(x = grp, y = value)) +
    geom_boxplot(aes(fill = grp), width = 0.6, outlier.shape = NA, alpha = 0.8) +
    geom_line(aes(group = interaction(patient, response)), colour = "grey60",
              linewidth = 0.3) +
    geom_point(size = 1.2) +
    scale_fill_manual(values = pal, guide = "none") +
    facet_wrap(stats::as.formula(paste("~", paste0("`", feature_col, "`"))),
               scales = "free_y", ncol = ncol) +
    labs(x = NULL, y = ylab, title = title) +
    theme_paper() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  if (nrow(ann)) {
    p <- p + ggpubr::stat_pvalue_manual(ann, label = "label", xmin = "group1",
                                        xmax = "group2", y.position = "y.position",
                                        tip.length = 0.01, size = 2.6, inherit.aes = FALSE)
  }
  p
}

## ---- differential expression ------------------------------------------------

#' Build a full-rank design: `required` covariates (always), `optional`
#' covariates (added only if they vary and keep the design full rank), then `main`.
build_design <- function(coldata, main, required = NULL, optional = NULL) {
  terms <- required
  for (v in optional) {
    if (length(unique(coldata[[v]])) < 2) next
    mm <- stats::model.matrix(stats::reformulate(c(terms, v, main)), coldata)
    if (qr(mm)$rank == ncol(mm) && nrow(mm) > ncol(mm)) terms <- c(terms, v)
  }
  f <- stats::reformulate(c(terms, main))
  mm <- stats::model.matrix(f, coldata)
  if (qr(mm)$rank < ncol(mm)) stop("Design ", deparse(f), " is not full rank.")
  if (nrow(mm) <= ncol(mm)) stop("Design ", deparse(f), " leaves no residual degrees of freedom.")
  f
}

#' DESeq2 on raw (pseudo)bulk counts. Genes are pre-filtered with edgeR::filterByExpr.
#' @param contrast c(variable, numerator, denominator)
run_deseq2 <- function(counts, coldata, design, contrast, filter = TRUE) {
  coldata <- as.data.frame(coldata)
  stopifnot(identical(colnames(counts), rownames(coldata)))
  for (v in all.vars(design)) {
    if (is.character(coldata[[v]])) coldata[[v]] <- factor(coldata[[v]])
  }
  coldata[[contrast[1]]] <- stats::relevel(factor(coldata[[contrast[1]]]), ref = contrast[3])
  if (filter) {
    keep <- edgeR::filterByExpr(counts, design = stats::model.matrix(design, coldata))
    counts <- counts[keep, , drop = FALSE]
  }
  counts <- round(counts)
  storage.mode(counts) <- "integer"
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, colData = coldata, design = design)
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  res <- DESeq2::results(dds, contrast = contrast)
  out <- as.data.frame(res)
  out$gene <- rownames(out)
  out <- out[order(out$pvalue), c("gene", setdiff(colnames(out), "gene"))]
  list(dds = dds, res = out, design = deparse(design))
}

## ---- enrichment ------------------------------------------------------------------

#' Pre-ranked GSEA (fgsea back-end) on a named numeric vector covering ALL tested
#' genes (e.g. DESeq2 Wald statistic). Never use a list pre-filtered by significance.
run_gsea <- function(ranks, term2gene, min_size = 10, max_size = 500, seed = cfg$seed) {
  ranks <- ranks[is.finite(ranks) & !is.na(names(ranks))]
  ranks <- ranks[!duplicated(names(ranks))]
  ranks <- sort(ranks, decreasing = TRUE)
  set.seed(seed)
  clusterProfiler::GSEA(ranks, TERM2GENE = term2gene, minGSSize = min_size,
                        maxGSSize = max_size, pvalueCutoff = 1, eps = 0,
                        seed = TRUE, verbose = FALSE)
}

#' Over-representation analysis against the set of tested genes (universe).
run_ora <- function(genes, universe, term2gene, min_genes = 5) {
  genes <- unique(genes)
  if (length(genes) < min_genes) return(NULL)
  clusterProfiler::enricher(genes, universe = universe, TERM2GENE = term2gene,
                            pvalueCutoff = 1, qvalueCutoff = 1,
                            minGSSize = 10, maxGSSize = 500)
}

#' Data frame from a clusterProfiler result (or empty data frame).
as_result_df <- function(x) {
  if (is.null(x)) return(data.frame())
  as.data.frame(x@result)
}
