# Bulk inputs are normalized gene-level StringTie TPM (genes x samples).
read_bulk_matrix <- function(path, samples, counts = FALSE, signed = FALSE) {
  if (!file.exists(path)) stop("Missing input matrix: ", path)
  tab <- utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  genes <- as.character(tab[[1]])
  if (!length(genes) || anyNA(genes) || any(genes == "") || anyDuplicated(genes))
    stop("Provide one non-empty, unique gene symbol per row: ", path)
  missing <- setdiff(samples, names(tab)[-1])
  if (anyDuplicated(names(tab)[-1]) || length(missing))
    stop("Duplicated sample names or missing matrix columns: ", paste(missing, collapse = ", "))
  mat <- as.matrix(tab[, samples, drop = FALSE])
  if (!is.numeric(mat) || any(!is.finite(mat)) || (!signed && any(mat < 0)))
    stop("Invalid or non-finite matrix entries in ", path)
  if (any(colSums(mat) <= 0)) stop("Empty sample column in ", path)
  if (counts && any(mat != round(mat))) stop("The DESeq2 input must contain raw integer counts.")
  rownames(mat) <- genes
  mat
}

load_bulk <- function() {
  meta <- readRDS(file.path(cfg$obj_dir, "bulk_meta.rds"))
  tpm <- readRDS(file.path(cfg$obj_dir, "bulk_tpm.rds"))
  stopifnot(identical(colnames(tpm), meta$sample))
  list(meta = meta, tpm = tpm, logtpm = log2(pmax(tpm, 0) + 1))
}

bulk_subset <- function(d, conditions, what = "logtpm", paired = FALSE) {
  m <- d$meta[d$meta$condition %in% conditions, , drop = FALSE]
  if (paired) {
    patients <- intersect(m$patient[m$timepoint == "Pre"], m$patient[m$timepoint == "Post"])
    m <- m[m$patient %in% patients, , drop = FALSE]
  }
  if (!nrow(m)) stop("No eligible samples in ", paste(conditions, collapse = ", "))
  list(x = d[[what]][, m$sample, drop = FALSE], meta = m)
}

signature_score <- function(x, genes, method = "ssgsea") {
  if (!identical(method, "ssgsea")) stop("Bulk marker signatures use ssGSEA.")
  gsva_scores(x, list(sig = genes), method = method)["sig", ]
}

# Use the installed GSVA interface without dropping analysis errors.
gsva_scores <- function(x, gene_sets, method = c("gsva", "ssgsea"), min_size = 2,
                        max_size = Inf) {
  method <- match.arg(method)
  x <- as.matrix(x)
  if (method == "ssgsea" && "ssgseaParam" %in% getNamespaceExports("GSVA")) {
    param <- GSVA::ssgseaParam(exprData = x, geneSets = gene_sets, minSize = min_size,
                               maxSize = max_size, normalize = TRUE)
    res <- GSVA::gsva(param, verbose = FALSE)
  } else if (method == "gsva" && "gsvaParam" %in% getNamespaceExports("GSVA")) {
    param <- GSVA::gsvaParam(exprData = x, geneSets = gene_sets, minSize = min_size,
                             maxSize = max_size, kcdf = "Gaussian")
    res <- GSVA::gsva(param, verbose = FALSE)
  } else {
    res <- GSVA::gsva(x, gene_sets, method = method, kcdf = "Gaussian",
                      min.sz = min_size, max.sz = max_size, verbose = FALSE)
  }
  res <- as.matrix(res)
  missing <- setdiff(names(gene_sets), rownames(res))
  if (length(missing)) stop("Unscorable gene sets: ", paste(missing, collapse = ", "))
  res
}

#' Paired Pre vs Post tests (patients with both) for every row of `x`
#' (genes, signatures or cell-type scores); optionally within strata.
paired_prepost_tests <- function(x, meta, strata = NULL, method = cfg$stats$method,
                                 p_adjust = cfg$stats$p_adjust, exact = FALSE) {
  long <- data.frame(feature = rep(rownames(x), times = ncol(x)),
                     sample = rep(colnames(x), each = nrow(x)),
                     value = as.vector(x), stringsAsFactors = FALSE) |>
    dplyr::left_join(meta, by = "sample")
  if (is.null(strata)) long$stratum <- "All" else long$stratum <- long[[strata]]
  long <- long |>
    dplyr::group_by(feature, stratum, patient, timepoint) |>
    dplyr::summarise(value = mean(value), .groups = "drop")
  wide <- tidyr::pivot_wider(long, names_from = timepoint, values_from = value) |>
    dplyr::filter(!is.na(Pre), !is.na(Post))
  res <- wide |>
    dplyr::group_by(stratum, feature) |>
    dplyr::summarise(n_pairs = dplyr::n(),
                     median_Pre = stats::median(Pre), median_Post = stats::median(Post),
                     median_delta = stats::median(Post - Pre),
                     p = if (length(Post) < 2 || all(Post == Pre)) NA_real_ else
                       suppressWarnings(stats::wilcox.test(Post, Pre, paired = TRUE, exact = exact,
                                          alternative = "two.sided")$p.value),
                     .groups = "drop") |>
    dplyr::group_by(stratum) |>
    dplyr::mutate(p_adj = stats::p.adjust(p, method = p_adjust, n = dplyr::n())) |>
    dplyr::ungroup() |>
    dplyr::arrange(stratum, p)
  list(tests = res, paired = wide)
}

#' Paired box plot (Pre -> Post) for selected features with p values.
plot_paired <- function(paired, tests, features, ylab, ncol = 4) {
  d <- paired |>
    dplyr::filter(feature %in% features) |>
    tidyr::pivot_longer(c(Pre, Post), names_to = "timepoint", values_to = "value") |>
    dplyr::mutate(timepoint = factor(timepoint, levels = c("Pre", "Post")),
                  feature = factor(feature, levels = features))
  lab <- tests |>
    dplyr::filter(feature %in% features) |>
    dplyr::mutate(feature = factor(feature, levels = features),
                  label = paste0(p_to_label(p), "\nFDR=", signif(p_adj, 2)))
  ggplot(d, aes(timepoint, value)) +
    geom_boxplot(aes(fill = timepoint), width = 0.55, outlier.shape = NA, alpha = 0.3) +
    geom_line(aes(group = patient), colour = "grey60", linewidth = 0.3) +
    geom_point(aes(colour = timepoint), size = 1.5) +
    geom_text(data = lab, aes(x = 1.5, y = Inf, label = label), vjust = 1.2,
              size = 2.6, inherit.aes = FALSE) +
    facet_wrap(stratum ~ feature, scales = "free_y", ncol = ncol) +
    scale_fill_manual(values = c(Pre = "#2C7FB8", Post = "#E69F00"), guide = "none") +
    scale_colour_manual(values = c(Pre = "#2C7FB8", Post = "#E69F00"), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    labs(x = NULL, y = ylab) + theme_paper()
}
