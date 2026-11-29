# Figures 3i, 4k-l and Supplementary Figure 8i-l. Run after bulk preprocessing.
source("config/config.R")
source("config/gene_sets.R")
source("R/utils_common.R")
source("R/utils_stats.R")
source("R/utils_bulk.R")
check_packages(c("GSVA", "pROC"))

od <- function(...) out_path("bulk", "biomarkers", ...)
d <- load_bulk()
score_compartment <- function(conditions, signatures, label) {
  block <- bulk_subset(d, conditions)
  if (!nrow(block$meta)) stop("No samples for ", label)
  if (anyNA(block$meta$patient)) stop("Missing patient identifier for ", label)
  coverage <- data.frame(signature = names(signatures), compartment = label,
                         expected = lengths(signatures),
                         found = vapply(signatures, function(g) sum(g %in% rownames(block$x)), integer(1)))
  write_table(coverage, od(paste0("gene_coverage_", label, ".csv")))
  if (any(coverage$found < 2)) stop("Insufficient gene-symbol overlap for ", label)
  scores <- gsva_scores(block$x, signatures, method = "ssgsea")
  block$meta[, rownames(scores)] <- t(scores[, block$meta$sample, drop = FALSE])
  if (!"CD274" %in% rownames(block$x)) stop("CD274 is absent from ", label)
  block$meta$CD274 <- as.numeric(block$x["CD274", block$meta$sample])
  fields <- intersect(c("response", "age", "Lauren"), names(block$meta))
  scores <- c(names(signatures), "CD274")
  if (all(c("EC11_Sphase", "EC12_IFN") %in% scores)) {
    block$meta$EC12_minus_EC11 <- block$meta$EC12_IFN - block$meta$EC11_Sphase
    block$meta$EC12_over_EC11 <- with(block$meta, ifelse(EC11_Sphase == 0, NA_real_, EC12_IFN / EC11_Sphase))
    scores <- c(scores, "EC12_minus_EC11", "EC12_over_EC11")
  }
  patient_groups <- dplyr::group_by(block$meta, patient, timepoint)
  consistency <- dplyr::summarise(patient_groups,
    dplyr::across(dplyr::all_of(fields), ~ dplyr::n_distinct(.x, na.rm = TRUE)), .groups = "drop")
  if (any(as.matrix(consistency[, fields, drop = FALSE]) > 1L)) {
    stop("Conflicting patient annotations within a time point in ", label)
  }
  # A participant can contribute multiple sequenced specimens at the same visit.
  # Average their scores first so each participant contributes once per visit.
  dplyr::summarise(patient_groups,
    sample = paste(patient[1], timepoint[1], sep = "_"), n_specimens = dplyr::n(),
    dplyr::across(dplyr::all_of(fields), ~ .x[match(TRUE, !is.na(.x))]),
    dplyr::across(dplyr::all_of(scores), mean), .groups = "drop") |>
    as.data.frame()
}

tumor <- score_compartment(c("tissue_BN", "tissue_AN"), gene_sets$markers, "tumor")
pbmc  <- score_compartment("PBMC_BN", gene_sets$markers["T5_CD8_GZMK_IFNG"], "baseline_PBMC")
write_table(tumor, od("tumor_scores.csv"))
write_table(pbmc, od("baseline_PBMC_scores.csv"))

# Subset only after scoring. Each test uses the patients with both measures.
paired_result <- function(meta, features, cohort, stratify = FALSE) {
  x <- t(as.matrix(meta[, features, drop = FALSE]))
  colnames(x) <- meta$sample
  patients <- intersect(meta$patient[meta$timepoint == "Pre"], meta$patient[meta$timepoint == "Post"])
  if (!length(patients)) return(NULL)
  meta <- meta[meta$patient %in% patients, , drop = FALSE]
  strata <- if (stratify) "response"
  ratio <- intersect(features, "EC12_over_EC11")
  other <- setdiff(features, ratio)
  result <- dplyr::bind_rows(
    if (length(other)) paired_prepost_tests(x[other, meta$sample, drop = FALSE], meta,
                                           strata = strata, exact = NULL)$tests,
    if (length(ratio)) paired_prepost_tests(x[ratio, meta$sample, drop = FALSE], meta,
                                           strata = strata, exact = FALSE)$tests)
  result <- dplyr::group_by(result, stratum) |>
    dplyr::mutate(p_adj = stats::p.adjust(p, "BH")) |>
    dplyr::ungroup()
  dplyr::mutate(result, cohort = cohort)
}
t5 <- "T5_CD8_GZMK_IFNG"
profiles <- c(t5, "EC11_Sphase", "EC12_IFN", "EC12_over_EC11", "EC12_minus_EC11")
paired <- list(paired_result(tumor, profiles, "All"),
               paired_result(subset(tumor, response %in% c("RE", "NONRE")),
                             c(t5, "EC11_Sphase"), "All", TRUE))
if ("age" %in% names(tumor) && any(!is.na(tumor$age))) {
  years <- suppressWarnings(as.numeric(as.character(tumor$age)))
  if (any(!is.na(tumor$age) & is.na(years))) stop("age must contain years or NA.")
  tumor$age <- years
  older <- subset(tumor, age >= 65)
  paired <- c(paired, list(paired_result(older, t5, "Age65plus"),
                           paired_result(older, t5, "Age65plus", TRUE)))
} else message("Age unavailable: Supplementary Fig. 8i skipped.")
if ("Lauren" %in% names(tumor) && any(!is.na(tumor$Lauren))) {
  diffuse <- subset(tumor, Lauren == "Diffuse")
  other <- subset(tumor, Lauren %in% c("Intestinal", "Mixed", "Intestinal/Mixed"))
  paired <- c(paired, list(paired_result(diffuse, c(t5, "EC12_over_EC11"), "Diffuse"),
                           paired_result(subset(diffuse, response %in% c("RE", "NONRE")),
                                         t5, "Diffuse", TRUE),
                           paired_result(other, "EC12_over_EC11", "Intestinal_or_mixed")))
} else message("Lauren classification unavailable: subgroup panels skipped.")
paired <- dplyr::bind_rows(paired)
if (nrow(paired)) {
  # Raw two-sided P values and BH correction across the reported tests per signature.
  paired <- dplyr::group_by(paired, feature) |>
    dplyr::mutate(p_adj_by_signature = p.adjust(p, "BH")) |>
    dplyr::ungroup()
  write_table(paired, od("paired_tumor_tests.csv"))
}

# Use the same evaluable participants for both baseline predictors within each tissue.
# CD274 is RNA expression. Higher values predict RE for both predictors in both tissues.
set.seed(cfg$seed)
tissues <- list(PBMC = pbmc, tumor = tumor)
tests <- rocs <- curves <- list()
for (tissue in names(tissues)) {
  base <- subset(tissues[[tissue]], timepoint == "Pre" & response %in% c("NONRE", "RE"))
  base <- base[is.finite(base[[t5]]) & is.finite(base$CD274), ]
  base$response <- factor(base$response, levels = c("NONRE", "RE"))
  n <- table(base$response)
  if (any(n < 2)) stop("Too few baseline participants in one response group for ", tissue)
  tests[[tissue]] <- data.frame(tissue = tissue, n_NONRE = unname(n[1]), n_RE = unname(n[2]),
    p = stats::wilcox.test(base[[t5]] ~ base$response, alternative = "two.sided")$p.value)
  for (marker in c(t5, "CD274")) {
    roc <- pROC::roc(base$response, base[[marker]], levels = c("NONRE", "RE"),
                     direction = "<", quiet = TRUE)
    # Report DeLong and bootstrap intervals with separate labels.
    ci <- pROC::ci.auc(roc, method = "delong")
    bc <- pROC::ci.auc(roc, method = "bootstrap", boot.n = 2000, boot.stratified = TRUE)
    id <- paste(tissue, marker)
    rocs[[id]] <- data.frame(tissue = tissue, marker = marker, AUC = as.numeric(pROC::auc(roc)),
      n_NONRE = unname(n[1]), n_RE = unname(n[2]), delong_low = as.numeric(ci[1]),
      delong_high = as.numeric(ci[3]), bootstrap_low = as.numeric(bc[1]),
      bootstrap_high = as.numeric(bc[3]))
    curves[[id]] <- data.frame(tissue = tissue, marker = marker, sensitivity = roc$sensitivities,
                               specificity = roc$specificities, threshold = roc$thresholds)
  }
}
write_table(dplyr::bind_rows(tests), od("baseline_T5_rank_sum.csv"))
write_table(dplyr::bind_rows(rocs), od("baseline_ROC.csv"))
write_table(dplyr::bind_rows(curves), od("baseline_ROC_coordinates.csv"))
