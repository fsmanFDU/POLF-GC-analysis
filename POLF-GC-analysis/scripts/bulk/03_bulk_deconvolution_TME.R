# Fig. 2b,e,f, Fig. 4a,b,e,f and Supplementary Fig. 2c.
source("config/config.R")
source("R/utils_common.R")
source("R/utils_stats.R")
source("R/utils_bulk.R")
check_packages(c("IOBR", "estimate", "GSVA"))
# IOBR 0.99.8 resolves its reference data by name from the attached packages.
suppressPackageStartupMessages(library(estimate))
suppressPackageStartupMessages(library(IOBR))
set.seed(cfg$seed)
out <- function(name) out_path("bulk", "deconvolution", name)
d <- load_bulk()
tumor <- bulk_subset(d, c("tissue_BN", "tissue_AN"), what = "tpm")
m <- tumor$meta
paired <- intersect(m$patient[m$timepoint == "Pre"], m$patient[m$timepoint == "Post"])
m$LaurenGroup <- ifelse(m$Lauren == "Diffuse", "Diffuse",
                        ifelse(m$Lauren %in% c("Intestinal", "Mixed", "Intestinal/Mixed"),
                               "Intestinal/Mixed", NA_character_))

# Stable identifiers prevent IOBR/ESTIMATE from changing punctuation in input sample IDs.
input <- tumor$x
colnames(input) <- sprintf("S%05d", seq_len(ncol(input)))

run_estimate <- function(eset) {
  # The IOBR wrapper uses fixed intermediate filenames in the working directory.
  work <- tempfile("polf-estimate-")
  if (!dir.create(work)) stop("Could not create an ESTIMATE working directory.")
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE)
  IOBR::deconvo_tme(eset = eset, method = "estimate")
}

run_xcell <- function(eset) {
  # The manuscript environment (GSVA 1.50.5) still accepts the original call.
  if (utils::packageVersion("IOBR") != "0.99.8" ||
      utils::packageVersion("GSVA") < "1.52.0") {
    return(IOBR::deconvo_tme(eset = eset, method = "xcell", arrays = FALSE))
  }

  # IOBR 0.99.8 uses the legacy GSVA API. Adapt just that call in local copies.
  # Ranking, signature aggregation, transformation and spillover remain IOBR's.
  message("Using the GSVA parameter-object API for IOBR 0.99.8 xCell.")
  ns <- asNamespace("IOBR")
  local_iobr <- new.env(parent = ns)
  for (name in c("deconvo_xcell", "xCellAnalysis", "rawEnrichmentAnalysis")) {
    fn <- get(name, envir = ns, inherits = FALSE)
    environment(fn) <- local_iobr
    local_iobr[[name]] <- fn
  }
  raw <- local_iobr$rawEnrichmentAnalysis
  old <- quote(scores <- GSVA::gsva(expr, signatures, method = "ssgsea", ssgsea.norm = FALSE))
  call <- which(vapply(as.list(body(raw)), identical, logical(1), old))
  if (length(call) != 1L) stop("Could not locate the IOBR 0.99.8 xCell ssGSEA call.")
  body(raw)[[call]] <- quote(
    scores <- GSVA::gsva(GSVA::ssgseaParam(expr, signatures, minSize = 1L,
                                        alpha = 0.25, normalize = FALSE), verbose = FALSE)
  )
  local_iobr$rawEnrichmentAnalysis <- raw
  local_iobr$deconvo_xcell(eset, arrays = FALSE)
}

scores <- function(method, suffix, ...) {
  tab <- as.data.frame(switch(method,
    estimate = run_estimate(input),
    xcell = run_xcell(input),
    IOBR::deconvo_tme(eset = input, method = method, ...)
  ))
  idx <- match(colnames(input), tab$ID)
  if (anyNA(idx) || anyDuplicated(tab$ID)) stop("Incomplete sample scores from ", method)
  fields <- names(tab)[endsWith(names(tab), paste0("_", suffix))]
  fields <- fields[!grepl("^(P.value|Correlation|RMSE)_", fields, ignore.case = TRUE)]
  if (!length(fields) || !all(vapply(tab[fields], is.numeric, logical(1)))) {
    stop("Missing or nonnumeric scores from ", method)
  }
  mat <- t(as.matrix(tab[idx, fields, drop = FALSE]))
  colnames(mat) <- m$sample
  rownames(mat) <- gsub("_", " ", sub(paste0("_", suffix, "$"), "", fields))
  mat
}

# Fig. 2b: all evaluable pretreatment participants define fixed cutoffs;
# average multiple specimens per patient/timepoint before computing medians.
est <- scores("estimate", "estimate")
estimate_data <- data.frame(patient = m$patient, timepoint = m$timepoint,
                            immune = as.numeric(est["ImmuneScore", ]),
                            stromal = as.numeric(est["StromalScore", ]))
person <- stats::aggregate(cbind(immune, stromal) ~ patient + timepoint, estimate_data, mean)
baseline <- person[person$timepoint == "Pre", ]
cut_i <- median(baseline$immune)
cut_s <- median(baseline$stromal)
person$phenotype <- with(person, ifelse(immune > cut_i,
                                        ifelse(stromal > cut_s, "IE/F", "IE"),
                                        ifelse(stromal > cut_s, "F", "D")))
write_table(data.frame(n_baseline = nrow(baseline), immune = cut_i, stromal = cut_s),
            out("ESTIMATE_baseline_cutoffs.csv"))
transitions <- tidyr::pivot_wider(person[person$patient %in% paired, c("patient", "timepoint", "phenotype")],
                                  names_from = timepoint, values_from = phenotype)
write_table(transitions, out("ESTIMATE_paired_phenotypes.csv"))
write_table(as.data.frame(table(transitions$Pre, transitions$Post),
                          responseName = "participants"), out("ESTIMATE_transitions.csv"))

# Relative LM22 fractions, 100 permutations in IOBR 0.99.8. xCell outputs enrichment scores.
xcell <- scores("xcell", "xCell")
ciber <- scores("cibersort", "CIBERSORT", arrays = FALSE,
                absolute.mode = FALSE, perm = cfg$bulk$cibersort_perm)
stopifnot(nrow(ciber) == 22L)
xcell_panel <- c("aDC", "B-cells", "CD4+ memory T-cells", "CD4+ naive T-cells",
                 "CD4+ T-cells", "CD4+ Tcm", "CD4+ Tem", "CD8+ naive T-cells",
                 "CD8+ T-cells", "CD8+ Tcm", "CD8+ Tem", "cDC", "DC", "iDC",
                 "Macrophages", "Macrophages M1", "Macrophages M2", "MSC", "NK cells",
                 "NKT", "pDC", "Th1 cells", "Th2 cells", "Tregs")
missing_xcell <- setdiff(xcell_panel, rownames(xcell))
if (length(missing_xcell)) stop("Missing xCell targets: ", paste(missing_xcell, collapse = ", "))
panels <- list(xCell = xcell[xcell_panel, , drop = FALSE], LM22 = ciber)
for (panel in names(panels)) {
  result <- paired_prepost_tests(panels[[panel]], m)
  write_table(result$tests, out(paste0(panel, "_overall_paired_Wilcoxon_BH.csv")))
  write_table(result$paired, out(paste0(panel, "_overall_paired_values.csv")))
  diffuse <- m[m$Lauren %in% "Diffuse" & m$patient %in% paired, ]
  if (nrow(diffuse)) {
    mat <- if (panel == "xCell") xcell else ciber
    result <- paired_prepost_tests(mat[, diffuse$sample, drop = FALSE], diffuse)
    write_table(result$tests, out(paste0(panel, "_diffuse_paired_Wilcoxon.csv")))
  }
}

# Fig. 2f uses one mean post-minus-pre score per patient and surgical pathology.
if ("tumor_regression_pct" %in% names(m)) {
  r <- paired_prepost_tests(xcell["CD8+ T-cells", , drop = FALSE], m)$paired
  r <- dplyr::left_join(r, unique(m[c("patient", "tumor_regression_pct")]), by = "patient")
  r <- r[is.finite(r$tumor_regression_pct), ]
  r$delta <- r$Post - r$Pre
  write_table(r, out("CD8_regression_complete_pairs.csv"))
  if (nrow(r) >= 3) {
    ct <- stats::cor.test(r$delta, r$tumor_regression_pct,
                          method = "spearman", alternative = "two.sided", exact = FALSE)
    write_table(data.frame(n_participants = nrow(r), rho = unname(ct$estimate), p = ct$p.value),
                out("CD8_regression_spearman.csv"))
  }
} else message("Fig. 2f needs tumor_regression_pct from the surgical specimen.")

# Fig. 4a,b: the archived classification applied the model to all measured tumors;
# the displayed frequencies count specimens from participants with both time points.
if (requireNamespace("TMEclassifier", quietly = TRUE)) {
  calls <- as.data.frame(TMEclassifier::tme_classifier(eset = input, scale = TRUE))
  idx <- match(colnames(input), calls$ID)
  if (anyNA(idx) || anyDuplicated(calls$ID) ||
      !all(calls$TMEcluster[idx] %in% c("IA", "IE", "IS"))) stop("Invalid TMEclassifier result.")
  classified <- transform(m, phenotype = calls$TMEcluster[idx])
  classified <- classified[classified$patient %in% paired & !is.na(classified$LaurenGroup), ]
  fractions <- classified |>
    dplyr::group_by(LaurenGroup, timepoint) |>
    dplyr::mutate(n_samples = dplyr::n(), n_participants = dplyr::n_distinct(patient)) |>
    dplyr::ungroup() |>
    dplyr::count(LaurenGroup, timepoint, n_samples, n_participants, phenotype, name = "samples") |>
    dplyr::mutate(percent_samples = 100 * samples / n_samples)
  write_table(classified[c("sample", "patient", "timepoint", "LaurenGroup", "phenotype")],
              out("TMEclassifier_specimens.csv"))
  write_table(fractions, out("TMEclassifier_frequencies.csv"))
} else message("Fig. 4a,b classification requires TMEclassifier 0.1.0.")
