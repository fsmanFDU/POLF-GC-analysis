# Supplementary Fig. 8d-h. Each cohort is scored independently.
# data/external/<cohort>/expression.tsv: gene symbols (first column), normalized
# expression (one column per analyzed sample). metadata.csv: sample, patient.
# Response cohorts: response=RE/NONRE, mapped from the original study outcome.
# Survival cohorts: pfs_time, pfs_event and/or os_time, os_event (months, 1=event).
# Re-estimate the optimal cutoff for each endpoint using this 50-gene ssGSEA score.
# surv_cutpoint optimizes the split with scores equal to the cutoff in the Low group.
# Longitudinal cohorts: timepoint=Pre/Post. comparison_design=paired/unpaired
# is required unless all patients have both samples. Never pool the six cohorts.
source("config/config.R")
source("config/gene_sets.R")
source("R/utils_common.R")
source("R/utils_bulk.R")
cohorts <- c("PRJEB25780", "GSE135222", "GSE126044", "IMvigor210", "GSE191127", "GSE179994")
endpoints <- list(GSE135222 = "pfs", GSE126044 = c("pfs", "os"), IMvigor210 = "os")
longitudinal <- c("GSE191127", "GSE179994")

analyze_endpoint <- function(m, endpoint, od) {
  time <- paste0(endpoint, "_time")
  event <- paste0(endpoint, "_event")
  if (!all(c(time, event) %in% names(m))) stop("Required columns: ", time, ", ", event)
  s <- data.frame(patient = m$patient, score = m$T5, time = m[[time]], event = m[[event]])
  if (!is.numeric(s$time) || any(!is.na(s$time) & (!is.finite(s$time) | s$time < 0)) ||
      any(!is.na(s$event) & !s$event %in% 0:1)) stop("Invalid survival times or event indicators.")
  s <- s[complete.cases(s), , drop = FALSE]
  if (!nrow(s) || !any(s$event == 1)) stop("No evaluable events for ", endpoint)
  check_packages(c("survival", "survminer"))
  cut <- survminer::surv_cutpoint(s, time = "time", event = "event", variables = "score",
                                  minprop = 0.1, progressbar = FALSE)
  cutoff <- cut$cutpoint["score", "cutpoint"]
  s$group <- survminer::surv_categorize(cut, variables = "score", labels = c("Low", "High"))$score
  if (length(unique(s$group)) != 2L) stop("Optimal cutoff does not separate both groups for ", endpoint)
  method <- "cohort/endpoint-specific 50-gene ssGSEA cutoff (exploratory)"
  s$group <- factor(s$group, levels = c("Low", "High"))
  fit <- survival::survfit(survival::Surv(time, event) ~ group, data = s)
  lr <- survival::survdiff(survival::Surv(time, event) ~ group, data = s)
  cx <- survival::coxph(survival::Surv(time, event) ~ group, data = s)
  ci <- exp(stats::confint(cx))
  out <- data.frame(endpoint = endpoint, grouping = method, cutpoint = cutoff,
                    n_low = sum(s$group == "Low"), n_high = sum(s$group == "High"),
                    n_at_cutpoint = sum(s$score == cutoff),
                    events = sum(s$event), HR_high_vs_low = exp(unname(stats::coef(cx))),
                    CI_low = ci[1], CI_high = ci[2],
                    logrank_p = stats::pchisq(lr$chisq, 1, lower.tail = FALSE))
  write_table(out, od(paste0(endpoint, "_survival.csv")))
  km <- summary(fit, censored = TRUE)
  write_table(data.frame(stratum = km$strata, month = km$time, at_risk = km$n.risk,
                         survival = km$surv, low = km$lower, high = km$upper),
              od(paste0(endpoint, "_KM.csv")))
}

status <- vector("list", length(cohorts))
names(status) <- cohorts
for (cohort in cohorts) {
  folder <- file.path("data", "external", cohort)
  paths <- file.path(folder, c("metadata.csv", "expression.tsv"))
  files_supplied <- file.exists(paths)
  if (!any(files_supplied)) {
    message("Skipping ", cohort, ": neither metadata.csv nor expression.tsv was supplied.")
    status[[cohort]] <- data.frame(cohort = cohort, status = "no_inputs", n_samples = NA_integer_,
                                  n_patients = NA_integer_, n_signature_genes_present = NA_integer_)
    next
  }
  if (!all(files_supplied)) stop(cohort, ": missing ", basename(paths[!files_supplied]), ".")
  od <- function(name) out_path("bulk", "external_T5", cohort, name)
  check_packages("GSVA")
  m <- utils::read.csv(paths[1], check.names = FALSE, na.strings = c("", "NA"),
                       colClasses = c(sample = "character", patient = "character"))
  if (!all(c("sample", "patient") %in% names(m)) || anyDuplicated(names(m)) || !nrow(m) ||
      anyNA(m$sample) || anyNA(m$patient) || any(!nzchar(trimws(m$sample))) ||
      any(!nzchar(trimws(m$patient))) || anyDuplicated(m$sample)) {
    stop(cohort, ": metadata require unique, non-empty sample IDs and non-empty patient IDs.")
  }
  if (!cohort %in% longitudinal && anyDuplicated(m$patient)) stop(cohort, ": need one sample per patient.")

  e <- utils::read.delim(paths[2], row.names = 1, check.names = FALSE)
  expression_columns <- match(m$sample, colnames(e))
  if (anyDuplicated(colnames(e)) || anyNA(expression_columns)) {
    stop(cohort, ": expression column names must be unique and include every metadata sample.")
  }
  e <- as.matrix(e[, expression_columns, drop = FALSE])
  if (!is.numeric(e) || any(!is.finite(e))) stop(cohort, ": require a finite normalized expression matrix.")
  sig <- gene_sets$markers["T5_CD8_GZMK_IFNG"]
  present <- intersect(sig[[1]], rownames(e))
  if (length(present) < 2L) stop(cohort, ": check human gene symbols.")
  scores <- gsva_scores(e, sig, method = "ssgsea")
  score_columns <- match(m$sample, colnames(scores))
  if (anyNA(score_columns) || anyDuplicated(colnames(scores))) {
    stop(cohort, ": ssGSEA outputs do not match the input samples.")
  }
  m$T5 <- as.numeric(scores[1, score_columns])
  if (any(!is.finite(m$T5))) stop(cohort, ": non-finite T5 signature scores.")
  write_table(data.frame(symbol = sig[[1]], present = sig[[1]] %in% present), od("gene_coverage.csv"))
  write_table(m, od("T5_scores.csv"))

  if (cohort %in% c("PRJEB25780", "GSE135222")) {
    if (!"response" %in% names(m)) stop(cohort, ": response column is required.")
    r <- m[!is.na(m$response), ]
    if (!setequal(unique(r$response), c("RE", "NONRE"))) stop(cohort, ": check response mapping.")
    p <- stats::wilcox.test(T5 ~ response, data = r, alternative = "two.sided")$p.value
    write_table(data.frame(n_RE = sum(r$response == "RE"), n_NONRE = sum(r$response == "NONRE"),
                           rank_sum_p = p), od("response.csv"))
  }
  for (endpoint in endpoints[[cohort]]) analyze_endpoint(m, endpoint, od)
  if (cohort %in% longitudinal) {
    if (!"timepoint" %in% names(m) || anyNA(m$timepoint) ||
        !setequal(unique(m$timepoint), c("Pre", "Post")) ||
        anyDuplicated(m[, c("patient", "timepoint")])) stop(cohort, ": check longitudinal metadata.")
    wide <- tidyr::pivot_wider(m[, c("patient", "timepoint", "T5")], names_from = timepoint,
                               values_from = T5)
    complete <- complete.cases(wide)
    design <- if ("comparison_design" %in% names(m)) unique(m$comparison_design) else
      if (all(complete)) "paired" else NA_character_
    if (length(design) != 1L || !design %in% c("paired", "unpaired")) {
      stop(cohort, ": supply the source comparison_design (paired/unpaired).")
    }
    if (design == "paired") {
      if (sum(complete) < 2L) stop(cohort, ": too few matched pairs.")
      p <- stats::wilcox.test(wide$Post[complete], wide$Pre[complete], paired = TRUE)$p.value
    } else {
      if (any(complete)) stop(cohort, ": overlapping participants violate an independent-group comparison.")
      p <- stats::wilcox.test(T5 ~ timepoint, data = m)$p.value
    }
    write_table(data.frame(test = design, n_Pre = sum(m$timepoint == "Pre"),
                           n_Post = sum(m$timepoint == "Post"), n_pairs = sum(complete), p = p),
                od("longitudinal_test.csv"))
  }
  status[[cohort]] <- data.frame(cohort = cohort, status = "analyzed", n_samples = nrow(m),
                                n_patients = length(unique(m$patient)), n_signature_genes_present = length(present))
}
write_table(dplyr::bind_rows(status), out_path("bulk", "external_T5", "cohort_status.csv"))
