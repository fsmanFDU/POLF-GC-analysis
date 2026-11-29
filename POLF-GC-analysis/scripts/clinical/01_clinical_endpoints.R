# Run from the repository root. Supply the supplementary workbook separately.
# Optional: POLF_FOLLOWUP_CSV is an adjudicated, one-row-per-participant export.
# Required columns: patient, first_dose_date, last_followup_date, progression_date,
# efs_progression_date, death_date (ISO dates YYYY-MM-DD; blanks for absent events).
# last_followup_date includes subsequent contacts through death, when applicable.
# progression_date = first progression, recurrence or distant metastasis.
# efs_progression_date = first progression precluding curative surgery,
# postoperative locoregional recurrence or distant metastasis.
workbook <- Sys.getenv("POLF_SUPP_XLSX", "data/clinical/supplementary_tables.xlsx")
if (!file.exists(workbook)) stop("Set POLF_SUPP_XLSX to the study supplementary workbook.")
if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl to read the workbook.")
out <- Sys.getenv("POLF_CLINICAL_OUT", "output/clinical")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
read_table <- function(n) {
  as.data.frame(readxl::read_excel(workbook, sheet = paste("Supplementary Table", n),
                                   skip = 1, col_types = "text", .name_repair = "minimal"))
}
save_table <- function(x, name) utils::write.csv(x, file.path(out, name), row.names = FALSE, na = "")

# Intersection-union design: both endpoints must exceed their one-sided nulls.
design_power <- function(n, alpha = 0.025) {
  successes <- 0:n
  q_pcr <- min(successes[stats::pbinom(successes - 1, n, 0.05, lower.tail = FALSE) <= alpha])
  q_mpr <- min(successes[stats::pbinom(successes - 1, n, 0.23, lower.tail = FALSE) <= alpha])
  pcr <- q_pcr:n
  # Conditional on pCR count, MPR without pCR occurs with probability (0.45 - 0.20)/(1 - 0.20).
  p_mpr_given_pcr <- stats::pbinom(q_mpr - pcr - 1L, n - pcr, 0.25 / 0.80,
                                  lower.tail = FALSE)
  data.frame(n = n, min_pcr = q_pcr, min_mpr = q_mpr,
             joint_power = sum(stats::dbinom(pcr, n, 0.20) * p_mpr_given_pcr))
}
save_table(do.call(rbind, lapply(c(48L, 49L), design_power)), "coprimary_design.csv")

tab <- read_table(1)
tab <- tab[grepl("^P[0-9]+$", tab[["Pt. ID"]]), ]  # Excludes the table footnote
id <- tab[["Pt. ID"]]
if (!length(id) || anyDuplicated(id)) stop("Check participant IDs in Supplementary Table 1.")
missing_value <- function(x) is.na(x) | trimws(x) %in% c("", "-", "\u2014", "\u2013", "NA")
grade <- tab[["Resection Grade"]]
pp <- grade %in% c("R0", "R1", "R2")
stage <- tab[["ypTNM Stage"]]
resid <- tab[["Percentage of Residual Viable Tumor (%)"]]
resid[missing_value(resid)] <- NA_character_
residual_pct <- as.numeric(resid)
if (any(!missing_value(grade) & !pp) || any(!is.na(resid) & !is.finite(residual_pct)) ||
    any(residual_pct < 0 | residual_pct > 100, na.rm = TRUE) ||
    any(!pp & (!missing_value(stage) | !is.na(residual_pct))) ||
    any(!missing_value(stage) & !grepl("^ypT[0-4][ab]?N[0-3][ab]?M[01]$", stage))) {
  stop("Check resection status, pathological stage and residual viable tumor fields.")
}
# Unresected participants and unconfirmed endpoint assessments are nonresponders.
pcr <- pp & !missing_value(stage) & grepl("^ypT0N0(M[01])$", stage)
mpr <- pp & !is.na(residual_pct) & residual_pct <= 10
if (any(pcr & !mpr)) stop("Review records with pCR but no confirmed MPR.")
age <- as.numeric(tab[["Age. years"]]); lauren <- tab[["Lauren Classification"]]
node_count <- suppressWarnings(as.numeric(tab[["No. of Metastatic Lymph Nodes"]]))
ypn0 <- grepl("N0M", stage)
discordant <- pp & !missing_value(stage) & !is.na(node_count) & (ypn0 != (node_count == 0))
if (any(discordant)) warning("Positive-node count and ypN0 status disagree for ",
                             paste(id[discordant], collapse = ", "), ". Review source pathology.")

rate <- function(group, endpoint, x, n, null = NA_real_) {
  ci <- stats::binom.test(x, n)$conf.int  # Two-sided Clopper-Pearson 95% CI
  p <- if (is.na(null)) NA_real_ else stats::binom.test(x, n, p = null, alternative = "greater")$p.value
  data.frame(group, endpoint, x, n, proportion = x / n, lower95 = ci[1], upper95 = ci[2],
             null_rate = null, p_one_sided = p)
}
groups <- list(mITT = rep(TRUE, length(id)), PP = pp, PP_age_ge65 = pp & age >= 65,
               PP_age_lt65 = pp & age < 65, PP_diffuse = pp & lauren == "Diffuse",
               PP_intestinal_mixed = pp & lauren %in% c("Intestinal", "Mixed"))
primary <- do.call(rbind, lapply(names(groups), function(g) {
  keep <- which(groups[[g]])
  rbind(rate(g, "pCR", sum(pcr[keep]), length(keep), if (g == "mITT") 0.05 else NA),
        rate(g, "MPR", sum(mpr[keep]), length(keep), if (g == "mITT") 0.23 else NA))
}))
save_table(primary, "pathological_response.csv")
message("Coprimary intersection-union criterion met: ", all(primary$p_one_sided[primary$group == "mITT"] < 0.025))

recist <- tab[["RECIST 1.1"]]
if (any(pp & !missing_value(recist) & !recist %in% c("CR", "PR", "SD", "PD", "NE"))) {
  stop("Unrecognized RECIST category.")
}
ev <- pp & recist %in% c("CR", "PR", "SD", "PD")
secondary <- rbind(rate("mITT", "surgery", sum(pp), length(id)),
                   rate("PP", "R0", sum(grade[pp] == "R0"), sum(pp)),
                   rate("PP_with_ypN", "ypN0", sum(ypn0[pp & !missing_value(stage)]), sum(pp & !missing_value(stage))),
                   rate("PP_RECIST_evaluable", "ORR", sum(recist[ev] %in% c("CR", "PR")), sum(ev)),
                   rate("PP_RECIST_evaluable", "DCR", sum(recist[ev] %in% c("CR", "PR", "SD")), sum(ev)))
save_table(secondary, "secondary_binary_endpoints.csv")

# The supplement provides aggregate safety counts. Recalculate rates and CIs
# from its participant totals; individual AE terms can overlap within a person.
safety <- read_table(6)
event_rows <- match(c("Treatment-related adverse events", "Immune-related adverse events"), safety[[1]])
if (anyNA(event_rows)) stop("Check the two safety summary rows in Supplementary Table 6.")
safety_rates <- do.call(rbind, lapply(seq_along(event_rows), function(j) {
  r <- event_rows[j]
  counts <- as.integer(sub("^([0-9]+).*", "\\1", unlist(safety[r, 2:3], use.names = FALSE)))
  rbind(rate("safety", paste(c("TRAE", "irAE")[j], "any grade"), counts[1], length(id)),
        rate("safety", paste(c("TRAE", "irAE")[j], "grade 3-4"), counts[2], length(id)))
}))
save_table(safety_rates, "safety_from_published_totals.csv")

# Table 7 provides participant counts by age. Use each mITT age stratum as its
# denominator, including participants who did not proceed to surgery.
by_age <- read_table(7)
age_rows <- which(grepl("yr \\(n =", by_age[[1]]))
if (length(age_rows) != 2L) stop("Check the age strata in Supplementary Table 7.")
age_safety <- do.call(rbind, lapply(age_rows, function(i) {
  older <- startsWith(by_age[[1]][i], "\u2265")
  if (!older && !startsWith(by_age[[1]][i], "<")) stop("Unrecognized age stratum.")
  n_age <- sum(if (older) age >= 65 else age < 65)
  stopifnot(n_age == as.integer(sub(".*n = ([0-9]+)\\).*", "\\1", by_age[[1]][i])))
  counts <- as.integer(sub("^([0-9]+).*", "\\1", unlist(by_age[i, 2:5], use.names = FALSE)))
  labels <- c("TRAE any grade", "TRAE grade 3-4", "irAE any grade", "irAE grade 3-4")
  do.call(rbind, lapply(seq_along(labels), function(j) {
    rate(if (older) "safety_age_ge65" else "safety_age_lt65", labels[j], counts[j], n_age)
  }))
}))
save_table(age_safety, "age_safety_from_published_totals.csv")

followup <- Sys.getenv("POLF_FOLLOWUP_CSV", "")
if (nzchar(followup)) {
  f <- utils::read.csv(followup, colClasses = "character", stringsAsFactors = FALSE)
  required <- c("patient", "first_dose_date", "last_followup_date", "progression_date", "efs_progression_date", "death_date")
  if (!all(required %in% names(f)) || anyDuplicated(f$patient) || !setequal(f$patient, id)) {
    stop("Follow-up input must contain the required columns and the entire mITT cohort exactly once.")
  }
  for (field in required[-1]) {
    value <- trimws(f[[field]])
    value[value == ""] <- NA_character_
    date <- as.Date(value, format = "%Y-%m-%d")
    if (any(!is.na(value) & (is.na(date) | format(date) != value))) stop("Invalid ISO date in ", field)
    f[[field]] <- date
  }
  cutoff <- as.Date("2026-11-10")
  censor <- pmin(f$last_followup_date, cutoff)
  if (anyNA(censor) || anyNA(f$first_dose_date) || any(censor < f$first_dose_date)) {
    stop("Each participant requires a documented first dose and a valid last follow-up date.")
  }
  for (field in c("progression_date", "efs_progression_date", "death_date")) {
    event_date <- f[[field]]
    if (any(event_date < f$first_dose_date | event_date > f$last_followup_date, na.rm = TRUE) ||
        any(event_date > f$death_date, na.rm = TRUE)) stop("Review chronology of ", field)
  }
  if (any(!is.na(f$efs_progression_date) & (is.na(f$progression_date) |
                                             f$efs_progression_date < f$progression_date))) {
    stop("EFS-qualifying progression cannot precede the first documented progression.")
  }
  dates <- list(pfs = pmin(f$progression_date, f$death_date, na.rm = TRUE),
                efs = pmin(f$efs_progression_date, f$death_date, na.rm = TRUE), os = f$death_date)
  km <- lapply(names(dates), function(e) {
    event_date <- dates[[e]]
    event <- !is.na(event_date) & event_date <= cutoff
    end_date <- censor
    end_date[event] <- event_date[event]
    time <- as.numeric(end_date - f$first_dose_date) / 30.4375
    fit <- survival::survfit(survival::Surv(time, event) ~ 1, conf.type = "log-log")
    s <- summary(fit, times = c(6, 12, 18, 24), extend = FALSE)
    points <- data.frame(endpoint = rep(e, length(s$time)), month = s$time, at_risk = s$n.risk,
                         estimate = s$surv, lower95 = s$lower, upper95 = s$upper)
    list(landmarks = points, time = time, event = event)
  })
  names(km) <- names(dates)
  # The trial used log-log intervals for survival and the default log
  # transformation for the reverse-KM follow-up confidence limits.
  revkm <- survival::survfit(survival::Surv(km$os$time, !km$os$event) ~ 1, conf.type = "log")
  save_table(do.call(rbind, lapply(km, `[[`, "landmarks")), "survival_landmarks.csv")
  save_table(as.data.frame(t(summary(revkm)$table[c("median", "0.95LCL", "0.95UCL")])), "median_followup.csv")
} else {
  message("Survival skipped: Supplementary Table 1 does not contain event/censoring times. Supply POLF_FOLLOWUP_CSV.")
}
