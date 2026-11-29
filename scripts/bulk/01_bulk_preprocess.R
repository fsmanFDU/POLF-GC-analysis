# Bulk RNA-seq after fastp, GRCh38/STAR and StringTie quantification.
# Start with the authors' gene-symbol TPM table. Counts are only needed for Fig. 4c,d.
source("config/config.R")
source("R/utils_common.R")
source("R/utils_bulk.R")
bc <- cfg$bulk
meta <- read_authorized_metadata(bc$sample_sheet, "POLF_BULK_SAMPLE_SHEET")
required <- c("sample", "patient", "condition", "tissue", "timepoint", "response", "Lauren")
if (!all(required %in% names(meta))) stop("Missing sample-sheet columns: ",
                                         paste(setdiff(required, names(meta)), collapse = ", "))
conditions <- c("tissue_BN", "tissue_AN", "PBMC_BN", "PBMC_AN")
meta <- meta[meta$condition %in% conditions & !meta$response %in% "OUT", , drop = FALSE]
# If a broader sequencing manifest is supplied, retain the locked study specimens.
if ("include_bulk" %in% names(meta)) {
  if (!all(meta$include_bulk %in% c("0", "1"))) stop("include_bulk must be 0 or 1.")
  meta <- meta[meta$include_bulk == "1", , drop = FALSE]
}
if (!nrow(meta) || anyNA(meta[c("patient", "sample", "tissue", "timepoint")]) ||
    anyDuplicated(meta$sample))
  stop("Provide unique sample IDs with patient, tissue and time point.")
expected_tissue <- ifelse(startsWith(meta$condition, "PBMC"), "pbmc", "tissue")
expected_state <- ifelse(endsWith(meta$condition, "_BN"), "Pre", "Post")
tissue <- tolower(meta$tissue)
tissue[tissue %in% c("tumour", "tumor")] <- "tissue"
if (any(tissue != expected_tissue | meta$timepoint != expected_state))
  stop("Check condition, tissue and Pre/Post time point in the sample sheet.")
meta$response[meta$response %in% "R"] <- "RE"
meta$response[meta$response %in% "NR"] <- "NONRE"
meta$response[meta$response %in% c("OUT", "Unknown")] <- NA_character_
if (any(!is.na(meta$response) & !meta$response %in% c("RE", "NONRE")))
  stop("Use RE (Mandard TRG 1-2) and NONRE (TRG 3-5) for evaluated participants.")
if ("tumor_regression_pct" %in% names(meta)) {
  raw <- meta$tumor_regression_pct
  meta$tumor_regression_pct <- suppressWarnings(as.numeric(raw))
  v <- meta$tumor_regression_pct
  if (any(!is.na(raw) & (!is.finite(v) | v < 0 | v > 100)))
    stop("tumor_regression_pct is pathological regression (100 - % residual viable tumor), range 0-100.")
}
# Propagate patient-level values recorded on a single visit without inventing missing outcomes.
for (field in intersect(c("response", "Lauren", "tumor_regression_pct"), names(meta))) {
  for (id in unique(meta$patient)) {
    idx <- meta$patient == id
    v <- unique(stats::na.omit(meta[[field]][idx]))
    if (length(v) > 1) stop("Inconsistent ", field, " for patient ", id)
    if (length(v) == 1) meta[[field]][idx] <- v
  }
}
scale <- bc$expression_scale
if (is.null(scale)) scale <- "stringtie_tpm"
if (!scale %in% c("stringtie_tpm", "archived_combat")) stop("Unknown bulk expression scale.")
# Archived mode accepts the original linear ComBat export (one column per specimen).
tpm <- read_bulk_matrix(bc$tpm_file, meta$sample, signed = scale == "archived_combat")
attr(tpm, "input_scale") <- scale
dir.create(cfg$obj_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(tpm, file.path(cfg$obj_dir, "bulk_tpm.rds"))
saveRDS(meta, file.path(cfg$obj_dir, "bulk_meta.rds"))
tumor <- meta[meta$condition %in% conditions[1:2], ]
patients_pre <- tumor$patient[tumor$timepoint == "Pre"]
patients_post <- tumor$patient[tumor$timepoint == "Post"]
audit <- data.frame(participants = length(union(patients_pre, patients_post)),
                    pre = length(unique(patients_pre)), post = length(unique(patients_post)),
                    pairs = length(intersect(patients_pre, patients_post)))
out <- file.path(cfg$out_dir, "bulk", "preprocess")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(audit, file.path(out, "tumor_sample_counts.csv"), row.names = FALSE)
message("Tumor bulk availability (expected: 42 participants, 35 pre, 38 post, 31 paired):")
print(audit)
if (!identical(as.integer(unlist(audit, use.names = FALSE)), c(42L, 35L, 38L, 31L))) {
  warning("Tumor availability differs from the study sample summary. Verify the locked specimen manifest.")
}
