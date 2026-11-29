# Fig. 3g,h and Supplementary Fig. 8a,b. Input: CeleScope V(D)J contigs and
# sample-prefixed cell barcodes in the final RNA annotation from script 04.
source("config/config.R")
source("R/utils_common.R")
check_packages("Startrac")
od <- function(name) out_path("scRNA", "TCR", name)
t5 <- "T5_CD8_GZMK_IFNG"
cd8 <- cfg$cd8_subsets
star_states <- c(cd8, "T6_FOS_NR4A1")

# With one row per productive contig, do not resolve multiple chains by UMI rank.
# Define each clonotype by its paired CDR3 amino-acid sequences.
paired_chains <- function(contigs, sample_id) {
  cols <- c("barcode", "chain", "productive", "cdr3")
  if (!all(cols %in% names(contigs))) stop("Missing contig columns for ", sample_id,
                                           ": ", paste(setdiff(cols, names(contigs)), collapse = ", "))
  productive <- tolower(trimws(as.character(contigs$productive))) %in% c("true", "t", "1")
  ab <- contigs[productive & contigs$chain %in% c("TRA", "TRB"), cols, drop = FALSE]
  if (anyNA(ab$barcode) || any(!nzchar(trimws(ab$barcode)))) stop("Missing contig barcodes: ", sample_id)
  # The retained barcode must occur exactly twice and once per chain.
  ab <- ab[!is.na(ab$barcode), , drop = FALSE]
  n <- table(ab$barcode)
  ab <- ab[ab$barcode %in% names(n)[n == 2L], , drop = FALSE]
  alpha <- ab[ab$chain == "TRA", , drop = FALSE]
  beta <- ab[ab$chain == "TRB", , drop = FALSE]
  b <- match(alpha$barcode, beta$barcode)
  keep <- !is.na(b) & !is.na(alpha$cdr3) & nzchar(trimws(alpha$cdr3)) &
    !is.na(beta$cdr3[b]) & nzchar(trimws(beta$cdr3[b]))
  if (!any(keep)) return(data.frame(cell = character(), clone = character()))
  data.frame(cell = paste(sample_id, alpha$barcode[keep], sep = "_"),
             clone = paste(alpha$cdr3[keep], beta$cdr3[b[keep]], sep = "|"))
}

# A metadata-only export of the final RNA annotation is also sufficient.
# Required columns: cell (<sample>_<RNA barcode>), sample and celltype_final.
# Use the reviewed cell-state labels assigned from the current RNA clusters.
meta_path <- cfg$tcr_metadata_file %||% file.path(cfg$raw_tcr_dir, "rna_cell_metadata.csv")
if (file.exists(meta_path)) {
  md <- utils::read.csv(meta_path, colClasses = "character", row.names = "cell")
} else {
  check_packages("SeuratObject")
  md <- readRDS(file.path(cfg$obj_dir, "04_final_annotated.rds"))[[]]
}
sheet <- read_sample_sheet()
if (!nrow(sheet) || anyNA(sheet$patient) ||
    anyDuplicated(sheet[, c("patient", "tissue", "state")])) {
  stop("Supply a single sample per participant, tissue and time point in the TCR sample sheet.")
}
paths <- vapply(sheet$sample, function(id) {
  contig_path <- file.path(cfg$raw_tcr_dir, id, "filtered_contig_annotations.csv")
  if (file.exists(contig_path)) return(contig_path)
  # The study's supplied CeleScope matrices use this flat file layout.
  found <- Sys.glob(file.path(cfg$raw_tcr_dir, paste0(id, "-T*_matrix.csv")))
  if (length(found) != 1L) stop("Expected exactly one VDJ contig file for ", id)
  found
}, character(1), USE.NAMES = FALSE)
paired <- dplyr::bind_rows(Map(function(path, id) {
  cols <- names(utils::read.csv(path, nrows = 0L))
  read_cols <- ifelse(cols %in% c("barcode", "chain", "productive", "cdr3"), "character", "NULL")
  paired_chains(utils::read.csv(path, colClasses = read_cols), id)
}, paths, sheet$sample))
if (anyDuplicated(paired$cell) || !all(c("sample", "celltype_final") %in% names(md)))
  stop("RNA metadata need sample and celltype_final, with unique sample-prefixed barcodes.")
if (anyNA(md$sample) || !all(md$sample %in% sheet$sample) ||
    !all(startsWith(rownames(md), paste0(md$sample, "_"))))
  stop("Check RNA sample identifiers and barcode prefixes.")
# The locked sample sheet supplies patient, tissue, visit and response for both input modes.
sample_index <- match(md$sample, sheet$sample)
for (field in c("patient", "tissue", "state", "response"))
  md[[field]] <- sheet[[field]][sample_index]
if (anyNA(md$celltype_final) || !any(md$celltype_final %in% star_states)) {
  stop("Provide reviewed RNA cell-state labels including the target T-cell states.")
}
md$clone <- paired$clone[match(rownames(md), paired$cell)]
md$cell <- rownames(md)
md <- md[md$celltype_final %in% star_states, , drop = FALSE]
md$celltype_final <- as.character(md$celltype_final)

# The Fig. S8a denominator is the five CD8 states plus early-activated T6.
# The numerator is the number passing the matched productive TRA/TRB filter.
# Fig. 3g,h uses only the five CD8 states.
tumor_states <- md[md$tissue == "Tumor", ]
tumor <- tumor_states[tumor_states$celltype_final %in% cd8, ]
recovery <- tumor_states |>
  dplyr::group_by(sample, patient, response, state) |>
  dplyr::summarise(n_candidate_tcells = dplyr::n(), n_paired = sum(!is.na(clone)),
                   fraction = n_paired / n_candidate_tcells, .groups = "drop")
write_table(recovery, od("FigS8a_barcode_recovery.csv"))
if (!nrow(recovery) || any(recovery$n_paired == 0L)) {
  stop("No matched productive TRA/TRB pairs in one or more tumor T cell samples; check barcode formats.")
}

# Size is measured across the five intratumoral CD8 states within each sample.
# Count a clone once per state it occupies, and each matched cell once.
clones <- tumor |>
  dplyr::filter(!is.na(clone)) |>
  dplyr::count(sample, patient, state, celltype_final, clone, name = "n_cells") |>
  dplyr::group_by(sample, clone) |>
  dplyr::mutate(size = sum(n_cells)) |>
  dplyr::ungroup() |>
  dplyr::mutate(size_class = cut(size, c(0, 1, 4, Inf), labels = c("singleton", "small", "expanded")),
                size_bin = factor(pmin(size, 5L), levels = 1:5, labels = c("1", "2", "3", "4", "5+")))
size_summary <- clones |>
  dplyr::group_by(state, celltype_final, size_bin, size_class) |>
  dplyr::summarise(n_clonotypes = dplyr::n(), n_cells = sum(n_cells), .groups = "drop") |>
  dplyr::group_by(state, celltype_final) |>
  dplyr::mutate(cell_fraction = n_cells / sum(n_cells)) |>
  dplyr::ungroup()
write_table(size_summary, od("Fig3g_clone_size.csv"))

# Fig. 3h compares the sets of observed clonotypes in T5 and the other CD8 states.
# Empty observed repertoires contribute a zero overlap score.
sharing <- tumor |>
  dplyr::filter(!is.na(clone)) |>
  dplyr::group_by(patient, sample, state, response) |>
  dplyr::group_modify(function(d, key) {
    a <- unique(d$clone[d$celltype_final == t5])
    dplyr::bind_rows(lapply(setdiff(cd8, t5), function(target) {
      b <- unique(d$clone[d$celltype_final == target])
      n <- length(intersect(a, b))
      u <- length(union(a, b))
      data.frame(target = target, n_t5 = length(a), n_target = length(b), shared = n,
                 jaccard = if (u) n / u else 0)
    }))
  }) |>
  dplyr::ungroup()
write_table(sharing, od("Fig3h_sharing_per_sample.csv"))
write_table(sharing |>
  dplyr::group_by(state, response, target) |>
  dplyr::summarise(n_patients = sum(!is.na(shared)), median_shared = median(shared, na.rm = TRUE),
                   median_jaccard = median(jaccard, na.rm = TRUE), .groups = "drop"),
  od("Fig3h_median_sharing.csv"))

# Supplementary Fig. 8b: lower triangle = pretreatment, upper = post-treatment.
# Compute pairwise state sharing across the six states *within* each participant,
# tissue and time point. These indices do not measure sharing across visits.
# Use STARTRAC 0.1.0's binary clone entropy and its original abundance weighting;
# computing the pair directly avoids the package's legacy data.table::dcast call.
if (utils::packageVersion("Startrac") != "0.1.0") stop("Use Startrac 0.1.0 for pTrans.")
clone_entropy <- getFromNamespace("mrow.entropy", "Startrac")
ptrans_patient <- function(d, key) {
  counts <- table(d$clone, factor(d$celltype_final, levels = star_states))
  dplyr::bind_rows(lapply(combn(star_states, 2L, simplify = FALSE), function(states) {
    m <- counts[, states, drop = FALSE]
    m <- unclass(m[rowSums(m) > 0L, , drop = FALSE])
    score <- if (nrow(m) && all(colSums(m) > 0)) weighted.mean(clone_entropy(m), rowSums(m)) else NA_real_
    data.frame(subset_a = states[1], subset_b = states[2], ptrans = score)
  }))
}
ptrans <- md |>
  dplyr::filter(!is.na(clone)) |>
  dplyr::group_by(patient, tissue, state, response) |>
  dplyr::group_modify(ptrans_patient) |>
  dplyr::ungroup() |>
  dplyr::mutate(panel_triangle = ifelse(state == "Pre", "lower", "upper"))
write_table(ptrans, od("FigS8b_pTrans_by_patient.csv"))
write_table(ptrans |>
  dplyr::group_by(tissue, response, state, panel_triangle, subset_a, subset_b) |>
  dplyr::summarise(n_patients = sum(is.finite(ptrans)), median_ptrans = median(ptrans, na.rm = TRUE),
                   .groups = "drop"), od("FigS8b_pTrans_medians.csv"))
