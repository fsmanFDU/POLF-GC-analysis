# Figures 3b,c, 4i and Supplementary Figures 4-6,9: proportions per participant.
source("config/config.R")
source("config/cell_annotation.R")
source("R/utils_common.R")
source("R/utils_stats.R")
source("R/utils_seurat.R")

scRNA <- readRDS(file.path(cfg$obj_dir, "02_major_annotated.rds"))
if (is.null(scRNA@misc$major_review_id)) stop("Complete the major cluster review in step 02.")
major <- as.character(scRNA$celltype_major)
lineage <- final <- major
for (lin in names(cfg$lineages)) {
  spec <- cfg$lineages[[lin]]
  eligible <- major %in% spec$major
  if (!is.null(spec$tissue)) eligible <- eligible & scRNA$tissue %in% spec$tissue
  sub <- readRDS(file.path(cfg$obj_dir, paste0("03_subset_", lin, ".rds")))
  if (!identical(sub@misc$major_review_id, scRNA@misc$major_review_id) ||
      !setequal(colnames(sub), colnames(scRNA)[eligible]) ||
      length(sub$celltype_final) != ncol(sub) || anyNA(sub$celltype_final)) {
    stop("Complete the subcluster review for ", lin, " using the current major atlas.")
  }
  lineage[eligible] <- lin
  final[match(colnames(sub), colnames(scRNA))] <- as.character(sub$celltype_final)
  if (lin == "T_NK") tnk <- sub
}
scRNA$lineage <- lineage
scRNA$celltype_final <- factor(final)
saveRDS(tnk, file.path(cfg$obj_dir, "04_TNK_final.rds"))
saveRDS(scRNA, file.path(cfg$obj_dir, "04_final_annotated.rds"))
md <- scRNA[[]]
write_table(data.frame(cell = rownames(md), md[, c("sample", "patient", "tissue", "state",
                       "response", "lauren", "celltype_major", "lineage", "celltype_final")]),
            out_path("scRNA", "annotation", "cell_annotation.csv"))
od <- function(...) out_path("scRNA", "composition", ...)

# Each sample contributes its own denominator; an observed lineage with an absent subtype has 0%.
composition <- function(m, label, states) {
  d <- data.frame(sample = as.character(m$sample), celltype = factor(m[[label]], levels = states),
                  n = if ("n" %in% names(m)) m$n else 1L)
  if (anyNA(d$celltype)) stop("A cell group is missing from the denominator.")
  counts <- as.data.frame(xtabs(n ~ sample + celltype, data = d), stringsAsFactors = FALSE)
  names(counts)[3] <- "n"
  counts$total <- ave(counts$n, counts$sample, FUN = sum)
  counts$prop <- counts$n / counts$total
  info <- unique(m[, c("sample", "patient", "tissue", "response", "state", "lauren")])
  if (anyDuplicated(info$sample)) stop("Inconsistent sample metadata.")
  merge(counts, info, by = "sample", sort = FALSE)
}

paired_tests <- function(comp, min_total) {
  eligible <- comp[comp$total >= min_total, ]
  if (!nrow(eligible)) return(data.frame())
  paired <- merge(eligible[eligible$state == "Pre", ], eligible[eligible$state == "On", ],
                  by = c("patient", "response", "celltype"), suffixes = c("_pre", "_post"))
  if (!nrow(paired)) return(data.frame())
  results <- list()
  for (arm in c("All", "RE", "NONRE")) {
    arm_rows <- if (arm == "All") paired else paired[paired$response == arm, ]
    for (x in split(arm_rows, arm_rows$celltype, drop = TRUE)) {
      results[[length(results) + 1L]] <- data.frame(
        celltype = as.character(x$celltype[1]), response = arm, n_pairs = nrow(x),
        median_pre = median(x$prop_pre), median_post = median(x$prop_post),
        median_change = median(x$prop_post - x$prop_pre),
        p = if (nrow(x) >= 2 && any(x$prop_post != x$prop_pre))
          wilcox.test(x$prop_post, x$prop_pre, paired = TRUE, exact = FALSE,
                      correct = TRUE, alternative = "two.sided")$p.value else NA_real_)
    }
  }
  res <- dplyr::bind_rows(results)
  res$p_adj_BH <- ave(res$p, res$response, FUN = function(p) p.adjust(p, "BH"))
  res
}

for (tissue in c("PBMC", "Tumor")) {
  m <- md[md$tissue == tissue, , drop = FALSE]
  panels <- list(Major = list(data = m, label = "celltype_major", states = major_types))
  # Fig. 3b denominator: total T cells (including T11); T11 is not a tested state.
  t <- m[m$celltype_major == "T cells", , drop = FALSE]
  panels$CD8_among_T <- list(data = t, label = "celltype_final", states = unique(c(t_states, as.character(t$celltype_final))))
  if (tissue == "Tumor") {
    for (lin in c("Myeloid", "B_Plasma", "Endothelial", "CAF")) {
      sub <- m[m$lineage == lin, , drop = FALSE]
      if (nrow(sub)) panels[[lin]] <- list(data = sub, label = "celltype_final",
                                           states = sort(unique(as.character(sub$celltype_final))))
      if (lin %in% c("Endothelial", "CAF")) {
        diffuse <- sub[sub$lauren == "Diffuse", , drop = FALSE]
        if (nrow(diffuse)) panels[[paste0(lin, "_diffuse")]] <- list(
          data = diffuse, label = "celltype_final", states = sort(unique(as.character(sub$celltype_final))))
      }
    }
  }
  for (panel in names(panels)) {
    p <- panels[[panel]]
    if (!nrow(p$data)) next
    cmp <- composition(p$data, p$label, p$states)
    if (panel == "CD8_among_T") cmp <- cmp[cmp$celltype %in% cfg$cd8_subsets, ]
    write_table(cmp, od(paste0(panel, "_", tissue, "_sample_proportions.csv")))
    if (panel == "CD8_among_T") {
      pre <- cmp[cmp$state == "Pre" & cmp$total >= 30, ]
      post <- cmp[cmp$state == "On" & cmp$total >= 30, ]
      w <- merge(pre, post, by = c("patient","response","celltype"), suffixes = c("_pre","_post"))
      if (nrow(w)) {
        change <- dplyr::summarise(dplyr::group_by(w, response, celltype),
          n_pairs = dplyr::n(), mean_pre = mean(prop_pre), mean_post = mean(prop_post),
          mean_delta = mean(prop_post - prop_pre), .groups = "drop")
        write_table(change, od(paste0(panel, "_", tissue, "_response_means.csv")))
      }
    }
    # Require >=30 lineage cells at both visits for paired subset tests.
    tests <- paired_tests(cmp, min_total = if (panel == "Major") 1 else 30)
    if (nrow(tests)) write_table(tests, od(paste0(panel, "_", tissue, "_paired_tests.csv")))
    if (panel %in% c("Myeloid", "B_Plasma")) {
      base <- cmp[cmp$state == "Pre", ]
      res <- two_group_tests(base, "celltype", "prop", "response", c("NONRE", "RE"))
      write_table(res, od(paste0(panel, "_", tissue, "_baseline_response.csv")))
    }
  }
}
