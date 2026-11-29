# Fig. 4c,d. DESeq2 raw counts, gene ranking by log2 fold change, preranked GSEA.
# Fig. 4d uses a patient-blocked time contrast to reflect the paired study design.
source("config/config.R")
source("R/utils_common.R")
source("R/utils_stats.R")
source("R/utils_bulk.R")
check_packages(c("DESeq2", "edgeR", "clusterProfiler"))
d <- load_bulk()
m <- bulk_subset(d, c("tissue_BN", "tissue_AN"))$meta
m$Lauren_group <- ifelse(m$Lauren == "Diffuse", "Diffuse",
                         ifelse(m$Lauren %in% c("Intestinal", "Mixed", "Intestinal/Mixed"),
                                "Intestinal_Mixed", NA_character_))
raw <- read_bulk_matrix(cfg$bulk$count_file, m$sample, counts = TRUE)
base <- m[m$timepoint == "Pre" & !is.na(m$Lauren_group), ]
diffuse <- m[m$Lauren_group %in% "Diffuse", ]
eligible <- intersect(diffuse$patient[diffuse$timepoint == "Pre"],
                      diffuse$patient[diffuse$timepoint == "Post"])
diffuse <- diffuse[diffuse$patient %in% eligible, ]
comparisons <- list(Lauren_baseline = list(meta = base,
                       contrast = c("Lauren_group", "Diffuse", "Intestinal_Mixed"), blocked = FALSE),
                    Diffuse_PostvsPre = list(meta = diffuse,
                       contrast = c("timepoint", "Post", "Pre"), blocked = TRUE))
for (name in names(comparisons)) {
  cmp <- comparisons[[name]]
  cd <- cmp$meta
  if (nrow(cd) == 0) stop("No eligible samples for ", name)
  # Pool raw reads from repeat specimens of the same participant and time point.
  group <- interaction(cd$patient, cd$timepoint, drop = TRUE)
  repeat_batch <- "batch" %in% names(cd) &&
    any(vapply(split(cd$batch, group), function(z) length(unique(z)) != 1L, logical(1)))
  counts <- t(rowsum(t(raw[, cd$sample, drop = FALSE]), group, reorder = FALSE))
  cd <- cd[!duplicated(group), , drop = FALSE]
  rownames(cd) <- colnames(counts)
  optional <- if ("batch" %in% names(cd) && !anyNA(cd$batch) && !repeat_batch) "batch"
  required <- if (cmp$blocked) "patient"
  design <- build_design(cd, cmp$contrast[1], required = required, optional = optional)
  de <- run_deseq2(counts, cd, design, cmp$contrast)
  dest <- function(file) out_path("bulk", "DESeq2", name, file)
  write_table(de$res, dest("DESeq2.csv"))
  write_table(data.frame(model = de$design, participants = length(unique(cd$patient)),
                         patient_timepoints = nrow(cd), specimens = nrow(cmp$meta)),
              dest("analysis_population.csv"))
  ranks <- stats::setNames(de$res$log2FoldChange, de$res$gene)
  databases <- if (cmp$blocked) "HALLMARK" else c("HALLMARK", "GOBP", "KEGG")
  for (db in databases) {
    gsea <- run_gsea(ranks, get_term2gene(db))
    write_table(as_result_df(gsea), dest(paste0("GSEA_", db, ".csv")))
    if (cmp$blocked) {
      terms <- c("HALLMARK_ANGIOGENESIS", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
                 "HALLMARK_HYPOXIA")
      saveRDS(gsea, dest("GSEA_HALLMARK.rds"))
      summary <- as_result_df(gsea)
      write_table(summary[summary$ID %in% terms, , drop = FALSE], dest("Fig4d_Hallmark.csv"))
    }
  }
}
