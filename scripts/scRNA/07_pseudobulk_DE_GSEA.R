# Fig. 4j and Supplementary Figs. 5c, 6c and 9i. Paired pseudobulk
# post- vs pretreatment enrichment, using the archived pooled-lineage edgeR
# design. The ten-cell threshold here is specific to differential expression.
source("config/config.R")
source("R/utils_common.R")
source("R/utils_seurat.R")
source("R/utils_stats.R")
check_packages(c("edgeR", "clusterProfiler"))
set.seed(cfg$seed)

obj <- join_layers_if_needed(readRDS(file.path(cfg$obj_dir, "04_final_annotated.rds")))
md <- obj[[]]
stopifnot(all(c("celltype_major", "celltype_final", "patient", "tissue", "state",
                "sample", "lauren") %in% names(md)))
# Pool by annotated major lineage. The counts reflect all retained subsets.
major <- as.character(md$celltype_major)
groups <- list(Endothelial = major == "Endothelial",
               Mesenchymal = major == "Mesenchymal",
               Mono_Mac = major %in% c("Monocytes", "Macrophages"),
               Neutrophil = major == "Neutrophils",
               DC = major == "Dendritic cells", Mast = major == "Mast cells",
               B = major == "B cells", Plasma = major == "Plasma cells")
collections <- lapply(c("HALLMARK", "GOBP", "KEGG", "REACTOME"), get_term2gene)
names(collections) <- c("HALLMARK", "GOBP", "KEGG", "REACTOME")
status <- list()

for (group in names(groups)) {
  keep <- groups[[group]] & md$tissue == "Tumor" & md$state %in% c("Pre", "On")
  if (group %in% c("Endothelial", "Mesenchymal")) {
    keep <- keep & tolower(as.character(md$lauren)) == "diffuse"
  }
  cells <- rownames(md)[which(keep)]
  dest <- function(f) out_path("scRNA", "pseudobulk_DE", group, f)
  if (!length(cells)) stop("No cells match the annotated lineage ", group, ". Check cell labels.")
  pb <- pseudobulk_counts(obj, cells = cells, sample_col = "sample", min_cells = 10)
  if (is.null(pb)) {
    status[[group]] <- data.frame(lineage = group, n_pairs = 0L, status = "insufficient cells")
    next
  }
  info <- unique(md[cells, c("sample","patient","state")])
  if (anyDuplicated(info$sample) || anyDuplicated(info[, c("patient","state")])) {
    stop(group, ": expected one specimen per patient and time point.")
  }
  info <- info[match(colnames(pb$counts), info$sample), , drop = FALSE]
  info$n_cells <- pb$n_cells
  info$state <- factor(info$state, levels = c("Pre","On"))
  tab <- table(info$patient, info$state)
  paired_ids <- rownames(tab)[rowSums(tab == 1L) == 2L]
  info <- info[info$patient %in% paired_ids, , drop = FALSE]
  write_table(info, dest("paired_samples.csv"))
  if (length(paired_ids) < 3L) {
    status[[group]] <- data.frame(lineage = group, n_pairs = length(paired_ids),
                                  status = "fewer than three complete pairs")
    next
  }
  info$patient <- droplevels(factor(info$patient))
  counts <- pb$counts[, info$sample, drop = FALSE]
  if (any(grepl("^ENSG[0-9]+", rownames(counts)))) {
    stop("Provide the gene-symbol RNA count layer from step 01 before GSEA.")
  }
  y <- edgeR::DGEList(counts = counts)
  expressed <- edgeR::filterByExpr(y, group = info$state, min.count = 5)
  y <- edgeR::calcNormFactors(y[expressed, , keep.lib.sizes = FALSE])
  design <- stats::model.matrix(~ patient + state, info)
  y <- edgeR::estimateDisp(y, design)
  fit <- edgeR::glmQLFit(y, design)
  test <- edgeR::glmQLFTest(fit, coef = "stateOn")
  de <- edgeR::topTags(test, n = Inf)$table
  de$gene <- rownames(de)
  de$statistic <- sign(de$logFC) * sqrt(de$F)
  write_table(de, dest("edgeR_post_vs_pre.csv"))
  ranks <- stats::setNames(de$statistic, toupper(de$gene))
  ranks <- ranks[order(abs(ranks), decreasing = TRUE)]
  ranks <- ranks[!duplicated(names(ranks))]
  for (collection in names(collections)) {
    gsea <- run_gsea(ranks, collections[[collection]])
    write_table(as_result_df(gsea), dest(paste0("GSEA_", collection, ".csv")))
  }
  status[[group]] <- data.frame(lineage = group, n_pairs = length(paired_ids), status = "complete")
}
write_table(dplyr::bind_rows(status), out_path("scRNA", "pseudobulk_DE", "lineage_status.csv"))

