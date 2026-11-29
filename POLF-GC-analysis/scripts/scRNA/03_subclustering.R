# Recluster the six lineages and assign subtypes using the new cluster markers.
source("config/config.R")
source("config/cell_annotation.R")
source("R/utils_common.R")
source("R/utils_seurat.R")
check_packages(c("Seurat", "harmony"))
set.seed(cfg$seed)
scRNA <- readRDS(file.path(cfg$obj_dir, "02_major_annotated.rds"))
if (is.null(scRNA@misc$major_review_id)) stop("Complete the major cluster review in step 02.")
annotation_dir <- Sys.getenv("POLF_SCRNA_SUBCLUSTER_ANNOTATIONS")
review_files <- if (nzchar(annotation_dir)) file.path(annotation_dir, paste0(names(cfg$lineages), ".csv"))
ready <- length(review_files) > 0L && all(file.exists(review_files))

for (lin in names(cfg$lineages)) {
  spec <- cfg$lineages[[lin]]
  keep <- scRNA$celltype_major %in% spec$major
  if (!is.null(spec$tissue)) keep <- keep & scRNA$tissue %in% spec$tissue
  if (!any(keep)) stop("No cells match lineage ", lin, ". Check the major cluster review.")
  sub <- counts_only_object(subset(scRNA, cells = colnames(scRNA)[keep]))
  sub <- run_cluster_pipeline(sub, resolution = spec$resolution)
  out <- function(...) out_path("scRNA", "subclusters", lin, ...)
  features <- switch(lin, T_NK = t_markers, Endothelial = endothelial_markers,
                     unlist(major_markers[spec$major]))
  review_path <- if (nzchar(annotation_dir)) file.path(annotation_dir, paste0(lin, ".csv")) else ""
  run_id <- write_marker_review(sub, out, "markers_clusters.csv", features, review_path)
  if (!ready) next
  allowed <- if (lin == "T_NK") c(t_states, "T cells") else NULL
  labels <- read_cluster_review(review_path, run_id, as.character(sub$seurat_clusters),
                                allowed_labels = allowed)
  sub$celltype_final <- labels
  sub$celltype_new <- factor(labels)
  sub@misc$major_review_id <- scRNA@misc$major_review_id
  Idents(sub) <- "celltype_new"
  if (lin == "Endothelial") {
    cycle <- Seurat::cc.genes.updated.2019
    sub <- CellCycleScoring(sub, s.features = cycle$s.genes, g2m.features = cycle$g2m.genes)
  }
  save_plot(DimPlot(sub, group.by = "celltype_new", label = TRUE, repel = TRUE),
            out("umap_reviewed_subsets"), 9, 6)
  saveRDS(sub, file.path(cfg$obj_dir, paste0("03_subset_", lin, ".rds")))
}

if (!ready) {
  stop("Review markers and complete the tables in output/scRNA/subclusters. ",
       "Set POLF_SCRNA_SUBCLUSTER_ANNOTATIONS to a directory with one reviewed <lineage>.csv per lineage.",
       call. = FALSE)
}
