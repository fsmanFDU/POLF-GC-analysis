# Integrate, cluster and annotate the major populations by canonical markers.
source("config/config.R")
source("config/cell_annotation.R")
source("R/utils_common.R")
source("R/utils_seurat.R")
check_packages(c("Seurat", "harmony"))
set.seed(cfg$seed)
scRNA <- readRDS(file.path(cfg$obj_dir, "01_merged_qc.rds"))
scRNA <- run_cluster_pipeline(scRNA, resolution = cfg$cluster$major_resolution)
od <- function(...) out_path("scRNA", "major", ...)
review_path <- Sys.getenv("POLF_SCRNA_MAJOR_ANNOTATIONS")
run_id <- write_marker_review(scRNA, od, "markers_major_clusters.csv",
                              unlist(major_markers), review_path)
if (!nzchar(review_path) || !file.exists(review_path)) {
  stop("Review the marker results and complete ", od("annotation_review.csv"),
       " before running this step with POLF_SCRNA_MAJOR_ANNOTATIONS.", call. = FALSE)
}
labels <- read_cluster_review(review_path, run_id, as.character(scRNA$seurat_clusters),
                              allowed_labels = major_types)
scRNA$celltype_major <- factor(labels, levels = major_types)
scRNA@misc$major_review_id <- cluster_membership_id(colnames(scRNA), labels)
Idents(scRNA) <- "celltype_major"
save_plot(DimPlot(scRNA, group.by = "celltype_major", label = TRUE, repel = TRUE),
          od("umap_major_celltypes"), 9, 6)
saveRDS(scRNA, file.path(cfg$obj_dir, "02_major_annotated.rds"))
