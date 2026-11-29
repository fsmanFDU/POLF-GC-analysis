# These marker panels guide review of the clusters found in the current analysis.
major_markers <- list(
  "T cells" = c("CD3D", "CD3E", "TRAC"),
  "NK cells" = c("NKG7", "GNLY", "KLRD1"),
  "B cells" = c("MS4A1", "CD79A", "CD74"),
  "Plasma cells" = c("MZB1", "JCHAIN", "SDC1"),
  "Dendritic cells" = c("CD1C", "FCER1A", "CLEC9A"),
  "Macrophages" = c("C1QA", "C1QB", "APOE"),
  "Monocytes" = c("CD14", "FCN1", "S100A8"),
  "Neutrophils" = c("FCGR3B", "CSF3R", "S100A9"),
  "Mast cells" = c("TPSAB1", "TPSB2", "KIT"),
  "Epithelial" = c("EPCAM", "KRT8", "KRT18"),
  "Endothelial" = c("PECAM1", "VWF", "CLDN5"),
  "Mesenchymal" = c("COL1A1", "DCN", "PDGFRA", "RGS5"),
  "Platelets" = c("PPBP", "PF4")
)
major_types <- names(major_markers)
t_states <- c("T1_CD4_FOXP3_CTLA4", "T2_CD4_MAF_ICOS", "T3_CD4_TCF7_CCR7",
              "T4_CD4_IL7R_GATA3", "T5_CD8_GZMK_IFNG", "T6_FOS_NR4A1",
              "T7_CD8_IL17A_CXCR6", "T8_CD8_GZMH_NKG7", "T9_CD8_GZMK_IL7R",
              "T10_CD8_TCF7_CCR7", "T11_SELL_TOB1")
t_markers <- c("CD4", "CD8A", "CD8B", "FOXP3", "CTLA4", "MAF", "ICOS", "TCF7",
               "CCR7", "IL7R", "GATA3", "GZMK", "IFNG", "CCL5", "FOS", "NR4A1",
               "IL17A", "CXCR6", "GZMH", "NKG7", "PRF1", "GNLY", "SELL", "TOB1")
endothelial_markers <- c("CLDN5", "VWF", "PECAM1", "CA4", "EMCN", "ESM1", "ACKR1",
                         "EFNB2", "SELE", "MKI67", "TOP2A", "PCLAF", "CXCL9",
                         "CXCL10", "CXCL11", "GBP1", "STAT1", "IDO1")

cluster_membership_id <- function(cells, clusters) {
  # Keep approved labels tied to the current cell-to-cluster assignments.
  path <- tempfile()
  on.exit(unlink(path), add = TRUE)
  i <- order(cells, method = "radix")
  writeLines(paste(cells[i], clusters[i], sep = "\t"), path, useBytes = TRUE)
  unname(tools::md5sum(path))
}

write_marker_review <- function(obj, out, marker_file, features, reviewed_path = "") {
  clusters <- as.character(obj$seurat_clusters)
  sizes <- table(clusters)
  run_id <- cluster_membership_id(colnames(obj), clusters)
  SeuratObject::Idents(obj) <- "seurat_clusters"
  write_table(find_all_markers(obj), out(marker_file))
  features <- intersect(unique(features), rownames(obj))
  if (length(features)) {
    p <- Seurat::DotPlot(obj, features = features, group.by = "seurat_clusters") +
      Seurat::RotatedAxis()
    save_plot(p, out("marker_expression"), 9, 6)
  }
  template <- out("annotation_review.csv")
  is_reviewed_file <- nzchar(reviewed_path) && file.exists(reviewed_path) &&
    identical(normalizePath(reviewed_path), normalizePath(template, mustWork = FALSE))
  if (!is_reviewed_file) {
    write_table(data.frame(cluster_run_id = run_id, cluster = names(sizes),
                           n_cells = as.integer(sizes), label = "", marker_evidence = ""),
                template)
  }
  run_id
}

read_cluster_review <- function(path, run_id, clusters, allowed_labels = NULL) {
  review <- utils::read.csv(path, colClasses = "character", check.names = FALSE)
  required <- c("cluster_run_id", "cluster", "label", "marker_evidence")
  if (!all(required %in% names(review)) || anyDuplicated(names(review))) {
    stop("Review columns required: ", paste(required, collapse = ", "), call. = FALSE)
  }
  review <- review[, required]
  if (anyNA(review) || any(vapply(review, function(x) any(!nzchar(trimws(x))), logical(1)))) {
    stop("Supply a biological label and marker evidence for every cluster in ", path, call. = FALSE)
  }
  if (anyDuplicated(review$cluster) || !setequal(review$cluster, unique(clusters)) ||
      !all(review$cluster_run_id == run_id)) {
    stop("Review does not match the current cluster assignments: ", path, call. = FALSE)
  }
  labels <- trimws(review$label)
  if (!is.null(allowed_labels) && !all(labels %in% allowed_labels)) {
    stop("Unrecognized cell labels in ", path, ": ",
         paste(setdiff(unique(labels), allowed_labels), collapse = ", "), call. = FALSE)
  }
  labels[match(clusters, review$cluster)]
}
