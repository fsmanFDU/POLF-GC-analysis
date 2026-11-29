# =============================================================================
# Seurat (v5) helpers
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
})

#' Join split layers (Seurat v5 objects created by merge()).
join_layers_if_needed <- function(obj, assay = "RNA") {
  if (length(SeuratObject::Layers(obj[[assay]], search = "counts")) > 1) {
    obj <- SeuratObject::JoinLayers(obj, assay = assay)
  }
  obj
}

#' Fresh object holding only raw counts + metadata (drops reductions, graphs,
#' normalised/scaled layers and previous clustering columns).
counts_only_object <- function(obj, assay = "RNA") {
  obj <- join_layers_if_needed(obj, assay)
  md <- obj@meta.data
  md <- md[, !grepl("^RNA_snn_res|^seurat_clusters$", colnames(md)), drop = FALSE]
  CreateSeuratObject(counts = SeuratObject::LayerData(obj, assay = assay, layer = "counts"),
                     assay = assay, meta.data = md)
}

#' Number of leading PCs explaining more than `threshold` of the variance
#' captured by the computed PCs.
select_pcs_by_variance <- function(obj, reduction = "pca", threshold = 0.9) {
  v <- Seurat::Stdev(obj, reduction = reduction)^2
  n <- which(cumsum(v) / sum(v) > threshold)[1]
  if (is.na(n)) n <- length(v)
  n
}

#' Standard workflow: LogNormalize -> HVG -> scale -> PCA -> Harmony (by sample)
#' -> SNN graph -> Louvain clustering -> UMAP.
#' Clusters for every value in `scan_resolutions` are stored as
#' RNA_snn_res.<r>; `seurat_clusters` always corresponds to `resolution`.
run_cluster_pipeline <- function(obj, resolution,
                                 nfeatures = cfg$cluster$nfeatures,
                                 var_threshold = cfg$cluster$var_explained,
                                 npcs = cfg$cluster$npcs,
                                 batch_var = cfg$cluster$batch_var,
                                 scan_resolutions = NULL,
                                 run_tsne = FALSE,
                                 seed = cfg$seed,
                                 verbose = FALSE) {
  DefaultAssay(obj) <- "RNA"
  obj <- join_layers_if_needed(obj)
  obj <- NormalizeData(obj, normalization.method = "LogNormalize",
                       scale.factor = 1e4, verbose = verbose)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = nfeatures,
                              verbose = verbose)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = verbose)
  npcs <- min(npcs, ncol(obj) - 1, length(VariableFeatures(obj)) - 1)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = npcs,
                seed.use = seed, verbose = verbose)
  n_pc <- select_pcs_by_variance(obj, "pca", var_threshold)
  dims <- seq_len(n_pc)

  red <- "pca"
  use_harmony <- !is.null(batch_var) && length(unique(obj@meta.data[[batch_var]])) > 1
  if (use_harmony) {
    set.seed(seed)
    obj <- harmony::RunHarmony(obj, group.by.vars = batch_var, dims.use = dims,
                               verbose = verbose)
    red <- "harmony"
  }
  obj <- FindNeighbors(obj, reduction = red, dims = dims, verbose = verbose)
  for (r in setdiff(sort(unique(scan_resolutions)), resolution)) {
    obj <- FindClusters(obj, resolution = r, random.seed = seed, verbose = verbose)
  }
  # run last so that `seurat_clusters` / Idents correspond to `resolution`
  obj <- FindClusters(obj, resolution = resolution, random.seed = seed, verbose = verbose)
  obj <- RunUMAP(obj, reduction = red, dims = dims, seed.use = seed, verbose = verbose)
  if (run_tsne) obj <- RunTSNE(obj, reduction = red, dims = dims, seed.use = seed)
  obj@misc$n_pcs_used <- n_pc
  obj@misc$integration_reduction <- red
  message(sprintf("  %d cells | %d PCs (> %.0f%% variance) | %d clusters at resolution %s",
                  ncol(obj), n_pc, var_threshold * 100,
                  length(unique(obj$seurat_clusters)), resolution))
  obj
}

#' AddModuleScore for a named list of gene sets; one metadata column per set,
#' named exactly as the list element (no numeric suffix).
add_module_scores <- function(obj, gene_sets, assay = "RNA", min_genes = 3,
                              ctrl = 100, seed = cfg$seed) {
  present <- rownames(obj[[assay]])
  ctrl <- min(ctrl, floor(length(present) / 24) - 1)   # 24 expression bins (Seurat default)
  coverage <- data.frame(set = names(gene_sets), n_genes = lengths(gene_sets),
                         n_found = NA_integer_)
  for (i in seq_along(gene_sets)) {
    nm <- names(gene_sets)[i]
    genes <- intersect(unique(gene_sets[[i]]), present)
    coverage$n_found[i] <- length(genes)
    if (length(genes) < min_genes) {
      warning("Skipping '", nm, "': only ", length(genes), " genes found.")
      next
    }
    obj <- AddModuleScore(obj, features = list(genes), name = "tmp_module_score_",
                          assay = assay, ctrl = ctrl, seed = seed)
    obj@meta.data[[nm]] <- obj@meta.data[["tmp_module_score_1"]]
    obj@meta.data[["tmp_module_score_1"]] <- NULL
  }
  attr(obj, "module_score_coverage") <- coverage
  obj
}

#' Sum raw counts per sample (pseudobulk). Samples with < min_cells are dropped.
pseudobulk_counts <- function(obj, cells = colnames(obj), sample_col = "sample",
                              assay = "RNA", min_cells = 10) {
  obj <- join_layers_if_needed(obj, assay)
  counts <- SeuratObject::LayerData(obj, assay = assay, layer = "counts")[, cells, drop = FALSE]
  s <- as.character(obj@meta.data[cells, sample_col])
  n_cells <- table(s)
  keep <- names(n_cells)[n_cells >= min_cells]
  if (length(keep) == 0) return(NULL)
  sel <- s %in% keep
  f <- factor(s[sel], levels = keep)
  mm <- Matrix::sparse.model.matrix(~ 0 + f)
  colnames(mm) <- levels(f)
  pb <- counts[, sel, drop = FALSE] %*% mm
  list(counts = as.matrix(pb), n_cells = as.integer(n_cells[keep]))
}

#' Mean expression per group computed in non-log space, returned as log1p.
average_expression <- function(obj, features, group_col, assay = "RNA") {
  obj <- join_layers_if_needed(obj, assay)
  features <- intersect(features, rownames(obj[[assay]]))
  dat <- SeuratObject::LayerData(obj, assay = assay, layer = "data")[features, , drop = FALSE]
  grp <- as.character(obj@meta.data[[group_col]])
  lv <- if (is.factor(obj@meta.data[[group_col]])) {
    intersect(levels(obj@meta.data[[group_col]]), unique(grp))
  } else sort(unique(grp))
  avg <- vapply(lv, function(g) Matrix::rowMeans(expm1(dat[, grp == g, drop = FALSE])),
                numeric(length(features)))
  if (length(features) == 1) avg <- matrix(avg, nrow = 1, dimnames = list(features, lv))
  log1p(avg)
}

#' Seurat FindAllMarkers; return significant positive markers ranked by average log2FC.
find_all_markers <- function(obj, max_cells = Inf, logfc = 0.25, min_pct = 0.25) {
  obj <- join_layers_if_needed(obj)
  m <- FindAllMarkers(obj, only.pos = TRUE, min.pct = min_pct, logfc.threshold = logfc,
                      max.cells.per.ident = max_cells, random.seed = cfg$seed,
                      verbose = FALSE)
  if (nrow(m)) {
    m <- m[!is.na(m$p_val_adj) & m$p_val_adj < 0.05, , drop = FALSE]
    m <- m[order(m$cluster, -m$avg_log2FC, m$gene), , drop = FALSE]
  }
  m
}

#' Run DoubletFinder on one sample (raw counts, QC-filtered).
#' Expected doublets = 5% of the QC-passing cells in each sample (Methods).
run_doubletfinder <- function(obj, pcs = cfg$doublet$pcs, pN = cfg$doublet$pN,
                              rate = cfg$doublet$rate,
                              resolution = cfg$doublet$resolution, seed = cfg$seed) {
  ns <- asNamespace("DoubletFinder")
  sweep_fun <- if (exists("paramSweep", envir = ns, inherits = FALSE))
    get("paramSweep", envir = ns) else get("paramSweep_v3", envir = ns)
  df_fun <- if (exists("doubletFinder", envir = ns, inherits = FALSE))
    get("doubletFinder", envir = ns) else get("doubletFinder_v3", envir = ns)

  set.seed(seed)
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = max(pcs), verbose = FALSE)
  obj <- FindNeighbors(obj, dims = pcs, verbose = FALSE)
  obj <- FindClusters(obj, resolution = resolution, verbose = FALSE)

  sweep <- sweep_fun(obj, PCs = pcs, sct = FALSE)
  bcmvn <- DoubletFinder::find.pK(DoubletFinder::summarizeSweep(sweep, GT = FALSE))
  pK <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
  n_exp <- round(rate * ncol(obj))
  obj <- df_fun(obj, PCs = pcs, pN = pN, pK = pK, nExp = n_exp)

  cls <- grep("^DF.classifications", colnames(obj@meta.data), value = TRUE)
  out <- data.frame(cell = colnames(obj),
                    doublet_class = obj@meta.data[[cls[length(cls)]]],
                    stringsAsFactors = FALSE)
  attr(out, "params") <- c(pK = pK, nExp = n_exp)
  out
}

#' UMAP coordinates + metadata as a data frame (for ggplot).
umap_df <- function(obj, vars, reduction = "umap") {
  emb <- Embeddings(obj, reduction)[, 1:2]
  colnames(emb) <- c("UMAP_1", "UMAP_2")
  cbind(as.data.frame(emb), obj@meta.data[, vars, drop = FALSE])
}
