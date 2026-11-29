# Supplementary Fig. 8c: agreement between two trajectory orderings.
# Compare five CD8 states and the early-activated T6 state. State ordering
# describes pseudotime agreement between methods.
source("config/config.R")
source("R/utils_common.R")
source("R/utils_seurat.R")
set.seed(cfg$seed)
od <- function(file) out_path("scRNA", "trajectory", file)
states <- c(cfg$cd8_subsets, "T6_FOS_NR4A1")
stopifnot(length(unique(states)) == 6L)
tnk <- join_layers_if_needed(readRDS(file.path(cfg$obj_dir, "04_TNK_final.rds")))
stopifnot(all(states %in% tnk$celltype_new))
cells <- colnames(tnk)[tnk$tissue == "Tumor" & tnk$celltype_new %in% states]
tobj <- subset(tnk, cells = cells)

# Slingshot uses the first 20 Harmony components. Monocle3 builds its own
# patient-aligned UMAP from UMI counts. Both start from the naive-like state.
check_packages(c("slingshot", "monocle3", "SingleCellExperiment", "igraph"))
root_state <- "T10_CD8_TCF7_CCR7"
set.seed(20260713)
tobj <- Seurat::NormalizeData(tobj, assay = "RNA", scale.factor = 10000, verbose = FALSE)
tobj <- Seurat::FindVariableFeatures(tobj, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
regress <- intersect(c("nCount_RNA", "percent.mt"), colnames(tobj[[]]))
tobj <- Seurat::ScaleData(tobj, vars.to.regress = regress, verbose = FALSE)
tobj <- Seurat::RunPCA(tobj, npcs = 30, verbose = FALSE)
tobj <- harmony::RunHarmony(tobj, group.by.vars = "patient", reduction.use = "pca",
                            dims.use = 1:30, reduction.save = "harmony_cd8", verbose = FALSE)
emb <- SeuratObject::Embeddings(tobj, "harmony_cd8")[, 1:20, drop = FALSE]
labels <- as.character(tobj[[]][rownames(emb), "celltype_new"])
fit <- slingshot::slingshot(emb, clusterLabels = labels, start.clus = root_state, approx_points = 150)
spt <- slingshot::slingPseudotime(fit, na = TRUE)
weights <- slingshot::slingCurveWeights(fit)
weights[!is.finite(spt)] <- 0
spt[!is.finite(spt)] <- 0
weighted_pt <- rowSums(spt * weights) / rowSums(weights)
names(weighted_pt) <- rownames(emb)
counts <- SeuratObject::LayerData(tobj, assay = "RNA", layer = "counts")
cds <- monocle3::new_cell_data_set(counts, cell_metadata = tobj[[]],
  gene_metadata = data.frame(gene_short_name = rownames(counts), row.names = rownames(counts)))
cds <- monocle3::preprocess_cds(cds, num_dim = 30, method = "PCA", norm_method = "log")
cds <- monocle3::align_cds(cds, preprocess_method = "PCA", alignment_group = "patient")
set.seed(20260713)
cds <- monocle3::reduce_dimension(cds, preprocess_method = "Aligned", umap.metric = "cosine",
                                  umap.n_neighbors = 30L, umap.min_dist = 0.30,
                                  umap.fast_sgd = FALSE, cores = 1)
cds <- monocle3::cluster_cells(cds, reduction_method = "UMAP")
cds <- monocle3::learn_graph(cds, use_partition = FALSE, close_loop = FALSE)
closest <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
root_cells <- colnames(tobj)[tobj$celltype_new == root_state]
root_vertex <- names(which.max(table(closest[root_cells, 1])))
graph <- monocle3::principal_graph(cds)[["UMAP"]]
vertex_names <- igraph::V(graph)$name
root_node <- if (root_vertex %in% vertex_names) root_vertex else vertex_names[as.integer(root_vertex)]
stopifnot(length(root_node) == 1L, !is.na(root_node))
cds <- monocle3::order_cells(cds, root_pr_nodes = root_node)
monocle_pt <- monocle3::pseudotime(cds)
pt <- data.frame(cell = cells, slingshot = unname(weighted_pt[cells]),
                 monocle3 = unname(monocle_pt[cells]))
origin <- "tumor_T10_root_independent_embeddings"
pt$subset <- as.character(tobj[[]][pt$cell, "celltype_new"])
pt$tissue <- as.character(tobj[[]][pt$cell, "tissue"])
write_table(pt, od("figS8c_cell_pseudotime.csv"))
trajectory_ranks <- function(pt, shared_cells_only = FALSE) {
  keep <- is.finite(pt$monocle3)
  if (shared_cells_only) keep <- keep & is.finite(pt$slingshot)
  ranks <- pt[keep, , drop = FALSE] |>
    dplyr::group_by(subset) |>
    dplyr::summarise(n_monocle3_cells = dplyr::n(), n_shared_cells = sum(is.finite(slingshot)),
                     slingshot = stats::median(slingshot[is.finite(slingshot)]),
                     monocle3 = stats::median(monocle3), .groups = "drop") |>
    dplyr::mutate(slingshot_rank = rank(slingshot), monocle3_rank = rank(monocle3))
  if (!setequal(ranks$subset, states) || any(ranks$n_shared_cells == 0L)) {
    stop("A displayed state lacks shared finite pseudotime estimates.")
  }
  ranks
}

# The Monocle3 medians use all finite Monocle3 cells. Slingshot
# medians use cells with finite estimates from both methods. Use exactly
# the same cells for both medians in the shared-cell sensitivity analysis.
rank_tables <- list(method_specific_state_medians = trajectory_ranks(pt),
                    shared_finite_cells = trajectory_ranks(pt, shared_cells_only = TRUE))
write_table(dplyr::bind_rows(rank_tables, .id = "comparison"), od("figS8c_subset_ranks.csv"))
agreement <- lapply(rank_tables, function(ranks) {
  result <- stats::cor.test(ranks$slingshot_rank, ranks$monocle3_rank, method = "spearman",
                            alternative = "two.sided", exact = FALSE)
  data.frame(source = origin, n_subsets = nrow(ranks), rho = unname(result$estimate),
             p_approx = result$p.value)
})
write_table(dplyr::bind_rows(agreement, .id = "comparison"), od("figS8c_rank_concordance.csv"))

# Supplementary Fig. 9c-e. Slingshot was used for the endothelial trajectories.
full <- join_layers_if_needed(readRDS(file.path(cfg$obj_dir, "04_final_annotated.rds")))
ec <- subset(full, cells = colnames(full)[which(full$celltype_major == "Endothelial" &
             full$tissue == "Tumor" & tolower(as.character(full$lauren)) == "diffuse")])
check_packages("slingshot")
set.seed(20260506)
ec <- Seurat::NormalizeData(ec, assay = "RNA", scale.factor = 10000, verbose = FALSE)
ec <- Seurat::FindVariableFeatures(ec, assay = "RNA", nfeatures = 2000, verbose = FALSE)
ec <- Seurat::ScaleData(ec, vars.to.regress = intersect(c("nCount_RNA", "percent.mt"), names(ec[[]])),
                        verbose = FALSE)
ec <- Seurat::RunPCA(ec, npcs = 30, verbose = FALSE)
ec_pca <- SeuratObject::Embeddings(ec, "pca")[, 1:20, drop = FALSE]
ec_states <- as.character(ec[[]][rownames(ec_pca), "celltype_final"])
endothelial_root <- "EC1_Junctional"
if (anyNA(ec_states) || !endothelial_root %in% ec_states) {
  stop("Use the reviewed endothelial annotations, including root state ", endothelial_root, ".")
}
ec_fit <- slingshot::slingshot(ec_pca, clusterLabels = ec_states, start.clus = endothelial_root)
lin <- slingshot::slingLineages(ec_fit)
route <- dplyr::bind_rows(lapply(seq_along(lin), function(i) {
  data.frame(lineage = i, step = seq_along(lin[[i]]), subtype = lin[[i]])
}))
write_table(route, od("figS9c_EC_slingshot_paths.csv"))
times <- slingshot::slingPseudotime(ec_fit, na = TRUE)
weights <- slingshot::slingCurveWeights(ec_fit)
ec_median <- dplyr::bind_rows(lapply(seq_len(ncol(times)), function(i) {
  data.frame(subtype = ec_states, lineage = i, pseudotime = times[, i], weight = weights[, i]) |>
    dplyr::filter(is.finite(pseudotime), weight > 0) |>
    dplyr::group_by(subtype, lineage) |>
    dplyr::summarise(n = dplyr::n(), median_time = stats::median(pseudotime), .groups = "drop")
}))
write_table(ec_median, od("figS9d_EC_median_times.csv"))

# Terminal membership was defined by annotated EC state. The denominator
# is all endothelial cells from that participant at that treatment time.
terminal <- list(Cycling = c("EC9_Cycling", "EC11_Sphase"),
                 HEV_venous = c("EC4_HEV", "EC8_Venous", "EC10_ActHEV"),
                 Capillary_tip = c("EC2_Capillary", "EC3_Tip"),
                 IFN_responsive = "EC12_IFN", Arterial = "EC7_Arterial")
stopifnot(all(unlist(terminal) %in% ec_states))

# The signed-rank null enumerates signs of nonzero paired changes. Ranks
# average tied absolute changes. At most nine participant pairs are expected.
signed_rank_exact <- function(post, pre) {
  delta <- post - pre
  delta <- delta[delta != 0]
  if (!length(delta)) return(1)
  ranks <- rank(abs(delta))
  signed_sums <- 0
  for (v in ranks) signed_sums <- c(signed_sums - v, signed_sums + v)
  mean(abs(signed_sums) >= abs(sum(sign(delta) * ranks)))
}

test_terminal_fractions <- function(metadata, terminal, min_cells) {
  ec_cells <- metadata[metadata$state %in% c("Pre", "On") & !is.na(metadata$patient), ]
  visits <- dplyr::count(ec_cells, patient, state, name = "n_ec") |>
    dplyr::group_by(patient) |>
    dplyr::mutate(eligible_pair = all(c("Pre", "On") %in% state[n_ec >= min_cells])) |>
    dplyr::ungroup()
  paired_cells <- dplyr::semi_join(ec_cells, visits[visits$eligible_pair, ], by = c("patient", "state"))
  prop <- dplyr::bind_rows(lapply(names(terminal), function(branch) {
    paired_cells |>
      dplyr::group_by(patient, state) |>
      dplyr::summarise(n_ec = dplyr::n(), fraction = mean(celltype_final %in% terminal[[branch]]),
                       .groups = "drop") |>
      dplyr::mutate(branch = branch)
  }))
  tests <- data.frame(branch = names(terminal), n_pairs = 0L, median_change = NA_real_,
                      p_paired = NA_real_)
  if (nrow(prop)) {
    tests <- prop |>
      tidyr::pivot_wider(id_cols = c(branch, patient), names_from = state, values_from = fraction) |>
      dplyr::group_by(branch) |>
      dplyr::summarise(n_pairs = dplyr::n(), median_change = stats::median(On - Pre),
                       p_paired = if (dplyr::n() >= 2L) signed_rank_exact(On, Pre) else NA_real_,
                       .groups = "drop")
  }
  tests$p_adj_BH <- stats::p.adjust(tests$p_paired, method = "BH", n = length(terminal))
  list(visits = visits, proportions = prop, tests = tests)
}

terminal_results <- test_terminal_fractions(ec[[]], terminal, cfg$stats$min_cells_per_sample)
write_table(terminal_results$visits, od("figS9e_EC_visit_eligibility.csv"))
write_table(terminal_results$proportions, od("figS9e_EC_terminal_fractions.csv"))
write_table(terminal_results$tests, od("figS9e_EC_paired_tests.csv"))
