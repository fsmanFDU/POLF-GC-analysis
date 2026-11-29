# Figure 3a,d-f: characterization of the annotated CD8+ T-cell states.
source("config/config.R")
source("config/gene_sets.R")
source("R/utils_common.R")
source("R/utils_seurat.R")
set.seed(cfg$seed)
od <- function(file) out_path("scRNA", "cd8", file)

tnk <- join_layers_if_needed(readRDS(file.path(cfg$obj_dir, "04_TNK_final.rds")))
t5 <- "T5_CD8_GZMK_IFNG"
cd8_labels <- cfg$cd8_subsets
stopifnot(length(unique(cd8_labels)) == 5L, t5 %in% cd8_labels,
          all(cd8_labels %in% tnk$celltype_new))
cd8 <- subset(tnk, cells = colnames(tnk)[tnk$celltype_new %in% cd8_labels])
SeuratObject::DefaultAssay(cd8) <- "RNA"

panel <- c("CD3D", "CD3E", "CD8A", "CD8B", "TCF7", "CCR7", "SELL", "IL7R", "IL17A",
           "CXCR6", "GZMK", "IFNG", "CCL5", "CXCR3", "GZMH", "NKG7", "PRF1", "GNLY",
           "GZMB", "PDCD1", "TIGIT", "LAG3", "HAVCR2", "TOX", "MKI67", "TOP2A")
dots <- Seurat::DotPlot(cd8, features = intersect(panel, rownames(cd8)), group.by = "celltype_new")
write_table(dots$data, od("fig3a_CD8_marker_dotplot.csv"))

# Figure 3d: the participant is the unit of inference. Pair within tissue and
# within the same annotated cell state. The pooled comparison uses all five states.
go_score <- "GOBP_T_CELL_MEDIATED_IMMUNE_RESPONSE_TO_TUMOR_CELL"
score_sets <- c(gene_sets$cd8[c("Cytotoxicity", "Terminally_Exhausted")],
                gene_sets$pathways[go_score])
stopifnot(length(score_sets) == 3L, all(lengths(score_sets) >= 3L))
cd8 <- add_module_scores(cd8, score_sets)
write_table(attr(cd8, "module_score_coverage"), od("fig3d_module_gene_coverage.csv"))
if (!all(names(score_sets) %in% colnames(cd8[[]]))) {
  stop("Insufficient gene coverage for the three Figure 3d modules.")
}

d <- cd8[[]] |>
  dplyr::select(patient, tissue, state, celltype_new, dplyr::all_of(names(score_sets))) |>
  tidyr::pivot_longer(dplyr::all_of(names(score_sets)), names_to = "module", values_to = "value") |>
  dplyr::mutate(celltype_new = as.character(celltype_new))
if (anyNA(d$patient) || anyNA(d$tissue) || !all(d$state %in% c("Pre", "On")) ||
    any(!is.finite(d$value))) stop("Invalid participant, tissue, visit, or module score.")
d <- dplyr::bind_rows(d, dplyr::mutate(d, celltype_new = "All_CD8"))
participant_scores <- d |>
  dplyr::group_by(patient, tissue, state, celltype_new, module) |>
  dplyr::summarise(value = mean(value), n_cells = dplyr::n(), .groups = "drop")
write_table(participant_scores, od("fig3d_participant_scores.csv"))

# R computes an exact signed-rank p value in small samples without zeros or
# tied absolute ranks and uses the continuity-corrected approximation otherwise.
paired_wilcoxon <- function(delta) {
  if (length(delta) < 2L) return(NA_real_)
  if (all(delta == 0)) return(1)
  exact <- length(delta) < 50L && all(delta != 0) && !anyDuplicated(abs(delta))
  stats::wilcox.test(delta, alternative = "two.sided", exact = exact, correct = TRUE)$p.value
}

pairs <- participant_scores |>
  dplyr::mutate(state = factor(state, levels = c("Pre", "On"))) |>
  tidyr::pivot_wider(id_cols = c(patient, tissue, celltype_new, module),
                     names_from = state, names_expand = TRUE, values_from = value) |>
  dplyr::filter(is.finite(Pre), is.finite(On))
write_table(pairs, od("fig3d_complete_pairs.csv"))

paired <- pairs |>
  dplyr::group_by(tissue, celltype_new, module) |>
  dplyr::summarise(n_pairs = dplyr::n(), mean_delta = mean(On - Pre),
                   median_delta = stats::median(On - Pre), p = paired_wilcoxon(On - Pre),
                   .groups = "drop") |>
  dplyr::group_by(tissue) |>
  dplyr::mutate(p_adj = stats::p.adjust(p, "BH", n = sum(is.finite(p)))) |>
  dplyr::ungroup()
write_table(paired, od("fig3d_participant_paired.csv"))
saveRDS(cd8, file.path(cfg$obj_dir, "05_CD8_scored.rds"))

# Figure 3e: construct one pseudobulk per participant and contrast arm from
# the same eligible tumor specimens. Each specimen must contain both arms.
check_packages(c("edgeR", "fgsea"))
md <- cd8[[]]
md <- md[md$tissue %in% "Tumor", , drop = FALSE]
md$group <- factor(ifelse(md$celltype_new == t5, "T5", "Other"), levels = c("Other", "T5"))
cross <- table(md$sample, md$group)
eligible <- rownames(cross)[rowSums(cross >= 10L) == 2L]
md <- md[md$sample %in% eligible, , drop = FALSE]
if (length(unique(md$patient)) < 4L) stop("Fewer than four participants support the paired T5 contrast.")
specimens <- dplyr::count(md, patient, sample, group, name = "n_cells")
write_table(specimens, od("fig3e_pseudobulk_specimens.csv"))
key <- interaction(md$patient, md$group, drop = TRUE)
agg <- Matrix::sparse.model.matrix(~ 0 + key)
counts <- SeuratObject::LayerData(cd8, assay = "RNA", layer = "counts")[, rownames(md), drop = FALSE]
pb <- as.matrix(counts %*% agg)
colnames(pb) <- levels(key)
samples <- md[match(levels(key), key), c("patient", "group"), drop = FALSE]
rownames(samples) <- colnames(pb)
samples$n_cells <- as.integer(Matrix::colSums(agg))
write_table(samples, od("fig3e_pseudobulk_samples_five_CD8_states.csv"))
design <- stats::model.matrix(~ factor(patient) + group, samples)
y <- edgeR::DGEList(counts = pb)
keep <- edgeR::filterByExpr(y, design = design)
if (!any(keep)) stop("No expressed genes passed the Figure 3e pseudobulk filter.")
y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
y <- edgeR::estimateDisp(y, design, robust = TRUE)
fit <- edgeR::glmQLFit(y, design, robust = TRUE)
qlf <- edgeR::glmQLFTest(fit, coef = match("groupT5", colnames(design)))
de <- edgeR::topTags(qlf, n = Inf)$table
de$gene <- rownames(de)
write_table(de, od("fig3e_T5_vs_other_five_CD8_states.csv"))
ranks <- stats::setNames(sign(de$logFC) * sqrt(de$F), de$gene)
ranks <- sort(ranks[is.finite(ranks)], decreasing = TRUE)
t2g <- get_term2gene("HALLMARK")
sets <- split(t2g$gene_symbol, t2g$gs_name)
g <- as.data.frame(fgsea::fgseaMultilevel(sets, ranks, minSize = 10L, maxSize = 500L,
                                         eps = 0, nproc = 1L))
g$leadingEdge <- vapply(g$leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))
write_table(g, od("fig3e_Hallmark_five_CD8_states.csv"))

# Figure 3f: preserve the seven historical displayed modules, documented in
# the accompanying TSV. Retain the six-state normalization and scaling
# background that includes T6; the plotted table contains the five CD8 states.
manifest <- read.delim("config/reference/fig3f_module_gene_sets.tsv",
                       colClasses = c(module = "character", n_genes = "integer", genes = "character"))
fig3f_sets <- stats::setNames(strsplit(manifest$genes, " ", fixed = TRUE), manifest$module)
stopifnot(length(fig3f_sets) == 7L, !anyDuplicated(names(fig3f_sets)),
          all(lengths(fig3f_sets) == manifest$n_genes))
tumor_states <- c(cd8_labels, "T6_FOS_NR4A1")
tumor <- subset(tnk, cells = colnames(tnk)[tnk$tissue %in% "Tumor" &
                                              tnk$celltype_new %in% tumor_states])
stopifnot(all(tumor_states %in% tumor$celltype_new))
tumor <- Seurat::NormalizeData(tumor, assay = "RNA", scale.factor = 1e4, verbose = FALSE)
tumor <- add_module_scores(tumor, fig3f_sets, ctrl = 50, seed = 20260713)
write_table(attr(tumor, "module_score_coverage"), od("fig3f_module_gene_coverage.csv"))
if (!all(names(fig3f_sets) %in% colnames(tumor[[]]))) stop("Insufficient Figure 3f module coverage.")
heat <- tumor[[]] |>
  dplyr::select(sample, celltype_new, dplyr::all_of(names(fig3f_sets))) |>
  tidyr::pivot_longer(dplyr::all_of(names(fig3f_sets)), names_to = "module", values_to = "score") |>
  dplyr::group_by(sample, celltype_new, module) |>
  dplyr::summarise(sample_median = stats::median(score), .groups = "drop") |>
  dplyr::group_by(celltype_new, module) |>
  dplyr::summarise(median_score = stats::median(sample_median), .groups = "drop") |>
  dplyr::group_by(module) |>
  dplyr::mutate(row_z = if (stats::sd(median_score) > 0) as.numeric(scale(median_score)) else 0) |>
  dplyr::ungroup()
write_table(heat, od("fig3f_original_scores_all_six_states.csv"))
write_table(dplyr::filter(heat, celltype_new %in% cd8_labels), od("fig3f_displayed_scores.csv"))

