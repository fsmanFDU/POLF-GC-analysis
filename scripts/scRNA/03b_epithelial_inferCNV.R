# Supplementary Fig. 7a,b: evaluate epithelial clusters against reference T cells.
# The archived 1,000-cell T reference drew from both PBMCs and tumours.
source("config/config.R")
source("R/utils_common.R")
source("R/utils_seurat.R")
check_packages(c("Seurat", "infercnv"))
set.seed(cfg$seed)

od <- function(...) out_path("scRNA", "inferCNV", ...)
scRNA <- readRDS(file.path(cfg$obj_dir, "02_major_annotated.rds"))
epi   <- readRDS(file.path(cfg$obj_dir, "03_subset_Epithelial.rds"))

## ---- cell groups --------------------------------------------------------------
obs <- data.frame(cell = colnames(epi), group = paste0("Epi_", epi$seurat_clusters))
ref_pool <- colnames(scRNA)[scRNA$celltype_major == "T cells"]
if (length(ref_pool) < 2L) stop("Insufficient T cells to calibrate inferCNV.")
ref_cells <- if (length(ref_pool) > cfg$infercnv$max_ref_cells)
  sample(ref_pool, cfg$infercnv$max_ref_cells) else ref_pool
ref <- data.frame(cell = ref_cells, group = "Reference_T")
anno <- rbind(obs, ref)
anno_df <- data.frame(group = anno$group, row.names = anno$cell)

counts <- SeuratObject::LayerData(scRNA, assay = "RNA", layer = "counts")[, anno$cell]
rm(scRNA); invisible(gc())

## ---- inferCNV -------------------------------------------------------------------
# gene order file: tab-separated gene / chr / start / end, e.g. generated with
# infercnv/scripts/gtf_to_position_file.py --attribute_name gene_name <gtf> <out>
icnv <- infercnv::CreateInfercnvObject(raw_counts_matrix = counts,
                                       annotations_file = anno_df,
                                       delim = "\t",
                                       gene_order_file = cfg$infercnv$gene_order_file,
                                       ref_group_names = "Reference_T")
icnv <- infercnv::run(icnv, cutoff = cfg$infercnv$cutoff, out_dir = cfg$infercnv$out_dir,
                      cluster_by_groups = TRUE, denoise = TRUE, HMM = FALSE,
                      num_threads = cfg$threads, write_expr_matrix = TRUE,
                      no_prelim_plot = TRUE, resume_mode = FALSE)

## ---- CNV score --------------------------------------------------------------------
expr <- icnv@expr.data                                       # genes x cells
ref_idx <- unlist(icnv@reference_grouped_cell_indices)
ref_expr <- expr[, ref_idx, drop = FALSE]
down <- mean(rowMeans(ref_expr)) - 2 * mean(apply(ref_expr, 1, sd))
up   <- mean(rowMeans(ref_expr)) + 2 * mean(apply(ref_expr, 1, sd))
one_copy <- up - down
a2 <- down - one_copy          # below: complete loss
a3 <- up + one_copy            # (up, a3]: 1-copy gain; above a3: >= 2-copy gain
if (!is.finite(one_copy) || one_copy <= 0) stop("Reference T cells lack CNV dispersion.")
score <- 2 * colSums(expr > 0 & expr <= a2) + colSums(expr > a2 & expr <= down) +
  colSums(expr > up & expr <= a3) + 2 * colSums(expr > a3)
tab <- data.frame(cell = colnames(expr), totalCNV = as.numeric(score),
                  group = anno_df[colnames(expr), "group"])
write_table(tab, od("totalCNV_per_cell.csv"))
ref_scores <- tab$totalCNV[tab$group == "Reference_T"]
groups <- split(tab$totalCNV[tab$group != "Reference_T"], tab$group[tab$group != "Reference_T"])
# Reanalysis choice: two-sided rank-sum test, BH across the epithelial clusters.
res <- do.call(rbind, lapply(names(groups), function(g) {
  x <- groups[[g]]
  data.frame(group = g, n = length(x), median = median(x), reference_median = median(ref_scores),
             p = wilcox.test(x, ref_scores, exact = FALSE, alternative = "two.sided")$p.value)
}))
res$p_adj_BH <- p.adjust(res$p, "BH")
res$malignant <- res$median > res$reference_median & res$p_adj_BH < 0.05
write_table(res, od("epithelial_cluster_vs_T_cells.csv"))
# Optional arm-level profiles, relative to the reference T-cell means.
arm_path <- "data/reference/hg38_gene_arms.csv"
if (file.exists(arm_path)) {
  arms <- read.csv(arm_path, colClasses = "character")
  if (!all(c("gene", "arm") %in% names(arms)) || anyDuplicated(arms$gene)) stop("Invalid hg38 arm map.")
  arm <- arms$arm[match(rownames(expr), arms$gene)]
  keep <- !is.na(arm) & nzchar(arm)
  if (!any(keep)) stop("No mapped chromosome arms for the inferCNV genes.")
  by_group <- vapply(unique(tab$group), function(g) rowMeans(expr[, tab$group == g, drop = FALSE]),
                     numeric(nrow(expr)))
  relative <- sweep(by_group, 1, rowMeans(ref_expr), "-")
  summed <- rowsum(relative[keep, , drop = FALSE], arm[keep])
  arm_scores <- summed / as.numeric(table(arm[keep])[rownames(summed)])
  write_table(data.frame(arm = rownames(arm_scores), arm_scores), od("cluster_arm_mean_deviation.csv"))
} else message("Arm summaries require ", arm_path)
