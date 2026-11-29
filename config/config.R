# Run from the repository root. Versions and historical settings are in the README.
cfg <- list(seed = 1234L, threads = 4L, out_dir = "output", obj_dir = "output/objects")
cfg$raw_10x_dir <- "data/scRNA"  # CeleScope filtered gene-by-barcode matrices in MEX format
cfg$raw_tcr_dir <- "data/scTCR"
cfg$sample_sheet <- Sys.getenv("POLF_SCRNA_SAMPLE_SHEET")

cfg$qc <- list(min_features = 400L, max_features = 8000L, min_counts = 500L,
               max_counts = 50000L, max_pct_mt = 10, min_gene_fraction = 0.001)
cfg$doublet <- list(pcs = 1:20, pN = 0.25, rate = 0.05, resolution = 0.5)
# Computational settings for rerunning clustering. Use the reviewed annotations
# for final cell identities. Numbers assigned to clusters are run-dependent.
cfg$cluster <- list(nfeatures = 2000L, var_explained = 0.90, npcs = 50L,
                    batch_var = "sample", major_resolution = 1.2)
cfg$lineages <- list(
  T_NK = list(major = "T cells", resolution = 0.8, tissue = NULL),
  Myeloid = list(major = c("Dendritic cells", "Macrophages", "Monocytes",
                           "Neutrophils", "Mast cells"), resolution = 1.2, tissue = NULL),
  B_Plasma = list(major = c("B cells", "Plasma cells"), resolution = 0.6, tissue = NULL),
  Epithelial = list(major = "Epithelial", resolution = 0.6, tissue = "Tumor"),
  Endothelial = list(major = "Endothelial", resolution = 0.6, tissue = "Tumor"),
  CAF = list(major = "Mesenchymal", resolution = 0.4, tissue = "Tumor")
)
cfg$infercnv <- list(gene_order_file = "data/reference/hg38_gene_order.tsv",
                     ref_groups = "T cells", max_ref_cells = 1000L, cutoff = 0.1,
                     out_dir = "output/scRNA/inferCNV")
cfg$cd8_subsets <- c("T5_CD8_GZMK_IFNG", "T7_CD8_IL17A_CXCR6", "T8_CD8_GZMH_NKG7",
                     "T9_CD8_GZMK_IL7R", "T10_CD8_TCF7_CCR7")
cfg$stats <- list(method = "wilcox", p_adjust = "BH", min_cells_per_sample = 30L)
cfg$cellchat <- list(min_cells = 10L)

cfg$bulk <- list(tpm_file = "data/bulk/stringtie_tpm.tsv",
                 count_file = "data/bulk/raw_counts.tsv",
                 sample_sheet = Sys.getenv("POLF_BULK_SAMPLE_SHEET"),
                 expression_scale = "stringtie_tpm",
                 cibersort_perm = 100L)
cfg$msigdb_dir <- "data/reference/msigdb_v7.5.1"
