# Input: CeleScope v2.7.3 filtered RNA matrices (genes x barcodes).
# Detect genes/UMIs on untrimmed counts; call DoubletFinder separately per library.
source("config/config.R")
source("R/utils_common.R")
source("R/utils_seurat.R")
check_packages(c("Seurat", "DoubletFinder"))
ss <- read_sample_sheet()
missing <- ss$sample[!dir.exists(file.path(cfg$raw_10x_dir, ss$sample))]
if (length(missing)) stop("Missing expression libraries: ", paste(missing, collapse = ", "))
objs <- list()
qc_rows <- list()
for (id in ss$sample) {
  counts <- Read10X(file.path(cfg$raw_10x_dir, id), gene.column = 2)
  if (is.list(counts)) counts <- counts[["Gene Expression"]]
  if (is.null(counts)) stop("Gene Expression matrix missing for ", id)
  obj <- CreateSeuratObject(counts, project = id, min.cells = 0, min.features = 0)
  obj <- RenameCells(obj, add.cell.id = id)
  obj$sample <- id
  if (!any(grepl("^MT-", rownames(obj)))) stop("No mitochondrial gene symbols in ", id)
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  md <- obj@meta.data
  pass <- with(md, nFeature_RNA >= cfg$qc$min_features & nFeature_RNA <= cfg$qc$max_features &
                   nCount_RNA >= cfg$qc$min_counts & nCount_RNA <= cfg$qc$max_counts &
                   percent.mt <= cfg$qc$max_pct_mt)
  if (!any(pass)) stop("No cells pass QC in ", id)
  obj <- subset(obj, cells = colnames(obj)[pass])
  calls <- run_doubletfinder(obj)
  singlets <- calls$cell[calls$doublet_class == "Singlet"]
  if (!length(singlets)) stop("No singlets retained in ", id)
  objs[[id]] <- subset(obj, cells = singlets)
  qc_rows[[id]] <- data.frame(sample = id, cells_input = nrow(md), cells_after_qc = sum(pass),
                              expected_doublets = attr(calls, "params")[["nExp"]],
                              singlets = length(singlets))
}
scRNA <- merge(objs[[1]], y = unname(objs[-1]))
scRNA <- join_layers_if_needed(scRNA)
# The 0.1% gene prevalence denominator here is all retained singlets from the atlas.
counts <- SeuratObject::LayerData(scRNA, assay = "RNA", layer = "counts")
genes <- Matrix::rowSums(counts > 0) >= ceiling(ncol(counts) * cfg$qc$min_gene_fraction)
if (!any(genes)) stop("No genes pass the atlas prevalence filter.")
scRNA <- subset(scRNA, features = rownames(counts)[genes])
scRNA <- add_sample_annotation(scRNA, ss)
write_table(dplyr::bind_rows(qc_rows), out_path("scRNA", "qc", "qc_summary_per_sample.csv"))
dir.create(cfg$obj_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(scRNA, file.path(cfg$obj_dir, "01_merged_qc.rds"))
