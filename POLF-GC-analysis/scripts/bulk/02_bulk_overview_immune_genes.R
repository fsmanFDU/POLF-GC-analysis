# Fig. 2c,d and Supplementary Fig. 2a,b: prespecified 32 genes and nine Table 9 sets.
source("config/config.R")
source("config/gene_sets.R")
source("R/utils_common.R")
source("R/utils_stats.R")
source("R/utils_bulk.R")
check_packages("GSVA")

data <- load_bulk()
tumor <- bulk_subset(data, c("tissue_BN", "tissue_AN"))
genes <- gene_sets$bulk_immune_genes
sets <- gene_sets$bulk_signatures
stopifnot(length(unique(genes)) == 32L, length(sets) == 9L)
missing <- setdiff(genes, rownames(tumor$x))
if (length(missing)) stop("Immune panel genes missing: ", paste(missing, collapse = ", "))
# The archived analysis scored measured tumor samples together; comparisons then use complete pairs.
activity <- gsva_scores(tumor$x, sets, method = "gsva")
panels <- list(immune_genes = tumor$x[genes, , drop = FALSE], immune_signatures = activity)
for (panel in names(panels)) {
  result <- paired_prepost_tests(panels[[panel]], tumor$meta)
  write_table(result$paired, out_path("bulk", "immune_prepost", paste0(panel, "_paired_values.csv")))
  write_table(result$tests, out_path("bulk", "immune_prepost", paste0(panel, "_wilcoxon_BH.csv")))
}
