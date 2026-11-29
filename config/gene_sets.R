# Reference lists transcribed from Supplementary Tables 8 and 9. Each row in
# study_gene_sets.tsv preserves the symbols and gene count of the published list.
study_sets <- read.delim("config/study_gene_sets.tsv", stringsAsFactors = FALSE,
                      check.names = FALSE)
members <- strsplit(study_sets$genes, " ", fixed = TRUE)
stopifnot(!anyDuplicated(study_sets$name), all(lengths(members) == study_sets$n_genes),
          all(vapply(members, anyDuplicated, integer(1)) == 0L))
names(members) <- study_sets$name
gene_sets <- lapply(split(seq_len(nrow(study_sets)), study_sets$group),
                    function(i) members[i])
rm(study_sets, members)

## ---- Curated T-cell gene panel for the subset heat map ----
gene_sets$tcell_panel <- list(
  "Coinhibitory receptors"  = c("PDCD1", "LAG3", "HAVCR2", "TIGIT"),
  "Exhaustion markers"      = c("TOX", "ENTPD1", "BATF", "PRDM1"),
  "Progenitor exhaustion"   = c("TCF7", "IL7R", "STAT4", "FOXP1", "GPR183", "SLAMF6"),
  "Costimulation/activation"= c("CD27", "CD82", "TNFRSF4", "CXCR3"),
  "Effector molecules"      = c("GZMA", "GZMB", "PRF1", "IFNG", "FASLG"),
  "Chemokines"              = c("CCL3", "CCL5", "CXCL13")
)

## ---- Bulk RNA-seq: immune genes and signatures ----
gene_sets$bulk_immune_genes <- c(
  "CD163", "CD27", "GNLY", "MX1", "FOXP3", "LAG3", "CXCR6", "STAT1", "CTLA4", "CD274",
  "IDO1", "PDCD1", "FGFBP2", "PSMB10", "GZMB", "GZMH", "GZMA", "CCL5", "NKG7", "CXCL13",
  "TIGIT", "CD8A", "PRF1", "IFI16", "IFI44", "CMKLR1", "CD4", "HAVCR2", "IFI27", "OASL",
  "CX3CR1", "GZMK")

