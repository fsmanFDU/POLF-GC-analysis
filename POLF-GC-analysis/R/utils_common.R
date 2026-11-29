# =============================================================================
# Shared helpers: I/O, plotting, palettes, sample sheets, MSigDB access
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

## ---- paths & saving --------------------------------------------------------

#' Build a path under cfg$out_dir and create its parent directory.
out_path <- function(...) {
  p <- file.path(cfg$out_dir, ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

#' Save a ggplot as PDF + PNG (file_stem without extension).
save_plot <- function(plot, file_stem, width = 6, height = 5, dpi = 300) {
  dir.create(dirname(file_stem), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(paste0(file_stem, ".pdf"), plot, width = width, height = height,
                  limitsize = FALSE)
  ggplot2::ggsave(paste0(file_stem, ".png"), plot, width = width, height = height,
                  dpi = dpi, limitsize = FALSE, bg = "white")
  invisible(file_stem)
}

#' Save base-graphics / grid output (ComplexHeatmap, pheatmap, CellChat) as PDF + PNG.
#' `draw_fun` is a function without arguments that draws the figure.
save_device_plot <- function(draw_fun, file_stem, width = 6, height = 5, res = 300) {
  dir.create(dirname(file_stem), recursive = TRUE, showWarnings = FALSE)
  grDevices::pdf(paste0(file_stem, ".pdf"), width = width, height = height)
  tryCatch(draw_fun(), finally = grDevices::dev.off())
  grDevices::png(paste0(file_stem, ".png"), width = width, height = height,
                 units = "in", res = res)
  tryCatch(draw_fun(), finally = grDevices::dev.off())
  invisible(file_stem)
}

#' Two-way table -> data frame with the row labels kept as the first column.
table_to_df <- function(tab, id = "id") {
  m <- as.data.frame.matrix(tab)
  out <- data.frame(rownames(m), m, check.names = FALSE, stringsAsFactors = FALSE)
  colnames(out)[1] <- id
  out
}

write_table <- function(df, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(df, file, row.names = FALSE)
  invisible(file)
}

## ---- sample sheet ----------------------------------------------------------

read_authorized_metadata <- function(path, env_var) {
  if (length(path) != 1L || is.na(path) || !nzchar(path) ||
      !file.exists(path) || dir.exists(path)) {
    stop("Set ", env_var, " to the authorized local metadata CSV. See the README for access conditions.",
         call. = FALSE)
  }
  utils::read.csv(path, colClasses = "character", na.strings = c("", "NA"), check.names = FALSE)
}

#' Read the authorized scRNA-seq sample metadata.
read_sample_sheet <- function(path = cfg$sample_sheet) {
  ss <- read_authorized_metadata(path, "POLF_SCRNA_SAMPLE_SHEET")
  need <- c("sample", "patient", "tissue", "state", "response", "lauren")
  miss <- setdiff(need, names(ss))
  if (length(miss)) stop("Single-cell metadata lack column(s): ", paste(miss, collapse = ", "))
  if (!nrow(ss) || anyNA(ss[c("sample", "patient")]) || anyDuplicated(ss$sample) ||
      any(!nzchar(trimws(ss$sample))) || any(!nzchar(trimws(ss$patient)))) {
    stop("Provide unique, nonempty single-cell sample IDs and matching participant IDs.")
  }
  stopifnot(all(ss$tissue %in% c("PBMC", "Tumor")),
            all(ss$state %in% c("Pre", "On")),
            all(ss$response %in% c("RE", "NONRE")))
  ss
}

#' Attach sample-level annotation to a Seurat object (by the `sample` column).
add_sample_annotation <- function(obj, ss, cols = setdiff(colnames(ss), "sample")) {
  idx <- match(obj$sample, ss$sample)
  if (anyNA(idx)) stop("Cells from samples missing in the sample sheet: ",
                       paste(unique(obj$sample[is.na(idx)]), collapse = ", "))
  for (cc in cols) obj@meta.data[[cc]] <- ss[[cc]][idx]
  obj$group <- factor(paste(obj$response, obj$state, sep = "_"),
                      levels = c("NONRE_Pre", "NONRE_On", "RE_Pre", "RE_On"))
  obj
}

## ---- palettes / themes -----------------------------------------------------

pal_group    <- c(NONRE_Pre = "#9ecae1", NONRE_On = "#3182bd",
                  RE_Pre = "#fcae91", RE_On = "#de2d26")
pal_state    <- c(Pre = "#8FC5E8", On = "#F18F8F")
pal_response <- c(NONRE = "#3C5488", RE = "#E64B35")
pal_tissue   <- c(PBMC = "coral", Tumor = "steelblue")

#' Reproducible colour vector for an arbitrary set of labels (NPG-based).
make_palette <- function(labels) {
  labels <- unique(as.character(labels))
  base <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4",
            "#91D1C2", "#DC0000", "#7E6148", "#B09C85")
  stats::setNames(grDevices::colorRampPalette(base)(length(labels)), labels)
}

theme_paper <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(panel.grid = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          axis.text = element_text(colour = "black"))
}

## ---- MSigDB ------------------------------------------------------------------

# Read the human gene-symbol GMT files from the MSigDB release specified in the manuscript.
get_term2gene <- function(db = c("HALLMARK", "KEGG", "GOBP", "REACTOME")) {
  db <- match.arg(db)
  collection <- c(HALLMARK = "h.all", KEGG = "c2.cp.kegg",
                  GOBP = "c5.go.bp", REACTOME = "c2.cp.reactome")
  path <- file.path(cfg$msigdb_dir, paste0(collection[[db]], ".v7.5.1.symbols.gmt"))
  if (!file.exists(path)) stop("Supply the human MSigDB v7.5.1 file: ", path)
  lines <- strsplit(readLines(path, warn = FALSE), "\t", fixed = TRUE)
  if (!length(lines) || any(lengths(lines) < 3L)) stop("Invalid GMT file: ", path)
  unique(data.frame(gs_name = rep(vapply(lines, `[`, character(1), 1L), lengths(lines) - 2L),
                    gene_symbol = unlist(lapply(lines, `[`, -(1:2)), use.names = FALSE)))
}

get_msigdb_sets <- function(set_names) {
  if (is.null(names(set_names))) stop("Supply named MSigDB pathway identifiers.")
  tables <- list()
  sets <- list()
  for (nm in names(set_names)) {
    id <- set_names[[nm]]
    prefix <- sub("_.*", "", id)
    if (!prefix %in% c("HALLMARK", "KEGG", "GOBP", "REACTOME"))
      stop("Unrecognized MSigDB pathway: ", id)
    if (is.null(tables[[prefix]])) tables[[prefix]] <- get_term2gene(prefix)
    tab <- tables[[prefix]]
    genes <- tab$gene_symbol[tab$gs_name == id]
    if (!length(genes)) stop("Pathway absent from the specified MSigDB release: ", id)
    sets[[nm]] <- unique(genes)
  }
  sets
}

## ---- misc ---------------------------------------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

check_packages <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop("Please install: ", paste(miss, collapse = ", "))
  invisible(TRUE)
}

p_to_label <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, "p<0.001", paste0("p=", formatC(p, format = "f", digits = 3))))
}
