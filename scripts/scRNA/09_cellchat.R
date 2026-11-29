# Fig. 4m,n. Infer the CellChat 1.6.1 network from authorized expression and
# annotations. The Lauren diffuse tumor EC/mesenchymal/CD8 fit pools both visits.
# Use the step 04 RNA data layer, or supply POLF_CELLCHAT_REFIT_RDS containing
# expression (gene-by-cell log-normalized RNA) and metadata (cell-by-field).
source("config/config.R")
source("R/utils_common.R")

check_refit_input <- function(expression, metadata) {
  sparse <- inherits(expression, "dgCMatrix")
  if (!sparse && (!is.matrix(expression) || !is.numeric(expression))) {
    stop("CellChat expression must be a numeric matrix or a dgCMatrix.")
  }
  complete_ids <- function(x) !is.null(x) && length(x) > 0L &&
    !anyNA(x) && all(nzchar(trimws(x))) && !anyDuplicated(x)
  if (!complete_ids(rownames(expression)) || !complete_ids(colnames(expression))) {
    stop("Supply unique gene symbols and cell barcodes in the expression dimnames.")
  }
  values <- if (sparse) expression@x else expression
  if (!all(is.finite(values)) || any(values < 0)) {
    stop("CellChat requires finite, nonnegative log-normalized RNA expression.")
  }
  fields <- c("tissue", "lauren", "state", "lineage", "celltype_comm")
  if (!is.data.frame(metadata) || !all(fields %in% names(metadata))) {
    stop("CellChat metadata must include: ", paste(fields, collapse = ", "))
  }
  if (!identical(colnames(expression), rownames(metadata))) {
    stop("CellChat metadata row names must match expression column names in the same order.")
  }
  if (anyNA(metadata[, fields]) || any(!nzchar(trimws(as.character(metadata$celltype_comm))))) {
    stop("Missing cell annotation in the CellChat refit metadata.")
  }
  if (!all(metadata$tissue == "Tumor") || !all(metadata$lauren == "Diffuse") ||
      !setequal(metadata$state, c("Pre", "On"))) {
    stop("Refit input must contain Lauren diffuse tumor cells from both Pre and On visits only.")
  }
  if (!setequal(metadata$lineage, c("Endothelial", "Mesenchymal", "CD8_T"))) {
    stop("Include Endothelial, Mesenchymal and CD8_T lineages in the original network fit.")
  }
  if (anyDuplicated(unique(metadata[, c("celltype_comm", "lineage")])$celltype_comm)) {
    stop("Each fine cell-state label must belong to only one CellChat lineage.")
  }
  labels <- as.character(metadata$celltype_comm)
  focus_t <- c(cfg$cd8_subsets, "T6_FOS_NR4A1")
  if (!setequal(focus_t, labels[metadata$lineage == "CD8_T"]) ||
      !"EC12_IFN" %in% labels[metadata$lineage == "Endothelial"]) {
    stop("Use the reviewed cell-state labels for the six T-cell states and EC12_IFN.")
  }
  if ("sample" %in% names(metadata)) {
    sheet <- read_sample_sheet()
    expected <- sheet[sheet$tissue == "Tumor" & sheet$lauren == "Diffuse", ]
    idx <- match(metadata$sample, expected$sample)
    if (anyNA(idx) || !setequal(metadata$sample, expected$sample) ||
        !all(metadata$state == expected$state[idx])) {
      stop("CellChat sample IDs and visits must match the diffuse tumors in the authorized scRNA sample sheet.")
    }
  }
}

fit_diffuse_network <- function(expression, metadata) {
  check_refit_input(expression, metadata)
  check_packages("CellChat")
  if (utils::packageVersion("CellChat") != "1.6.1") stop("Use CellChat 1.6.1 to fit the network.")
  metadata$celltype_comm <- droplevels(factor(metadata$celltype_comm))
  set.seed(cfg$seed)
  cc <- CellChat::createCellChat(object = expression, meta = metadata, group.by = "celltype_comm")
  cc@DB <- CellChat::CellChatDB.human
  cc <- CellChat::subsetData(cc)
  cc <- CellChat::identifyOverExpressedGenes(cc)
  cc <- CellChat::identifyOverExpressedInteractions(cc)
  cc <- CellChat::projectData(cc, CellChat::PPI.human)
  cc <- CellChat::computeCommunProb(cc, raw.use = FALSE, population.size = TRUE)
  cc <- CellChat::filterCommunication(cc, min.cells = cfg$cellchat$min_cells)
  CellChat::subsetCommunication(cc, thresh = 0.05)
}

load_atlas_input <- function() {
  atlas_path <- file.path(cfg$obj_dir, "04_final_annotated.rds")
  if (!file.exists(atlas_path)) {
    stop("Supply the authorized step 04 atlas or set POLF_CELLCHAT_REFIT_RDS.")
  }
  check_packages("SeuratObject")
  atlas <- readRDS(atlas_path)
  if (!inherits(atlas, "Seurat") || !"RNA" %in% SeuratObject::Assays(atlas)) {
    stop("The step 04 atlas must be a Seurat object with an RNA assay.")
  }
  md <- atlas[[]]
  fields <- c("tissue", "lauren", "state", "sample", "celltype_major", "celltype_final")
  if (!all(fields %in% names(md))) stop("The step 04 atlas lacks required CellChat annotations.")

  t_states <- c(cfg$cd8_subsets, "T6_FOS_NR4A1")
  keep_t <- md$celltype_major == "T cells" & md$celltype_final %in% t_states
  keep <- which(md$tissue == "Tumor" & md$lauren == "Diffuse" &
                  (md$celltype_major %in% c("Endothelial", "Mesenchymal") | keep_t))
  if (!length(keep)) stop("No eligible Lauren diffuse tumor cells in the step 04 atlas.")
  selected <- md[keep, c("tissue", "lauren", "state", "sample"), drop = FALSE]
  selected$lineage <- as.character(md$celltype_major[keep])
  selected$lineage[keep_t[keep]] <- "CD8_T"
  selected$celltype_comm <- as.character(md$celltype_final[keep])

  data_layers <- SeuratObject::Layers(atlas[["RNA"]], search = "^data($|[.])")
  if (!length(data_layers)) stop("The step 04 atlas needs a log-normalized RNA data layer.")
  if (length(data_layers) > 1L) {
    atlas <- SeuratObject::JoinLayers(atlas, assay = "RNA", layers = "data", new = "data")
    data_layers <- "data"
  }
  expression <- SeuratObject::LayerData(atlas, assay = "RNA", layer = data_layers[[1L]])
  cells <- rownames(selected)
  if (!all(cells %in% colnames(expression))) stop("The RNA data layer is missing selected atlas cells.")
  list(expression = expression[, cells, drop = FALSE], metadata = selected)
}

refit_path <- Sys.getenv("POLF_CELLCHAT_REFIT_RDS")
if (nzchar(refit_path)) {
  if (!file.exists(refit_path)) stop("The authorized CellChat input RDS does not exist.")
  input <- readRDS(refit_path)
  if (!is.list(input) || !all(c("expression", "metadata") %in% names(input)) ||
      anyDuplicated(names(input))) stop("The CellChat input RDS needs named expression and metadata entries.")
} else {
  input <- load_atlas_input()
}
raw <- fit_diffuse_network(input$expression, input$metadata)
od <- function(name) out_path("scRNA", "cellchat", name)

keep <- c("source", "target", "ligand", "receptor", "interaction_name", "pathway_name", "prob", "pval")
if (!is.data.frame(raw) || !all(keep %in% names(raw))) stop("Invalid CellChat interaction table.")
raw <- raw[, keep, drop = FALSE]
stopifnot(!anyNA(raw), !anyDuplicated(raw[, c("source", "target", "interaction_name")]),
          all(is.finite(raw$prob) & raw$prob > 0),
          all(is.finite(raw$pval) & raw$pval >= 0 & raw$pval < 0.05))
tstates <- c(cfg$cd8_subsets, "T6_FOS_NR4A1")
raw <- raw[(raw$source == "EC12_IFN" & raw$target %in% tstates) |
           (raw$target == "EC12_IFN" & raw$source %in% tstates), , drop = FALSE]
raw$direction <- ifelse(raw$source == "EC12_IFN", "EC12_to_T", "T_to_EC12")
raw <- raw[order(raw$direction, -raw$prob, raw$pval), ]
write_table(raw, od("CellChat_diffuse_EC12_interactions.csv"))
visible <- function(d) {
  display <- c(cfg$cd8_subsets, "EC12_IFN")
  d[d$source %in% display & d$target %in% display, , drop = FALSE]
}
lr <- visible(raw)
summary <- lr |>
  dplyr::group_by(source, target, direction) |>
  dplyr::summarise(n_lr = dplyr::n(), summed_probability = sum(prob), .groups = "drop")
write_table(summary, od("Fig4m_EC12_CD8_summary.csv"))
write_table(lr, od("Fig4n_EC12_CD8_ligand_receptor_pairs.csv"))
top_lr <- raw |> dplyr::group_by(direction) |> dplyr::slice_head(n = 20) |> dplyr::ungroup()
write_table(visible(top_lr), od("Fig4n_representative_pairs.csv"))
