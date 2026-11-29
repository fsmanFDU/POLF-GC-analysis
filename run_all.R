# Run from the repository root: Rscript run_all.R --list
# Select a module, e.g. Rscript run_all.R clinical
args <- commandArgs(trailingOnly = TRUE)
target <- if (length(args)) args[[1]] else "all"
if (length(args) > 1) stop("Specify one module or individual step name.")

module <- function(folder, pattern = "^[0-9].*[.]R$") {
  sort(list.files(file.path("scripts", folder), pattern = pattern, full.names = TRUE))
}
all_bulk <- module("bulk")
stages <- list(clinical = module("clinical"), bulk = all_bulk[!grepl("external", all_bulk)],
               scRNA = module("scRNA"), external = all_bulk[grepl("external", all_bulk)])
if (!length(stages$clinical) || !length(stages$scRNA) || !length(stages$bulk))
  stop("Run this command in the POLF-GC-analysis directory.")
all_steps <- unlist(stages, use.names = FALSE)
ids <- tools::file_path_sans_ext(basename(all_steps))
if (target %in% c("--list", "--help")) {
  for (key in names(stages)) {
    cat(key, "\n"); cat(paste0("  ", stages[[key]], "\n"), sep = "")
  }
  quit(status = 0)
}
steps <- if (target == "all") all_steps else if (target %in% names(stages)) stages[[target]] else {
  match_id <- which(ids == target)
  if (length(match_id) != 1L) stop("Unknown step: ", target, ". Use --list.")
  all_steps[match_id]
}
if (!length(steps)) stop("No scripts found for ", target)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
for (s in steps) {
  message("Running ", s)
  status <- system2(rscript, c("--vanilla", shQuote(s)))
  if (status != 0L) stop("Failed at ", s, " (exit ", status, ").")
}
dir.create("output", showWarnings = FALSE)
ip <- as.data.frame(installed.packages()[, c("Package", "Version")], stringsAsFactors = FALSE)
write.csv(ip, "output/software_versions.csv", row.names = FALSE)
writeLines(c(R.version.string, Sys.info()[["sysname"]]), "output/runtime.txt")
