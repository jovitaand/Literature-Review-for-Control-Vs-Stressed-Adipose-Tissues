# Shared start of every generic stage. `out_dir`, `params` and `stage` are written above this line by the factory.
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(jsonlite); library(ggplot2)})
set.seed(1)
profile <- fromJSON(file.path(out_dir, "profile.json"), simplifyVector = TRUE)
dir.create(file.path(out_dir, "qc"), showWarnings = FALSE)
dir.create(file.path(out_dir, "cluster"), showWarnings = FALSE)
dir.create(file.path(out_dir, "de"), showWarnings = FALSE)
as_vec <- function(x) if (is.null(x)) character(0) else as.character(unlist(x))
write_manifest <- function(m) {
  m$stage <- stage; m$seurat <- as.character(packageVersion("Seurat"))
  write_json(m, file.path(out_dir, paste0("manifest_", stage, ".json")), auto_unbox = TRUE, null = "null", digits = NA)
  writeLines(capture.output(sessionInfo()), file.path(out_dir, paste0("sessionInfo_", stage, ".txt")))
}
