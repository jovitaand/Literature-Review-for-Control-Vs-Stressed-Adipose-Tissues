# STAGE load_data: read every library listed in sample_sheet.csv, attach donor / group / batch / covariates, INSPECT QC (nothing is filtered).
sheet <- read.csv(file.path(out_dir, "sample_sheet.csv"), stringsAsFactors = FALSE, check.names = FALSE)
raw_dir <- profile$input$raw_dir
fmt <- profile$input$format
all_files <- list.files(raw_dir, recursive = TRUE, full.names = TRUE)
covariates <- as_vec(profile$covariates)

files_of <- function(prefix) all_files[startsWith(basename(all_files), prefix) | basename(dirname(all_files)) == prefix]
pick <- function(files, rx, what) {
  f <- files[grepl(rx, basename(files))]
  if (length(f) != 1) stop("expected exactly one ", what, " file, found ", length(f), ": ", paste(basename(files), collapse = ", "))
  f
}
open_any <- function(f) if (grepl("\\.gz$", f)) gzfile(f) else f
to_symbols <- function(ft) {
  id <- ft[[1]]; sym <- if (ncol(ft) >= 2) ft[[2]] else ft[[1]]
  make.unique(as.character(sym))
}
read_one <- function(prefix) {
  files <- files_of(prefix)
  if (length(files) == 0) stop("no files for sample prefix '", prefix, "' in ", raw_dir)
  if (fmt == "10x_mtx") {
    m <- as(readMM(open_any(pick(files, "matrix\\.mtx(\\.gz)?$", "matrix"))), "CsparseMatrix")
    bc <- read.delim(pick(files, "barcodes\\.tsv(\\.gz)?$", "barcodes"), header = FALSE)[[1]]
    ft <- read.delim(pick(files, "(features|genes)\\.tsv(\\.gz)?$", "features"), header = FALSE)
    rownames(m) <- to_symbols(ft); colnames(m) <- bc
  } else if (fmt == "10x_h5") {
    m <- Read10X_h5(pick(files, "\\.h5$", "h5"))
    if (is.list(m)) m <- m[[1]]
  } else if (fmt == "counts_table") {
    f <- pick(files, "\\.(csv|tsv|txt)(\\.gz)?$", "counts table")
    sep <- if (grepl("\\.csv", f)) "," else "\t"
    d <- read.table(open_any(f), header = TRUE, sep = sep, row.names = 1, check.names = FALSE, quote = "\"")
    if (identical(profile$input$table_orientation, "cells_by_genes")) d <- t(d)
    m <- as(as.matrix(d), "CsparseMatrix")
  } else stop("unsupported input format: ", fmt)
  m
}
cat("reading", nrow(sheet), "libraries (format", fmt, ")\n")
objs <- list()
if (fmt == "seurat_rds") {
  big <- readRDS(file.path(raw_dir, profile$input$object_file))
  cnt <- LayerData(big, assay = "RNA", layer = "counts")
  smp <- as.character(big@meta.data[[profile$input$object_sample_column]])
  for (lib in sheet$library_id) {
    idx <- which(smp == lib); if (!length(idx)) stop("library ", lib, " not found in the object's sample column")
    objs[[lib]] <- CreateSeuratObject(counts = cnt[, idx, drop = FALSE], project = lib)
  }
} else {
  for (i in seq_len(nrow(sheet))) {
    lib <- sheet$library_id[i]
    m <- read_one(sheet$file_prefix[i])
    colnames(m) <- paste0(lib, "_", colnames(m))
    objs[[lib]] <- CreateSeuratObject(counts = m, project = lib, min.cells = 0, min.features = 0)
    cat(" ", lib, ncol(m), "cells\n")
  }
}
obj <- if (length(objs) > 1) merge(objs[[1]], objs[-1]) else objs[[1]]
obj <- JoinLayers(obj)
rm(objs); invisible(gc())

# ---- metadata from the sample sheet
lib_of_cell <- sub("_[^_]*$", "", colnames(obj))
if (!all(lib_of_cell %in% sheet$library_id)) lib_of_cell <- as.character(obj$orig.ident)
idx <- match(lib_of_cell, sheet$library_id)
obj$library_id <- sheet$library_id[idx]
obj$donor <- sheet$donor[idx]
obj$group <- sheet$group[idx]
obj$batch <- if ("batch" %in% names(sheet)) sheet$batch[idx] else sheet$library_id[idx]
for (cv in setdiff(covariates, c("batch", "donor", "group"))) obj@meta.data[[cv]] <- sheet[[cv]][idx]

# ---- optional barcode -> donor table for pooled (multiplexed) libraries
demux_removed <- 0
demux_file <- as_vec(profile$demux_csv)
if (length(demux_file) && !is.na(demux_file[1]) && nzchar(demux_file[1])) {
  dm <- read.csv(demux_file[1], stringsAsFactors = FALSE)
  key_cell <- paste(obj$library_id, sub("^.*_", "", colnames(obj)))
  key_dm <- paste(dm$library_id, dm$barcode)
  d <- dm$donor[match(key_cell, key_dm)]
  demux_removed <- sum(is.na(d))
  obj$donor <- d
  obj <- subset(obj, cells = colnames(obj)[!is.na(d)])
  for (cv in setdiff(covariates, c("batch", "donor", "group"))) {
    dd <- unique(sheet[, c("donor", cv)]); obj@meta.data[[cv]] <- dd[[cv]][match(obj$donor, dd$donor)]
  }
}

# ---- checks the guardrails read
counts <- LayerData(obj, assay = "RNA", layer = "counts")
first_values <- head(counts@x, 1e5)
gene_found <- function(g) { hit <- rownames(obj)[tolower(rownames(obj)) == tolower(g)]; if (length(hit)) hit[1] else NA_character_ }
goi <- unique(c(as_vec(profile$primary_gene), as_vec(profile$genes_of_interest)))
goi_found <- vapply(goi, gene_found, character(1))
mito_rx <- profile$mito_pattern
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = mito_rx)

# ---- QC inspection only
md <- obj@meta.data
per_lib <- do.call(rbind, lapply(split(md, md$library_id), function(x) data.frame(
  library_id = x$library_id[1], donor_n = length(unique(x$donor)), group = x$group[1], batch = x$batch[1], cells = nrow(x),
  median_genes = median(x$nFeature_RNA), median_umis = median(x$nCount_RNA), median_percent_mito = round(median(x$percent.mt), 2))))
write.csv(per_lib, file.path(out_dir, "qc", "per_library_summary.csv"), row.names = FALSE)
cut_tab <- function(by) do.call(rbind, lapply(split(md, md[[by]]), function(x) data.frame(level = x[[by]][1], cells = nrow(x),
  genes_below_200 = sum(x$nFeature_RNA < 200), genes_below_500 = sum(x$nFeature_RNA < 500), genes_below_1000 = sum(x$nFeature_RNA < 1000),
  umis_below_1000 = sum(x$nCount_RNA < 1000), mito_above_5 = sum(x$percent.mt > 5), mito_above_10 = sum(x$percent.mt > 10),
  mito_above_20 = sum(x$percent.mt > 20), mito_above_40 = sum(x$percent.mt > 40))))
cmp <- rbind(cbind(by = "group", cut_tab("group")), cbind(by = "batch", cut_tab("batch")))
write.csv(cmp, file.path(out_dir, "qc", "cutoff_comparison.csv"), row.names = FALSE)
p <- VlnPlot(obj, c("nFeature_RNA", "nCount_RNA", "percent.mt"), group.by = "library_id", pt.size = 0, ncol = 3, combine = TRUE) & theme(axis.text.x = element_text(angle = 90, size = 5))
ggsave(file.path(out_dir, "qc", "violin_per_library.png"), p, width = 14, height = 5, dpi = 120)
d <- unique(md[, c("donor", "group")])
dc <- unique(md[, c("donor", "group", "batch")])
saveRDS(obj, file.path(out_dir, "prefilter_object.rds"))
write.csv(unique(md[, c("donor", "group", "batch", covariates[covariates %in% names(md)])]), file.path(out_dir, "donor_table.csv"), row.names = FALSE)
write_manifest(list(cells = ncol(obj), genes = nrow(obj), libraries = nrow(sheet),
  donors_by_group = as.list(table(d$group)), libraries_by_group = as.list(table(unique(md[, c("library_id", "group")])$group)),
  batches = length(unique(md$batch)), raw_counts_are_integers = all(first_values == round(first_values)),
  genes_of_interest_found = as.list(goi_found), genes_of_interest_missing = goi[is.na(goi_found)],
  demux_cells_without_donor = demux_removed, species = profile$species, mito_pattern = mito_rx))
