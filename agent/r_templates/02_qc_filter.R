# STAGE qc_filter: per-library ambient RNA, doublets, cut-offs, exclusion log. Original counts stay in the RNA assay.
obj <- readRDS(file.path(out_dir, "prefilter_object.rds"))
min_features <- params$min_features; min_counts <- params$min_counts; max_mito <- params$max_mito
cells_before <- ncol(obj)
libs <- unique(obj$library_id)
cnt <- LayerData(obj, assay = "RNA", layer = "counts")
dec_cols <- list(); dbl <- setNames(rep("not_tested", ncol(obj)), colnames(obj)); ambient_done <- FALSE; doublets_done <- FALSE
for (lib in libs) {
  cells <- colnames(obj)[obj$library_id == lib]
  m <- cnt[, cells, drop = FALSE]
  if (isTRUE(params$run_ambient) && requireNamespace("celda", quietly = TRUE) && length(cells) >= 200) {
    r <- try(celda::decontX(as(m, "CsparseMatrix"), verbose = FALSE), silent = TRUE)
    if (!inherits(r, "try-error")) { dec_cols[[lib]] <- round(r$decontXcounts); ambient_done <- TRUE }
  }
  if (isTRUE(params$run_doublets) && requireNamespace("scDblFinder", quietly = TRUE) && requireNamespace("SingleCellExperiment", quietly = TRUE) && length(cells) >= 200) {
    r <- try(scDblFinder::scDblFinder(SingleCellExperiment::SingleCellExperiment(list(counts = m)))$scDblFinder.class, silent = TRUE)
    if (!inherits(r, "try-error")) { dbl[cells] <- as.character(r); doublets_done <- TRUE }
  }
}
obj$doublet_class <- dbl[colnames(obj)]
if (length(dec_cols) == length(libs)) {
  dm <- do.call(cbind, dec_cols)[, colnames(obj)]
  obj[["decontX"]] <- CreateAssay5Object(counts = as(dm, "CsparseMatrix"))
}
md <- obj@meta.data
fail_feat <- md$nFeature_RNA < min_features; fail_umi <- md$nCount_RNA < min_counts; fail_mt <- md$percent.mt > max_mito
fail_dbl <- md$doublet_class == "doublet"
keep <- !(fail_feat | fail_umi | fail_mt | fail_dbl)
log <- do.call(rbind, lapply(split(seq_len(nrow(md)), md$library_id), function(i) data.frame(library_id = md$library_id[i[1]], group = md$group[i[1]],
  batch = md$batch[i[1]], cells = length(i), removed_genes = sum(fail_feat[i]), removed_umis = sum(fail_umi[i]), removed_mito = sum(fail_mt[i]),
  removed_doublets = sum(fail_dbl[i]), kept = sum(keep[i]), percent_kept = round(100 * sum(keep[i]) / length(i), 1))))
dir.create(file.path(out_dir, "qc"), showWarnings = FALSE)
write.csv(log, file.path(out_dir, "qc", "exclusion_log.csv"), row.names = FALSE)
obj_qc <- subset(obj, cells = colnames(obj)[keep])
p <- VlnPlot(obj_qc, c("nFeature_RNA", "nCount_RNA", "percent.mt"), group.by = "library_id", pt.size = 0, ncol = 3) & theme(axis.text.x = element_text(angle = 90, size = 5))
ggsave(file.path(out_dir, "qc", "violin_after_qc.png"), p, width = 14, height = 5, dpi = 120)
saveRDS(obj_qc, file.path(out_dir, "qc_object.rds"))
write_manifest(list(cells_before = cells_before, cells_after = ncol(obj_qc),
  cutoffs = list(min_features = min_features, min_counts = min_counts, max_mito = max_mito),
  original_counts_kept = "RNA" %in% Assays(obj_qc), ambient_assay_present = "decontX" %in% Assays(obj_qc), doublets_tested = doublets_done))
