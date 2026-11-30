# STAGE cluster_annotate: normalise, elbow, integrate across donors/batches (never across disease groups), cluster, UMAP, annotate from marker panels.
obj <- readRDS(file.path(out_dir, "qc_object.rds"))
assay_used <- if (params$analysis_assay %in% Assays(obj)) params$analysis_assay else "RNA"
split_col <- params$integration_by                      # donor | batch | none  (a disease column is not offered: R14)
an <- CreateSeuratObject(counts = LayerData(obj, assay = assay_used, layer = "counts"), meta.data = obj@meta.data)
if (split_col != "none") {
  tab <- table(an@meta.data[[split_col]]); an <- subset(an, cells = colnames(an)[an@meta.data[[split_col]] %in% names(tab)[tab >= params$min_cells_batch]])
}
n_levels <- if (split_col == "none") 1 else length(unique(an@meta.data[[split_col]]))
if (n_levels > 1) an[["RNA"]] <- split(an[["RNA"]], f = an@meta.data[[split_col]])
an <- NormalizeData(an, verbose = FALSE)
an <- FindVariableFeatures(an, nfeatures = params$n_variable_genes, verbose = FALSE)
an <- ScaleData(an, verbose = FALSE)
npc_max <- min(50, ncol(an) - 1, length(VariableFeatures(an)) - 1)
an <- RunPCA(an, npcs = npc_max, verbose = FALSE)
sdev <- an[["pca"]]@stdev
ed <- ElbowPlot(an, ndims = npc_max) + ggtitle("Elbow plot")
ggsave(file.path(out_dir, "cluster", "elbow_plot.png"), ed, width = 6, height = 4, dpi = 120)
drop <- abs(diff(sdev)) / sdev[-length(sdev)]
n_pcs <- which(drop < 0.02)[1]; if (is.na(n_pcs)) n_pcs <- npc_max
n_pcs <- max(min(10, npc_max), min(n_pcs, params$max_pcs, npc_max))
integrated <- FALSE; reduction <- "pca"
if (n_levels > 1) {
  for (kw in c(100, 50, 20)) {
    res <- try(IntegrateLayers(an, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "integrated.rpca", dims = 1:n_pcs, k.weight = kw, verbose = FALSE), silent = TRUE)
    if (!inherits(res, "try-error")) { an <- res; integrated <- TRUE; reduction <- "integrated.rpca"; break }
  }
  an <- JoinLayers(an)
}
an <- FindNeighbors(an, reduction = reduction, dims = 1:n_pcs, verbose = FALSE)
an <- FindClusters(an, resolution = params$cluster_resolution, verbose = FALSE)
an <- RunUMAP(an, reduction = reduction, dims = 1:n_pcs, verbose = FALSE)
umap_plot <- function(by, f) ggsave(file.path(out_dir, "cluster", f), DimPlot(an, group.by = by, raster = ncol(an) > 5e4) + ggtitle(by), width = 7, height = 5.5, dpi = 120)
umap_plot("seurat_clusters", "umap_by_cluster.png"); umap_plot("donor", "umap_by_donor.png"); umap_plot("batch", "umap_by_batch.png"); umap_plot("group", "umap_by_group.png")

# ---- cluster composition (donor- or batch-specific clusters suggest integration problems)
md <- an@meta.data
top_share <- function(x) round(100 * max(table(x)) / length(x), 1)
comp <- do.call(rbind, lapply(split(md, md$seurat_clusters), function(x) data.frame(cluster = x$seurat_clusters[1], cells = nrow(x),
  top_donor = names(which.max(table(x$donor))), percent_top_donor = top_share(x$donor), top_batch = names(which.max(table(x$batch))), percent_top_batch = top_share(x$batch))))
write.csv(comp, file.path(out_dir, "cluster", "cluster_composition.csv"), row.names = FALSE)

# ---- annotation from the human-supplied marker panels (the primary gene and genes of interest are never panel genes: R16)
labels <- setNames(rep("Unassigned", nlevels(an$seurat_clusters)), levels(an$seurat_clusters))
panel_file <- as_vec(profile$marker_panels_csv)[1]
annotation <- data.frame(cluster = names(labels), label = "Unassigned", score = NA_real_, margin = NA_real_, markers_in_panel = "", cells = as.integer(table(an$seurat_clusters)))
panels_used <- FALSE
if (!is.na(panel_file) && nzchar(panel_file) && file.exists(panel_file)) {
  pan <- read.csv(panel_file, stringsAsFactors = FALSE)
  excluded <- tolower(c(as_vec(profile$primary_gene), as_vec(profile$genes_of_interest)))
  pan <- pan[!tolower(pan$gene) %in% excluded, ]
  avg <- AverageExpression(an, assays = "RNA", layer = "data", group.by = "seurat_clusters")$RNA
  rownames(avg) <- rownames(avg); avg <- as.matrix(avg)
  z <- t(scale(t(log1p(avg)))); z[is.na(z)] <- 0
  sc <- list(); used <- list()
  for (ct in unique(pan$cell_type)) {
    g <- pan$gene[pan$cell_type == ct]; g <- rownames(z)[match(tolower(g), tolower(rownames(z)))]; g <- g[!is.na(g)]
    if (length(g) >= 2) { sc[[ct]] <- colMeans(z[g, , drop = FALSE]); used[[ct]] <- g }
  }
  if (length(sc)) {
    panels_used <- TRUE
    S <- do.call(rbind, sc); colnames(S) <- sub("^g", "", colnames(S))
    for (j in seq_len(ncol(S))) {
      o <- order(S[, j], decreasing = TRUE); best <- S[o[1], j]; second <- if (nrow(S) > 1) S[o[2], j] else -Inf
      cl <- colnames(S)[j]; k <- match(cl, annotation$cluster)
      annotation$score[k] <- round(best, 3); annotation$margin[k] <- round(best - second, 3)
      if (best >= params$min_score && best - second >= params$min_margin) { annotation$label[k] <- rownames(S)[o[1]]; annotation$markers_in_panel[k] <- paste(used[[rownames(S)[o[1]]]], collapse = ",") }
    }
  }
}
write.csv(annotation, file.path(out_dir, "cluster", "cluster_annotation.csv"), row.names = FALSE)
an$cell_type <- annotation$label[match(as.character(an$seurat_clusters), annotation$cluster)]
umap_plot("cell_type", "umap_annotated.png")
mk <- try(FindAllMarkers(an, only.pos = TRUE, max.cells.per.ident = 500, logfc.threshold = 0.5, min.pct = 0.25, verbose = FALSE), silent = TRUE)
if (!inherits(mk, "try-error") && nrow(mk)) write.csv(do.call(rbind, lapply(split(mk, mk$cluster), head, 10)), file.path(out_dir, "cluster", "cluster_markers_top10.csv"), row.names = FALSE)

# ---- counts and proportions
md <- an@meta.data
write.csv(as.data.frame(table(cell_type = md$cell_type)), file.path(out_dir, "cluster", "cell_counts_overall.csv"), row.names = FALSE)
by_donor <- as.data.frame.matrix(table(md$donor, md$cell_type)); by_donor <- cbind(donor = rownames(by_donor), by_donor)
write.csv(by_donor, file.path(out_dir, "cluster", "cell_counts_by_donor.csv"), row.names = FALSE)
prop <- as.data.frame(prop.table(table(md$donor, md$cell_type), 1)); names(prop) <- c("donor", "cell_type", "proportion")
prop$group <- md$group[match(prop$donor, md$donor)]
write.csv(prop, file.path(out_dir, "cluster", "cell_proportions_by_donor.csv"), row.names = FALSE)
ggsave(file.path(out_dir, "cluster", "cell_type_proportions_by_group.png"),
  ggplot(prop, aes(group, proportion, fill = cell_type)) + stat_summary(fun = mean, geom = "col", position = "stack") + theme_bw(), width = 6, height = 5, dpi = 120)

# ---- bring the labels back onto the full object (all assays, original counts untouched)
obj <- subset(obj, cells = colnames(an))
obj$seurat_clusters <- an$seurat_clusters[colnames(obj)]; obj$cell_type <- an$cell_type[colnames(obj)]
obj[["umap"]] <- CreateDimReducObject(embeddings = Embeddings(an, "umap")[colnames(obj), ], key = "UMAP_", assay = "RNA")
saveRDS(obj, file.path(out_dir, "annotated_object.rds"))
bt <- table(unique(md[, c("donor", "batch")])$batch)
write_manifest(list(cells = ncol(obj), clusters = nlevels(an$seurat_clusters), cell_types = as.list(table(obj$cell_type)), assay = assay_used,
  n_pcs = n_pcs, integration_by = split_col, integrated = integrated, annotation_available = panels_used,
  batch_check_valid = length(bt) >= 2 && all(bt >= 2)))
