# STAGE pseudobulk_de: the target population, genes of interest, donor-level pseudobulk (edgeR). Cells are never the replicate.
suppressPackageStartupMessages(library(edgeR))
obj <- readRDS(file.path(out_dir, "annotated_object.rds"))
control <- profile$control_group; groups <- as_vec(profile$groups)
goi <- unique(c(as_vec(profile$primary_gene), as_vec(profile$genes_of_interest)))
primary <- as_vec(profile$primary_gene)[1]
assay_used <- if (params$analysis_assay %in% Assays(obj)) params$analysis_assay else "RNA"
cnt_all <- LayerData(obj, assay = "RNA", layer = "counts")                 # original counts: positivity and panel tables
cnt <- LayerData(obj, assay = assay_used, layer = "counts")
md <- obj@meta.data
sym <- function(g) { h <- rownames(cnt)[tolower(rownames(cnt)) == tolower(g)]; if (length(h)) h[1] else NA_character_ }

# ---- primary gene: percent of cells with >= 1 UMI in the original counts, per cell type and donor (exploration, not a test)
if (!is.na(sym(primary))) {
  pos <- as.numeric(cnt_all[sym(primary), ] >= 1)
  tab <- aggregate(pos ~ cell_type + donor + group, data = data.frame(pos = pos, cell_type = md$cell_type, donor = md$donor, group = md$group), FUN = function(x) c(cells = length(x), positive = sum(x)))
  tab <- data.frame(tab[, 1:3], cells = tab$pos[, "cells"], positive_cells = tab$pos[, "positive"]); tab$percent_positive <- round(100 * tab$positive_cells / tab$cells, 2)
  write.csv(tab, file.path(out_dir, "de", "primary_gene_positivity_by_cell_type_donor.csv"), row.names = FALSE)
  by_ct <- aggregate(cbind(cells, positive_cells) ~ cell_type, data = tab, FUN = sum); by_ct$percent_positive <- round(100 * by_ct$positive_cells / by_ct$cells, 2)
  write.csv(by_ct, file.path(out_dir, "de", "primary_gene_positivity_by_cell_type.csv"), row.names = FALSE)
  ggsave(file.path(out_dir, "de", "primary_gene_positivity_by_cell_type.png"), ggplot(by_ct, aes(reorder(cell_type, percent_positive), percent_positive)) + geom_col() + coord_flip() + labs(x = NULL, y = paste0("% cells with >= 1 UMI of ", primary)) + theme_bw(), width = 6, height = 5, dpi = 120)
}

# ---- the target population (labels from cluster_annotate; ALL = every cell)
target <- as_vec(profile$target_population)
cells <- if (any(toupper(target) == "ALL")) colnames(obj) else colnames(obj)[md$cell_type %in% target]
if (!length(cells)) stop("target population not found. Available labels: ", paste(unique(md$cell_type), collapse = ", "))
md <- md[cells, ]
cat("target population:", length(cells), "cells,", length(unique(md$donor)), "donors\n")

# ---- donor-level pseudobulk from COUNTS only (R13)
don <- unique(md$donor); ind <- sparseMatrix(i = match(md$donor, don), j = seq_len(nrow(md)), x = 1, dims = c(length(don), nrow(md)))
pb <- as.matrix(cnt[, cells] %*% t(ind)); colnames(pb) <- don
ncell <- as.integer(table(md$donor)[don])
info <- data.frame(donor = don, group = md$group[match(don, md$donor)], cells = ncell, stringsAsFactors = FALSE)
covs <- as_vec(profile$covariates)
for (cv in covs) info[[cv]] <- md[[cv]][match(don, md$donor)]
info$used <- info$cells >= params$min_cells_sample
write.csv(info, file.path(out_dir, "de", "pseudobulk_samples.csv"), row.names = FALSE)    # R18: coverage table
use <- info[info$used, ]
n_g <- table(use$group)
groups_ok <- names(n_g)[n_g >= params$min_donors_group]
if (!control %in% groups_ok) stop("control group '", control, "' has fewer than ", params$min_donors_group, " eligible donors: insufficient information")
use <- use[use$group %in% groups_ok, ]; pbu <- pb[, use$donor, drop = FALSE]
use$group <- factor(use$group, levels = c(control, setdiff(groups_ok, control)))

# ---- design: drop covariates until the model is estimable (R21), and say which
fit_design <- function(covs_try) {
  d <- use; for (cv in covs_try) if (is.numeric(d[[cv]])) d[[cv]] <- as.numeric(scale(d[[cv]])) else d[[cv]] <- factor(d[[cv]])
  f <- as.formula(paste("~", paste(c("group", covs_try), collapse = " + ")))
  X <- model.matrix(f, d); list(f = f, X = X, rank = qr(X)$rank, ncol = ncol(X), df = nrow(d) - qr(X)$rank)
}
ok_cov <- covs[vapply(covs, function(cv) !anyNA(use[[cv]]) && length(unique(use[[cv]])) > 1, logical(1))]
dropped <- setdiff(covs, ok_cov); dr <- list()
cur <- ok_cov
repeat {
  dz <- fit_design(cur)
  dr[[length(dr) + 1]] <- data.frame(covariates = paste(cur, collapse = "+"), columns = dz$ncol, rank = dz$rank, residual_df = dz$df, estimable = dz$rank == dz$ncol && dz$df >= 3)
  if (dz$rank == dz$ncol && dz$df >= 3) break
  if (!length(cur)) break
  dropped <- c(dropped, cur[length(cur)]); cur <- cur[-length(cur)]
}
design_check <- do.call(rbind, dr); design_check$dropped_so_far <- NA; design_check$dropped_final <- paste(dropped, collapse = ",")
write.csv(design_check, file.path(out_dir, "de", "design_check.csv"), row.names = FALSE)
if (!(dz$rank == dz$ncol && dz$df >= 1)) stop("insufficient information: even the group-only model cannot be estimated with these donors")
used_formula <- dz$f
dgl <- DGEList(counts = pbu, group = use$group)
keep <- filterByExpr(dgl, group = use$group); keep[rownames(pbu) %in% vapply(goi, sym, character(1))] <- TRUE
dgl <- dgl[keep, , keep.lib.sizes = FALSE]; dgl <- calcNormFactors(dgl)
fit <- glmQLFit(estimateDisp(dgl, dz$X), dz$X)
res_all <- list(); rows <- list()
for (g in setdiff(levels(use$group), control)) {
  co <- paste0("group", g); if (!co %in% colnames(dz$X)) next
  tt <- topTags(glmQLFTest(fit, coef = co), n = Inf, sort.by = "none")$table
  tt$gene <- rownames(tt); tt$group <- g; tt$vs_control <- control; res_all[[g]] <- tt
}
all_res <- do.call(rbind, res_all); write.csv(all_res, file.path(out_dir, "de", "pseudobulk_all_genes.csv"), row.names = FALSE)
for (g in names(res_all)) {
  tt <- res_all[[g]]
  for (gene in goi) {
    s <- sym(gene)
    if (is.na(s) || !s %in% rownames(tt)) { rows[[length(rows) + 1]] <- data.frame(gene = gene, group = g, vs_control = control, logFC = NA, PValue = NA, FDR_panel = NA, donors_group = sum(use$group == g), donors_control = sum(use$group == control), call = "gene not in dataset"); next }
    rows[[length(rows) + 1]] <- data.frame(gene = gene, group = g, vs_control = control, logFC = tt[s, "logFC"], PValue = tt[s, "PValue"], FDR_panel = NA,
      donors_group = sum(use$group == g), donors_control = sum(use$group == control), call = "")
  }
}
summ <- do.call(rbind, rows)
for (g in unique(summ$group)) { i <- summ$group == g & !is.na(summ$PValue); summ$FDR_panel[i] <- p.adjust(summ$PValue[i], "BH") }
summ$call <- ifelse(summ$call != "", summ$call, ifelse(summ$donors_group < params$min_donors_group | summ$donors_control < params$min_donors_group, "insufficient donors",
  ifelse(!is.na(summ$FDR_panel) & summ$FDR_panel < params$fdr_cut, paste0("significant (FDR < ", params$fdr_cut, ")"), "not significant")))
write.csv(summ, file.path(out_dir, "de", "genes_of_interest_summary.csv"), row.names = FALSE)

# ---- donor-level plot of the genes of interest
lc <- cpm(dgl, log = TRUE); present <- vapply(goi, sym, character(1)); present <- present[!is.na(present) & present %in% rownames(lc)]
if (length(present)) {
  long <- do.call(rbind, lapply(names(present), function(n) data.frame(gene = n, donor = colnames(lc), log_cpm = lc[present[n], ], group = use$group[match(colnames(lc), use$donor)])))
  write.csv(long, file.path(out_dir, "de", "genes_of_interest_donor_logcpm.csv"), row.names = FALSE)
  ggsave(file.path(out_dir, "de", "genes_of_interest_by_group.png"), ggplot(long, aes(group, log_cpm)) + geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.15, size = 1) + facet_wrap(~gene, scales = "free_y") + theme_bw(), width = 9, height = 6, dpi = 120)
}
# ---- sensitivity: the other counts assay, if present
agree <- NULL
other <- setdiff(intersect(c("RNA", "decontX"), Assays(obj)), assay_used)
if (length(other) == 1) {
  c2 <- LayerData(obj, assay = other, layer = "counts"); pb2 <- as.matrix(c2[, cells] %*% t(ind)); colnames(pb2) <- don; pb2 <- pb2[, use$donor, drop = FALSE]
  d2 <- DGEList(counts = pb2, group = use$group); d2 <- d2[rownames(d2) %in% rownames(dgl), , keep.lib.sizes = FALSE]; d2 <- calcNormFactors(d2)
  f2 <- glmQLFit(estimateDisp(d2, dz$X), dz$X)
  agree <- do.call(rbind, lapply(setdiff(levels(use$group), control), function(g) {
    t2 <- topTags(glmQLFTest(f2, coef = paste0("group", g)), n = Inf, sort.by = "none")$table; t1 <- res_all[[g]]
    s <- intersect(rownames(t1), rownames(t2)); data.frame(group = g, assay_main = assay_used, assay_other = other, genes = length(s), logFC_correlation = round(cor(t1[s, "logFC"], t2[s, "logFC"]), 3))
  }))
  write.csv(agree, file.path(out_dir, "de", "sensitivity_assay_agreement.csv"), row.names = FALSE)
}
write_manifest(list(population_cells = length(cells), target_population = target, donors_by_group = as.list(table(use$group)),
  model = paste(deparse(used_formula), collapse = ""), dropped_covariates = dropped, assay = assay_used, min_cells_sample = params$min_cells_sample,
  min_donors_group = params$min_donors_group, donors_excluded_low_cells = sum(!info$used), sensitivity_assay_run = !is.null(agree)))
