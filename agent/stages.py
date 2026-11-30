"""The four stages of the factory line and how each one is built from the notebooks.

The notebooks stay the single source of truth for the analysis code. A stage is a slice of
notebook cells, with (1) paths filled in from config.json, (2) a few allow-listed parameters
changed within fixed limits, and (3) a short epilogue that writes a manifest the guardrails read.
"""
import json
import re
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
NOTEBOOKS = REPO / "notebooks"
NB_STAGE1 = NOTEBOOKS / "GSE221156_islet_ND_T2D_seurat.ipynb"
NB_STAGE2 = NOTEBOOKS / "GSE221156_stage2_clustering_annotation.ipynb"
NB_STAGE3 = NOTEBOOKS / "GSE221156_stage3_endothelial_ERG_pseudobulk.ipynb"

ORDER = ["load_match", "qc_filter", "cluster_annotate", "endothelial_pseudobulk"]

DESCRIPTION = {
    "load_match": "Unpack, read GEO sample records, match libraries to donors/groups/BMI/chemistry, assign pooled-library cells, build the Seurat object, and INSPECT QC (no filtering).",
    "qc_filter": "Ambient RNA (DecontX), doublets (scDblFinder), apply the QC cut-offs, exclusion log, retention comparison.",
    "cluster_annotate": "Normalise, elbow plot, integrate across donors, cluster, UMAPs, Human Protein Atlas annotation, cell counts.",
    "endothelial_pseudobulk": "Endothelial cells, the eight genes, ERG in every cell type, donor-level pseudobulk (edgeR), interactions, sensitivity.",
}

# Parameters the agent may change. Anything else is refused. ("num", low, high) | ("choice", [...]) | ("choices", [...])
PARAMS = {
    "load_match": {
        "groups_to_keep": ("choices", ["ND", "PD", "T2D"]),
        "lean_cutoff": ("num", 18.5, 30),
        "obese_cutoff": ("num", 25, 40),
    },
    "qc_filter": {
        "min_features": ("num", 500, 3000),     # lower bounds keep the guide's warning about a universal "200 genes, <5% mito" rule
        "min_counts": ("num", 500, 5000),
        "max_mito": ("num", 10, 60),
    },
    "cluster_annotate": {
        "analysis_assay": ("choice", ["decontX", "RNA"]),
        "n_variable_genes": ("num", 1000, 5000),
        "max_pcs": ("num", 10, 50),
        "cluster_resolution": ("num", 0.05, 2),
        "min_cells_batch": ("num", 30, 500),
    },
    "endothelial_pseudobulk": {
        "analysis_assay": ("choice", ["decontX", "RNA"]),
        "min_cells_sample": ("num", 10, 50),
        "min_donors_group": ("num", 3, 10),
        "fdr_cut": ("num", 0.01, 0.1),
    },
}

# Settings that come from config.json (set by the human, never by the agent): variable name -> config key
PATH_VARS = {
    "all": {"out_dir": "out_dir"},
    "load_match": {"tar_file": "tar_file", "raw_dir": "raw_dir", "demux_file": "demux_file"},
    "cluster_annotate": {"hpa_markers_csv": "hpa_markers_csv"},
}

EPILOGUE = {
    "load_match": r'''
saveRDS(obj, file.path(out_dir, "prefilter_object.rds"))
m <- obj@meta.data
d <- unique(m[, c("donor", "group", "chemistry")])
cnt <- LayerData(obj, assay = "RNA", layer = "counts")
first_values <- head(cnt@x, 1e5)
manifest <- list(stage = "load_match", cells = ncol(obj), genes = nrow(obj),
  donors_by_group = as.list(table(d$group)),
  donors_by_chemistry_group = lapply(split(d$group, d$chemistry), function(x) as.list(table(x))),
  raw_counts_are_integers = all(first_values == round(first_values)),
  erg_in_features = "ERG" %in% rownames(obj),
  seurat = as.character(packageVersion("Seurat")))
jsonlite::write_json(manifest, file.path(out_dir, "manifest_load_match.json"), auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_load_match.txt"))
''',
    "qc_filter": r'''
manifest <- list(stage = "qc_filter", cells_before = ncol(obj), cells_after = ncol(obj_qc),
  cutoffs = list(min_features = min_features, min_counts = min_counts, max_mito = max_mito),
  original_counts_kept = "RNA" %in% Assays(obj_qc),
  ambient_assay_present = "decontX" %in% Assays(obj_qc),
  doublets_tested = any(obj$doublet_class != "not_tested"))
jsonlite::write_json(manifest, file.path(out_dir, "manifest_qc_filter.json"), auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_qc_filter.txt"))
''',
    "cluster_annotate": r'''
manifest <- list(stage = "cluster_annotate", cells = ncol(obj), clusters = length(unique(obj$seurat_clusters)),
  cell_types = as.list(table(obj$cell_type)), assay = analysis_assay, n_pcs = n_pcs)
jsonlite::write_json(manifest, file.path(out_dir, "manifest_cluster_annotate.json"), auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_cluster_annotate.txt"))
''',
    "endothelial_pseudobulk": r'''
manifest <- list(stage = "endothelial_pseudobulk", endothelial_cells = ncol(ec),
  model = paste(deparse(used_formula), collapse = ""), donors_by_group = as.list(table(pb_ec$info$group)),
  assay = analysis_assay, min_cells_sample = min_cells_sample, min_donors_group = min_donors_group)
jsonlite::write_json(manifest, file.path(out_dir, "manifest_endothelial_pseudobulk.json"), auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_endothelial_pseudobulk.txt"))
''',
}


def _code_cells(path):
    nb = json.loads(Path(path).read_text())
    return ["".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "code"]


def _index(cells, marker):
    for i, c in enumerate(cells):
        if marker in c:
            return i
    raise KeyError(f"marker not found in notebook: {marker}")


def r_literal(value):
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, (int, float)):
        return repr(value)
    if isinstance(value, str):
        return json.dumps(value)
    if isinstance(value, (list, tuple)):
        return "c(" + ", ".join(r_literal(v) for v in value) + ")"
    raise TypeError(f"cannot write {value!r} as an R value")


def set_variable(code, name, value):
    """Replace the first top-level assignment `name <- ...` (the whole line, comment included)."""
    pattern = re.compile(rf"^{re.escape(name)}\s*<-[^\n]*$", re.M)
    if not pattern.search(code):
        raise KeyError(f"variable {name} not found in the stage script")
    return pattern.sub(lambda _: f"{name} <- {r_literal(value)}", code, count=1)


def raw_script(stage):
    if stage == "load_match":
        cells = _code_cells(NB_STAGE1)
        end = _index(cells, "percent_removed(meta$chemistry)")      # last QC INSPECTION cell: nothing is filtered yet
        return "\n\n".join(cells[: end + 1])
    if stage == "qc_filter":
        cells = _code_cells(NB_STAGE1)
        start = _index(cells, 'decontx_dir <- file.path(qc_dir, "decontx")')
        header = cells[0] + "\n\n" + cells[_index(cells, "min_features <-")]
        load = 'obj <- readRDS(file.path(out_dir, "prefilter_object.rds"))'
        return "\n\n".join([header, load] + cells[start:])
    if stage == "cluster_annotate":
        return "\n\n".join(_code_cells(NB_STAGE2))
    if stage == "endothelial_pseudobulk":
        return "\n\n".join(_code_cells(NB_STAGE3))
    raise KeyError(stage)


def build_script(stage, config, params):
    code = raw_script(stage)
    for group in ("all", stage):
        for var, key in PATH_VARS.get(group, {}).items():
            if key in config and re.search(rf"^{var}\s*<-", code, re.M):
                code = set_variable(code, var, config[key])
    for name, value in params.items():
        code = set_variable(code, name, value)
    return code + "\n\n" + EPILOGUE[stage]
