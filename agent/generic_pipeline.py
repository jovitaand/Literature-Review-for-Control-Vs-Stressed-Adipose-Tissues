"""The dataset-agnostic factory line: any GEO single-cell RNA-seq series, described by a human-approved profile.

Same interface as the islet pipeline (stages.py + guardrails.py): ORDER, PARAMS, DESCRIPTION, build_script, validate_plan,
validate_params, check_prerequisites, post_check, final_checklist, rules_for, RULES, load_state, save_state.
Stage code lives in r_templates/*.R and reads profile.json (written only after a human approves it).
"""
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEMPLATES = HERE / "r_templates"
RULES = json.loads((HERE / "guardrails_generic.json").read_text())["rules"]
STATE_NAME = "factory_state.json"

ORDER = ["load_data", "qc_filter", "cluster_annotate", "pseudobulk_de"]
TEMPLATE = {"load_data": "01_load_data.R", "qc_filter": "02_qc_filter.R", "cluster_annotate": "03_cluster_annotate.R", "pseudobulk_de": "04_pseudobulk_de.R"}
RULE_STAGE = {"load_data": "load_match", "qc_filter": "qc_filter", "cluster_annotate": "cluster_annotate", "pseudobulk_de": "endothelial_pseudobulk"}
DESCRIPTION = {
    "load_data": "Read every library in the approved sample sheet, attach donor/group/batch/covariates, check raw counts and genes of interest, INSPECT QC (nothing is filtered).",
    "qc_filter": "Per-library ambient RNA and doublets (if the packages are installed), apply the QC cut-offs, exclusion log, retention comparison.",
    "cluster_annotate": "Normalise, elbow plot, integrate across donors or batches (never across disease groups), cluster, UMAPs, annotate from the marker panels, cell counts.",
    "pseudobulk_de": "Primary-gene positivity per cell type, donor-level pseudobulk of the target population (edgeR), genes of interest, design check, sensitivity.",
}
DEFAULTS = {
    "load_data": {},
    "qc_filter": {"min_features": 500, "min_counts": 1000, "max_mito": 20, "run_ambient": True, "run_doublets": True},
    "cluster_annotate": {"analysis_assay": "RNA", "n_variable_genes": 2000, "max_pcs": 30, "cluster_resolution": 0.5, "min_cells_batch": 50,
                         "integration_by": "donor", "min_score": 0.25, "min_margin": 0.25},
    "pseudobulk_de": {"analysis_assay": "RNA", "min_cells_sample": 20, "min_donors_group": 3, "fdr_cut": 0.05},
}
# ("num", low, high) | ("choice", [...]); a disease column is never an option for integration (R14) and there is no downsampling parameter (R24)
PARAMS = {
    "load_data": {},
    "qc_filter": {"min_features": ("num", 100, 3000), "min_counts": ("num", 200, 5000), "max_mito": ("num", 2, 60),
                  "run_ambient": ("choice", [True, False]), "run_doublets": ("choice", [True, False])},
    "cluster_annotate": {"analysis_assay": ("choice", ["RNA", "decontX"]), "n_variable_genes": ("num", 1000, 5000), "max_pcs": ("num", 10, 50),
                         "cluster_resolution": ("num", 0.05, 2), "min_cells_batch": ("num", 30, 500),
                         "integration_by": ("choice", ["donor", "batch", "none"]), "min_score": ("num", 0.1, 1.0), "min_margin": ("num", 0.1, 1.0)},
    "pseudobulk_de": {"analysis_assay": ("choice", ["RNA", "decontX"]), "min_cells_sample": ("num", 10, 50), "min_donors_group": ("num", 3, 10), "fdr_cut": ("num", 0.01, 0.1)},
}
FORMATS = ["10x_mtx", "10x_h5", "counts_table", "seurat_rds"]
SPECIES_MITO = {"human": "^MT-", "mouse": "^mt-"}


def rules_for(stage):
    key = RULE_STAGE.get(stage, stage)
    return [r for r in RULES if stage == "all" or r["stage"] in (key, stage, "all")]


# ---------------------------------------------------------------- state
def load_state(out_dir):
    path = Path(out_dir) / STATE_NAME
    return json.loads(path.read_text()) if path.exists() else {"plan": None, "profile": None, "stages": {}}


def save_state(out_dir, state):
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    (Path(out_dir) / STATE_NAME).write_text(json.dumps(state, indent=2))


def file_sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------- plan and profile
def validate_plan(plan):
    errors, warnings = [], []
    for key in ("question", "groups", "control_group", "genes_of_interest", "target_population", "covariates"):
        if not plan.get(key):
            errors.append(f"R01: the plan needs '{key}'")
    if plan.get("unit_of_replication") != "donor":
        errors.append("R02: donors, not cells, are the replicates: unit_of_replication must be 'donor'")
    if plan.get("control_group") and plan.get("groups"):
        if plan["control_group"] not in plan["groups"]:
            errors.append("R01: control_group must be one of the groups")
        if len(plan["groups"]) < 2:
            errors.append("R04: at least two groups are needed to compare")
    cov = [c.lower() for c in plan.get("covariates", [])]
    if any(c in ("disease", "group", "condition", "treatment", "status") for c in cov):
        errors.append("R14: the group being tested cannot also be a covariate to remove")
    if "batch" not in cov:
        warnings.append("R03: batch is not a covariate; if libraries come from more than one batch or chemistry, list it")
    return errors, warnings


def validate_profile(profile, out_dir, plan):
    """Checks on the profile and the sample sheet. Returns (errors, warnings)."""
    errors, warnings = [], []
    for key in ("accession", "species", "input", "control_group", "groups", "genes_of_interest", "primary_gene", "target_population", "covariates"):
        if profile.get(key) in (None, "", []):
            errors.append(f"profile needs '{key}'")
    if errors:
        return errors, warnings
    inp = profile["input"]
    if inp.get("format") not in FORMATS:
        errors.append(f"input.format must be one of {FORMATS} (h5ad and single combined matrices must be converted first)")
    if not inp.get("raw_dir"):
        errors.append("input.raw_dir (folder with the downloaded files) is needed")
    if inp.get("format") == "seurat_rds" and not (inp.get("object_file") and inp.get("object_sample_column")):
        errors.append("seurat_rds input needs input.object_file and input.object_sample_column")
    if not profile.get("mito_pattern"):
        mp = SPECIES_MITO.get(str(profile["species"]).lower())
        if mp:
            profile["mito_pattern"] = mp
        else:
            errors.append("species is not human or mouse: give mito_pattern (a regular expression for mitochondrial genes)")
    if plan:
        for key in ("groups", "control_group", "covariates"):
            if profile.get(key) != plan.get(key):
                errors.append(f"R01: profile.{key} differs from the approved plan; change the plan first")
        if sorted(profile.get("genes_of_interest", [])) != sorted(plan.get("genes_of_interest", [])):
            errors.append("R01: profile.genes_of_interest differs from the approved plan")
    else:
        errors.append("R01: write and approve the analysis plan before the profile")
    sheet_path = Path(out_dir) / "sample_sheet.csv"
    if not sheet_path.exists():
        errors.append("sample_sheet.csv is missing: run build_sample_sheet first (or write it by hand)")
        return errors, warnings
    rows = list(csv.DictReader(open(sheet_path, newline="", encoding="utf-8")))
    need = {"library_id", "file_prefix", "donor", "group"} | {c for c in profile["covariates"] if c not in ("batch",)}
    missing = need - set(rows[0].keys()) if rows else need
    if missing:
        errors.append("sample_sheet.csv lacks columns: " + ", ".join(sorted(missing)))
        return errors, warnings
    if any(any(sep in r["donor"] for sep in ("/", ";", "|")) for r in rows) and not profile.get("demux_csv"):
        errors.append("R02: a library holds several donors (a '/' in the donor column). Cells cannot be assigned to donors without demux_csv (columns library_id, barcode, donor)")
    groups_found = {r["group"] for r in rows}
    if profile["control_group"] not in groups_found:
        errors.append(f"control group '{profile['control_group']}' has no library in the sample sheet (found: {sorted(groups_found)})")
    for g in profile["groups"]:
        n = len({r["donor"] for r in rows if r["group"] == g})
        if n < 3:
            warnings.append(f"R04: group {g} has {n} donors (fewer than 3): no group test is possible for it")
    ndon = len({r["donor"] for r in rows}); nlib = len(rows)
    if ndon == nlib:
        warnings.append("R02: every library has its own donor value. If the sheet had no donor column, check that no person gave two libraries")
    for c in profile["covariates"]:
        if c in rows[0]:
            miss = sum(r[c] in ("", "NA") for r in rows)
            if miss:
                warnings.append(f"covariate {c} is missing for {miss} libraries; it will be dropped from the model if any donor lacks it")
    # a covariate that is the same as the group can never be estimated together with it
    for c in profile["covariates"]:
        if c in rows[0] and len({(r["group"], r[c]) for r in rows}) == len({r["group"] for r in rows}) and len({r[c] for r in rows}) > 1:
            warnings.append(f"covariate {c} is completely tied to group: it cannot be separated from the group effect")
    return errors, warnings


# ---------------------------------------------------------------- parameters and order
def validate_params(stage, params, justification):
    errors = []
    allowed = PARAMS[stage]
    for name, value in params.items():
        if name not in allowed:
            errors.append(f"R14/R24: '{name}' cannot be changed. Allowed for {stage}: {sorted(allowed) or 'none'}")
            continue
        spec = allowed[name]
        if spec[0] == "num":
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                errors.append(f"{name} must be a number")
            elif not spec[1] <= value <= spec[2]:
                errors.append(f"R08: {name}={value} is outside the allowed range {spec[1]} to {spec[2]}")
        elif spec[0] == "choice" and value not in spec[1]:
            errors.append(f"{name} must be one of {spec[1]}")
    if stage == "qc_filter" and len((justification or "").strip()) < 20:
        errors.append("R08: QC cut-offs need a written justification (at least 20 characters) that refers to qc/per_library_summary.csv and qc/cutoff_comparison.csv")
    if stage != "qc_filter" and params and len((justification or "").strip()) < 15:
        errors.append("a justification (at least 15 characters) is needed whenever a default parameter is changed")
    return errors


def check_prerequisites(stage, state):
    errors = []
    if stage == "load_data":
        if not state.get("plan"):
            errors.append("R01: write and approve the analysis plan (plan_analysis) before any data are touched")
        if not state.get("profile"):
            errors.append("R01: write and approve the dataset profile (propose_profile) first")
    else:
        previous = ORDER[ORDER.index(stage) - 1]
        done = state["stages"].get(previous)
        if not done or not done.get("completed"):
            reason = {"qc_filter": "R07: inspect per-library QC (load_data) before filtering",
                      "pseudobulk_de": "R15: annotate the whole dataset (cluster_annotate) before isolating the target population"}.get(stage, "run stages in order")
            errors.append(f"{reason}. '{previous}' has not completed cleanly.")
    if state.get("profile") and state["profile"].get("sha256") and state.get("profile_path"):
        pass
    return errors


def profile_changed(out_dir, state):
    p = Path(out_dir) / "profile.json"
    return bool(state.get("profile")) and (not p.exists() or file_sha(p) != state["profile"].get("sha256"))


# ---------------------------------------------------------------- build the R script
def _prelude(out_dir, stage, params):
    return (f'out_dir <- {json.dumps(str(out_dir))}\nstage <- {json.dumps(stage)}\n'
            f'params <- jsonlite::fromJSON({json.dumps(json.dumps(params))})\n')


def build_script(stage, config, params):
    merged = {**DEFAULTS[stage], **params}
    return (_prelude(config["out_dir"], stage, merged) + (TEMPLATES / "00_prelude.R").read_text() + "\n" + (TEMPLATES / TEMPLATE[stage]).read_text())


# ---------------------------------------------------------------- after a stage
def _read_csv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def post_check(stage, out_dir, params):
    out = Path(out_dir)
    findings = []

    def add(level, rule, message):
        findings.append({"level": level, "rule": rule, "message": message})

    mpath = out / f"manifest_{stage}.json"
    if not mpath.exists():
        add("FAIL", "R25", f"manifest_{stage}.json was not written: the stage did not finish")
        return findings
    m = json.loads(mpath.read_text())
    if not (out / f"sessionInfo_{stage}.txt").exists():
        add("FAIL", "R25", "session information was not saved")
    prof = json.loads((out / "profile.json").read_text())
    merged = {**DEFAULTS[stage], **params}

    if stage == "load_data":
        if not m.get("raw_counts_are_integers"):
            add("FAIL", "R05", "the counts are not whole numbers: this is not a raw count matrix (normalised or corrected values cannot be used)")
        missing = m.get("genes_of_interest_missing") or []
        if prof["primary_gene"] in missing or prof["primary_gene"].lower() in [x.lower() for x in missing]:
            add("FAIL", "R06", f"the primary gene {prof['primary_gene']} is not in the feature list (check the species and the symbol)")
        elif missing:
            add("WARN", "R06", "genes of interest not found: " + ", ".join(missing))
        for g in prof["groups"]:
            n = (m.get("donors_by_group") or {}).get(g, 0)
            if n < 3:
                add("WARN", "R04", f"group {g} has {n} donors in the object (fewer than 3): no group test is possible for it")
        if m.get("demux_cells_without_donor"):
            add("WARN", "R02", f"{m['demux_cells_without_donor']} cells had no donor in the demux table and were removed")
        add("INFO", "R07", "QC tables (qc/per_library_summary.csv, qc/cutoff_comparison.csv) were produced; nothing was filtered")

    if stage == "qc_filter":
        if not m.get("original_counts_kept"):
            add("FAIL", "R05", "the original counts assay is missing after filtering")
        if not m.get("ambient_assay_present"):
            add("WARN", "R11", "ambient RNA was NOT corrected (celda missing, step switched off, or small libraries)")
        if not m.get("doublets_tested"):
            add("WARN", "R11", "doublets were NOT detected (scDblFinder missing, step switched off, or small libraries)")
        log = out / "qc" / "exclusion_log.csv"
        if not log.exists():
            add("FAIL", "R09", "exclusion log is missing")
        else:
            rows = _read_csv(log)
            by_group = {}
            for r in rows:
                g = by_group.setdefault(r["group"], [0.0, 0.0])
                g[0] += float(r["kept"]); g[1] += float(r["cells"])
            rates = {g: 100 * k / c for g, (k, c) in by_group.items() if c > 0}
            if rates and max(rates.values()) - min(rates.values()) > 10:
                add("WARN", "R10", "retention differs by more than 10 percentage points between groups " + str({g: round(v, 1) for g, v in rates.items()}) + ": QC may be creating the difference")
            low = sorted({r["library_id"] for r in rows if float(r["percent_kept"]) < 50})
            if low:
                add("WARN", "R09", "libraries that lose more than half their cells: " + ", ".join(low))

    if stage == "cluster_annotate":
        ann = out / "cluster" / "cluster_annotation.csv"
        if not ann.exists():
            add("FAIL", "R16", "cluster annotation table is missing")
        else:
            rows = _read_csv(ann)
            banned = {g.lower() for g in [prof["primary_gene"]] + list(prof["genes_of_interest"])}
            if any(banned & {x.lower() for x in (r.get("markers_in_panel") or "").split(",")} for r in rows):
                add("FAIL", "R16", "the primary gene or a gene of interest was used to name a cluster")
            n_un = sum(r["label"] == "Unassigned" for r in rows)
            if not m.get("annotation_available"):
                add("WARN", "R17", "no marker panels were usable: every cluster is Unassigned. Supply marker_panels_csv (columns cell_type, gene; 2 or more genes per type), or use cluster_markers_top10.csv to name clusters by hand")
            elif n_un:
                add("INFO", "R17", f"{n_un} cluster(s) left Unassigned for review")
        comp = out / "cluster" / "cluster_composition.csv"
        if comp.exists():
            rows = _read_csv(comp)
            donor_odd = [r["cluster"] for r in rows if float(r["cells"]) > 200 and float(r["percent_top_donor"]) > 90]
            if donor_odd:
                add("WARN", "R14", "clusters made almost entirely of one donor (check integration): " + ", ".join(donor_odd))
            if m.get("batch_check_valid"):
                batch_odd = [r["cluster"] for r in rows if float(r["cells"]) > 200 and float(r["percent_top_batch"]) > 90]
                if batch_odd:
                    add("WARN", "R14", "clusters made almost entirely of one batch (check integration): " + ", ".join(batch_odd))
        if not m.get("integrated") and m.get("integration_by") != "none":
            add("WARN", "R14", "integration did not run or failed: clusters may reflect donors or batches")

    if stage == "pseudobulk_de":
        if not (out / "de" / "design_check.csv").exists():
            add("FAIL", "R21", "the design check (rank and residual degrees of freedom) is missing")
        elif m.get("dropped_covariates"):
            add("WARN", "R21", "covariates dropped because they could not be estimated: " + ", ".join(m["dropped_covariates"]) + ". Remaining confounding must be reported")
        samples = out / "de" / "pseudobulk_samples.csv"
        floor = merged["min_cells_sample"]
        if samples.exists():
            used = [r for r in _read_csv(samples) if r["used"] == "TRUE"]
            if any(float(r["cells"]) < floor for r in used):
                add("FAIL", "R18", f"a donor with fewer than {floor} cells of the target population was used")
        if floor < 20:
            add("WARN", "R18", f"min_cells_sample={floor} is below the planning heuristic of 20 to 30")
        summary = out / "de" / "genes_of_interest_summary.csv"
        if not summary.exists():
            add("FAIL", "R20", "the genes-of-interest summary is missing")
        else:
            floor_d = merged["min_donors_group"]
            for r in _read_csv(summary):
                n = min(float(r["donors_group"]), float(r["donors_control"]))
                if n < floor_d and r["call"].startswith("significant"):
                    add("FAIL", "R20", f"{r['gene']} {r['group']} vs {r['vs_control']} is called significant with only {n:g} donors in one arm")
        if not m.get("sensitivity_assay_run"):
            add("INFO", "R23", "assay sensitivity was not run (only one counts assay exists)")
        add("WARN", "R23", "leave-one-donor-out, QC-threshold and cell-number sensitivity were not run; say so in the report")
    return findings


FINAL_OUTPUTS = [
    ("Dataset audit", ["manifest_load_data.json", "sample_sheet.csv", "profile.json"]),
    ("Metadata table", ["donor_table.csv"]),
    ("QC report", ["qc/exclusion_log.csv", "qc/violin_per_library.png"]),
    ("Annotated object", ["annotated_object.rds", "cluster/cluster_annotation.csv"]),
    ("Coverage table", ["de/pseudobulk_samples.csv"]),
    ("Primary-gene figure", ["de/primary_gene_positivity_by_cell_type.png"]),
    ("Differential-expression tables", ["de/pseudobulk_all_genes.csv", "de/genes_of_interest_summary.csv", "de/design_check.csv"]),
    ("Composition results (descriptive only)", ["cluster/cell_counts_by_donor.csv"]),
    ("Pathway results", []),
    ("Sensitivity report (partial)", ["de/sensitivity_assay_agreement.csv"]),
    ("Reproducibility record", ["sessionInfo_load_data.txt", "factory_state.json", "run_log.jsonl"]),
]


def final_checklist(out_dir):
    lines = []
    for name, files in FINAL_OUTPUTS:
        if not files:
            lines.append(f"[not implemented] {name}")
            continue
        missing = [f for f in files if not (Path(out_dir) / f).exists()]
        lines.append(f"[{'ok' if not missing else 'MISSING: ' + ', '.join(missing)}] {name}")
    return "\n".join(lines)
