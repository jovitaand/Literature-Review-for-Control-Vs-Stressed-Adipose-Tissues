"""Guardrails of the factory, enforced in code (the agent cannot bypass them).

Rule texts live in guardrails.json (rule ids R01 to R29, taken from the 18-step guide).
"""
import csv
import json
from pathlib import Path

from stages import ORDER, PARAMS

HERE = Path(__file__).resolve().parent
RULES = json.loads((HERE / "guardrails.json").read_text())["rules"]
STATE_NAME = "factory_state.json"


def rules_for(stage):
    return [r for r in RULES if stage == "all" or r["stage"] in (stage, "all")]


# ---------- plan (R01, R02, R03)
def validate_plan(plan):
    errors, warnings = [], []
    for key in ("question", "groups", "control_group", "primary_gene", "primary_population", "covariates"):
        if not plan.get(key):
            errors.append(f"R01: the plan needs '{key}'")
    if plan.get("unit_of_replication") != "donor":
        errors.append("R02: donors, not cells, are the replicates: unit_of_replication must be 'donor'")
    if plan.get("control_group") and plan.get("groups") and plan["control_group"] not in plan["groups"]:
        errors.append("R01: control_group must be one of the groups")
    cov = [c.lower() for c in plan.get("covariates", [])]
    if "bmi" not in cov:
        warnings.append("R03: BMI is not a covariate; do not equate obesity with T2D")
    if any(c in ("disease", "group", "t2d", "diabetes") for c in cov):
        errors.append("R14: disease status is the variable being tested; it cannot also be a covariate to remove")
    return errors, warnings


# ---------- parameters (R08, R14, R24)
def validate_params(stage, params, justification):
    errors = []
    allowed = PARAMS[stage]
    for name, value in params.items():
        if name not in allowed:
            errors.append(f"R14/R24: '{name}' cannot be changed. Allowed for {stage}: {sorted(allowed)}")
            continue
        spec = allowed[name]
        if spec[0] == "num":
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                errors.append(f"{name} must be a number")
            elif not spec[1] <= value <= spec[2]:
                errors.append(f"R08: {name}={value} is outside the allowed range {spec[1]} to {spec[2]}")
        elif spec[0] == "choice":
            if value not in spec[1]:
                errors.append(f"{name} must be one of {spec[1]}")
        elif spec[0] == "choices":
            if not isinstance(value, list) or not value or any(v not in spec[1] for v in value):
                errors.append(f"{name} must be a non-empty list drawn from {spec[1]}")
    if stage == "qc_filter" and len((justification or "").strip()) < 20:
        errors.append("R08: QC cut-offs need a written justification (at least 20 characters) that refers to the inspected tables")
    if stage != "qc_filter" and params and len((justification or "").strip()) < 15:
        errors.append("a justification (at least 15 characters) is needed whenever a default parameter is changed")
    return errors


# ---------- order and state (R01, R07, R15, R28)
def load_state(out_dir):
    path = Path(out_dir) / STATE_NAME
    return json.loads(path.read_text()) if path.exists() else {"plan": None, "stages": {}}


def save_state(out_dir, state):
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    (Path(out_dir) / STATE_NAME).write_text(json.dumps(state, indent=2))


def check_prerequisites(stage, state):
    errors = []
    if stage == "load_match" and not state.get("plan"):
        errors.append("R01: write and approve the analysis plan (plan_analysis) before any data are touched")
    position = ORDER.index(stage)
    if position > 0:
        previous = ORDER[position - 1]
        done = state["stages"].get(previous)
        if not done or not done.get("completed"):
            reason = {"qc_filter": "R07: inspect per-library QC (load_match) before filtering",
                      "endothelial_pseudobulk": "R15: annotate the whole dataset (cluster_annotate) before isolating endothelial cells"}.get(stage, "run stages in order")
            errors.append(f"{reason}. '{previous}' has not completed cleanly.")
    return errors


# ---------- after a stage (R04 to R06, R09 to R11, R16, R18, R20, R21)
def _read_csv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _find(out_dir, *candidates):
    for c in candidates:
        p = Path(out_dir) / c
        if p.exists():
            return p
    return None


def post_check(stage, out_dir, params):
    out = Path(out_dir)
    findings = []

    def add(level, rule, message):
        findings.append({"level": level, "rule": rule, "message": message})

    manifest_path = out / f"manifest_{stage}.json"
    if not manifest_path.exists():
        add("FAIL", "R25", f"manifest_{stage}.json was not written: the stage did not finish")
        return findings
    manifest = json.loads(manifest_path.read_text())
    if not (out / f"sessionInfo_{stage}.txt").exists():
        add("FAIL", "R25", "session information was not saved")

    if stage == "load_match":
        if not manifest.get("raw_counts_are_integers"):
            add("FAIL", "R05", "the counts are not whole numbers: this is not a raw count matrix")
        if not manifest.get("erg_in_features"):
            add("FAIL", "R06", "ERG is not in the original feature list")
        kept = params.get("groups_to_keep", ["ND", "PD", "T2D"])
        donors = manifest.get("donors_by_group", {})
        for g in kept:
            n = donors.get(g, 0)
            if n < 3:
                add("WARN", "R04", f"group {g} has {n} donors in the object (fewer than 3): no group test is possible for it")
        add("INFO", "R07", "QC distributions and the cut-off comparison were produced but nothing was filtered")

    if stage == "qc_filter":
        if not manifest.get("original_counts_kept"):
            add("FAIL", "R05", "the original counts assay is missing after filtering")
        if not manifest.get("ambient_assay_present"):
            add("WARN", "R11", "ambient RNA was NOT corrected (celda missing or step skipped)")
        if not manifest.get("doublets_tested"):
            add("WARN", "R11", "doublets were NOT detected (scDblFinder missing or step skipped)")
        log = _find(out, "qc/exclusion_log.csv")
        if not log:
            add("FAIL", "R09", "exclusion log is missing")
        else:
            rows = _read_csv(log)
            by_group = {}
            for r in rows:
                g = by_group.setdefault(r["group"], [0, 0])
                g[0] += float(r["kept"]); g[1] += float(r["cells"])
            rates = {g: 100 * k / c for g, (k, c) in by_group.items() if c > 0}
            if rates and max(rates.values()) - min(rates.values()) > 10:
                add("WARN", "R10", "retention differs by more than 10 percentage points between groups " + str({g: round(v, 1) for g, v in rates.items()}) + ": QC may be creating the difference")
            low = [r["library_id"] for r in rows if float(r["percent_kept"]) < 50]
            if low:
                add("WARN", "R09", "libraries that lose more than half their cells: " + ", ".join(sorted(set(low))))

    if stage == "cluster_annotate":
        annotation = _find(out, "stage2/cluster_annotation.csv")
        if not annotation:
            add("FAIL", "R16", "cluster annotation table is missing")
        else:
            rows = _read_csv(annotation)
            if any("ERG" in (r.get("markers_in_panel") or "").split(",") for r in rows):
                add("FAIL", "R16", "ERG was used to name a cluster")
            n_un = sum(r["label"] == "Unassigned" for r in rows)
            if n_un:
                add("INFO", "R17", f"{n_un} cluster(s) left Unassigned for review")
        composition = _find(out, "stage2/cluster_composition.csv")
        if composition:
            odd = [r["cluster"] for r in _read_csv(composition) if float(r["cells"]) > 200 and (float(r["percent_V2"]) > 90 or float(r["percent_V2"]) < 10)]
            if odd:
                add("WARN", "R14", "clusters made almost entirely of one chemistry (check integration): " + ", ".join(odd))

    if stage == "endothelial_pseudobulk":
        if not _find(out, "stage3/design_check.csv"):
            add("FAIL", "R21", "the design check (rank and residual degrees of freedom) is missing")
        samples = _find(out, "stage3/pseudobulk_endothelial_samples.csv")
        floor = params.get("min_cells_sample", 20)
        if samples and any(float(r["cells"]) < floor for r in _read_csv(samples)):
            add("FAIL", "R18", f"a donor with fewer than {floor} endothelial cells was used")
        if floor < 20:
            add("WARN", "R18", f"min_cells_sample={floor} is below the planning heuristic of 20 to 30")
        summary = _find(out, "stage3/genes_of_interest_endothelial_summary.csv")
        if not summary:
            add("FAIL", "R20", "the genes-of-interest summary is missing")
        else:
            floor_d = params.get("min_donors_group", 3)
            for r in _read_csv(summary):
                n = {"groupPD": r["donors_PD"], "groupT2D": r["donors_T2D"]}.get(r["comparison"])
                if n is not None and float(n) < floor_d and r["call"].startswith("significant"):
                    add("FAIL", "R20", f"{r['gene_label']} {r['comparison']} is called significant with only {n} donors")
        add("WARN", "R23", "leave-one-donor-out, QC-threshold and cell-number sensitivity were not run; say so in the report")
    return findings


FINAL_OUTPUTS = [
    ("Dataset audit", ["manifest_load_match.json", "donor_table_BMI.csv"]),
    ("Metadata table", ["donor_table_BMI.csv", "stage2/sample_table.csv"]),
    ("QC report", ["qc/exclusion_log.csv", "qc/violin_per_donor.png"]),
    ("Annotated object", ["GSE221156_annotated.rds"]),
    ("Coverage table", ["stage3/pseudobulk_endothelial_samples.csv"]),
    ("ERG expression figure", ["stage3/ERG_percent_endothelial_by_donor.png", "stage3/ERG_percent_by_cell_type.png"]),
    ("Differential-expression tables", ["stage3/pseudobulk_endothelial_combined_allgenes.csv", "stage3/genes_of_interest_endothelial_summary.csv"]),
    ("Composition results (descriptive only)", ["stage2/cell_counts_by_donor.csv"]),
    ("Pathway results", []),
    ("Sensitivity report (partial)", ["stage3/agreement_V2_V3_combined_T2D.csv"]),
    ("Reproducibility record", ["sessionInfo_load_match.txt", "factory_state.json", "run_log.jsonl"]),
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
