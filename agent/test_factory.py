"""Offline tests: no API key, no R and no data needed. Run:  python test_factory.py"""
import json
import tempfile
from pathlib import Path

import factory_agent as fa
import guardrails as g
import stages

passed = 0


def check(name, condition):
    global passed
    assert condition, "FAILED: " + name
    passed += 1
    print("ok  ", name)


# ---- plan (R01, R02, R03, R14)
good = dict(question="Is ERG different in T2D?", groups=["ND", "T2D"], control_group="ND", primary_gene="ERG",
            primary_population="endothelial cells", covariates=["age", "bmi"], unit_of_replication="donor")
check("a complete plan is accepted", g.validate_plan(good)[0] == [])
check("a cell-level plan is refused (R02)", any("R02" in e for e in g.validate_plan({**good, "unit_of_replication": "cell"})[0]))
check("a plan without BMI is warned (R03)", any("R03" in w for w in g.validate_plan({**good, "covariates": ["age"]})[1]))
check("disease as a covariate is refused (R14)", any("R14" in e for e in g.validate_plan({**good, "covariates": ["bmi", "disease"]})[0]))
check("a plan with no gene is refused (R01)", any("R01" in e for e in g.validate_plan({**good, "primary_gene": ""})[0]))

# ---- parameters (R08, R14, R24)
check("an allowed parameter inside its range passes", g.validate_params("qc_filter", {"max_mito": 40}, "p90 mito is 48% in V3 libraries; 40% keeps most cells") == [])
check("the universal 5% mito rule is refused (R08)", any("R08" in e for e in g.validate_params("qc_filter", {"max_mito": 5}, "x" * 30)))
check("the universal 200-gene rule is refused (R08)", any("R08" in e for e in g.validate_params("qc_filter", {"min_features": 200}, "x" * 30)))
check("QC without a justification is refused (R08)", any("R08" in e for e in g.validate_params("qc_filter", {}, "")))
check("regressing out disease is refused (R14)", any("R14" in e for e in g.validate_params("cluster_annotate", {"vars_to_regress": "group"}, "x" * 20)))
check("downsampling is refused (R24)", any("R24" in e for e in g.validate_params("cluster_annotate", {"downsample": 1000}, "x" * 20)))
check("fewer than 3 donors per group is refused", g.validate_params("endothelial_pseudobulk", {"min_donors_group": 2}, "x" * 20) != [])
check("a bad choice is refused", g.validate_params("cluster_annotate", {"analysis_assay": "integrated"}, "x" * 20) != [])

# ---- order (R01, R07, R15)
state = {"plan": None, "stages": {}}
check("no plan, no data (R01)", any("R01" in e for e in g.check_prerequisites("load_match", state)))
state["plan"] = {"approved": "now"}
check("with a plan load_match may run", g.check_prerequisites("load_match", state) == [])
check("cannot filter before inspecting (R07)", any("R07" in e for e in g.check_prerequisites("qc_filter", state)))
state["stages"]["load_match"] = {"completed": False}
check("a failed stage does not unlock the next", g.check_prerequisites("qc_filter", state) != [])
state["stages"]["load_match"] = {"completed": True}
check("after a clean load_match, qc_filter may run", g.check_prerequisites("qc_filter", state) == [])
check("cannot isolate endothelial cells before annotating (R15)", any("R15" in e for e in g.check_prerequisites("endothelial_pseudobulk", state)))

# ---- scripts are built from the notebooks, with paths and parameters filled in
config = {"out_dir": "C:/results", "tar_file": "C:/x/GSE221156_RAW.tar", "raw_dir": "C:/x/raw", "demux_file": ""}
for stage in stages.ORDER:
    script = stages.build_script(stage, config, {})
    check(f"{stage}: script builds and ends with its manifest", f'manifest_{stage}.json' in script and 'out_dir <- "C:/results"' in script)
s1 = stages.build_script("load_match", config, {"groups_to_keep": ["ND", "T2D"], "lean_cutoff": 25})
check("load_match: parameters substituted", 'groups_to_keep <- c("ND", "T2D")' in s1 and 'raw_dir <- "C:/x/raw"' in s1)
check("load_match stops before any filtering", "subset(obj, subset = nFeature_RNA" not in s1 and "violins" in s1 and "decontx_dir" not in s1)
s2 = stages.build_script("qc_filter", config, {"max_mito": 40})
check("qc_filter: reads the pre-filter object and applies the cut-off", "prefilter_object.rds" in s2 and "max_mito <- 40" in s2 and "subset(obj, subset = nFeature_RNA" in s2)

# ---- post-checks
def fake_output(stage, manifest, files):
    d = Path(tempfile.mkdtemp())
    (d / f"manifest_{stage}.json").write_text(json.dumps(manifest))
    (d / f"sessionInfo_{stage}.txt").write_text("info")
    for name, text in files.items():
        (d / name).parent.mkdir(parents=True, exist_ok=True)
        (d / name).write_text(text)
    return d


def levels(findings, level):
    return [f["rule"] for f in findings if f["level"] == level]


d = fake_output("load_match", {"raw_counts_are_integers": False, "erg_in_features": True, "donors_by_group": {"ND": 17, "T2D": 2}}, {})
f = g.post_check("load_match", d, {"groups_to_keep": ["ND", "T2D"]})
check("non-integer counts fail (R05)", "R05" in levels(f, "FAIL"))
check("a group with 2 donors is warned (R04)", "R04" in levels(f, "WARN"))
d = fake_output("load_match", {"raw_counts_are_integers": True, "erg_in_features": False, "donors_by_group": {"ND": 17, "T2D": 17}}, {})
check("missing ERG fails (R06)", "R06" in levels(g.post_check("load_match", d, {"groups_to_keep": ["ND", "T2D"]}), "FAIL"))

log = "library_id,group,cells,kept,percent_kept\nA,ND,100,95,95\nB,ND,100,90,90\nC,T2D,100,60,60\nD,T2D,100,40,40\n"
d = fake_output("qc_filter", {"original_counts_kept": True, "ambient_assay_present": False, "doublets_tested": False}, {"qc/exclusion_log.csv": log})
f = g.post_check("qc_filter", d, {})
check("unequal retention between groups is warned (R10)", "R10" in levels(f, "WARN"))
check("skipped ambient and doublet steps are warned (R11)", levels(f, "WARN").count("R11") == 2)
check("a library losing over half its cells is listed (R09)", "R09" in levels(f, "WARN"))

d = fake_output("cluster_annotate", {}, {"stage2/cluster_annotation.csv": "cluster,label,markers_in_panel\n0,Endothelial,\"PLVAP,ERG\"\n",
                                         "stage2/cluster_composition.csv": "cluster,cells,percent_V2\n0,500,95\n"})
f = g.post_check("cluster_annotate", d, {})
check("naming a cluster with ERG fails (R16)", "R16" in levels(f, "FAIL"))
check("a one-chemistry cluster is warned", "R14" in levels(f, "WARN"))

summary = "gene_label,comparison,donors_PD,donors_T2D,call\nERG,groupPD,2,10,significant (FDR < 0.05)\n"
d = fake_output("endothelial_pseudobulk", {}, {"stage3/design_check.csv": "model\n", "stage3/pseudobulk_endothelial_samples.csv": "donor,cells\na,25\nb,12\n",
                                              "stage3/genes_of_interest_endothelial_summary.csv": summary})
f = g.post_check("endothelial_pseudobulk", d, {"min_cells_sample": 20, "min_donors_group": 3})
check("a donor below the cell minimum fails (R18)", "R18" in levels(f, "FAIL"))
check("significant with 2 donors fails (R20)", "R20" in levels(f, "FAIL"))
check("not-run sensitivity is reported (R23)", "R23" in levels(f, "WARN"))

# ---- tools: approval gate (R28) and data stay local (R29)
out = Path(tempfile.mkdtemp())
cfg = {"out_dir": str(out), "pipeline": "islet_gse221156"}
fa.approve = lambda prompt: False
check("an unapproved plan is not saved (R28)", "did not approve" in fa.do_plan(cfg, good) and g.load_state(out)["plan"] is None)
fa.approve = lambda prompt: True
check("an approved plan is saved", "approved" in fa.do_plan(cfg, good) and g.load_state(out)["plan"] is not None)
fa.approve = lambda prompt: False
check("an unapproved stage does not run (R28)", "did NOT approve" in fa.do_run_stage(cfg, "load_match", {}, ""))
check("a guardrail refusal comes back as text", "REFUSED" in fa.do_run_stage(cfg, "qc_filter", {"max_mito": 40}, "x" * 30))
(out / "table.csv").write_text("a,b\n1,2\n")
(out / "object.rds").write_text("binary")
check("a csv summary can be read", "a,b" in fa.do_inspect(cfg, "table.csv", 5))
check("an object cannot be read (R29)", "REFUSED" in fa.do_inspect(cfg, "object.rds", 5))
check("a path outside the results folder cannot be read (R29)", "REFUSED" in fa.do_inspect(cfg, "../../etc/passwd", 5))
check("the run log records decisions", (out / "run_log.jsonl").exists())
print(f"\nall {passed} checks passed")
