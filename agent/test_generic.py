"""Offline checks for the generic pipeline (no R, no network, no API key). Run: python test_generic.py"""
import csv
import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import factory_agent as fa
import generic_pipeline as gp
import geo_discover as gd

fails = []


def check(name, cond):
    print(("ok   " if cond else "FAIL ") + name)
    if not cond:
        fails.append(name)


SERIES = "^SERIES = GSE1\n!Series_title = t\n!Series_type = Expression profiling by high throughput sequencing\n!Series_summary = single-cell RNA-seq\n"
ARRAY = "^SERIES = GSE2\n!Series_title = chip\n!Series_type = Expression profiling by array\n"


def samples(n, files="x_matrix.mtx.gz"):
    out = ""
    for i in range(n):
        out += (f"^SAMPLE = GSM{i+1}\n!Sample_title = s{i+1}\n!Sample_organism_ch1 = Homo sapiens\n!Sample_library_strategy = RNA-Seq\n"
                f"!Sample_library_source = transcriptomic single cell\n!Sample_characteristics_ch1 = disease: {'case' if i % 2 else 'ctrl'}\n"
                f"!Sample_characteristics_ch1 = donor: D{i // 1}\n!Sample_characteristics_ch1 = age: {30 + i} years\n!Sample_supplementary_file_1 = ftp://x/GSM{i+1}_{files}\n")
    return out


out = Path(tempfile.mkdtemp())
cfg = {"pipeline": "generic", "out_dir": str(out), "raw_dir": str(out / "raw")}
fa.approve = lambda prompt: True

# ---- discovery
text = fa.do_discover(cfg, "GSE1", lambda url: SERIES if "targ=self" in url else samples(6))
check("discovery reads organism and suggests the 10x format", "Homo sapiens" in text and "10x_mtx" in text)
check("discovery writes the draft table", (out / "geo_sample_draft.csv").exists())
check("a bad accession is refused", "REFUSED" in fa.do_discover(cfg, "../etc", lambda u: ""))
check("a microarray record is called unsupported", "supported by the factory: False" in gd.discover("GSE2", out / "arr", lambda url: ARRAY if "targ=self" in url else samples(3).replace("RNA-Seq", "").replace("transcriptomic single cell", "")))
check("h5ad is flagged for conversion", "convert" in gd.discover("GSE3", out / "h5", lambda url: SERIES if "targ=self" in url else samples(3, "x.h5ad")))
check("a network error is reported, not raised", "could not read" in fa.do_discover(cfg, "GSE1", lambda u: (_ for _ in ()).throw(OSError("offline"))))

# ---- sample sheet
err, summary = gd.build_sample_sheet(out, {"group": "disease", "donor": "donor", "covariates": {"age": "age"}, "group_recode": {"case": "treated"}})
check("sample sheet is built with donors per group", not err and "treated=3" in summary and "ctrl=3" in summary)
rows = list(csv.DictReader(open(out / "sample_sheet.csv")))
check("a numeric covariate is stored as a number", rows[0]["age"] == "30.0")
check("an unknown group column is refused", gd.build_sample_sheet(out, {"group": "nope"})[0])
err2, summary2 = gd.build_sample_sheet(out, {"group": "disease"})
check("no donor column gives an R02 warning", "R02" in summary2)

# ---- plan and profile
plan = dict(question="q", groups=["ctrl", "treated"], control_group="ctrl", genes_of_interest=["ERG"], target_population=["Endo"], covariates=["age", "batch"], unit_of_replication="donor")
gd.build_sample_sheet(out, {"group": "disease", "donor": "donor", "covariates": {"age": "age"}, "group_recode": {"case": "treated"}})
check("a plan with the group as covariate is refused (R14)", gp.validate_plan({**plan, "covariates": ["disease"]})[0])
check("cells as replicates are refused (R02)", gp.validate_plan({**plan, "unit_of_replication": "cell"})[0])
check("a plan is approved and saved", "approved" in fa.do_plan(cfg, plan) and gp.load_state(out)["plan"])
prof = dict(accession="GSE1", species="human", input={"format": "10x_mtx"}, groups=["ctrl", "treated"], control_group="ctrl",
            genes_of_interest=["ERG"], primary_gene="ERG", target_population=["Endo"], covariates=["age", "batch"])
check("a stage cannot run before the profile is approved (R01)", "profile" in fa.do_run_stage(cfg, "load_data", {}, ""))
check("a profile that differs from the plan is refused", "differs" in fa.do_profile(cfg, {**prof, "control_group": "treated"}))
check("an unsupported format is refused", "input.format" in fa.do_profile(cfg, {**prof, "input": {"format": "h5ad"}}))
check("a species without a mito pattern is refused", "mito_pattern" in fa.do_profile(cfg, {**prof, "species": "zebrafish"}))
check("the agent cannot choose paths (raw_dir comes from config)", "approved" in fa.do_profile(cfg, {**prof, "input": {"format": "10x_mtx", "raw_dir": "/etc"}}) and json.loads((out / "profile.json").read_text())["input"]["raw_dir"] == str(out / "raw"))
check("the mito pattern is filled from the species", json.loads((out / "profile.json").read_text())["mito_pattern"] == "^MT-")
state = gp.load_state(out)
check("profile hash recorded", state["profile"]["sha256"] == gp.file_sha(out / "profile.json"))
(out / "profile.json").write_text((out / "profile.json").read_text().replace("ERG", "XYZ"))
check("a profile edited after approval blocks the stage", "changed after it was approved" in fa.do_run_stage(cfg, "load_data", {}, ""))

# pooled libraries
pooled = out / "pooled"; pooled.mkdir()
(pooled / "sample_sheet.csv").write_text("library_id,file_prefix,donor,group,age\nL1,L1,D1/D2,ctrl,30\nL2,L2,D3,treated,31\n")
e, _ = gp.validate_profile({**prof, "input": {"format": "10x_mtx", "raw_dir": "x"}, "mito_pattern": "^MT-"}, pooled, plan)
check("a pooled library without a demux table is refused (R02)", any("R02" in x for x in e))

# ---- parameters and order
check("QC needs a justification (R08)", gp.validate_params("qc_filter", {"max_mito": 20}, ""))
check("QC cut-off outside the bounds is refused", gp.validate_params("qc_filter", {"max_mito": 90}, "x" * 30))
check("integration by group is not offered (R14)", gp.validate_params("cluster_annotate", {"integration_by": "group"}, "x" * 30))
check("downsampling cannot be requested (R24)", gp.validate_params("cluster_annotate", {"downsample": 100}, "x" * 30))
check("a stage cannot be skipped", gp.check_prerequisites("pseudobulk_de", {"stages": {}}))

# ---- post checks on made-up manifests
res = Path(tempfile.mkdtemp()); (res / "profile.json").write_text(json.dumps({**prof, "mito_pattern": "^MT-"}))
(res / "manifest_load_data.json").write_text(json.dumps({"raw_counts_are_integers": False, "genes_of_interest_missing": ["ERG"], "donors_by_group": {"ctrl": 2, "treated": 5}}))
(res / "sessionInfo_load_data.txt").write_text("x")
f = gp.post_check("load_data", res, {})
check("normalised counts fail (R05)", any(x["rule"] == "R05" and x["level"] == "FAIL" for x in f))
check("a missing primary gene fails (R06)", any(x["rule"] == "R06" and x["level"] == "FAIL" for x in f))
check("a group with 2 donors warns (R04)", any(x["rule"] == "R04" for x in f))
(res / "cluster").mkdir()
(res / "manifest_cluster_annotate.json").write_text(json.dumps({"annotation_available": True, "integrated": True, "integration_by": "donor", "batch_check_valid": True}))
(res / "sessionInfo_cluster_annotate.txt").write_text("x")
(res / "cluster" / "cluster_annotation.csv").write_text("cluster,label,score,margin,markers_in_panel,cells\n0,Endo,1,1,\"Pecam1,erg\",100\n")
(res / "cluster" / "cluster_composition.csv").write_text("cluster,cells,top_donor,percent_top_donor,top_batch,percent_top_batch\n0,300,D1,95,b1,50\n")
f = gp.post_check("cluster_annotate", res, {})
check("naming a cluster with the gene tested fails (R16)", any(x["rule"] == "R16" and x["level"] == "FAIL" for x in f))
check("a one-donor cluster warns", any("one donor" in x["message"] for x in f))
(res / "de").mkdir()
(res / "manifest_pseudobulk_de.json").write_text(json.dumps({"dropped_covariates": ["age"]}))
(res / "sessionInfo_pseudobulk_de.txt").write_text("x")
(res / "de" / "design_check.csv").write_text("covariates\nx\n")
(res / "de" / "pseudobulk_samples.csv").write_text("donor,group,cells,used\nD1,ctrl,5,TRUE\n")
(res / "de" / "genes_of_interest_summary.csv").write_text("gene,group,vs_control,logFC,PValue,FDR_panel,donors_group,donors_control,call\nERG,treated,ctrl,1,0.001,0.001,2,5,significant (FDR < 0.05)\n")
f = gp.post_check("pseudobulk_de", res, {})
check("a donor below the cell minimum fails (R18)", any(x["rule"] == "R18" and x["level"] == "FAIL" for x in f))
check("significance with 2 donors fails (R20)", any(x["rule"] == "R20" and x["level"] == "FAIL" for x in f))
check("dropped covariates are reported (R21)", any(x["rule"] == "R21" for x in f))

# ---- scripts
script = gp.build_script("qc_filter", {"out_dir": "C:/r"}, {"max_mito": 15})
check("the R script carries the merged parameters and out_dir", 'max_mito' in script and '15' in script and "min_features" in script and 'out_dir <- "C:/r"' in script)
check("the script reads counts only for statistics (R13)", "layer = \"counts\"" in (gp.TEMPLATES / "04_pseudobulk_de.R").read_text())
check("no template mentions a disease column for integration", "group" not in (gp.TEMPLATES / "03_cluster_annotate.R").read_text().split("split_col <-")[1].split("\n")[0])
check("raw download refuses a bad accession", "REFUSED" in fa.do_download(cfg, "x; rm -rf"))
# ---- download and safe unpacking (a local file:// URL stands in for GEO)
import io, tarfile
src = Path(tempfile.mkdtemp()); good = src / "good.tar"
with tarfile.open(good, "w") as t:
    d = src / "a.txt"; d.write_text("hi"); t.add(d, arcname="GSM1_a.txt")
bad = src / "bad.tar"
with tarfile.open(bad, "w") as t:
    d = src / "b.txt"; d.write_text("x"); t.add(d, arcname="../escape.txt")
dl = Path(tempfile.mkdtemp()); cfg_dl = {**cfg, "raw_dir": str(dl / "raw")}
gd.RAW_URL = good.as_uri()
check("download unpacks into raw_dir", "unpacked" in fa.do_download(cfg_dl, "GSE5") and (dl / "raw" / "GSM1_a.txt").exists())
gd.RAW_URL = bad.as_uri()
check("a tar that escapes the folder is refused", "unsafe" in fa.do_download({**cfg, "raw_dir": str(dl / "raw2")}, "GSE5") and not (dl / "escape.txt").exists())

print("\n" + ("FAILED: " + ", ".join(fails) if fails else "all checks passed"))
sys.exit(1 if fails else 0)
