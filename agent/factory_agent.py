"""A guard-railed analyst agent for single-cell RNA-seq factory lines (any GEO series via the generic pipeline; GSE221156 islets via the legacy one).

The agent (Claude) plans and requests stages; THIS program decides whether a stage may run
(guardrails.py), asks a human to approve it, runs the Seurat code (Rscript, on this computer),
checks the outputs, and returns only short summaries. The data never go to the API.

Setup:  pip install anthropic     (and R with Seurat; see README.md)
        copy config.example.json to config.json and edit the paths
        set ANTHROPIC_API_KEY (or run `ant auth login`)
Run:    python factory_agent.py            (or:  python factory_agent.py "your instruction")
"""
import datetime
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import shutil
import tarfile
import types
import urllib.request

import geo_discover
import guardrails
import stages

HERE = Path(__file__).resolve().parent
MAX_CHARS = 4000


def _config():
    path = Path(os.environ.get("FACTORY_CONFIG", HERE / "config.json"))
    return json.loads(path.read_text())


def _pipeline(config):
    """The generic pipeline unless config says pipeline = islet_gse221156 (the original GSE221156 line)."""
    if config.get("pipeline", "generic") == "islet_gse221156":
        return types.SimpleNamespace(ORDER=stages.ORDER, PARAMS=stages.PARAMS, DESCRIPTION=stages.DESCRIPTION, GENERIC=False,
                                     validate_plan=guardrails.validate_plan, validate_params=guardrails.validate_params,
                                     check_prerequisites=guardrails.check_prerequisites, post_check=guardrails.post_check,
                                     final_checklist=guardrails.final_checklist, rules_for=guardrails.rules_for, RULES=guardrails.RULES,
                                     load_state=guardrails.load_state, save_state=guardrails.save_state, build_script=stages.build_script)
    import generic_pipeline
    generic_pipeline.GENERIC = True
    return generic_pipeline


def _short(text):
    return text if len(text) <= MAX_CHARS else text[:MAX_CHARS] + "\n...[truncated]"


def _now():
    return datetime.datetime.now().isoformat(timespec="seconds")


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def ask_human(prompt):
    """The human gate (R28). No terminal means no approval."""
    print("\n" + "=" * 70 + "\n" + prompt + "\n" + "=" * 70)
    try:
        return input("Approve? [y/N] ").strip().lower() == "y"
    except EOFError:
        return False


approve = ask_human          # replaced only by the offline tests


def log_event(out_dir, **event):
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    with open(Path(out_dir) / "run_log.jsonl", "a", encoding="utf-8") as handle:
        handle.write(json.dumps({"time": _now(), **event}) + "\n")


# ---------------------------------------------------------------- tool bodies (plain functions: testable without the API)
def do_plan(config, plan):
    out_dir = config["out_dir"]
    pl = _pipeline(config)
    errors, warnings = pl.validate_plan(plan)
    if errors:
        return "REFUSED:\n" + "\n".join(errors)
    if not approve("ANALYSIS PLAN proposed by the agent:\n" + json.dumps(plan, indent=2) + ("\nWarnings:\n" + "\n".join(warnings) if warnings else "")):
        return "The human did not approve the plan. Revise it with the human's feedback."
    state = pl.load_state(out_dir)
    state["plan"] = {**plan, "approved": _now()}
    pl.save_state(out_dir, state)
    log_event(out_dir, tool="plan_analysis", plan=plan)
    return "Plan approved and saved." + ("\nWarnings: " + "; ".join(warnings) if warnings else "")


def do_run_stage(config, stage, params, justification):
    out_dir = config["out_dir"]
    pl = _pipeline(config)
    if stage not in pl.ORDER:
        return f"REFUSED: unknown stage '{stage}'. Stages: {pl.ORDER}"
    state = pl.load_state(out_dir)
    errors = pl.check_prerequisites(stage, state) + pl.validate_params(stage, params, justification)
    if getattr(pl, "GENERIC", False) and pl.profile_changed(out_dir, state):
        errors.append("R01: profile.json changed after it was approved; propose and approve it again")
    if errors:
        log_event(out_dir, tool="run_stage", stage=stage, params=params, refused=errors)
        return "REFUSED by the guardrails:\n" + "\n".join(errors)

    script = pl.build_script(stage, config, params)
    run_dir = Path(out_dir) / "agent_runs"
    run_dir.mkdir(parents=True, exist_ok=True)
    script_path = run_dir / f"{stage}_{datetime.datetime.now():%Y%m%d_%H%M%S}.R"
    script_path.write_text(script)

    summary = (f"STAGE: {stage}\n{pl.DESCRIPTION[stage]}\nparameters changed: {json.dumps(params) or '{}'}\n"
               f"justification: {justification or '(none)'}\nscript saved at: {script_path}\n"
               f"rules in force: {', '.join(r['id'] for r in pl.rules_for(stage))}")
    if not approve(summary):
        log_event(out_dir, tool="run_stage", stage=stage, params=params, declined=True)
        return "The human did NOT approve this stage. Do not run it; ask the human what to change."

    inputs = {}
    for key in ("tar_file", "marker_panels_csv", "demux_csv"):
        if config.get(key) and Path(config[key]).is_file():
            inputs[key] = _sha256(config[key])
    for name in ("profile.json", "sample_sheet.csv"):
        if (Path(out_dir) / name).is_file() and getattr(pl, "GENERIC", False):
            inputs[name] = _sha256(Path(out_dir) / name)
    env = dict(os.environ)
    if config.get("r_libs"):
        env["R_LIBS"] = config["r_libs"]
    log_path = run_dir / (script_path.stem + ".log")
    started = _now()
    try:
        with open(log_path, "w", encoding="utf-8") as handle:
            result = subprocess.run([config.get("rscript", "Rscript"), str(script_path)], cwd=run_dir, env=env, stdout=handle,
                                    stderr=subprocess.STDOUT, timeout=3600 * float(config.get("timeout_hours", 6)))
        returncode = result.returncode
    except subprocess.TimeoutExpired:
        returncode = -1
    tail = "\n".join(log_path.read_text(errors="replace").splitlines()[-25:])

    if returncode == 0:
        findings = pl.post_check(stage, out_dir, params)
    else:
        findings = [{"level": "FAIL", "rule": "R25", "message": f"Rscript exited with code {returncode}"}]
    completed = returncode == 0 and not any(f["level"] == "FAIL" for f in findings)
    state["stages"][stage] = {"completed": completed, "params": params, "justification": justification, "started": started, "finished": _now(),
                              "script": str(script_path), "script_sha256": hashlib.sha256(script.encode()).hexdigest(),
                              "input_sha256": inputs, "findings": findings}
    pl.save_state(out_dir, state)
    log_event(out_dir, tool="run_stage", stage=stage, params=params, completed=completed, findings=findings)

    lines = [f"stage {stage}: {'COMPLETED' if completed else 'NOT COMPLETED'} (Rscript exit code {returncode})", "guardrail findings:"]
    lines += [f"  [{f['level']}] {f['rule']}: {f['message']}" for f in findings] or ["  none"]
    lines.append("end of the R log:\n" + tail)
    return _short("\n".join(lines))


def do_inspect(config, relative_path, max_rows):
    root = Path(config["out_dir"]).resolve()
    path = (root / relative_path).resolve()
    if root not in path.parents:
        return "REFUSED (R29): only files inside the results folder can be read."
    if path.suffix.lower() not in (".csv", ".txt", ".json"):
        return "REFUSED (R29): only .csv, .txt and .json summaries can be read, never objects or images."
    if not path.exists():
        return f"not found: {relative_path}"
    lines = path.read_text(errors="replace").splitlines()
    return _short("\n".join(lines[: max(1, min(int(max_rows), 40)) + (1 if path.suffix == ".csv" else 0)]) + f"\n[{len(lines)} lines in the file]")


def do_status(config):
    out_dir = config["out_dir"]
    pl = _pipeline(config)
    state = pl.load_state(out_dir)
    lines = ["plan: " + ("approved" if state.get("plan") else "NOT written")]
    if getattr(pl, "GENERIC", False):
        lines.append("profile and sample sheet: " + ("approved" if state.get("profile") else "NOT approved"))
    for stage in pl.ORDER:
        s = state["stages"].get(stage)
        lines.append(f"{stage}: " + ("not run" if not s else ("completed" if s.get("completed") else "NOT completed") + f" ({s.get('finished', 'time not recorded')})"))
    return "\n".join(lines)


def do_guardrails(stage, config=None):
    pl = _pipeline(config or {"pipeline": "islet_gse221156"})
    rules = pl.rules_for(stage) if stage in ("all", *pl.ORDER, "plan", "reporting") else []
    if not rules:
        return f"unknown stage '{stage}'. Use all, plan, reporting or one of {pl.ORDER}"
    text = "\n".join(f"{r['id']} [{r['level']}] (guide {r['guide']}): {r['text']}" for r in rules)
    if stage in pl.PARAMS:
        text += "\n\nparameters you may change (limits):\n" + "\n".join(f"  {k}: {v[1:]}" for k, v in pl.PARAMS[stage].items()) if pl.PARAMS[stage] else "\n\n(no parameters can be changed in this stage)"
    return text


# ---------------------------------------------------------------- generic pipeline: dataset discovery, sample sheet, profile, download
def _require_generic(config):
    if not getattr(_pipeline(config), "GENERIC", False):
        return "This tool belongs to the generic pipeline (config pipeline = generic)."
    return None


def do_discover(config, accession, fetch=None):
    msg = _require_generic(config)
    if msg:
        return msg
    try:
        text = geo_discover.discover(accession, config["out_dir"], fetch or geo_discover.fetch_text)
    except Exception as exc:                      # network or parsing problems are reported, not hidden
        return f"could not read the GEO record: {type(exc).__name__}: {exc}"
    log_event(config["out_dir"], tool="discover_dataset", accession=accession)
    return _short(text)


def do_build_sheet(config, mapping):
    msg = _require_generic(config)
    if msg:
        return msg
    if not (Path(config["out_dir"]) / "geo_sample_draft.csv").exists():
        return "REFUSED: run discover_dataset first (it writes geo_sample_draft.csv)"
    errors, summary = geo_discover.build_sample_sheet(config["out_dir"], mapping)
    if errors:
        return "REFUSED:\n" + "\n".join(errors)
    log_event(config["out_dir"], tool="build_sample_sheet", mapping=mapping)
    return summary + "\nsample_sheet.csv written. Check it, then propose the profile."


def do_profile(config, profile):
    import generic_pipeline as gp
    msg = _require_generic(config)
    if msg:
        return msg
    out_dir = config["out_dir"]
    profile = dict(profile)
    inp = dict(profile.get("input") or {})
    inp["raw_dir"] = config.get("raw_dir", "")                       # paths come from the human's config, never from the agent
    profile["input"] = inp
    profile["marker_panels_csv"] = config.get("marker_panels_csv", "")
    profile["demux_csv"] = config.get("demux_csv", "")
    state = gp.load_state(out_dir)
    errors, warnings = gp.validate_profile(profile, out_dir, state.get("plan"))
    if errors:
        return "REFUSED:\n" + "\n".join(errors)
    summary = "DATASET PROFILE proposed by the agent:\n" + json.dumps(profile, indent=2) + ("\nWarnings:\n" + "\n".join(warnings) if warnings else "")
    if not approve(summary):
        return "The human did not approve the profile. Revise it with the human's feedback."
    path = Path(out_dir) / "profile.json"
    path.write_text(json.dumps(profile, indent=2))
    state["profile"] = {"approved": _now(), "sha256": gp.file_sha(path), "sample_sheet_sha256": gp.file_sha(Path(out_dir) / "sample_sheet.csv")}
    gp.save_state(out_dir, state)
    log_event(out_dir, tool="propose_profile", warnings=warnings)
    return "Profile approved and saved." + ("\nWarnings: " + "; ".join(warnings) if warnings else "")


def _safe_extract(tar_path, dest):
    dest = Path(dest).resolve()
    with tarfile.open(tar_path) as tar:
        for member in tar.getmembers():
            target = (dest / member.name).resolve()
            if dest not in target.parents and target != dest or not (member.isfile() or member.isdir()):
                raise ValueError(f"unsafe or unsupported tar member: {member.name}")
        tar.extractall(dest)


def do_download(config, accession):
    msg = _require_generic(config)
    if msg:
        return msg
    accession = accession.strip().upper()
    if not geo_discover.re.fullmatch(r"GSE\d+", accession):
        return "REFUSED: give a GEO series accession such as GSE123456"
    raw_dir = Path(config.get("raw_dir") or "")
    if not str(raw_dir):
        return "REFUSED: raw_dir is not set in config.json"
    url = geo_discover.RAW_URL.format(acc=accession)
    if not approve(f"DOWNLOAD the supplementary files of {accession} from GEO (can be several GB)\nfrom: {url}\ninto: {raw_dir}"):
        return "The human did not approve the download."
    raw_dir.mkdir(parents=True, exist_ok=True)
    tar_path = raw_dir / f"{accession}_RAW.tar"
    with urllib.request.urlopen(url, timeout=120) as r, open(tar_path, "wb") as h:
        shutil.copyfileobj(r, h, 1 << 20)
    try:
        _safe_extract(tar_path, raw_dir)
    except (tarfile.TarError, ValueError) as exc:
        return f"downloaded to {tar_path} but could not unpack it: {exc}"
    log_event(config["out_dir"], tool="download_raw", accession=accession, sha256=_sha256(tar_path))
    return f"downloaded and unpacked: {len(list(raw_dir.iterdir()))} entries in {raw_dir}; archive sha256 {_sha256(tar_path)[:16]}..."


# ---------------------------------------------------------------- the agent
def main():
    import anthropic
    from anthropic import beta_tool

    config = _config()
    pl = _pipeline(config)
    generic = getattr(pl, "GENERIC", False)

    if generic:
        @beta_tool
        def plan_analysis(question: str, groups: list[str], control_group: str, genes_of_interest: list[str], target_population: list[str],
                          covariates: list[str], unit_of_replication: str = "donor") -> str:
            """Write the analysis plan before any data are touched. A human must approve it.

            Args:
                question: The primary question in one sentence.
                groups: The groups compared, as they will be labelled in the sample sheet, for example ["control", "treated"].
                control_group: The reference group (must be one of the groups).
                genes_of_interest: Gene symbols to test. The first one is the primary gene.
                target_population: Cell-type labels of the population to test, as named by the marker panels; ["ALL"] means every cell.
                covariates: Sample-level variables to adjust for (not the group itself), for example ["age", "sex", "batch"].
                unit_of_replication: Must be "donor".
            """
            return do_plan(config, dict(question=question, groups=groups, control_group=control_group, genes_of_interest=genes_of_interest,
                                        target_population=target_population, covariates=covariates, unit_of_replication=unit_of_replication))

        @beta_tool
        def discover_dataset(accession: str) -> str:
            """Read the public GEO record of a series (title, organism, samples, characteristics, file types) and draft the sample table.

            Args:
                accession: A GEO series accession such as GSE123456.
            """
            return do_discover(config, accession)

        @beta_tool
        def download_raw_files(accession: str) -> str:
            """Download and unpack the supplementary files of a GEO series into the folder set by the human. A human must approve.

            Args:
                accession: A GEO series accession such as GSE123456.
            """
            return do_download(config, accession)

        @beta_tool
        def build_sample_sheet(mapping_json: str) -> str:
            """Turn geo_sample_draft.csv into sample_sheet.csv (one row per library: donor, group, batch, covariates).

            Args:
                mapping_json: JSON object with group (draft column holding the group), group_recode (raw value to label), donor (draft column naming the person; empty if unknown), batch (draft column or empty), covariates (object: name to draft column), exclude (list of GSM ids to leave out).
            """
            try:
                mapping = json.loads(mapping_json)
            except json.JSONDecodeError:
                return "REFUSED: mapping_json is not valid JSON"
            return do_build_sheet(config, mapping) if isinstance(mapping, dict) else "REFUSED: mapping_json must be a JSON object"

        @beta_tool
        def propose_profile(profile_json: str) -> str:
            """Propose the dataset profile. Paths are taken from the human's config, not from you. A human must approve.

            Args:
                profile_json: JSON object with accession, species (human, mouse or other), input (format: 10x_mtx, 10x_h5, counts_table or seurat_rds; for counts_table optionally table_orientation), groups, control_group, genes_of_interest, primary_gene, target_population, covariates, and mito_pattern (only for species other than human or mouse).
            """
            try:
                profile = json.loads(profile_json)
            except json.JSONDecodeError:
                return "REFUSED: profile_json is not valid JSON"
            return do_profile(config, profile) if isinstance(profile, dict) else "REFUSED: profile_json must be a JSON object"
        plan_tools = [plan_analysis, discover_dataset, download_raw_files, build_sample_sheet, propose_profile]
        prompt_file = "system_prompt_generic.md"
        task_default = ("Analyse the GEO series the human names, from the source files to the donor-level comparison of the groups, stage by stage. "
                        "Start by asking which accession and question, then discover_dataset, plan_analysis, build_sample_sheet, propose_profile, and the stages.")
    else:
        @beta_tool
        def plan_analysis(question: str, groups: list[str], control_group: str, primary_gene: str, primary_population: str,
                          covariates: list[str], unit_of_replication: str = "donor") -> str:
            """Write the analysis plan before any data are touched. A human must approve it.

            Args:
                question: The primary question in one sentence.
                groups: The disease groups compared, for example ["ND", "T2D", "PD"].
                control_group: The reference group (must be one of the groups).
                primary_gene: The primary gene, for example ERG.
                primary_population: The primary cell population, for example endothelial cells.
                covariates: Variables to adjust for, for example ["age", "bmi", "sex", "chemistry"].
                unit_of_replication: Must be "donor".
            """
            return do_plan(config, dict(question=question, groups=groups, control_group=control_group, primary_gene=primary_gene,
                                        primary_population=primary_population, covariates=covariates, unit_of_replication=unit_of_replication))
        plan_tools = [plan_analysis]
        prompt_file = "system_prompt.md"
        task_default = ("Plan and run the GSE221156 analysis from the source files to the donor-level pseudobulk comparison of ND, PD and T2D, "
                        "stage by stage. After each stage, inspect the outputs, report all guardrail findings and propose the next step.")

    @beta_tool
    def run_stage(stage: str, params_json: str = "{}", justification: str = "") -> str:
        """Request one stage of the factory line. The guardrails check it, a human approves it, then it runs.

        Args:
            stage: The stage name; get_status lists the stages of this pipeline in order.
            params_json: A JSON object of allowed parameter changes, for example {"max_mito": 40}. Use {} for defaults.
            justification: Why the parameters are changed, referring to what you saw in earlier outputs.
        """
        try:
            params = json.loads(params_json or "{}")
        except json.JSONDecodeError:
            return "REFUSED: params_json is not valid JSON"
        if not isinstance(params, dict):
            return "REFUSED: params_json must be a JSON object"
        return do_run_stage(config, stage, params, justification)

    @beta_tool
    def inspect_output(relative_path: str, max_rows: int = 15) -> str:
        """Read the first rows of a .csv, .txt or .json summary in the results folder (never data objects).

        Args:
            relative_path: Path inside the results folder, for example qc/exclusion_log.csv.
            max_rows: Rows to show (at most 40).
        """
        return do_inspect(config, relative_path, max_rows)

    @beta_tool
    def get_status() -> str:
        """Show which stages have run and whether the plan is approved."""
        return do_status(config)

    @beta_tool
    def get_guardrails(stage: str = "all") -> str:
        """List the guardrail rules and the parameter limits for a stage (all, plan, reporting, or a stage name).

        Args:
            stage: The stage name.
        """
        return do_guardrails(stage, config)

    @beta_tool
    def final_checklist() -> str:
        """Check the final outputs list of the guide against the files that exist."""
        return pl.final_checklist(config["out_dir"])

    rules = "\n".join(f"{r['id']} [{r['level']}] {r['text']}" for r in pl.RULES)
    system = (HERE / prompt_file).read_text() + "\nGuardrail rules (ids and levels):\n" + rules
    task = " ".join(sys.argv[1:]) or task_default
    client = anthropic.Anthropic()
    runner = client.beta.messages.tool_runner(
        model=config.get("model", "claude-opus-5-5"), max_tokens=16000, thinking={"type": "adaptive"}, system=system,
        tools=plan_tools + [run_stage, inspect_output, get_status, get_guardrails, final_checklist],
        messages=[{"role": "user", "content": task}])
    final = None
    for message in runner:
        final = message
    print("".join(block.text for block in final.content if block.type == "text"))


if __name__ == "__main__":
    main()
