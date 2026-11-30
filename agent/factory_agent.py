"""A guard-railed analyst agent for the GSE221156 single-cell factory line.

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

import guardrails
import stages

HERE = Path(__file__).resolve().parent
MAX_CHARS = 4000


def _config():
    path = Path(os.environ.get("FACTORY_CONFIG", HERE / "config.json"))
    return json.loads(path.read_text())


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
    errors, warnings = guardrails.validate_plan(plan)
    if errors:
        return "REFUSED:\n" + "\n".join(errors)
    if not approve("ANALYSIS PLAN proposed by the agent:\n" + json.dumps(plan, indent=2) + ("\nWarnings:\n" + "\n".join(warnings) if warnings else "")):
        return "The human did not approve the plan. Revise it with the human's feedback."
    state = guardrails.load_state(out_dir)
    state["plan"] = {**plan, "approved": _now()}
    guardrails.save_state(out_dir, state)
    log_event(out_dir, tool="plan_analysis", plan=plan)
    return "Plan approved and saved." + ("\nWarnings: " + "; ".join(warnings) if warnings else "")


def do_run_stage(config, stage, params, justification):
    out_dir = config["out_dir"]
    if stage not in stages.ORDER:
        return f"REFUSED: unknown stage '{stage}'. Stages: {stages.ORDER}"
    state = guardrails.load_state(out_dir)
    errors = guardrails.check_prerequisites(stage, state) + guardrails.validate_params(stage, params, justification)
    if errors:
        log_event(out_dir, tool="run_stage", stage=stage, params=params, refused=errors)
        return "REFUSED by the guardrails:\n" + "\n".join(errors)

    script = stages.build_script(stage, config, params)
    run_dir = Path(out_dir) / "agent_runs"
    run_dir.mkdir(parents=True, exist_ok=True)
    script_path = run_dir / f"{stage}_{datetime.datetime.now():%Y%m%d_%H%M%S}.R"
    script_path.write_text(script)

    summary = (f"STAGE: {stage}\n{stages.DESCRIPTION[stage]}\nparameters changed: {json.dumps(params) or '{}'}\n"
               f"justification: {justification or '(none)'}\nscript saved at: {script_path}\n"
               f"rules in force: {', '.join(r['id'] for r in guardrails.rules_for(stage))}")
    if not approve(summary):
        log_event(out_dir, tool="run_stage", stage=stage, params=params, declined=True)
        return "The human did NOT approve this stage. Do not run it; ask the human what to change."

    inputs = {}
    for key in ("tar_file",):
        if config.get(key) and Path(config[key]).is_file():
            inputs[key] = _sha256(config[key])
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
        findings = guardrails.post_check(stage, out_dir, params)
    else:
        findings = [{"level": "FAIL", "rule": "R25", "message": f"Rscript exited with code {returncode}"}]
    completed = returncode == 0 and not any(f["level"] == "FAIL" for f in findings)
    state["stages"][stage] = {"completed": completed, "params": params, "justification": justification, "started": started, "finished": _now(),
                              "script": str(script_path), "script_sha256": hashlib.sha256(script.encode()).hexdigest(),
                              "input_sha256": inputs, "findings": findings}
    guardrails.save_state(out_dir, state)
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
    state = guardrails.load_state(out_dir)
    lines = ["plan: " + ("approved" if state.get("plan") else "NOT written")]
    for stage in stages.ORDER:
        s = state["stages"].get(stage)
        lines.append(f"{stage}: " + ("not run" if not s else ("completed" if s.get("completed") else "NOT completed") + f" ({s.get('finished', 'time not recorded')})"))
    return "\n".join(lines)


def do_guardrails(stage):
    rules = guardrails.rules_for(stage) if stage in ("all", *stages.ORDER, "plan", "reporting") else []
    if not rules:
        return f"unknown stage '{stage}'. Use all, plan, reporting or one of {stages.ORDER}"
    text = "\n".join(f"{r['id']} [{r['level']}] (guide {r['guide']}): {r['text']}" for r in rules)
    if stage in stages.PARAMS:
        text += "\n\nparameters you may change (limits):\n" + "\n".join(f"  {k}: {v[1:]}" for k, v in stages.PARAMS[stage].items())
    return text


# ---------------------------------------------------------------- the agent
def main():
    import anthropic
    from anthropic import beta_tool

    config = _config()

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

    @beta_tool
    def run_stage(stage: str, params_json: str = "{}", justification: str = "") -> str:
        """Request one stage of the factory line. The guardrails check it, a human approves it, then it runs.

        Args:
            stage: One of load_match, qc_filter, cluster_annotate, endothelial_pseudobulk.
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
        return do_guardrails(stage)

    @beta_tool
    def final_checklist() -> str:
        """Check the final outputs list of the guide against the files that exist."""
        return guardrails.final_checklist(config["out_dir"])

    rules = "\n".join(f"{r['id']} [{r['level']}] {r['text']}" for r in guardrails.RULES)
    system = (HERE / "system_prompt.md").read_text() + "\nGuardrail rules (ids and levels):\n" + rules

    task = " ".join(sys.argv[1:]) or ("Plan and run the GSE221156 analysis from the source files to the donor-level pseudobulk comparison of ND, PD and T2D, "
                                      "stage by stage. After each stage, inspect the outputs, report all guardrail findings and propose the next step.")
    client = anthropic.Anthropic()
    runner = client.beta.messages.tool_runner(
        model=config.get("model", "claude-opus-5-5"), max_tokens=16000, thinking={"type": "adaptive"}, system=system,
        tools=[plan_analysis, run_stage, inspect_output, get_status, get_guardrails, final_checklist],
        messages=[{"role": "user", "content": task}])
    final = None
    for message in runner:
        final = message
    print("".join(block.text for block in final.content if block.type == "text"))


if __name__ == "__main__":
    main()
