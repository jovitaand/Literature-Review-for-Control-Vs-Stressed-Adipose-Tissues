# Guard-railed analyst agent for the GSE221156 single-cell factory line

An agent (Claude, through the Claude API) that takes the GSE221156 islet data from the source files to a donor-level
comparison, using Seurat, **under the rules of your 18-step guide**. It plans and requests work; a Python program decides
whether the work may run, a human approves it, and R/Seurat does it on your computer.

## Why this design
- **The data never leave your computer.** The agent sees only short summaries (a few table rows, a manifest). Object files cannot be read by it (R29).
- **Guardrails are code, not a prompt.** A prompt can be ignored; the checks in `guardrails.py` run on every request, and the agent has no tool that could break a rule (no cell-level disease test, no downsampling, no regressing out disease).
- **A human gate before every stage (R28).** Nothing runs until you type `y`.
- **The notebooks stay the source of truth.** Each stage is a slice of `notebooks/GSE221156_*.ipynb`, with only allow-listed parameters changed.

## The line
| Stage | Does | Needs before it | Parameters the agent may change (limits) |
|---|---|---|---|
| `plan_analysis` | Writes the question, groups, control, gene, population, covariates, unit = donor | nothing | none |
| `load_match` | Unpack, GEO records, donor/group/BMI/chemistry table, pooled-library assignment, Seurat object, QC **inspection only** | an approved plan (R01) | groups_to_keep, lean_cutoff 18.5 to 30, obese_cutoff 25 to 40 |
| `qc_filter` | DecontX, scDblFinder, cut-offs, exclusion log, retention comparison | load_match clean (R07) | min_features 500 to 3000, min_counts 500 to 5000, max_mito 10 to 60, **with a written justification** (R08) |
| `cluster_annotate` | Normalise, elbow plot, integrate by donor, cluster, UMAP, HPA annotation, counts | qc_filter clean | analysis_assay, n_variable_genes 1000 to 5000, max_pcs 10 to 50, cluster_resolution 0.05 to 2, min_cells_batch 30 to 500 |
| `endothelial_pseudobulk` | Endothelial cells, the 8 genes, ERG everywhere, edgeR pseudobulk, interactions, sensitivity | cluster_annotate clean (R15) | analysis_assay, min_cells_sample 10 to 50, min_donors_group 3 to 10, fdr_cut 0.01 to 0.1 |

After each stage the program reads the outputs and reports findings as **FAIL** (the stage does not count as done and unlocks nothing), **WARN** or **INFO**.

## The guardrails (from the guide, `guardrails.json`)
`enforced` = code refuses or fails the stage. `warn` = code checks and reports. `advisory` = system prompt only. `not_implemented` = asked for by the guide, **not done by this factory**.

| Level | Rules |
|---|---|
| enforced | R01 plan first, R02 donor is the replicate, R05 raw counts whole numbers and preserved, R06 ERG in features, R07 inspect before filtering, R08 no universal cut-off (bounds + justification), R09 per-library QC with exclusion log, R12 two representations, R13 pseudobulk from counts only, R14 never regress out disease, R15 annotate before isolating ECs, R16 ERG never names a cluster or selects ECs, R18 missing is not zero (minimum cells per donor), R20 at least 3 donors per group, R21 model rank checked, R24 no downsampling, R25 reproducibility record, R28 human approval, R29 data stay local |
| warn | R03 BMI covariate, R04 eligibility, R10 QC retention between groups, R11 ambient/doublets skipped, R23 robustness incomplete, R26 final outputs checklist |
| advisory | R17 keep an Unassigned category, R19 explore ERG before testing |
| **not implemented** | **R22 composition test (scCODA)**, **R27 pathways, TF activity, cell-cell communication, trajectories**; leave-one-donor-out, QC-threshold and cell-number sensitivity (part of R23) |

## Run it
1. R with Seurat 5 and the packages the notebooks use (Seurat, Matrix, ggplot2, edgeR, jsonlite; celda and scDblFinder for the ambient and doublet steps).
2. `pip install anthropic`
3. Copy `config.example.json` to `config.json` and set your paths. **Only you set paths; the agent cannot.**
4. Set `ANTHROPIC_API_KEY` (or run `ant auth login`).
5. `python factory_agent.py` (or give your own instruction in quotes). Answer `y` at each approval prompt.
6. Offline checks without a key or data: `python test_factory.py`.

Everything is written to `out_dir`: results, `factory_state.json` (stages, parameters, findings, script hash), `run_log.jsonl` (every request, refusal and decision), `agent_runs/` (the exact R script of every run and its log) and `sessionInfo_*.txt`.

## Limits
- The agent loop itself (the API call) has not been run: I have no API key here. The guardrails, script building and R stages were tested on made-up data.
- The notebooks have not run on the real 2.9 GB data; expect to fix errors there.
- The factory is specific to GSE221156 (islets). The guide is written for adipose endothelial cells; the stage code and the endothelial sub-population panel come from the islet and adipose work, and the marker panels were written from memory of the Human Protein Atlas.
- Islet84 and Islet85 cannot be recovered without a barcode table (see stage 1).
- Keep a human in the loop for interpretation. The agent drafts and flags; it does not decide what is scientifically true.
