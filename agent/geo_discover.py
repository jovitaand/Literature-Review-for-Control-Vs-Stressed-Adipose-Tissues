"""Read a GEO series record and draft a sample sheet. Only public metadata is fetched (the accession number goes to NCBI, not to the API).

fetch_text(url) is the only function that touches the network, so the parsers can be tested offline.
"""
import csv
import re
import urllib.request
from pathlib import Path

GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ={targ}&form=text&view=brief"
RAW_URL = "https://www.ncbi.nlm.nih.gov/geo/download/?acc={acc}&format=file"


def fetch_text(url, timeout=60):
    with urllib.request.urlopen(url, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def parse_soft(text):
    """Return (series dict, [sample dict]) from GEO SOFT 'brief' text."""
    series, samples, cur = {}, [], None
    for line in text.splitlines():
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=", 1)[1].strip(), "characteristics": {}, "files": []}
            samples.append(cur)
            continue
        if line.startswith("^SERIES"):
            cur = series
            series["accession"] = line.split("=", 1)[1].strip()
            continue
        if line.startswith("^") or not line.startswith("!") or cur is None or "=" not in line:
            continue
        key, value = [x.strip() for x in line[1:].split("=", 1)]
        if key.startswith("Sample_characteristics_ch"):
            if ":" in value:
                k, v = value.split(":", 1)
                cur["characteristics"][k.strip().lower()] = v.strip()
            else:
                cur["characteristics"].setdefault("characteristic", value)
        elif "supplementary_file" in key:
            if value.lower() != "none":
                cur["files"].append(value)
        elif key in ("Sample_title", "Sample_organism_ch1", "Sample_library_strategy", "Sample_library_source", "Sample_molecule_ch1", "Sample_platform_id"):
            cur[key.replace("Sample_", "")] = value
        elif key in ("Series_title", "Series_summary", "Series_overall_design", "Series_type"):
            series.setdefault(key.replace("Series_", ""), []).append(value)
    return series, samples


def judge(series, samples):
    """A plain verdict on whether the factory can handle this record."""
    notes, ok = [], True
    types = " ".join(series.get("type", [])).lower()
    if samples and not any("rna-seq" in (s.get("library_strategy", "") + types).lower() or "high throughput sequencing" in types for s in samples):
        ok = False
        notes.append("not sequencing data (microarray or other): this factory only handles single-cell RNA-seq counts")
    orgs = sorted({s.get("organism_ch1", "") for s in samples if s.get("organism_ch1")})
    if len(orgs) > 1:
        notes.append("more than one organism: " + ", ".join(orgs))
    sc = "single cell" in (" ".join(series.get("title", []) + series.get("summary", []) + series.get("overall_design", [])) + types +
                           " ".join(s.get("library_source", "") for s in samples)).lower() or any("single" in s.get("library_source", "").lower() for s in samples)
    if not sc:
        notes.append("the record does not say 'single cell': check that this is scRNA-seq or snRNA-seq, not bulk")
    exts = sorted({re.sub(r"^.*?(\.[A-Za-z0-9]+(?:\.gz)?)$", r"\1", f) for s in samples for f in s["files"]})
    fmt = "unknown"
    joined = " ".join(f for s in samples for f in s["files"]).lower()
    if "matrix.mtx" in joined:
        fmt = "10x_mtx"
    elif ".h5" in joined and "h5ad" not in joined:
        fmt = "10x_h5"
    elif "h5ad" in joined:
        notes.append("h5ad files: convert to 10x matrix or a Seurat .rds first (not read directly)")
    elif re.search(r"\.(csv|tsv|txt)(\.gz)?", joined):
        fmt = "counts_table"
    if fmt == "unknown":
        notes.append("no per-sample supplementary files recognised (matrix.mtx, .h5, counts table). The data may be in a series-level file or an .rds: set the input format by hand")
    return {"supported": ok, "organisms": orgs, "suggested_format": fmt, "file_extensions": exts, "notes": notes}


def discover(accession, out_dir, fetch=fetch_text):
    """Fetch the series and sample records, write geo_sample_draft.csv, return a short text summary."""
    accession = accession.strip().upper()
    if not re.fullmatch(r"GSE\d+", accession):
        return "REFUSED: give a GEO series accession such as GSE123456"
    s_series, _ = parse_soft(fetch(GEO.format(acc=accession, targ="self")))
    _, samples = parse_soft(fetch(GEO.format(acc=accession, targ="gsm")))
    if not samples:
        return f"{accession}: no sample records were returned"
    verdict = judge(s_series, samples)
    keys = sorted({k for s in samples for k in s["characteristics"]})
    out = Path(out_dir); out.mkdir(parents=True, exist_ok=True)
    with open(out / "geo_sample_draft.csv", "w", newline="", encoding="utf-8") as h:
        w = csv.writer(h)
        w.writerow(["gsm", "title"] + keys + ["files"])
        for s in samples:
            w.writerow([s["gsm"], s.get("title", "")] + [s["characteristics"].get(k, "") for k in keys] + [";".join(s["files"])])
    lines = [f"{accession}: {(s_series.get('title') or [''])[0]}", f"samples: {len(samples)}; organism: {', '.join(verdict['organisms']) or 'not stated'}",
             f"supported by the factory: {verdict['supported']}; suggested input format: {verdict['suggested_format']}",
             "sample characteristics available for the sample sheet (with example values):"]
    for k in keys:
        vals = sorted({s["characteristics"].get(k, "") for s in samples})
        lines.append(f"  {k}: {len(vals)} distinct, e.g. {', '.join(vals[:4])}")
    lines += ["notes: " + n for n in verdict["notes"]]
    lines.append("draft saved at: " + str(out / "geo_sample_draft.csv"))
    return "\n".join(lines)


def num_or_text(value):
    m = re.search(r"-?\d+(?:\.\d+)?", value or "")
    return float(m.group()) if m else None


def build_sample_sheet(out_dir, mapping):
    """mapping: {group: key, group_recode: {raw: label}, donor: key|'', batch: key|'', covariates: {name: key}, exclude: [gsm]}.
    Returns (errors, summary text). Writes sample_sheet.csv."""
    draft = list(csv.DictReader(open(Path(out_dir) / "geo_sample_draft.csv", newline="", encoding="utf-8")))
    errors = []
    if not mapping.get("group") or mapping["group"] not in draft[0]:
        return ["'group' must name a column of geo_sample_draft.csv: " + ", ".join(draft[0].keys())], ""
    rec = mapping.get("group_recode") or {}
    rows = []
    for r in draft:
        if r["gsm"] in (mapping.get("exclude") or []):
            continue
        raw = r[mapping["group"]]
        label = rec.get(raw, raw)
        if label in ("", None):
            continue
        row = {"library_id": r["gsm"], "file_prefix": r["gsm"], "donor": r.get(mapping.get("donor") or "", "") or r["gsm"], "group": label,
               "batch": r.get(mapping.get("batch") or "", "") or r["gsm"]}
        for name, key in (mapping.get("covariates") or {}).items():
            if key not in r:
                errors.append(f"covariate column '{key}' not found")
            else:
                v = r[key]
                row[name] = v
        rows.append(row)
    if errors:
        return errors, ""
    # numeric covariates: store numbers when every value parses
    for name in (mapping.get("covariates") or {}):
        parsed = [num_or_text(r[name]) for r in rows]
        if all(p is not None for p in parsed):
            for r, p in zip(rows, parsed):
                r[name] = p
    fields = list(rows[0].keys())
    with open(Path(out_dir) / "sample_sheet.csv", "w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=fields); w.writeheader(); w.writerows(rows)
    donors = {}
    for r in rows:
        donors.setdefault(r["group"], set()).add(r["donor"])
    lines = [f"sample sheet: {len(rows)} libraries", "donors per group: " + ", ".join(f"{g}={len(d)}" for g, d in sorted(donors.items()))]
    if not mapping.get("donor"):
        lines.append("WARNING: no donor column mapped, so each library is treated as its own donor. If several libraries come from one person this is wrong (R02).")
    miss = {c: sum(r[c] in ("", None) for r in rows) for c in fields if c not in ("library_id", "file_prefix")}
    gaps = ", ".join(f"{c}={n}" for c, n in miss.items() if n)
    lines.append("missing values: " + (gaps or "none"))
    return [], "\n".join(lines)
