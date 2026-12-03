#!/usr/bin/env python3
"""Run-level aggregate summary for NanoHIV-DR.

Reads the consensus Stanford HIVdb JSON, the per-sample By-Reads JSONs and the
run metadata, and writes:

  * a multi-sample resistance matrix (TSV) -- one row per sample, QC columns
    plus the highest resistance level per drug class and a per-drug level matrix;
  * a run-level HTML overview that shows every sample at a glance (subtype, QC,
    coverage, drug-class resistance, mutations) and links to each per-sample
    DOCX report.

Parsing is reused from parse_json_write_docx.py (same bin/ directory) so the
aggregate and per-sample reports stay consistent.
"""
import argparse
import csv
import html
import json
from pathlib import Path

import parse_json_write_docx as R  # same directory; reuse the HIVdb parsers

LEVELS = {
    1: "Susceptible",
    2: "Potential Low-Level Resistance",
    3: "Low-Level Resistance",
    4: "Intermediate Resistance",
    5: "High-Level Resistance",
}

# Cell colour by Stanford resistance level.
LEVEL_COLOUR = {
    1: "#e6f4ea", 2: "#fff8e1", 3: "#ffecb3",
    4: "#ffe0b2", 5: "#ffcdd2",
}


def cov_str(coverage, gene):
    for c in coverage:
        if c.get("gene") == gene:
            first, last = c.get("first"), c.get("last")
            if first is not None and last is not None:
                return f"{first}-{last}"
    return ""


def worst_level(drugs, klass):
    levels = [
        d.get("level")
        for d in drugs.values()
        if d.get("class") == klass and isinstance(d.get("level"), (int, float))
    ]
    return int(max(levels)) if levels else None


def collect(consensus_json, reads_dir, metadata_tsv):
    metadata = R.load_metadata(metadata_tsv)
    reads = R.load_reads_dir(reads_dir)
    with open(consensus_json, encoding="utf-8") as fh:
        consensus = json.load(fh)
    if not isinstance(consensus, list):
        consensus = [consensus]

    rows = []
    drug_index = []  # (class, drug) preserving first-seen, ordered later
    seen = set()
    for rec in consensus:
        sid = rec.get("inputSequence", {}).get("header", "").strip()
        if not sid:
            continue
        rrec = R.as_record(reads.get(sid))
        cdrugs = R.extract_drugs(rec)
        rdrugs = R.extract_drugs(rrec)
        muts = R.extract_mutations_and_comments(rec)
        res_muts = sorted(n for n, x in muts.items() if x.get("classes") or x.get("comments"))
        coverage = R.extract_coverage(rec)
        depth = (rrec.get("readDepthStats") or {}).get("p50")
        row = {
            "sample_id": sid,
            "patient_id": metadata.get(sid, {}).get("patient_id", ""),
            "subtype": rec.get("subtypeText") or "",
            "median_depth": "" if depth is None else int(depth),
            "PR_cov": cov_str(coverage, "PR"),
            "RT_cov": cov_str(coverage, "RT"),
            "IN_cov": cov_str(coverage, "IN"),
            "n_resistance_mutations": len(res_muts),
            "n_discordant_drugs": R.discordant_drug_count(cdrugs, rdrugs),
            "resistance_mutations": "; ".join(res_muts),
        }
        for klass in R.CLASS_ORDER:
            lvl = worst_level(cdrugs, klass)
            row["_lvl_" + klass] = lvl
            row[klass] = LEVELS.get(lvl, "") if lvl else ""
        rows.append((row, cdrugs))
        for name, d in cdrugs.items():
            if name not in seen:
                seen.add(name)
                drug_index.append((d.get("class", "Unknown"), name))

    order = {k: i for i, k in enumerate(R.CLASS_ORDER)}
    drug_index.sort(key=lambda kn: (order.get(kn[0], 99), kn[1]))
    drug_cols = [n for _, n in drug_index]
    return rows, drug_cols


BASE_COLS = [
    "sample_id", "patient_id", "subtype", "median_depth",
    "PR_cov", "RT_cov", "IN_cov", "n_resistance_mutations",
    "n_discordant_drugs",
] + R.CLASS_ORDER + ["resistance_mutations"]


def write_tsv(path, rows, drug_cols):
    with open(path, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(BASE_COLS + drug_cols)
        for row, cdrugs in rows:
            line = [row.get(c, "") for c in BASE_COLS]
            for dn in drug_cols:
                d = cdrugs.get(dn)
                line.append(d.get("text") if d else "")
            w.writerow(line)


def write_html(path, rows, report_subdir):
    def esc(x):
        return html.escape("" if x is None else str(x))

    head = (
        "<!doctype html><html><head><meta charset='utf-8'>"
        "<title>NanoHIV-DR run summary</title>"
        "<style>"
        "body{font-family:Arial,Helvetica,sans-serif;margin:24px;color:#222}"
        "h1{font-size:20px}"
        "table{border-collapse:collapse;width:100%;font-size:13px}"
        "th,td{border:1px solid #ccc;padding:6px 8px;text-align:left;vertical-align:top}"
        "th{background:#D9EAF7}"
        "tr:nth-child(even) td{background:#fafafa}"
        ".note{color:#555;font-size:12px;margin:8px 0}"
        ".exp{color:#b00;font-weight:bold}"
        "a{color:#1155cc}"
        "</style></head><body>"
    )
    parts = [head, "<h1>NanoHIV-DR — run summary</h1>"]
    parts.append(
        f"<p class='note'>{len(rows)} sample(s). Cells show the consensus Stanford HIVdb "
        "resistance level per drug class (highest within the class). "
        "<span class='exp'>INSTI calls are experimental and not validated — "
        "do not use for clinical decisions.</span> "
        "Interpretation uses the online Stanford HIVdb service.</p>"
    )
    headers = ["Sample", "Patient", "Subtype", "Median depth",
               "PR", "RT", "IN", "#DRMs", "#Discordant",
               "PI", "NRTI", "NNRTI", "INSTI*", "Resistance mutations", "Report"]
    parts.append("<table><tr>" + "".join(f"<th>{esc(h)}</th>" for h in headers) + "</tr>")
    for row, _ in rows:
        sid = row["sample_id"]
        link = f"{report_subdir}/{sid}_report.docx"
        cells = [
            esc(sid), esc(row["patient_id"]), esc(row["subtype"]), esc(row["median_depth"]),
            esc(row["PR_cov"]), esc(row["RT_cov"]), esc(row["IN_cov"]),
            esc(row["n_resistance_mutations"]), esc(row["n_discordant_drugs"]),
        ]
        tds = "".join(f"<td>{c}</td>" for c in cells)
        for klass in R.CLASS_ORDER:
            lvl = row.get("_lvl_" + klass)
            colour = LEVEL_COLOUR.get(lvl, "")
            style = f" style='background:{colour}'" if colour else ""
            tds += f"<td{style}>{esc(row.get(klass, ''))}</td>"
        tds += f"<td>{esc(row['resistance_mutations'])}</td>"
        tds += f"<td><a href='{esc(link)}'>{esc(sid)}_report.docx</a></td>"
        parts.append("<tr>" + tds + "</tr>")
    parts.append("</table>")
    parts.append(
        "<p class='note'>* INSTI = integrase strand-transfer inhibitors (experimental, "
        "unvalidated). Levels: Susceptible &lt; Potential Low-Level &lt; Low-Level &lt; "
        "Intermediate &lt; High-Level Resistance.</p>"
    )
    parts.append("</body></html>")
    Path(path).write_text("".join(parts), encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description="NanoHIV-DR run-level aggregate summary")
    ap.add_argument("--json", required=True, help="Consensus Stanford HIVdb JSON")
    ap.add_argument("--reads-dir", required=True, help="Directory of *.reads.json")
    ap.add_argument("--data", required=True, help="Metadata TSV")
    ap.add_argument("--report-subdir", default="clinical_reports",
                    help="Per-sample report directory (for HTML links), relative to the HTML")
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-html", required=True)
    args = ap.parse_args()

    rows, drug_cols = collect(args.json, args.reads_dir, args.data)
    write_tsv(args.out_tsv, rows, drug_cols)
    write_html(args.out_html, rows, args.report_subdir)
    print(f"Run summary (matrix): {args.out_tsv}")
    print(f"Run summary (HTML):   {args.out_html}")
    print(f"Samples summarised:   {len(rows)}")


if __name__ == "__main__":
    main()
