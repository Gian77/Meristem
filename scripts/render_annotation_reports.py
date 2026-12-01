#!/usr/bin/env python3
"""Render readable Meristem annotation reports without third-party packages.

The script intentionally uses only the Python standard library so it works in
the lightweight test profile and in the MultiQC container. It writes a useful
HTML report/data directory plus simple, portable DOCX and PDF versions of the
combined summary and interpretation.
"""

import argparse
import csv
import html
import json
import math
import re
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape as xml_escape


def parse_key_value_table(path):
    values = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                values[fields[0]] = fields[1]
    return values


def read_tsv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def number(value, default=0.0):
    try:
        return float(value or default)
    except (TypeError, ValueError):
        return default


def fmt_int(value):
    try:
        return f"{int(float(value or 0)):,}"
    except (TypeError, ValueError):
        return value or "not available"


def fmt_pct(value):
    try:
        return f"{float(value):.1f}%"
    except (TypeError, ValueError):
        return value or "not available"


def yes(value):
    return value.strip().lower() in {"1", "true", "yes", "on"}


def method_rows(rows):
    return {row.get("method", "").lower(): row for row in rows if row.get("method")}


def feature_rows(rows):
    return {row.get("metric", "").lower(): row for row in rows if row.get("metric")}


BUSCO_SCOPE = ("BUSCO counts conserved single-copy genes only, so it measures gene-space completeness, "
               "not the accuracy of the whole gene set.")


def interpretation(sample, lineage, assembly, busco, features, run_edta,
                   run_repeatmasker, run_interproscan, run_eggnog):
    total_length = number(assembly.get("total_length"))
    gaps = number(assembly.get("gap_bases"))
    gap_fraction = (100 * gaps / total_length) if total_length else 0.0
    methods = list(busco)

    lines = [
        f"# Interpretation — {sample}",
        "",
        "## Executive assessment",
        "",
        "The workflow report was generated after the upstream reporting inputs were available. "
        "That means the computational run reached the reporting stage successfully; it does not, "
        "by itself, establish biological correctness. The interpretation below separates execution "
        "status from annotation quality.",
        "",
        "## 1. Genome assessment",
        "",
        f"- **Sequences at the configured minimum length:** {fmt_int(assembly.get('sequences_ge_min'))}",
        f"- **Total assembly length:** {fmt_int(assembly.get('total_length'))} bp",
        f"- **Largest sequence:** {fmt_int(assembly.get('largest'))} bp",
        f"- **N50:** {fmt_int(assembly.get('N50'))} bp",
        f"- **Gap bases:** {fmt_int(assembly.get('gap_bases'))} ({gap_fraction:.4f}% of reported assembly length)",
        "",
        "Interpret N50 alongside sequence counts and total length. These values describe continuity; "
        "they do not establish gene-space completeness or rule out contamination. Confirm that the "
        "assembly statistics have passed consistency checks before using them to compare annotations.",
        "",
        "## 2. Repeat discovery and masking",
        "",
        f"- **EDTA repeat discovery:** {'enabled' if run_edta else 'not run; an existing repeat library was supplied'}",
        f"- **RepeatMasker masking:** {'enabled' if run_repeatmasker else 'not run; the supplied assembly/library was used as configured'}",
        "",
        "The annotation predictors were intended to receive the repeat-prepared assembly produced by "
        "the configured repeat branch. Repeat masking reduces the chance that repetitive sequence is "
        "called as genes, but the quality of the repeat library and the masking rate should be checked "
        "in the repeat outputs before finalizing the annotation.",
        "",
        "## 3. Structural annotation",
        "",
    ]

    for method in ("braker4", "helixer"):
        if method not in features.get('gene', {}) and method not in busco:
            continue
        row = features.get("gene", {})
        gene_count = row.get(method, "not available")
        if method == "helixer" and row:
            gene_count = row.get("helixer", gene_count)
        elif method == "braker4" and row:
            gene_count = row.get("braker4", gene_count)
        lines.append(f"- **{method.upper()} predicted genes:** {fmt_int(gene_count)}")

    if "gene" in features:
        gene = features["gene"]
        lines.append(
            f"- The feature comparison reports {fmt_int(gene.get('braker4'))} BRAKER4 genes versus "
            f"{fmt_int(gene.get('helixer'))} Helixer genes."
        )
    lines.extend(
        [
            "",
            "Gene counts are not a quality score by themselves. Differences can reflect model granularity, "
            "transcript selection, and treatment of fragmented or repetitive loci. Check the GFF3/FASTA "
            "identifier consistency and inspect protein length distributions before merging or selecting models.",
            "",
            "## 4. BUSCO completeness",
            "",
        ]
    )

    if busco:
        lines.append(f"BUSCO lineage: **{lineage}**.")
        lines.append("")
        lines.append("| Method | Complete | Single-copy | Duplicated | Fragmented | Missing |")
        lines.append("|---|---:|---:|---:|---:|---:|")
        for method, row in busco.items():
            lines.append(
                f"| {method} | {fmt_pct(row.get('complete_pct'))} | {fmt_pct(row.get('single_copy_pct'))} | "
                f"{fmt_pct(row.get('duplicated_pct'))} | {fmt_pct(row.get('fragmented_pct'))} | "
                f"{fmt_pct(row.get('missing_pct'))} |"
            )
        lines.append("")
        comparable = all(finite_number(row.get(key)) is not None
                         for row in busco.values() for key in ('complete_pct', 'missing_pct'))
        if "braker4" in busco and "helixer" in busco and comparable:
            braker_complete = number(busco["braker4"].get("complete_pct"))
            helixer_complete = number(busco["helixer"].get("complete_pct"))
            braker_missing = number(busco["braker4"].get("missing_pct"))
            helixer_missing = number(busco["helixer"].get("missing_pct"))
            if braker_complete > helixer_complete and braker_missing < helixer_missing:
                lines.append(
                    f"BRAKER4 has the stronger BUSCO result in this comparison: {braker_complete:.1f}% complete "
                    f"versus {helixer_complete:.1f}% for Helixer, and {braker_missing:.1f}% versus "
                    f"{helixer_missing:.1f}% missing. " + BUSCO_SCOPE
                )
            else:
                if helixer_complete > braker_complete and helixer_missing < braker_missing:
                    lines.append(
                        f"Helixer has the stronger BUSCO result in this comparison: {helixer_complete:.1f}% complete "
                        f"versus {braker_complete:.1f}% for BRAKER4, and {helixer_missing:.1f}% versus "
                        f"{braker_missing:.1f}% missing. " + BUSCO_SCOPE
                    )
                else:
                    lines.append(
                        "The BUSCO comparison does not identify a single method as clearly superior on both "
                        "completeness and missing BUSCOs; review the original summaries and structural metrics."
                    )
        elif len(methods) == 1 and comparable:
            method = methods[0]
            complete = number(busco[method].get("complete_pct"))
            missing = number(busco[method].get("missing_pct"))
            lines.append(
                f"The selected method reports {complete:.1f}% complete and {missing:.1f}% missing BUSCOs. "
                "Interpret this together with gene-model structure and contamination checks."
            )
        else:
            lines.append("BUSCO summary values are incomplete; a completeness ranking is unavailable.")
    else:
        lines.append("BUSCO was not run, so completeness-based interpretation is unavailable for this run.")

    lines.extend(
        [
            "",
            "## 5. Functional annotation and next steps",
            "",
            f"- **InterProScan:** {'enabled' if run_interproscan else 'not enabled'}",
            f"- **eggNOG:** {'enabled' if run_eggnog else 'not enabled'}",
            "",
            "For a final annotation decision, review the assembly QC, repeat outputs, GFF3/FASTA "
            "consistency, BUSCO summaries, and contamination evidence together. If the structural "
            "annotation is accepted, functional annotation can be enabled as a separate opt-in stage. "
            "Do not treat a successful workflow status as proof that every biological quality criterion passed.",
            "",
            "## 6. Readiness decision",
            "",
            "This report does not decide whether the annotation is ready for release. That decision needs "
            "the assembly QC, repeat outputs, BUSCO summaries, and any gene origin results reviewed together "
            "for this genome.",
            "",
        ]
    )
    return "\n".join(lines)


def combined_text(summary, interpretation_path):
    return summary.read_text() + "\n\n" + interpretation_path.read_text()


def write_docx(text, output):
    paragraphs = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            paragraphs.append("")
            continue
        line = re.sub(r"^#{1,6}\s*", "", line)
        line = re.sub(r"\*\*(.*?)\*\*", r"\1", line)
        line = re.sub(r"`(.*?)`", r"\1", line)
        line = line.replace("|", "  ")
        paragraphs.append(line)

    body = []
    for paragraph in paragraphs:
        if paragraph:
            body.append(f"<w:p><w:r><w:t xml:space=\"preserve\">{xml_escape(paragraph)}</w:t></w:r></w:p>")
        else:
            body.append("<w:p/>")
    document = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
        "<w:body>"
        + "".join(body)
        + '<w:sectPr><w:pgSz w:w="12240" w:h="15840"/><w:pgMar w:top="1000" w:right="1000" w:bottom="1000" w:left="1000"/></w:sectPr>'
        "</w:body></w:document>"
    )
    content_types = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
        "</Types>"
    )
    relationships = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>'
        "</Relationships>"
    )
    with zipfile.ZipFile(output, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("[Content_Types].xml", content_types)
        archive.writestr("_rels/.rels", relationships)
        archive.writestr("word/document.xml", document)


def pdf_escape(text):
    text = text.encode("latin-1", "replace").decode("latin-1")
    return text.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")


def write_pdf(text, output):
    lines = []
    for raw in text.splitlines():
        line = re.sub(r"^#{1,6}\s*", "", raw.strip())
        line = re.sub(r"\*\*(.*?)\*\*", r"\1", line)
        line = re.sub(r"`(.*?)`", r"\1", line)
        line = line.replace("|", "  ")
        if not line:
            lines.append("")
            continue
        while len(line) > 105:
            split = line.rfind(" ", 0, 105)
            split = split if split > 20 else 105
            lines.append(line[:split])
            line = line[split:].lstrip()
        lines.append(line)

    page_lines = 52
    pages = [lines[index : index + page_lines] for index in range(0, len(lines), page_lines)] or [[""]]
    objects = []
    objects.append(b"<< /Type /Catalog /Pages 2 0 R >>")
    page_ids = [4 + i * 2 for i in range(len(pages))]
    content_ids = [5 + i * 2 for i in range(len(pages))]
    kids = " ".join(f"{page_id} 0 R" for page_id in page_ids)
    objects.append(f"<< /Type /Pages /Kids [{kids}] /Count {len(pages)} >>".encode())
    objects.append(b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>")
    for page, content_id in zip(pages, content_ids):
        stream_lines = ["BT", "/F1 9 Tf", "48 760 Td", "11 TL"]
        for line in page:
            stream_lines.append(f"({pdf_escape(line)}) Tj")
            stream_lines.append("0 -11 Td")
        stream_lines.append("ET")
        stream = "\n".join(stream_lines).encode("latin-1", "replace")
        objects.append(
            f"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 3 0 R >> >> /Contents {content_id} 0 R >>".encode()
        )
        objects.append(b"<< /Length " + str(len(stream)).encode() + b" >>\nstream\n" + stream + b"\nendstream")

    output_bytes = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for object_id, obj in enumerate(objects, start=1):
        offsets.append(len(output_bytes))
        output_bytes.extend(f"{object_id} 0 obj\n".encode())
        output_bytes.extend(obj)
        output_bytes.extend(b"\nendobj\n")
    xref = len(output_bytes)
    output_bytes.extend(f"xref\n0 {len(objects) + 1}\n".encode())
    output_bytes.extend(b"0000000000 65535 f \n")
    for offset in offsets[1:]:
        output_bytes.extend(f"{offset:010d} 00000 n \n".encode())
    output_bytes.extend(
        f"trailer\n<< /Size {len(objects) + 1} /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n".encode()
    )
    output.write_bytes(output_bytes)


def write_html(sample, lineage, assembly, busco, features, interpretation_path,
               output, data_dir):
    data_dir.mkdir(parents=True, exist_ok=True)
    data_path = data_dir / "meristem_annotation_summary_mqc.tsv"
    with data_path.open("w") as handle:
        handle.write("sample\tsection\tmetric\tvalue\n")
        for key, value in assembly.items():
            handle.write(f"{sample}\tassembly\t{key}\t{value}\n")
        for method, row in busco.items():
            for metric in ("complete_pct", "single_copy_pct", "duplicated_pct", "fragmented_pct", "missing_pct"):
                handle.write(f"{sample}\tbusco_{method}\t{metric}\t{row.get(metric, '')}\n")
        for metric, row in features.items():
            for method in ("braker4", "helixer"):
                handle.write(f"{sample}\tfeatures\t{method}_{metric}\t{row.get(method, '')}\n")

    def table(headers, rows):
        result = ['<div class="table"><table><thead><tr>' + "".join(f"<th>{html.escape(h)}</th>" for h in headers) + "</tr></thead><tbody>"]
        for row in rows:
            result.append("<tr>" + "".join(f"<td>{html.escape(str(value))}</td>" for value in row) + "</tr>")
        result.append("</tbody></table></div>")
        return "".join(result)

    busco_table = table(
        ["Method", "Complete", "Single-copy", "Duplicated", "Fragmented", "Missing"],
        [
            [method, fmt_pct(row.get("complete_pct")), fmt_pct(row.get("single_copy_pct")), fmt_pct(row.get("duplicated_pct")), fmt_pct(row.get("fragmented_pct")), fmt_pct(row.get("missing_pct"))]
            for method, row in busco.items()
        ],
    ) if busco else "<p>BUSCO was not run.</p>"
    feature_table = table(
        ["Feature", "BRAKER4", "Helixer"],
        [[metric, row.get("braker4", ""), row.get("helixer", "")] for metric, row in features.items()],
    )
    assembly_table = table([["Metric", "Value"]][0], [[key, value] for key, value in assembly.items()])
    interpretation_html = html.escape(interpretation_path.read_text()).replace("\n", "<br>\n")
    document = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Meristem annotation report — {html.escape(sample)}</title>
<style>{REPORT_CSS}pre{{white-space:pre-wrap}}</style></head>
<body><main><h1>Meristem annotation report — {html.escape(sample)}</h1>
<p class="gen"><em>BUSCO lineage: {html.escape(lineage)} · {GENERATED_BY}</em></p>
<h2>Assembly assessment</h2>{assembly_table}
<h2>BUSCO completeness</h2>{busco_table}
<h2>Annotation feature counts</h2>{feature_table}
<h2>Detailed interpretation</h2><pre>{interpretation_html}</pre>
</main></body></html>"""
    output.write_text(document)


# Same look as Canopy's reports (Canopy bin/canopy_report_html.py), so assembly and annotation
# releases read alike. The block after "Meristem-only elements" styles the parts Canopy has no
# equivalent for: summary cards, notices and the tool guide.
REPORT_CSS = """
:root { --bg:#fff; --fg:#1f2933; --muted:#5f6c7b; --line:#d9dfe5; --head:#f1f4f7; --note:#f3f7f4;
        --accent:#2f6f4f; --code:#eef1f4; --callout:#fff6e0; --callout-line:#c58a00; }
@media (prefers-color-scheme: dark) {
  :root { --bg:#14181c; --fg:#e4e8ec; --muted:#9aa6b2; --line:#333b44; --head:#1e242a; --note:#1a231e;
          --accent:#6fbf94; --code:#252c33; --callout:#2a2414; --callout-line:#e0a82e; }
}
* { box-sizing:border-box; }
body { margin:0 auto; max-width:60rem; padding:2rem 1rem 3rem; background:var(--bg); color:var(--fg);
       font:16px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; }
h1 { font-size:1.8rem; margin:0 0 .25rem; }
h2 { font-size:1.3rem; margin:2.25rem 0 .75rem; padding-bottom:.3rem; border-bottom:1px solid var(--line); }
h3 { font-size:1.05rem; margin:1.5rem 0 .5rem; }
nav { margin:1.25rem 0 0; padding:.75rem 1rem; background:var(--head); border-radius:6px; font-size:.92rem; }
nav ol { margin:0; padding:0; list-style:none; }
nav li { margin:.15rem 0; }
a { color:var(--accent); }
.gen, footer { color:var(--muted); font-size:.88rem; }
footer { margin-top:2.5rem; }
code { font-family:"Courier New",Courier,monospace; font-size:.92em; background:var(--code);
       padding:.05em .3em; border-radius:3px; overflow-wrap:anywhere; }
pre code { padding:0; background:none; overflow-wrap:normal; }
.table { overflow-x:auto; margin:.75rem 0 1rem; }
table { border-collapse:collapse; font-size:.9rem; }
th, td { padding:.35rem .6rem; border:1px solid var(--line); text-align:left; vertical-align:top; }
th { background:var(--head); }
td.num, th.num { text-align:right; font-variant-numeric:tabular-nums; white-space:nowrap; }
blockquote { margin:.75rem 0; padding:.6rem .9rem; background:var(--note); border-left:3px solid var(--accent);
             border-radius:0 6px 6px 0; }
blockquote.callout { background:var(--callout); border-left:5px solid var(--callout-line); }
.notice { margin:.75rem 0; padding:.6rem .9rem; background:var(--note); border-left:3px solid var(--accent);
          border-radius:0 6px 6px 0; }
.notice.warning { background:var(--callout); border-left:5px solid var(--callout-line); }
pre { margin:.75rem 0; padding:.7rem .9rem; overflow-x:auto; background:var(--code); border-radius:6px;
      font-size:.85rem; tab-size:8; }
ul, ol { margin:.6rem 0; padding-left:1.5rem; }
li { margin:.3rem 0; }
hr { margin:2.25rem 0 0; border:0; border-top:1px solid var(--line); }
p { margin:.6rem 0; }
/* Meristem-only elements */
.cards { display:grid; grid-template-columns:repeat(auto-fit,minmax(11rem,1fr)); gap:.75rem; margin:1.25rem 0; }
.card { padding:.7rem .9rem; border:1px solid var(--line); border-radius:6px; background:var(--head); }
.card .label, .card small { display:block; color:var(--muted); font-size:.85rem; }
.card .value { display:block; font-size:1.5rem; font-weight:600; margin:.15rem 0; }
.tool { margin:1.25rem 0; padding:.2rem 1rem .8rem; border:1px solid var(--line); border-radius:6px; }
.tool h2 { margin-top:.8rem; border:0; }
.tool dl { display:grid; grid-template-columns:9rem 1fr; gap:.35rem 1rem; margin:.6rem 0 0; }
.tool dt { font-weight:600; }
.tool dd { margin:0; overflow-wrap:anywhere; }
.badge { display:inline-block; font-size:.8rem; padding:.05rem .5rem; border:1px solid var(--line); border-radius:1rem;
         background:var(--note); }
.search { width:100%; margin:.4rem 0 .6rem; padding:.45rem .6rem; font:inherit; color:var(--fg); background:var(--bg);
          border:1px solid var(--line); border-radius:6px; }
@media (max-width:40rem) { .tool dl { grid-template-columns:1fr; } }
@media print {
  body { max-width:none; padding:0; font-size:10.5pt; }
  nav, .search { display:none; }
  .table { overflow:visible; }
  h2, h3 { break-after:avoid; }
  table, blockquote, pre, .card, .tool, .notice { break-inside:avoid; }
}
"""

GENERATED_BY = ('Generated by Meristem · <a href="https://github.com/Gian77/Meristem">github.com/Gian77/Meristem</a>'
                ' · Developed by Gian M. N. Benucci, © 2026 (MIT License)')
NUMERIC = re.compile(r"^[-+]?[\d,]*\.?\d+\s*(%|bp|kb|Mb|Gb|x)?$")


def safe_url(value):
    """Only local relative links and primary documentation URLs are rendered."""
    if re.match(r"https?://", value, re.I):
        return value
    if value.startswith(('#', './', '../')) or re.match(r'^[A-Za-z0-9_][A-Za-z0-9_.-]*$', value):
        return value
    return None


def inline_markdown(text):
    # Escape raw HTML, and permit only a narrow link syntax with safe URLs.
    escaped = html.escape(text)
    def link(match):
        target = html.unescape(match.group(2))
        url = safe_url(target)
        return f'<a href="{html.escape(url, quote=True)}">{match.group(1)}</a>' if url else match.group(1)
    escaped = re.sub(r'\[([^\]]+)\]\(([^)]+)\)', link, escaped)
    escaped = re.sub(r'`([^`]+)`', r'<code>\1</code>', escaped)
    escaped = re.sub(r'\*\*(.+?)\*\*', r'<strong>\1</strong>', escaped)
    # *italic* (species names), never inside code spans such as `*.gff3`.
    parts = re.split(r'(<code>.*?</code>)', escaped)
    return ''.join(part if part.startswith('<code>') else
                   re.sub(r'(?<![*\w])\*([^*\s](?:[^*]*?[^*\s])?)\*(?![*\w])', r'<em>\1</em>', part)
                   for part in parts)


def markdown_sections(text):
    """Render the headings, tables, lists, and notes used by Meristem reports."""
    lines = text.splitlines()
    result, toc, seen = [], [], {}
    index, list_type = 0, None
    def close_list():
        nonlocal list_type
        if list_type:
            result.append(f'</{list_type}>')
            list_type = None
    while index < len(lines):
        line = lines[index]
        if line.startswith('```'):
            close_list()
            code = []
            index += 1
            while index < len(lines) and not lines[index].startswith('```'):
                code.append(lines[index]); index += 1
            result.append('<pre><code>' + html.escape('\n'.join(code)) + '</code></pre>')
        elif line.startswith('|'):
            close_list()
            rows = []
            while index < len(lines) and lines[index].startswith('|'):
                row = lines[index]
                if not re.fullmatch(r'[|\s:-]+', row):
                    rows.append([cell.strip() for cell in row.strip().strip('|').split('|')])
                index += 1
            result.append('<div class="table"><table>')
            for row_index, row in enumerate(rows):
                tag = 'th' if row_index == 0 else 'td'
                cells = []
                for cell in row:
                    numeric = row_index > 0 and NUMERIC.match(cell.replace('**', ''))
                    attr = ' class="num"' if numeric else ''
                    cells.append(f'<{tag}{attr}>{inline_markdown(cell)}</{tag}>')
                result.append('<tr>' + ''.join(cells) + '</tr>')
            result.append('</table></div>')
            continue
        elif line.startswith('#'):
            close_list()
            match = re.match(r'^(#{1,6})\s+(.+)', line)
            if match:
                title = match.group(2)
                depth = max(2, min(4, len(match.group(1))))
                slug = re.sub(r'[^a-z0-9]+', '-', title.lower()).strip('-') or 'section'
                seen[slug] = seen.get(slug, 0) + 1
                ident = slug if seen[slug] == 1 else f'{slug}-{seen[slug]}'
                result.append(f'<h{depth} id="{ident}">{inline_markdown(title)}</h{depth}>')
                if depth == 2:
                    toc.append((ident, re.sub(r'[*`]', '', title)))
        elif re.match(r'^(- |\d+\. )', line):
            kind = 'ul' if line.startswith('- ') else 'ol'
            if list_type != kind:
                close_list(); result.append(f'<{kind}>'); list_type = kind
            item = [re.sub(r'^(- |\d+\. )', '', line)]
            # A wrapped item continues on indented lines.
            while index + 1 < len(lines) and re.match(r'^ {2,}\S', lines[index + 1]):
                index += 1; item.append(lines[index].strip())
            result.append('<li>' + inline_markdown(' '.join(item)) + '</li>')
        elif line.startswith('> '):
            close_list(); result.append('<blockquote>' + inline_markdown(line[2:]) + '</blockquote>')
        elif re.fullmatch(r'-{3,}', line):
            close_list(); result.append('<hr>')
        elif line.strip():
            close_list()
            paragraph = [line]
            while index + 1 < len(lines) and lines[index + 1].strip() and not re.match(r'^(#|\||```|> |\d+\. |- )', lines[index + 1]):
                index += 1; paragraph.append(lines[index])
            joined = ' '.join(paragraph)
            italic = re.fullmatch(r'_(.+)_|\*([^*].*)\*', joined)
            if italic:
                # A wholly italic paragraph is a generated-on line, shown like Canopy's.
                result.append('<p class="gen"><em>' + inline_markdown(italic.group(1) or italic.group(2)) + '</em></p>')
            else:
                result.append('<p>' + inline_markdown(joined) + '</p>')
        else:
            close_list()
        index += 1
    close_list()
    return '\n'.join(result), toc


def report_page(title, subtitle, body, toc, companion, companion_label):
    """One page in Canopy's layout: title, generated-by line, contents list, sections, footer."""
    navigation = ''.join(f'<li><a href="#{html.escape(key)}">{html.escape(label)}</a></li>' for key, label in toc)
    nav = f'<nav aria-label="Sections"><ol>{navigation}</ol></nav>' if navigation else ''
    url = safe_url(companion)
    companion_link = f' · <a href="{html.escape(url, quote=True)}">{html.escape(companion_label)}</a>' if url and url != '#' else ''
    return f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>{html.escape(title)}</title><style>{REPORT_CSS}</style></head><body>
<main>
<h1>{html.escape(title)}</h1>
<p class="gen"><em>{html.escape(subtitle)}{companion_link}</em></p>
<p class="gen"><em>{GENERATED_BY}</em></p>
{nav}
{body}
</main>
<footer>Self-contained report: no network connection is needed to read it. Use your browser’s Print command for a PDF.</footer>
</body></html>'''


# Tool descriptions describe this repository's invocation, not every upstream mode.
TOOL_CATALOG = [
    ('Assembly statistics', 'Preparation', None, 'VALIDATE_ASSEMBLY', None,
     'Checks the assembly FASTA and summarizes sequence length, continuity, and gaps.',
     'Assembly FASTA', 'assembly_qc/ and assembly statistics TSV',
     'N50 describes continuity, not annotation accuracy. Validate the counters before interpreting the summary.', None),
    ('EDTA', 'Preparation', 'run_edta', 'EDTA_DISCOVERY', 'edta_container',
     'Discovers transposable elements and builds the repeat library used by the masking stage.',
     'Assembly and optional supplied repeat database', 'Repeat library and TE annotation GFF3',
     'A missing published TE GFF is not proof that repeat discovery failed; inspect the native EDTA outputs.', 'https://github.com/oushujun/EDTA'),
    ('RepeatMasker', 'Preparation', 'run_repeatmasker', 'REPEATMASKER', 'repeatmasker_container',
     'Identifies library-matching repeats and softmasks their bases before gene prediction.',
     'Assembly and repeat library', 'Lowercase-masked FASTA and repeat alignments',
     'Masking is not deletion. Repeat-overlapping coding models need evidence review rather than blanket removal.', 'https://www.repeatmasker.org/'),
    ('MMseqs2', 'Evidence preparation', 'cluster_proteins', 'CLUSTER_PROTEINS', 'mmseqs_container',
     'Clusters redundant evidence proteins so BRAKER4 can use a smaller representative set.',
     'Protein evidence FASTA and identity/coverage thresholds', 'Cluster representatives and assignments',
     'Clustering changes the evidence supplied to prediction. These representatives are not the predicted gene set.', 'https://github.com/soedinglab/MMseqs2'),
    ('BRAKER4', 'Structural annotation', 'run_braker4', 'BRAKER4', 'braker4_runner_container',
     'Runs protein-supported gene prediction and model selection through the staged Snakemake workflow.',
     'Masked genome and protein evidence; this parent workflow uses protein-only mode', 'GFF3, predicted proteins, coding sequences, and native logs',
     'Evidence used for prediction is not independent validation. This invocation supplies no RNA-seq input.', 'https://github.com/Gaius-Augustus/BRAKER4'),
    ('Snakemake', 'BRAKER4 component', 'run_braker4', None, None,
     'Schedules and resumes the rules inside BRAKER4.', 'BRAKER4 rules, samples table, and configuration',
     'Native rule logs and intermediate results', 'Meristem schedules the outer task with Nextflow; Snakemake manages its internal rules.', 'https://snakemake.readthedocs.io/'),
    ('ProtHint', 'BRAKER4 component', 'run_braker4', None, None,
     'Derives gene-structure hints from homologous protein evidence.', 'Genome and reference proteins', 'Protein-derived hints',
     'Hint source codes must retain their provenance; a combined code alone does not establish RNA-seq support.', 'https://github.com/gatech-genemark/ProtHint'),
    ('GeneMark', 'BRAKER4 component', 'run_braker4', None, None,
     'Produces gene predictions used in the BRAKER4 training and selection workflow.', 'Genome and configured hints',
     'Gene models and training candidates', 'Intermediate models are distinct from the final selected annotation.', 'https://github.com/Gaius-Augustus/BRAKER'),
    ('AUGUSTUS', 'BRAKER4 component', 'run_braker4', None, None,
     'Predicts exon and intron structures using a trained gene model and hints.', 'Genome, trained parameters, and hints',
     'Candidate gene structures', 'Internal training scores do not measure the accuracy of every final gene.', 'https://github.com/Gaius-Augustus/Augustus'),
    ('TSEBRA', 'BRAKER4 component', 'run_braker4', None, None,
     'Selects between candidate transcript structures using evidence support.', 'Candidate transcripts and hints', 'Selected transcript set',
     'Selection can retain isoforms; transcript duplicates are not necessarily duplicated genomic loci.', 'https://github.com/Gaius-Augustus/TSEBRA'),
    ('compleasm', 'BRAKER4 component', 'run_braker4', None, None,
     'Assesses conserved-marker recovery and supplies marker-based information inside BRAKER4.',
     'Genome or proteins and a lineage dataset', 'Completeness summaries and marker-derived hints',
     'Genome mapping and protein-mode BUSCO are different assessments; marker-guided prediction limits independence.', 'https://github.com/huangnengCSU/compleasm'),
    ('Helixer', 'Structural annotation', 'run_helixer', 'HELIXER', 'helixer_container',
     'Uses the local plant neural-network model to predict gene structures from genomic sequence.',
     'Masked assembly and local HDF5 model', 'Gene annotation GFF3',
     'The GFF must be translated correctly before protein-mode completeness is evaluated; short models need independent support.', 'https://github.com/usadellab/Helixer'),
    ('CDS-to-protein extraction', 'Annotation assessment', 'run_helixer', 'HELIXER_PROTEINS', 'busco_container',
     'Reconstructs Helixer coding sequences in transcript order and translates them for assessment.',
     'GFF3, matching genome, strand, and CDS phases', 'Helixer protein FASTA',
     'Incorrect phase trimming can create artificial stops and depress BUSCO. Verify junction-spanning codons and protein IDs.', 'https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md'),
    ('BUSCO', 'Annotation assessment', 'busco_db', 'ANNOTATION_BUSCO', 'busco_container',
     'Measures recovery of expected conserved marker genes in the predicted proteins.',
     'Protein FASTA and local lineage dataset', 'Complete, single-copy, duplicated, fragmented, and missing marker summaries',
     'Compare the same lineage and protein-selection policy. Completeness is not false-positive rate, and isoforms can inflate duplication.', 'https://busco.ezlab.org/busco_userguide'),
    ('Annotation comparison', 'Annotation assessment', 'both_methods', 'ANNOTATION_COMPARISON', None,
     'Counts annotation features for a side-by-side method comparison.', 'BRAKER4 and Helixer GFF3 files', 'Feature comparison TSV',
     'A larger gene count is not proof of better annotation; feature counts do not measure exact locus agreement.', None),
    ('InterProScan', 'Optional functional annotation', 'interproscan', 'INTERPROSCAN', 'interproscan_container',
     'Assigns protein-family and domain signatures to predicted proteins.', 'BRAKER4 proteins and supplied signature databases',
     'InterPro annotation table', 'Opt-in. Domain absence alone does not prove a false gene.', 'https://interproscan-docs.readthedocs.io/'),
    ('eggNOG-mapper', 'Optional functional annotation', 'eggnog', 'EGGNOG', 'eggnog_container',
     'Transfers functional annotations using orthology assignments.', 'BRAKER4 proteins and local eggNOG database',
     'Orthology and functional annotation tables', 'Opt-in. Functional transfers depend on orthology and database coverage.', 'https://github.com/eggnogdb/eggnog-mapper'),
    ('MultiQC', 'Reporting', None, None, 'multiqc_container',
     'Aggregates supported native QC logs when recognizable inputs are present.', 'Native tool reports recognized by installed modules',
     'MultiQC HTML and data when native inputs are recognized',
     'Meristem renders its custom tables itself; the custom analysis page is not evidence that a native MultiQC module ran.', 'https://seqera.io/multiqc/'),
    ('Nextflow and Apptainer', 'Execution and provenance', None, None, None,
     'Coordinate the parent workflow and provide configured container execution.', 'Workflow, parameters, local inputs, and available images',
     'Task trace, timeline, execution report, and task command files',
     'Successful execution does not establish biological quality. Container tags describe configuration, not measured binary versions.', 'https://www.nextflow.io/docs/latest/'),
]


def selected(value):
    return yes(str(value)) if isinstance(value, (str, bool, int)) else bool(value)


def tool_status(flag, process, config, completed):
    if process and process in completed:
        return 'Observed completed/cached'
    if flag == 'both_methods':
        if not all(key in config for key in ('run_braker4', 'run_helixer')):
            return 'Selection not recorded'
        enabled = selected(config.get('run_braker4')) and selected(config.get('run_helixer'))
    elif flag is None:
        return 'Workflow/reporting component'
    elif flag not in config:
        return 'Selection not recorded'
    else:
        enabled = selected(config[flag])
    if flag in ('interproscan', 'eggnog', 'cluster_proteins'):
        enabled = enabled and selected(config.get('run_braker4'))
    if not enabled:
        return 'Not selected'
    return 'BRAKER4 component; inspect native logs' if process is None else 'Selected; completion not verified here'


def render_tools_report(outdir, config, trace=None, analysis_link=None):
    completed = set()
    if trace:
        for row in read_tsv(trace):
            if row.get('status') in ('COMPLETED', 'CACHED'):
                name = row.get('name', '').split(' (')[0].split(':')[-1]
                completed.add(name)
    lines = ['# Pipeline tools — Meristem', '',
             'This companion guide explains why each tool is present, what it consumes and produces, and how to interpret its output.', '',
             'Selection comes from the supplied run configuration. Completed/cached status is shown only when an explicit task trace supports it. '
             'Nested BRAKER4 components require their native logs. Container references are configured images, not measured executable versions.', '',
             '## Pipeline at a glance', '',
             'Assembly checks → repeat discovery → softmasking → independent gene prediction → protein reconstruction → conserved-marker assessment → interpretation.', '',
             'Optional protein clustering precedes BRAKER4. Optional domain/orthology annotation follows structural prediction.', '',
             '## Run configuration', '', '| Setting | Recorded value |', '|---|---|']
    # Explicit allowlist: never dump arbitrary environment or parameter values.
    for key in ('run_edta', 'run_repeatmasker', 'run_braker4', 'run_helixer', 'cluster_proteins',
                'cluster_min_seq_id', 'cluster_coverage', 'busco_lineage', 'interproscan', 'eggnog'):
        lines.append(f'| {key} | {config.get(key, "not recorded")} |')
    lines.extend(['', '## Tools and their roles', ''])
    overview, toc = markdown_sections('\n'.join(lines))
    cards = []
    for index, entry in enumerate(TOOL_CATALOG):
        name, stage, flag, process, image_key, purpose, inputs, outputs, caveat, source = entry
        status = tool_status(flag, process, config, completed)
        fields = [('Stage', stage), ('Purpose', purpose), ('Inputs', inputs), ('Outputs', outputs), ('Interpretation', caveat)]
        if image_key:
            fields.append(('Configured image', str(config.get(image_key) or 'not recorded; inspect configuration/native logs')))
        if source:
            fields.append(('Documentation', source))
        ident = f'tool-{index}'
        toc.append((ident, name))
        details = []
        lines.extend([f'### {name}', '', f'**Run status:** {status}', ''])
        for label, value in fields:
            rendered = f'<a href="{html.escape(value, quote=True)}">Official documentation</a>' if label == 'Documentation' else html.escape(value)
            details.append(f'<dt>{label}</dt><dd>{rendered}</dd>')
            lines.append(f'- **{label}:** {value}')
        lines.append('')
        cards.append(f'<section class="tool" data-tool="{html.escape(name.lower())}"><h2 id="{ident}">{html.escape(name)}</h2><span class="badge">{html.escape(status)}</span><dl>{"".join(details)}</dl></section>')
    lines.extend(['## Provenance and versions', '',
                  'For measured versions, consult native logs, the staged BRAKER4 checkout, BUSCO summary JSON, and task command files. '
                  'A missing version is unrecorded, not inferred from a filename. The execution trace establishes outer task completion, not every nested tool invocation.', ''])
    text = '\n'.join(lines)
    (outdir / 'pipeline_tools.md').write_text(text)
    write_docx(text, outdir / 'pipeline_tools.docx')
    write_pdf(text, outdir / 'pipeline_tools.pdf')
    body = overview + '<label for="tool-search">Find a tool</label><input class="search" id="tool-search" type="search" placeholder="Search tools by name">' + ''.join(cards)
    body += '<script>document.getElementById("tool-search").addEventListener("input",function(){const q=this.value.toLowerCase();document.querySelectorAll("[data-tool]").forEach(e=>e.hidden=!e.dataset.tool.includes(q));});</script>'
    body += '<h2 id="versions">Provenance and versions</h2><p>' + html.escape(lines[-2]) + '</p>'
    toc.append(('versions', 'Provenance and versions'))
    page = report_page('Tools and methods', 'A practical guide to the annotation workflow, its evidence, and its limitations.', body, toc,
                       analysis_link or '#', 'Open the analysis report' if analysis_link else 'Tools guide')
    (outdir / 'pipeline_tools.html').write_text(page)


def finite_number(value):
    try:
        parsed = float(value)
        return parsed if math.isfinite(parsed) else None
    except (TypeError, ValueError):
        return None


def render_analysis_page(sample, lineage, text, assembly, busco, tools_link, reviewed=False):
    cards = []
    for method, row in busco.items():
        val = finite_number(row.get('complete_pct'))
        shown = f'{val:.1f}%' if val is not None else 'Not measured'
        cards.append(f'<div class="card"><span class="label">{html.escape(method.upper())} · complete BUSCOs</span><strong class="value">{shown}</strong><small>{html.escape(lineage)} · conserved gene recovery</small></div>')
    length = finite_number(assembly.get('total_length'))
    if length is not None:
        cards.append(f'<div class="card"><span class="label">Assembly length</span><strong class="value">{length / 1e6:,.1f} Mb</strong><small>Source statistics; see validation notes</small></div>')
    body, toc = markdown_sections(text)
    note = ('Reviewed quality assessment: reconstructed proteins, reassessed BUSCO summaries, and independently recalculated assembly statistics. '
            'This is a quality reassessment of the completed run, not a new gene-prediction run.') if reviewed else (
            'This report interprets the supplied summary inputs. Protein extraction, isoform policy, and assembly-statistic validity must be checked before ranking methods. '
            'A generated report does not establish overall run success; consult pipeline_info/RUN_STATUS.md.')
    warning = '' if reviewed else ' warning'
    content = '<div class="cards">' + ''.join(cards) + '</div><div class="notice' + warning + '">' + html.escape(note) + '</div>' + body
    return report_page(f'{sample} · Analysis report', 'Results, quality evidence, interpretation, and decisions for plant genome annotation.', content, toc, tools_link, 'Open the tools and methods guide')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", default="Meristem")
    parser.add_argument("--lineage", default="poales_odb10")
    parser.add_argument("--summary", type=Path)
    parser.add_argument("--busco", type=Path)
    parser.add_argument("--comparison", type=Path)
    parser.add_argument("--assembly", type=Path)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--tools-only", action="store_true")
    parser.add_argument("--with-tools", action="store_true")
    parser.add_argument("--tools-config", type=Path)
    parser.add_argument("--trace", type=Path)
    parser.add_argument("--analysis-markdown", type=Path)
    parser.add_argument("--method", choices=('braker4', 'helixer'))
    parser.add_argument("--review-metrics", type=Path)
    parser.add_argument("--tools-link", default="../pipeline_tools.html")
    parser.add_argument("--run-edta", default="false")
    parser.add_argument("--run-repeatmasker", default="false")
    parser.add_argument("--interproscan", default="false")
    parser.add_argument("--eggnog", default="false")
    args = parser.parse_args()

    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', args.sample):
        parser.error('--sample must be a simple identifier containing letters, numbers, dots, underscores, or hyphens')
    args.outdir.mkdir(parents=True, exist_ok=True)
    config = json.loads(args.tools_config.read_text()) if args.tools_config else {}
    if args.tools_only or args.with_tools:
        render_tools_report(args.outdir, config, args.trace,
                            f'{args.sample}_analysis_report.html' if args.with_tools else None)
    if args.tools_only:
        return
    if args.method:
        if not args.analysis_markdown or not args.assembly:
            parser.error('--method requires --analysis-markdown and --assembly')
        text = args.analysis_markdown.read_text()
        page = render_analysis_page(args.sample, args.lineage, text,
                                    parse_key_value_table(args.assembly), {}, args.tools_link)
        (args.outdir / f'{args.sample}.{args.method}.analysis_report.html').write_text(page)
        return
    if not all((args.summary, args.busco, args.comparison, args.assembly)):
        parser.error("analysis requires --summary, --busco, --comparison, and --assembly")
    assembly = parse_key_value_table(args.assembly)
    busco = method_rows(read_tsv(args.busco))
    features = feature_rows(read_tsv(args.comparison))
    reviewed = False
    if args.review_metrics:
        review = json.loads(args.review_metrics.read_text())
        if not args.analysis_markdown:
            parser.error('--review-metrics requires the accompanying --analysis-markdown assessment')
        measured_length = finite_number(assembly.get('total_length'))
        if measured_length is None or measured_length != review.get('assembly', {}).get('total'):
            parser.error('review metrics and assembly summary do not agree')
        if not busco:
            parser.error('reviewed assessment requires reassessed BUSCO summaries')
        for method, row in busco.items():
            evidence = review.get('reassessed_busco', {}).get(method, {})
            measured_complete = finite_number(row.get('complete_pct'))
            if measured_complete is None or measured_complete != evidence.get('Complete percentage'):
                parser.error(f'reviewed BUSCO completeness does not match the supplied {method} summary')
            if review.get('methods', {}).get(method, {}).get('reconstructed_proteins', {}).get('internal_stop') != 0:
                parser.error(f'reviewed proteins for {method} need an explicit zero-internal-stop integrity result')
        reviewed = True
    interpretation_path = args.outdir / f"{args.sample}_annotation_interpretation.md"
    interpretation_path.write_text(
        interpretation(
            args.sample,
            args.lineage,
            assembly,
            busco,
            features,
            yes(args.run_edta),
            yes(args.run_repeatmasker),
            yes(args.interproscan),
            yes(args.eggnog),
        )
    )
    interpretation_text = interpretation_path.read_text()
    write_pdf(interpretation_text, args.outdir / f"{args.sample}_annotation_interpretation.pdf")
    interpretation_body, interpretation_toc = markdown_sections(interpretation_text)
    interpretation_html = report_page(
        f"{args.sample} · Annotation interpretation",
        "Biological quality assessment and limitations.",
        interpretation_body, interpretation_toc, args.tools_link, "Open the tools and methods guide",
    )
    (args.outdir / f"{args.sample}_annotation_interpretation.html").write_text(interpretation_html)
    combined = args.analysis_markdown.read_text() if args.analysis_markdown else combined_text(args.summary, interpretation_path)
    write_docx(combined, args.outdir / f"{args.sample}_annotation_report.docx")
    write_pdf(combined, args.outdir / f"{args.sample}_annotation_report.pdf")
    # Keep the custom data export for consumers. multiqc_report.html stays reserved
    # for what the workflow's MultiQC step wrote.
    write_html(args.sample, args.lineage, assembly, busco, features, interpretation_path,
               args.outdir / 'multiqc_data' / 'meristem_annotation_summary.html', args.outdir / 'multiqc_data')
    analysis_html = render_analysis_page(
        args.sample, args.lineage, combined, assembly, busco,
        'pipeline_tools.html' if args.with_tools else args.tools_link,
        reviewed=reviewed,
    )
    (args.outdir / f'{args.sample}_analysis_report.html').write_text(analysis_html)
    (args.outdir / f'{args.sample}_analysis_report.md').write_text(combined)


if __name__ == "__main__":
    main()
