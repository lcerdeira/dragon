#!/usr/bin/env python3
"""Render a clean, clinician-facing typing report from Thundera output.

Input: a `dragon type` per-genome TSV (and the catalogue used). Output: a
self-contained HTML report per genome — no command line for the reader, every
call traceable to a catalogue rule, grade and source, stamped with the catalogue
and engine version. Designed as the deterministic, auditable report layer of the
CAP/CLIA-oriented workflow (Discussion of the manuscript); machine learning, if
added later, would appear only as a clearly separated investigational section.

Deliberately dependency-free (standard library only) so it runs anywhere.

Usage:
  thundera_report.py --typing result.typing.tsv --catalogue mtb.toml \\
      --engine-version "$(dragon --version)" --outdir reports/
  # one <sample>.html per genome, plus index.html
"""
import argparse
import csv
import datetime
import html
import os
import re
import sys

RUO = ("For Research Use Only. Not for use in diagnostic procedures. "
       "Resistance interpretation is based on the referenced catalogue and "
       "must be confirmed by a qualified professional.")

GRADE_CLASS = {
    "Assoc w/ R": "r", "Assoc w/ R - interim": "ri",
    "Uncertain significance": "u",
    "Not assoc w/ R - interim": "s", "Not assoc w/ R": "s",
    "Uncatalogued": "unc",
}


def parse_catalogue_meta(path):
    """Pull organism / catalogue_version / reference from the TOML header
    without a TOML dependency."""
    meta = {}
    if path and os.path.exists(path):
        for line in open(path):
            m = re.match(r'\s*(organism|catalogue_version|reference)\s*=\s*"(.*)"', line)
            if m:
                meta[m.group(1)] = m.group(2)
            if line.strip().startswith("[["):
                break
    return meta


def split_calls(field):
    """`gyrA_S83F(Assoc w/ R);katG_S315T(Assoc w/ R)` → [(gyrA_S83F, grade), …]"""
    out = []
    if field and field != "-":
        for c in field.split(";"):
            c = c.strip()
            m = re.match(r"(.+?)\((.+)\)$", c)
            if m:
                out.append((m.group(1), m.group(2)))
            elif c:
                out.append((c, ""))
    return out


CSS = """
body{font:14px/1.5 -apple-system,Segoe UI,Roboto,sans-serif;color:#1a1a1a;max-width:820px;margin:2rem auto;padding:0 1rem}
h1{font-size:1.5rem;margin:.2rem 0}h2{font-size:1.1rem;border-bottom:2px solid #2a5;padding-bottom:.2rem;margin-top:1.6rem}
.meta{color:#555;font-size:.9rem}.meta b{color:#222}
table{border-collapse:collapse;width:100%;margin:.6rem 0}th,td{text-align:left;padding:.4rem .6rem;border-bottom:1px solid #e2e2e2}
th{background:#f6f8f6;font-weight:600}
.pill{display:inline-block;padding:.05rem .5rem;border-radius:1rem;font-size:.8rem;font-weight:600}
.r{background:#fde8e8;color:#a11}.ri{background:#fdf0e0;color:#a60}.u{background:#eef;color:#446}.s{background:#eafbea;color:#161}.unc{background:#eee;color:#555}
.res{color:#a11;font-weight:600}.sus{color:#161}
.ruo{margin-top:2rem;padding:.7rem 1rem;background:#f6f8f6;border-left:4px solid #999;color:#555;font-size:.85rem}
.foot{margin-top:1rem;color:#888;font-size:.8rem}
"""


def drug_status(calls):
    """Map calls → {drug: (status, [determinants])}. A drug is Resistant if any
    of its determinants is graded resistance-associated."""
    # calls carry grades but not drugs; we present at the determinant level and
    # summarise resistant determinants. (Drug rollup needs the catalogue's
    # drug map; the TSV's resistant_drugs column already gives it — see caller.)
    return calls


def render(sample, row, meta, engine_version):
    calls = split_calls(row.get("resistance_calls", ""))
    resistant_drugs = [d.strip() for d in (row.get("resistant_drugs") or "-").split(";")
                       if d.strip() and d != "-"]
    lineage = row.get("lineage", "-")
    speciation = row.get("speciation", "-")
    markers = [m for m in (row.get("markers_typed") or "").split(";") if m]
    now = datetime.date.today().isoformat()

    def esc(x):
        return html.escape(str(x))

    parts = [f"<!doctype html><meta charset=utf-8><title>Thundera report — {esc(sample)}</title>",
             f"<style>{CSS}</style>",
             f"<h1>Resistance &amp; lineage report</h1>",
             "<div class=meta>",
             f"<div><b>Sample:</b> {esc(sample)}</div>",
             f"<div><b>Organism:</b> {esc(meta.get('organism','—'))}</div>",
             f"<div><b>Catalogue:</b> {esc(meta.get('catalogue_version','—'))} "
             f"(reference {esc(meta.get('reference','—'))})</div>",
             f"<div><b>Engine:</b> Thundera / {esc(engine_version)}</div>",
             f"<div><b>Report date:</b> {now}</div>",
             "</div>"]

    # Resistance summary
    parts.append("<h2>Predicted resistance</h2>")
    if resistant_drugs:
        parts.append("<div><span class=res>Resistance predicted to:</span> "
                     + ", ".join(esc(d) for d in sorted(resistant_drugs)) + ".</div>")
    else:
        parts.append("<div class=sus>No resistance-associated determinant catalogued for this genome.</div>")

    # Determinants, split for clinical readability: resistance-associated first,
    # then variants for review, with benign/neutral changes collapsed to a count
    # (as TB-Profiler separates dr_variants from other_variants).
    assoc = [(c, g) for c, g in calls if g in ("Assoc w/ R", "Assoc w/ R - interim")]
    review = [(c, g) for c, g in calls if g == "Uncatalogued"]
    benign = [(c, g) for c, g in calls
              if g in ("Not assoc w/ R", "Not assoc w/ R - interim", "Uncertain significance")]

    if assoc:
        parts.append("<h2>Resistance determinants</h2><table>"
                     "<tr><th>Determinant</th><th>Grade</th></tr>")
        for change, grade in assoc:
            cls = GRADE_CLASS.get(grade, "unc")
            parts.append(f"<tr><td>{esc(change)}</td>"
                         f"<td><span class='pill {cls}'>{esc(grade)}</span></td></tr>")
        parts.append("</table>")

    if review:
        parts.append("<h2>Uncatalogued variants for review</h2>"
                     "<div class=meta>Changes in interrogated genes not present in "
                     "the catalogue — reported for expert review; not an automated "
                     "resistance call. (A fixed-panel caller cannot surface these.)</div>"
                     "<table><tr><th>Variant</th></tr>")
        for change, _ in review:
            parts.append(f"<tr><td>{esc(change)}</td></tr>")
        parts.append("</table>")

    if benign:
        parts.append(f"<div class=meta style='margin-top:.6rem'>"
                     f"{len(benign)} further variant(s) graded not-associated or "
                     f"uncertain are omitted from the summary above.</div>")

    # Lineage / speciation
    parts.append("<h2>Lineage &amp; genotype</h2><table>")
    parts.append(f"<tr><th>Lineage / genotype</th><td>{esc(lineage)}</td></tr>")
    if speciation and speciation != "-":
        parts.append(f"<tr><th>Speciation</th><td>{esc(speciation)}</td></tr>")
    parts.append("</table>")

    # Callability / QC
    parts.append("<h2>Quality &amp; coverage</h2>")
    parts.append(f"<div class=meta>Markers interrogated: <b>{len(markers)}</b>. "
                 "A determinant can only be called where its marker was covered; "
                 "absence of a call is not evidence of susceptibility unless the "
                 "marker was interrogated.</div>")

    parts.append(f"<div class=ruo><b>Interpretation.</b> {RUO}</div>")
    parts.append("<div class=foot>Grades follow the source catalogue "
                 "(WHO 5-tier where applicable). Every call above is reproducible "
                 "from the stated catalogue and engine version.</div>")
    return "".join(parts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--typing", required=True, help="dragon type per-genome TSV")
    ap.add_argument("--catalogue", default=None, help="catalogue TOML (for header metadata)")
    ap.add_argument("--engine-version", default="unknown")
    ap.add_argument("--outdir", default="reports")
    ap.add_argument("--max", type=int, default=0, help="limit number of reports (0 = all)")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    meta = parse_catalogue_meta(args.catalogue)

    rows = list(csv.DictReader(open(args.typing, newline=""), delimiter="\t"))
    if args.max:
        rows = rows[: args.max]

    index = ["<!doctype html><meta charset=utf-8><title>Thundera reports</title>",
             f"<style>{CSS}</style><h1>Thundera reports</h1>",
             f"<div class=meta>{html.escape(meta.get('organism','—'))} · "
             f"{html.escape(meta.get('catalogue_version','—'))} · {len(rows)} samples</div>",
             "<table><tr><th>Sample</th><th>Resistant to</th><th>Lineage</th></tr>"]
    for row in rows:
        sample = row["genome"]
        out = render(sample, row, meta, args.engine_version)
        fn = re.sub(r"[^0-9A-Za-z._-]", "_", sample) + ".html"
        open(os.path.join(args.outdir, fn), "w").write(out)
        rd = row.get("resistant_drugs", "-")
        index.append(f"<tr><td><a href='{html.escape(fn)}'>{html.escape(sample)}</a></td>"
                     f"<td>{html.escape(rd)}</td><td>{html.escape(row.get('lineage','-'))}</td></tr>")
    index.append("</table>")
    open(os.path.join(args.outdir, "index.html"), "w").write("".join(index))
    print(f"[out] {len(rows)} reports + index.html in {args.outdir}/", file=sys.stderr)


if __name__ == "__main__":
    main()
