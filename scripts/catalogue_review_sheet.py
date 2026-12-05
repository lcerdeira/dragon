#!/usr/bin/env python3
"""Emit a per-rule review sheet for a catalogue, for expert sign-off.

"Have an expert review the catalogue" is not an actionable task; reviewing 2,375
rules in a TOML file certainly is not. This turns it into one: one row per rule,
carrying everything the reviewer needs to judge it (position, the reference
residue as verified against the real sequence, the change, the assigned grade,
the drugs, the evidence note and its citation) plus empty columns for their
verdict.

The output is a CSV, so it opens in a spreadsheet and comes back as a diffable
artefact. Completed sheets are the provenance record a laboratory-developed test
needs: who approved which rule, when, and on what evidence.

Usage:
    python3 scripts/catalogue_review_sheet.py catalogues/*.toml --out review/
    python3 scripts/catalogue_review_sheet.py catalogues/x.toml --ungraded-only
"""

import argparse
import csv
import os
import sys

try:
    import tomllib
except ModuleNotFoundError:  # Python < 3.11
    try:
        import tomli as tomllib
    except ModuleNotFoundError:
        sys.exit("needs Python 3.11+ (tomllib) or `pip install tomli`")

# Reviewer-facing columns, left blank for them to fill.
REVIEW_COLS = [
    "reviewer_verdict",  # agree | change-grade | remove | needs-discussion
    "reviewer_grade",  # if change-grade: the grade they propose
    "reviewer_citation",  # a better/primary citation, if they have one
    "reviewer_comment",
    "reviewer_initials",
    "reviewer_date",
]

CODON_TABLE_4 = None  # built lazily only if a Mollicute catalogue is seen


def build_table(mollicute):
    bases = "TCAG"
    aa11 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
    t = {}
    for i, b0 in enumerate(bases):
        for j, b1 in enumerate(bases):
            for k, b2 in enumerate(bases):
                c = b0 + b1 + b2
                aa = aa11[i * 16 + j * 4 + k]
                t[c] = "W" if (mollicute and c == "TGA") else aa
    return t


def clean(seq):
    """Catalogue sequences may be wrapped TOML multi-line strings."""
    return "".join(seq.split()).upper()


def observed_ref(marker, rule, table):
    """What the reference actually carries at this rule's position.

    Reported so the reviewer can see the rule was checked against sequence, not
    transcribed from a paper — the numbering conventions in this area are the
    single commonest source of silently-wrong catalogues.
    """
    seq = clean(marker.get("ref_cds", ""))
    if not seq:
        return "", ""
    hp = rule.get("hgvs_p")
    if hp:
        # e.g. "S83I" -> codon 83
        digits = "".join(c for c in hp if c.isdigit())
        if not digits:
            return "", ""
        codon = int(digits)
        cod = seq[(codon - 1) * 3 : (codon - 1) * 3 + 3]
        return f"codon {codon}", f"{cod}={table.get(cod, 'X')}"
    hc = rule.get("hgvs_c")
    if hc:
        # e.g. "c.2071A>G" or "c.-15C>T"
        body = hc[2:] if hc.startswith("c.") else hc
        num = ""
        for ch in body:
            if ch.isdigit() or (ch == "-" and not num):
                num += ch
            else:
                break
        if not num or num == "-":
            return "", ""
        pos = int(num)
        coord_start = marker.get("coord_start", 1)
        idx = pos - coord_start
        if 0 <= idx < len(seq):
            return f"nt {pos}", seq[idx]
        return f"nt {pos}", "OUT-OF-RANGE"
    if rule.get("event"):
        return f"structural: {rule['event']}", "n/a"
    return "", ""


def rows_for(path):
    with open(path, "rb") as fh:
        cat = tomllib.load(fh)
    mollicute = str(cat.get("translation_table", "11")) == "4"
    table = build_table(mollicute)

    out = []
    for marker in cat.get("marker", []):
        for rule in marker.get("rule", []):
            where, ref_obs = observed_ref(marker, rule, table)
            change = rule.get("hgvs_p") or rule.get("hgvs_c") or rule.get("event", "")
            out.append(
                {
                    "organism": cat.get("organism", ""),
                    "catalogue_version": cat.get("catalogue_version", ""),
                    "reference": cat.get("reference", ""),
                    "translation_table": "4" if mollicute else "11",
                    "marker": marker.get("name", ""),
                    "marker_kind": marker.get("kind", ""),
                    "change": change,
                    "position": where,
                    "reference_observed": ref_obs,
                    "grade": rule.get("grade", ""),
                    "drugs": ";".join(rule.get("drugs", [])),
                    "evidence_note": rule.get("source", ""),
                    "citation": rule.get("pmid", "") or rule.get("doi", ""),
                    **{c: "" for c in REVIEW_COLS},
                }
            )
    return out, cat


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("catalogues", nargs="+")
    ap.add_argument("--out", default="review", help="output directory")
    ap.add_argument(
        "--ungraded-only",
        action="store_true",
        help="only rules lacking a citation — the ones review must not skip",
    )
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    for path in args.catalogues:
        rows, cat = rows_for(path)
        if args.ungraded_only:
            rows = [r for r in rows if not r["citation"]]
        if not rows:
            print(f"{path}: no rules to review")
            continue
        base = os.path.splitext(os.path.basename(path))[0]
        dest = os.path.join(args.out, f"{base}.review.csv")
        with open(dest, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        n_cited = sum(1 for r in rows if r["citation"])
        print(
            f"{dest}: {len(rows)} rules "
            f"({n_cited} with a citation, {len(rows) - n_cited} without) "
            f"— {cat.get('organism', '?')} {cat.get('catalogue_version', '')}"
        )


if __name__ == "__main__":
    main()
