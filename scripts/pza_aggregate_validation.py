#!/usr/bin/env python3
"""Aggregate validation of the pncA / pyrazinamide catalogue.

CRyPTIC carries no pyrazinamide phenotype (PZA was excluded from the UKMYC5
plate because it only acts at acidic pH), so per-isolate PZA validation is not
possible with our main truth set. The India nationwide study
(Front Microbiol 2025, BioProject PRJNA1155695, CC-BY) phenotyped 2,207
isolates but publishes phenotype only **per mutation**, not per isolate.

This script uses that aggregate: for each of the 171 reported pncA mutations we
compare the observed resistant/susceptible split against the grade our
WHO-imported catalogue assigns. It answers two questions:

  1. Do the mutations we grade "associated with resistance" actually show a
     high resistant fraction in an independent phenotyped collection?
  2. Among mutations the catalogue does NOT contain, are any strongly
     resistance-associated — i.e. determinants a catalogue-bound tool would
     miss but which Dragon still reports as uncatalogued?

This is weaker than a per-isolate benchmark and must be described as such.
"""
import argparse
import re
import sys
import zipfile
from collections import Counter


def sheet_rows(path):
    z = zipfile.ZipFile(path)
    shared = []
    if "xl/sharedStrings.xml" in z.namelist():
        shared = re.findall(r"<t[^>]*>(.*?)</t>",
                            z.read("xl/sharedStrings.xml").decode("utf8", "ignore"))
    name = [n for n in z.namelist() if n.startswith("xl/worksheets/sheet")][0]
    xml = z.read(name).decode("utf8", "ignore")
    out = []
    for r in re.findall(r"<row[^>]*>(.*?)</row>", xml, re.S):
        cells = []
        for m in re.finditer(r'<c\b([^>]*)>(.*?)</c>|<c\b([^>]*)/>', r, re.S):
            attrs = (m.group(1) or m.group(3) or "")
            inner = m.group(2) or ""
            t = re.search(r't="([^"]+)"', attrs)
            t = t.group(1) if t else ""
            v = re.search(r"<v>(.*?)</v>", inner, re.S)
            val = v.group(1) if v else ""
            if t == "s" and val.isdigit():
                val = shared[int(val)]
            cells.append(val)
        out.append(cells)
    return out


def to_short(mut):
    """`L/182/S` → `L182S`; `STOP/187/R` → `*187R`; `A/-11/G` → promoter."""
    parts = mut.split("/")
    if len(parts) != 3:
        return None, None
    ref, pos, alt = (p.strip() for p in parts)
    ref = "*" if ref.upper() == "STOP" else ref
    alt = "*" if alt.upper() == "STOP" else alt
    if pos.startswith("-"):
        return None, f"c.{pos}{ref}>{alt}"      # promoter, nucleotide-level
    return f"{ref}{pos}{alt}", None


def load_catalogue_pnca(path):
    """Return {short_protein_change: grade} and {hgvs_c: grade} for pncA."""
    prot, nuc = {}, {}
    cur, in_pnca = None, False
    hgvs_p = hgvs_c = grade = None
    for line in open(path):
        s = line.strip()
        if s == "[[marker]]":
            in_pnca = False
        if s.startswith("name = "):
            cur = s.split("=", 1)[1].strip().strip('"')
            in_pnca = cur in ("pncA", "pncA_promoter")
        if s == "[[marker.rule]]":
            hgvs_p = hgvs_c = grade = None
        if s.startswith("hgvs_p = "):
            hgvs_p = s.split("=", 1)[1].strip().strip('"')
        if s.startswith("hgvs_c = "):
            hgvs_c = s.split("=", 1)[1].strip().strip('"')
        if s.startswith("grade = "):
            grade = s.split("=", 1)[1].strip().strip('"')
            if in_pnca and grade:
                if hgvs_p:
                    prot.setdefault(hgvs_p, grade)
                elif hgvs_c:
                    nuc.setdefault(hgvs_c, grade)
    return prot, nuc


RESISTANT_GRADES = {"assoc_r", "assoc_r_interim"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table1", required=True, help="Supplementary Table 1 xlsx")
    ap.add_argument("--catalogue", required=True, help="TB catalogue TOML")
    ap.add_argument("--out", default="-")
    args = ap.parse_args()

    rows = sheet_rows(args.table1)
    hdr = [c.strip() for c in rows[0]]
    idx = {h: i for i, h in enumerate(hdr)}
    mut_i = idx.get("Mutations")
    r_i = idx.get("pDST Resistant Isolates")
    s_i = idx.get("pDST Susceptible Isolates")
    if None in (mut_i, r_i, s_i):
        sys.exit(f"unexpected header: {hdr}")

    prot, nuc = load_catalogue_pnca(args.catalogue)
    print(f"[cat] pncA rules: {len(prot)} protein, {len(nuc)} promoter",
          file=sys.stderr)

    records = []
    for row in rows[1:]:
        if len(row) <= max(mut_i, r_i, s_i):
            continue
        mut = (row[mut_i] or "").strip()
        try:
            nR, nS = int(row[r_i] or 0), int(row[s_i] or 0)
        except ValueError:
            continue
        if not mut or (nR + nS) == 0:
            continue
        short, hgvs_c = to_short(mut)
        grade = prot.get(short) if short else nuc.get(hgvs_c)
        records.append({"mut": mut, "short": short or hgvs_c, "nR": nR, "nS": nS,
                        "grade": grade})

    # ── summarise ────────────────────────────────────────────────────────
    def frac(rs):
        R = sum(x["nR"] for x in rs); S = sum(x["nS"] for x in rs)
        return R, S, (R / (R + S) if (R + S) else float("nan"))

    graded_r = [x for x in records if x["grade"] in RESISTANT_GRADES]
    graded_not = [x for x in records if x["grade"] and x["grade"] not in RESISTANT_GRADES]
    uncat = [x for x in records if not x["grade"]]

    fh = sys.stdout if args.out == "-" else open(args.out, "w")
    fh.write("# pncA / pyrazinamide — aggregate catalogue validation\n\n")
    fh.write("Independent collection: India nationwide study, BioProject "
             "PRJNA1155695 (2,207 phenotyped isolates; per-mutation counts).\n"
             "Phenotype is published per MUTATION, not per isolate, so this is an "
             "aggregate concordance analysis, **not** a per-genome sensitivity/"
             "specificity benchmark.\n\n")
    fh.write(f"- pncA mutations reported: **{len(records)}**\n")
    fh.write(f"- present in our WHO-imported catalogue: "
             f"**{len(graded_r) + len(graded_not)}** "
             f"({len(graded_r)} graded resistance-associated, "
             f"{len(graded_not)} graded not-associated/uncertain)\n")
    fh.write(f"- absent from the catalogue: **{len(uncat)}**\n\n")

    fh.write("| mutation set | n mutations | isolates R | isolates S | R fraction |\n")
    fh.write("|---|---|---|---|---|\n")
    for label, rs in (("catalogue: associated with resistance", graded_r),
                      ("catalogue: not associated / uncertain", graded_not),
                      ("absent from catalogue", uncat)):
        R, S, f = frac(rs)
        fh.write(f"| {label} | {len(rs)} | {R} | {S} | "
                 f"{'-' if f != f else f'{100*f:.1f}%'} |\n")

    strong = sorted([x for x in uncat if x["nR"] >= 3 and x["nR"] > x["nS"]],
                    key=lambda x: -x["nR"])
    if strong:
        fh.write("\n## Resistance-associated mutations absent from the catalogue\n\n")
        fh.write("Reported with ≥3 resistant isolates and more resistant than "
                 "susceptible — determinants a catalogue-bound caller cannot "
                 "report, but which Dragon surfaces as uncatalogued.\n\n")
        fh.write("| mutation | R | S |\n|---|---|---|\n")
        for x in strong[:25]:
            fh.write(f"| {x['short'] or x['mut']} | {x['nR']} | {x['nS']} |\n")

    print(f"[out] {len(records)} mutations analysed", file=sys.stderr)


if __name__ == "__main__":
    main()
