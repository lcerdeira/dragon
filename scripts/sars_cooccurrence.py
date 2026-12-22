#!/usr/bin/env python3
"""Validate SARS-CoV-2 typing by Spike substitution co-occurrence with the
known (NCBI-assigned) Pango lineage.

For each genome we know its Pango lineage (requested via `datasets --lineage`).
We check that Thundera's Spike substitution calls include the variant-of-concern-
defining substitutions expected for that lineage. This validates that the same
engine, given a viral catalogue, correctly reads variant-defining changes — it
is NOT a lineage-assignment claim (that is Pangolin/Nextclade's job).
"""
import argparse
import csv
import re
from collections import defaultdict

# Expected Spike VOC-defining substitutions per lineage (well established).
EXPECTED = {
    "B.1.1.7":   ["N501Y", "P681H", "D614G"],           # Alpha
    "B.1.351":   ["K417N", "E484K", "N501Y", "D614G"],  # Beta
    "P.1":       ["K417T", "E484K", "N501Y", "D614G"],  # Gamma
    "B.1.617.2": ["L452R", "T478K", "P681R", "D614G"],  # Delta
    "BA.1":      ["N501Y", "T478K", "Q498R", "P681H", "D614G"],  # Omicron BA.1
    "BA.2":      ["N501Y", "T478K", "Q498R", "P681H", "D614G"],  # Omicron BA.2
}


def spike_changes(calls_field):
    out = set()
    for c in (calls_field or "").split(";"):
        m = re.match(r"Spike_([A-Z]\d+[A-Z*])", c.strip())
        if m:
            out.add(m.group(1))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--typing", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--out", default="-")
    args = ap.parse_args()

    truth = {}
    with open(args.truth) as fh:
        for r in csv.DictReader(fh):
            truth[r["sample"]] = r["lineage"]

    called = {}
    with open(args.typing, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            s = r["genome"].replace(".fa", "")
            called[s] = spike_changes(r.get("resistance_calls", ""))

    # per lineage: fraction of genomes carrying each expected substitution
    per = defaultdict(lambda: defaultdict(lambda: [0, 0]))  # lin -> sub -> [carry, total]
    n_lin = defaultdict(int)
    for s, lin in truth.items():
        if s not in called:
            continue
        n_lin[lin] += 1
        for sub in EXPECTED.get(lin, []):
            per[lin][sub][1] += 1
            if sub in called[s]:
                per[lin][sub][0] += 1

    import sys
    fh = sys.stdout if args.out == "-" else open(args.out, "w")
    fh.write("# SARS-CoV-2 pan-organism validation (Thundera)\n\n")
    fh.write("Spike VOC-defining substitution recovery, by NCBI-assigned Pango "
             "lineage. One engine + one viral catalogue; the lineage label is "
             "the reference truth (not predicted here).\n\n")
    for lin in sorted(per):
        fh.write(f"## {lin} (n={n_lin[lin]} genomes typed)\n\n")
        fh.write("| defining substitution | detected | of typed | recovery |\n")
        fh.write("|---|---|---|---|\n")
        for sub in EXPECTED[lin]:
            c, t = per[lin][sub]
            fh.write(f"| Spike {sub} | {c} | {t} | "
                     f"{'-' if not t else f'{100*c/t:.1f}%'} |\n")
        fh.write("\n")


if __name__ == "__main__":
    main()
