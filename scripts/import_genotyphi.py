#!/usr/bin/env python3
"""Add the GenoTyphi lineage barcode to the Salmonella Typhi catalogue.

Source: `GenoTyphi_specification.csv` from
github.com/typhoidgenomics/genotyphi — the canonical scheme (Wong et al. 2016,
extended by Dyson & Holt 2021). Each row defines one genotype by a single SNP
at a CT18 genome coordinate.

Dragon anchors barcode SNPs to a *marker* (a query sequence) plus an offset, so
for each SNP we cut a short window of CT18 centred on it and emit that window as
a non-coding marker. Windows are merged when SNPs fall close together.

Two things this has to get right:

* **Derived allele, not "alternative".** The genotype-defining base is the
  `Derived allele` column, which for some genotypes is identical to the CT18
  reference base. Dragon reads barcode positions directly (rather than off a
  substitution list) precisely so those still register.
* **Hierarchy.** `parent` is the longest dotted prefix that actually exists in
  the scheme — intermediate levels are not always defined, and Dragon's
  resolver requires an unbroken ancestral chain.
"""
import argparse
import csv
import re
import sys
from collections import defaultdict

WINDOW = 120  # bp of CT18 carried per barcode marker (SNP sits in the middle)


def load_genome(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True, help="GenoTyphi_specification.csv")
    ap.add_argument("--genome", required=True, help="CT18 genome FASTA (AL513382)")
    ap.add_argument("--catalogue", required=True, help="Typhi catalogue TOML to append to")
    args = ap.parse_args()

    genome = load_genome(args.genome)
    print(f"[in] CT18 {len(genome)} bp", file=sys.stderr)

    rows = []
    with open(args.spec, newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            gt = (r.get("Genotype") or "").strip()
            pos = (r.get("Position in CT18 reference sequence") or "").strip()
            derived = (r.get("Derived allele") or "").strip().upper()
            ref = (r.get("Reference allele (CT18)") or "").strip().upper()
            if not gt or not pos.isdigit() or derived not in "ACGT":
                continue
            rows.append({"gt": gt, "pos": int(pos), "derived": derived, "ref": ref})
    print(f"[in] {len(rows)} barcode SNPs", file=sys.stderr)

    # Verify the CT18 reference base at each coordinate (1-based).
    bad = []
    for r in rows:
        got = genome[r["pos"] - 1].upper()
        if r["ref"] and got != r["ref"]:
            bad.append((r["gt"], r["pos"], r["ref"], got))
    if bad:
        print(f"[FAIL] {len(bad)} reference-base mismatches — check coordinates:",
              file=sys.stderr)
        for gt, p, e, g in bad[:5]:
            print(f"   genotype {gt} @ {p}: spec {e}, CT18 {g}", file=sys.stderr)
        sys.exit(1)
    print("[ok] every SNP's CT18 reference base matches the genome", file=sys.stderr)

    # One marker per SNP (windows are small; merging is unnecessary and would
    # complicate offsets). Marker name encodes the genotype it defines.
    genotypes = {r["gt"] for r in rows}

    def parent_of(gt):
        parts = gt.split(".")
        for i in range(len(parts) - 1, 0, -1):
            cand = ".".join(parts[:i])
            if cand in genotypes:
                return cand
        return None

    markers, barcodes = [], []
    for r in rows:
        half = WINDOW // 2
        start = r["pos"] - 1 - half
        if start < 0 or start + WINDOW > len(genome):
            print(f"[skip] genotype {r['gt']} too close to the contig end",
                  file=sys.stderr)
            continue
        seq = genome[start : start + WINDOW].upper()
        offset = r["pos"] - 1 - start  # index of the SNP inside the window
        assert seq[offset] == r["ref"] or not r["ref"], "window offset wrong"
        name = "gt_" + re.sub(r"[^0-9A-Za-z]", "_", r["gt"])
        markers.append((name, seq))
        barcodes.append({
            "genotype": r["gt"],
            "marker": name,
            "ref_pos": offset,
            "alt": r["derived"],
            "parent": parent_of(r["gt"]),
        })

    with open(args.catalogue, "a") as fh:
        fh.write(
            "\n# ── GenoTyphi lineage barcode ──────────────────────────────\n"
            "# Source: GenoTyphi_specification.csv (typhoidgenomics/genotyphi);\n"
            "# Wong et al. 2016 Nat Commun 7:12827, extended by Dyson & Holt 2021.\n"
            "# One short CT18 window per genotype-defining SNP. `alt` is the\n"
            "# DERIVED allele, which for some genotypes equals the CT18\n"
            "# reference base — Dragon reads barcode positions directly so those\n"
            "# still register. Every window's reference base was verified\n"
            "# against AL513382 at import.\n"
        )
        for name, seq in markers:
            fh.write("\n[[marker]]\n")
            fh.write(f'name = "{name}"\n')
            fh.write('kind = "noncoding"\n')
            fh.write('strand = "+"\n')
            fh.write(f'ref_cds = "{seq}"\n')
        for b in barcodes:
            fh.write("\n[[barcode]]\n")
            fh.write(f'genotype = "{b["genotype"]}"\n')
            fh.write(f'marker = "{b["marker"]}"\n')
            fh.write(f'ref_pos = {b["ref_pos"]}\n')
            fh.write(f'alt = "{b["alt"]}"\n')
            if b["parent"]:
                fh.write(f'parent = "{b["parent"]}"\n')

    rooted = sum(1 for b in barcodes if b["parent"] is None)
    print(f"[out] appended {len(markers)} markers + {len(barcodes)} barcode SNPs "
          f"to {args.catalogue} ({rooted} top-level clades)", file=sys.stderr)


if __name__ == "__main__":
    main()
