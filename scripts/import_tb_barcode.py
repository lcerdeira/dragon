#!/usr/bin/env python3
"""Add the M. tuberculosis lineage barcode to the TB catalogue.

Source: `barcode.bed` from github.com/jodyphelan/tbdb — the scheme TB-Profiler
uses (Coll et al. 2014, extended, including the M. bovis `La*` lineages).
Columns: chromosome, start(0-based), end, lineage, derived allele, lineage
name, spoligotype, RD.

Using the same scheme TB-Profiler calls from means our lineage assignments are
directly comparable to it, the way the GenoTyphi import makes Typhi comparable
to Mykrobe.

Two details this handles:

* **Derived allele may equal the H37Rv reference.** H37Rv is itself lineage 4,
  so for many lineage-4 SNPs the reference already carries the defining base.
  A genome with that lineage produces no substitution, which is exactly why
  Dragon reads barcode positions directly rather than off a substitution list.
  The count of such SNPs is reported.
* **Window merging.** One marker per SNP would mean >1,100 queries. SNPs closer
  together than the window size share a single marker, cutting the query count
  substantially.
"""
import argparse
import re
import sys
from collections import defaultdict

WINDOW = 120     # bp per barcode marker
MERGE_GAP = 100  # SNPs closer than this share one window


def load_genome(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bed", required=True, help="tbdb barcode.bed")
    ap.add_argument("--genome", required=True, help="H37Rv genome FASTA (NC_000962.3)")
    ap.add_argument("--catalogue", required=True, help="TB catalogue TOML to append to")
    args = ap.parse_args()

    genome = load_genome(args.genome)
    print(f"[in] H37Rv {len(genome)} bp", file=sys.stderr)

    snps = []
    for line in open(args.bed):
        f = line.rstrip("\n").split("\t")
        if len(f) < 5 or not f[2].isdigit():
            continue
        pos = int(f[2])            # 1-based coordinate (BED end)
        lineage, derived = f[3].strip(), f[4].strip().upper()
        if not lineage or derived not in "ACGT" or pos < 1 or pos > len(genome):
            continue
        snps.append({"pos": pos, "lineage": lineage, "derived": derived})
    print(f"[in] {len(snps)} barcode SNPs, "
          f"{len({s['lineage'] for s in snps})} lineages", file=sys.stderr)

    same_as_ref = sum(1 for s in snps if genome[s["pos"] - 1] == s["derived"])
    print(f"[note] {same_as_ref} SNPs whose derived allele EQUALS the H37Rv "
          f"reference base — invisible to substitution-based barcode reading",
          file=sys.stderr)

    # Merge nearby SNPs into shared windows.
    snps.sort(key=lambda s: s["pos"])
    groups, cur = [], []
    for s in snps:
        if cur and s["pos"] - cur[-1]["pos"] <= MERGE_GAP:
            cur.append(s)
        else:
            if cur:
                groups.append(cur)
            cur = [s]
    if cur:
        groups.append(cur)

    markers, barcodes = [], []
    skipped = 0
    for gi, grp in enumerate(groups):
        lo, hi = grp[0]["pos"], grp[-1]["pos"]
        span = hi - lo + 1
        pad = max(WINDOW - span, 0) // 2
        start = lo - 1 - pad
        length = span + 2 * pad
        if start < 0 or start + length > len(genome):
            skipped += len(grp)
            continue
        seq = genome[start : start + length]
        name = f"tbbc_{gi:04d}"
        markers.append((name, seq))
        for s in grp:
            offset = s["pos"] - 1 - start
            assert 0 <= offset < len(seq)
            barcodes.append({"genotype": s["lineage"], "marker": name,
                             "ref_pos": offset, "derived": s["derived"]})

    # Hierarchy: parent is the longest dotted prefix that actually exists.
    known = {b["genotype"] for b in barcodes}

    def parent_of(g):
        parts = g.split(".")
        for i in range(len(parts) - 1, 0, -1):
            cand = ".".join(parts[:i])
            if cand in known:
                return cand
        return None

    with open(args.catalogue, "a") as fh:
        fh.write(
            "\n# ── M. tuberculosis lineage barcode ────────────────────────\n"
            "# Source: barcode.bed from github.com/jodyphelan/tbdb — the scheme\n"
            "# TB-Profiler calls from (Coll et al. 2014, extended; includes the\n"
            "# M. bovis La* lineages), so our calls are directly comparable.\n"
            "# `alt` is the DERIVED allele; for many lineage-4 SNPs that equals\n"
            "# the H37Rv reference base (H37Rv is lineage 4), which is why\n"
            "# Dragon reads barcode positions directly rather than off a\n"
            "# substitution list. Nearby SNPs share one window marker.\n"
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
            fh.write(f'alt = "{b["derived"]}"\n')
            p = parent_of(b["genotype"])
            if p:
                fh.write(f'parent = "{p}"\n')

    rooted = sum(1 for b in barcodes if parent_of(b["genotype"]) is None)
    print(f"[out] {len(markers)} window markers carrying {len(barcodes)} barcode "
          f"SNPs ({rooted} top-level); {skipped} skipped near contig ends",
          file=sys.stderr)
    print(f"[out] merged {len(snps)} SNPs into {len(markers)} queries "
          f"({len(snps)/max(len(markers),1):.1f} SNPs per query)", file=sys.stderr)


if __name__ == "__main__":
    main()
