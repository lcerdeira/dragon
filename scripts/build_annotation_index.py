#!/usr/bin/env python3
"""Build a coordinate -> product lookup from RefSeq GFF, for naming search hits.

A BLAST hit tells you WHERE you matched. What a user actually wants is WHAT
they matched — the gene and its product. Doing that by realigning against a
protein set is a second expensive pass, and for a collection-scale index it is
the wrong shape of work entirely.

It is unnecessary when the collection was built from annotated assemblies: the
GFF already says that contig X, 1200-2400 is `gyrA`, "DNA gyrase subunit A".
Once a hit lands at contig:start-stop, naming it is a lookup.

Note what this does NOT come from. ATB's `amrfinderplus.parquet` lists which
AMR genes each genome carries but has no coordinates, so it cannot answer
"what is at this position" — it can only say "this genome carries blaCTX-M
somewhere". Both are useful and they are different questions; this file answers
the first.

Output: one JSONL per collection, sorted by (contig, start), so a hit is
resolved by bisection rather than a scan.

Usage:
    python3 scripts/build_annotation_index.py --gff-dir <dir> --out features.jsonl
"""

import argparse
import glob
import json
import os
import re
import sys

# GFF types worth naming. Pseudogenes and regulatory features are kept: a hit
# landing in one is information, not noise.
WANTED = {"CDS", "gene", "rRNA", "tRNA", "ncRNA", "tmRNA", "pseudogene",
          "riboswitch", "regulatory_region"}


def unescape(v):
    return re.sub(r"%([0-9A-Fa-f]{2})", lambda m: chr(int(m.group(1), 16)), v)


def attrs(field):
    out = {}
    for kv in field.split(";"):
        if "=" in kv:
            k, _, v = kv.partition("=")
            out[k.strip()] = unescape(v.strip())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gff-dir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    files = sorted(glob.glob(os.path.join(a.gff_dir, "*.gff")))
    if not files:
        sys.exit(f"no .gff files in {a.gff_dir}")

    rows, skipped = [], 0
    for path in files:
        genome = os.path.basename(path)[:-4]
        with open(path, errors="replace") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] not in WANTED:
                    continue
                at = attrs(f[8])
                product = at.get("product") or at.get("Note") or ""
                name = at.get("gene") or at.get("Name") or at.get("locus_tag") or ""
                # A feature with neither a name nor a product cannot name a hit.
                if not product and not name:
                    skipped += 1
                    continue
                try:
                    start, end = int(f[3]), int(f[4])
                except ValueError:
                    continue
                rows.append({
                    "genome": genome, "contig": f[0], "start": start, "end": end,
                    "strand": f[6], "type": f[2], "gene": name,
                    "product": product, "locus": at.get("locus_tag", ""),
                })

    # Sorted so lookup is a bisection on (contig, start).
    rows.sort(key=lambda r: (r["genome"], r["contig"], r["start"]))
    with open(a.out, "w") as out:
        for r in rows:
            out.write(json.dumps(r, separators=(",", ":")) + "\n")

    genomes = len({r["genome"] for r in rows})
    kinds = {}
    for r in rows:
        kinds[r["type"]] = kinds.get(r["type"], 0) + 1
    print(f"{a.out}: {len(rows):,} features across {genomes} genomes")
    print(f"  by type: {dict(sorted(kinds.items(), key=lambda x: -x[1]))}")
    print(f"  skipped (no name and no product): {skipped:,}")
    named = sum(1 for r in rows if r["product"])
    print(f"  with a product name: {named:,} ({100.0*named/max(len(rows),1):.1f}%)")


if __name__ == "__main__":
    main()
