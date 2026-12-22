#!/usr/bin/env python3
"""Convert the NCBI AMRFinderPlus database into Dragon typing catalogues.

AMRFinderPlus (and ResFinder/PointFinder) split resistance detection in two: a
large presence/absence set of ACQUIRED genes (blaCTX-M, mecA, vanA...), and a
smaller set of POINT MUTATIONS in chromosomal targets (gyrA, rpoB, 16S/23S
rRNA). Users normally run the two halves as separate tools and join the reports
by hand. Dragon expresses both in one catalogue, so a single alignment pass
reports the genes a genome carries AND the mutations that confer resistance.

THREE SOURCE FILES, because AMRFinderPlus ships them differently:

  AMR_CDS.fa                  nucleotide CDS of acquired genes
                              -> one marker each, with a `gene_presence` rule
  AMR_DNA-<org>.fa / .tsv     nucleotide chromosomal targets (rRNA genes)
                              -> `hgvs_c` rules
  AMRProt-mutation.tsv        protein-level mutations; AMRFinderPlus ships only
                              PROTEIN sequence for these, so the nucleotide CDS
                              is fetched separately (see fetch_targets.py) into
                              mutation_targets_cds.fa -> `hgvs_p` rules

EVERY rule is verified against the reference before being written: protein
mutations against the translated CDS, nucleotide mutations against the target
sequence. A rule whose reference residue or base disagrees is REJECTED, not
emitted. That check is not ceremony — it is what catches a wrong coordinate
convention or a mis-fetched sequence, which otherwise produces a catalogue that
looks right and calls wrong.

Catalogues are emitted per taxgroup: the same codon in the same gene is graded
differently, and numbered against a different reference, in different species.

Two limits that belong in any write-up of results from these catalogues:

  * AMRFinderPlus also screens with HMMs to catch distant homologs of a gene
    family. Dragon aligns nucleotide queries and does not replicate that, so
    highly divergent family members may be missed where AMRFinderPlus finds
    them. That is a difference in method, not a threshold.
  * A `gene_presence` call means the reference allele aligned above the
    configured coverage and identity. It does not prove the gene is intact or
    expressed; a disrupted copy can still align well enough to pass.

Usage:
    python3 scripts/import_amrfinder_catalogue.py --db <amrfinder_db> --out catalogues/amrfinder/
"""

import argparse
import csv
import os
import re
import sys
from collections import defaultdict, OrderedDict

# The AMRFinderPlus reference set is curated but not phenotype-graded the way
# the WHO tuberculosis catalogue is, so rules carry the interim label rather
# than borrowing a confidence the source never asserts.
GRADE = "assoc_r_interim"

_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {}
for _i, _b0 in enumerate(_B):
    for _j, _b1 in enumerate(_B):
        for _k, _b2 in enumerate(_B):
            CODON[_b0 + _b1 + _b2] = _AA[_i * 16 + _j * 4 + _k]


def read_fasta(path):
    name, buf = None, []
    if not os.path.exists(path):
        return
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def drugs_of(*fields):
    """AMRFinderPlus packs several drugs into one `/`-joined subclass field."""
    for f in fields:
        if f:
            ds = [d.strip().lower().replace("_", " ") for d in f.split("/") if d.strip()]
            if ds:
                return ds
    return []


def esc(s):
    return str(s).replace("\\", "\\\\").replace('"', '\\"')


def wrap(seq, w=70):
    return "\n".join(seq[i:i + w] for i in range(0, len(seq), w))


def toml_list(xs):
    return "[" + ", ".join(f'"{esc(x)}"' for x in xs) + "]"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-genes", type=int, default=0,
                    help="cap acquired-gene markers per catalogue (0 = all ~9.8k; "
                         "the full set is a very large query set)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    stats = defaultdict(int)

    # ---------- gene metadata ----------
    meta = {}
    with open(os.path.join(a.db, "ReferenceGeneCatalog.txt")) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            for key in (row.get("allele"), row.get("gene_family")):
                if key and key not in meta:
                    meta[key] = row

    # ---------- acquired genes ----------
    acquired = OrderedDict()
    for h, seq in read_fasta(os.path.join(a.db, "AMR_CDS.fa")):
        p = h.split("|")
        if len(p) < 7 or not seq:
            continue
        name = p[5] or p[4]
        if name and name not in acquired:
            acquired[name] = {"seq": seq.upper(), "prot": p[0],
                              "product": p[6].split(" ")[0]}
    stats["acquired_cds"] = len(acquired)

    # ---------- protein mutation targets (CDS fetched separately) ----------
    targets = {}
    for h, seq in read_fasta(os.path.join(a.db, "mutation_targets_cds.fa")):
        prot = h.split("|")[0]
        gene = h.split("|")[1] if "|" in h else prot
        targets[prot] = {"seq": seq.upper(), "gene": gene}
    stats["mutation_target_cds"] = len(targets)
    if not targets:
        print("WARNING: mutation_targets_cds.fa absent or empty — protein-level "
              "mutations will be skipped. Run fetch_targets.py first.",
              file=sys.stderr)

    # ---------- protein mutations, verified ----------
    prot_rules = defaultdict(lambda: defaultdict(list))   # tax -> prot -> rules
    with open(os.path.join(a.db, "AMRProt-mutation.tsv")) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tax = row.get("#taxgroup") or row.get("taxgroup") or ""
            acc = row.get("accession_version", "")
            sym = row.get("standard_mutation_symbol", "")
            m = re.match(r"^(.+?)_([A-Z*])(\d+)([A-Z*])$", sym)
            if not m:
                stats["prot_skipped_not_substitution"] += 1
                continue
            if acc not in targets:
                stats["prot_skipped_no_cds"] += 1
                continue
            gene, ref_aa, pos, alt_aa = m.group(1), m.group(2), int(m.group(3)), m.group(4)
            seq = targets[acc]["seq"]
            codon = seq[(pos - 1) * 3:(pos - 1) * 3 + 3]
            got = CODON.get(codon, "X")
            if got != ref_aa:
                stats["prot_REJECTED_ref_mismatch"] += 1
                continue
            stats["prot_verified"] += 1
            prot_rules[tax][acc].append({
                "gene": gene, "hgvs": f"{ref_aa}{pos}{alt_aa}",
                "drugs": drugs_of(row.get("subclass"), row.get("class")),
                "cls": row.get("class", ""),
            })

    # ---------- DNA-level mutations, verified ----------
    dna_rules = defaultdict(lambda: defaultdict(list))    # tax -> header -> rules
    dna_seq = {}
    for fn in sorted(os.listdir(a.db)):
        if not (fn.startswith("AMR_DNA-") and fn.endswith(".tsv")):
            continue
        tax = fn[len("AMR_DNA-"):-len(".tsv")]
        fa = os.path.join(a.db, f"AMR_DNA-{tax}.fa")
        seqs = {h.split()[0]: s.upper() for h, s in read_fasta(fa)}
        dna_seq.update(seqs)
        with open(os.path.join(a.db, fn)) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                key = (row.get("#accesion_version@gene_name@gene_symbol:start-stop")
                       or row.get("accesion_version@gene_name@gene_symbol:start-stop") or "")
                sym = row.get("standard_mutation_symbol", "")
                m = re.match(r"^(.+?)_([ACGT])(\d+)([ACGT])$", sym)
                if not m or key not in seqs:
                    stats["dna_skipped"] += 1
                    continue
                gene, ref_b, pos, alt_b = m.group(1), m.group(2), int(m.group(3)), m.group(4)
                s = seqs[key]
                if pos - 1 >= len(s) or s[pos - 1] != ref_b:
                    stats["dna_REJECTED_ref_mismatch"] += 1
                    continue
                stats["dna_verified"] += 1
                dna_rules[tax][key].append({
                    "gene": gene, "hgvs": f"c.{pos}{ref_b}>{alt_b}",
                    "drugs": drugs_of(row.get("subclass"), row.get("class")),
                    "cls": row.get("class", ""),
                })

    # ---------- emit ----------
    taxgroups = sorted(set(prot_rules) | set(dna_rules))
    for tax in taxgroups:
        out = [f'''# {tax.replace("_", " ")} — AMRFinderPlus-derived resistance catalogue
#
# GENERATED by scripts/import_amrfinder_catalogue.py from the NCBI
# AMRFinderPlus database. Do not hand-edit.
#
# Reports BOTH halves of resistance detection in one alignment pass: the
# acquired genes a genome carries (`gene_presence` rules, the ResFinder half)
# and the point mutations that confer resistance (`hgvs_p` / `hgvs_c` rules, the
# PointFinder half).
#
# Every rule below was verified against its reference before being written —
# protein mutations against the translated CDS, nucleotide mutations against
# the target sequence. Rules whose reference residue or base disagreed were
# REJECTED rather than emitted.
#
# LIMITS, which belong in any write-up of results from this catalogue:
#   * AMRFinderPlus also screens with HMMs for distant homologs of a gene
#     family; Dragon aligns nucleotide queries and does not replicate that, so
#     highly divergent family members may be missed.
#   * A `gene_presence` call means the reference allele aligned above the
#     coverage/identity thresholds. It does not prove the gene is intact or
#     expressed.
#
# Grades are `assoc_r_interim`: the AMRFinderPlus set is curated but not
# phenotype-graded the way the WHO tuberculosis catalogue is.

schema_version = 0
organism = "{esc(tax.replace("_", " "))}"
catalogue_version = "amrfinderplus-import-0.1.0"
reference = "NCBI AMRFinderPlus database"
''']
        nmark = nrule = 0

        for acc, rules in sorted(prot_rules.get(tax, {}).items()):
            t = targets[acc]
            out.append(f'\n[[marker]]\nname = "{esc(rules[0]["gene"])}"\nkind = "cds"')
            out.append(f'# AMRFinderPlus protein {acc}; chromosomal mutation target')
            out.append(f'ref_cds = """\n{wrap(t["seq"])}\n"""')
            for r in rules:
                out.append("\n[[marker.rule]]")
                out.append(f'hgvs_p = "{esc(r["hgvs"])}"')
                out.append(f'drugs = {toml_list(r["drugs"])}')
                out.append(f'grade = "{GRADE}"')
                out.append(f'source = "AMRFinderPlus {esc(acc)} ({esc(r["cls"])})"')
                nrule += 1
            nmark += 1

        for key, rules in sorted(dna_rules.get(tax, {}).items()):
            out.append(f'\n[[marker]]\nname = "{esc(rules[0]["gene"])}"\nkind = "noncoding"')
            out.append("coord_start = 1")
            out.append(f'# AMRFinderPlus DNA target {esc(key)}')
            out.append(f'ref_cds = """\n{wrap(dna_seq[key])}\n"""')
            for r in rules:
                out.append("\n[[marker.rule]]")
                out.append(f'hgvs_c = "{esc(r["hgvs"])}"')
                out.append(f'drugs = {toml_list(r["drugs"])}')
                out.append(f'grade = "{GRADE}"')
                out.append(f'source = "AMRFinderPlus {esc(key)} ({esc(r["cls"])})"')
                nrule += 1
            nmark += 1

        ngene = 0
        for name, info in acquired.items():
            if a.max_genes and ngene >= a.max_genes:
                break
            md = meta.get(name, {})
            scope = (md.get("scope") or "").lower()
            if scope and scope != "core":
                pass  # plasmid/acquired: exactly what we want
            dr = drugs_of(md.get("subclass"), md.get("class"))
            if not dr:
                continue
            out.append(f'\n[[marker]]\nname = "{esc(name)}"\nkind = "cds"')
            out.append(f'# acquired gene; {esc(md.get("product_name", info["product"]))}')
            out.append(f'ref_cds = """\n{wrap(info["seq"])}\n"""')
            out.append("\n[[marker.rule]]")
            out.append('event = "gene_presence"')
            out.append(f'drugs = {toml_list(dr)}')
            out.append(f'grade = "{GRADE}"')
            pm = (md.get("pubmed_reference") or "").split(",")[0].strip()
            if pm.isdigit():
                out.append(f'pmid = "{pm}"')
            out.append(f'source = "AMRFinderPlus {esc(info["prot"])}"')
            ngene += 1
            nrule += 1

        slug = tax.lower().replace(" ", "_")
        dest = os.path.join(a.out, f"amrfinder_{slug}.toml")
        with open(dest, "w") as fh:
            fh.write("\n".join(out) + "\n")
        print(f"  {os.path.basename(dest)}: {nmark} mutation markers, "
              f"{ngene} acquired-gene markers, {nrule} rules")

    print("\n=== import summary ===")
    for k in sorted(stats):
        print(f"  {k}: {stats[k]}")
    if stats["prot_REJECTED_ref_mismatch"] or stats["dna_REJECTED_ref_mismatch"]:
        print("  (rejected rules are a feature: their reference residue/base did "
              "not match the fetched sequence, so emitting them would have "
              "produced a catalogue that calls wrong.)")


if __name__ == "__main__":
    main()
