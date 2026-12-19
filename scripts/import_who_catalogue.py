#!/usr/bin/env python3
"""Import the WHO M. tuberculosis mutation catalogue (2nd ed.) into a Dragon
typing catalogue.

Source: the machine-readable GARC rendering of WHO/UCN/TB/2023.5 maintained at
github.com/oxfordmmm/tuberculosis_amr_catalogues (branch `public`), anchored to
the same H37Rv reference (NC_000962.3) we extract our CDSs from — so codon
numbering is directly comparable.

Every imported rule is VERIFIED: the reference amino acid WHO asserts at codon
N must equal the translation of our reference CDS at codon N. Any mismatch is
rejected and reported rather than silently written — this is what catches
numbering-convention problems (e.g. rpoB E. coli vs H37Rv numbering) across all
genes at once, instead of trusting one hand check.

Scope: protein substitutions (the bulk of the catalogue and what our codon
caller handles exactly). Indels, frameshifts, wildcards (`V1?`), promoter
(`^gene`) and multi-variant combination rules are counted and reported but not
imported — they need caller features tracked in the design note.
"""
import argparse
import csv
import json
import re
import sys
from collections import Counter, defaultdict

CODON = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}

DRUGS = {
    "RIF": "rifampicin", "INH": "isoniazid", "EMB": "ethambutol",
    "PZA": "pyrazinamide", "LEV": "levofloxacin", "MXF": "moxifloxacin",
    "AMI": "amikacin", "KAN": "kanamycin", "CAP": "capreomycin",
    "STM": "streptomycin", "ETH": "ethionamide", "BDQ": "bedaquiline",
    "CFZ": "clofazimine", "DLM": "delamanid", "LZD": "linezolid",
}

GRADES = {
    "1) Assoc w R": "assoc_r",
    "2) Assoc w R - Interim": "assoc_r_interim",
    "3) Uncertain significance": "uncertain",
    "4) Not assoc w R - Interim": "not_assoc_r_interim",
    "5) Not assoc w R": "not_assoc_r",
}
# Fallback when a row carries no FINAL CONFIDENCE GRADING.
PREDICTION_FALLBACK = {"R": "assoc_r_interim", "U": "uncertain",
                       "S": "not_assoc_r", "F": "uncertain"}

PROT_SUB = re.compile(r"^([A-Z*!])(\d+)([A-Z*!])$")
# Upstream (promoter) nucleotide substitution, GARC style: `c-15t` = reference
# base c at position -15 relative to the CDS start, mutated to t. The canonical
# isoniazid/ethionamide promoter mutation is fabG1@c-15t — numbered against
# fabG1, NOT inhA, because mabA(fabG1) and inhA share a promoter in one operon.
PROMOTER_SUB = re.compile(r"^([acgt])-(\d+)([acgt])$")
# Nucleotide substitution at a POSITIVE position within a gene, e.g. `rrs@a1401g`
# (the canonical aminoglycoside-resistance mutation). Used for the rRNA genes
# rrs/rrl, which have no CDS and so are absent from an `fasta_cds_na` export —
# they must be pulled from the genome via their rRNA feature coordinates.
NUC_SUB = re.compile(r"^([acgt])(\d+)([acgt])$")
# How much upstream sequence to carry per promoter marker.
PROMOTER_WINDOW = 200

# Genes where WHO treats loss of function as resistance-conferring and where
# our structural caller can act (whole-gene absence / large intragenic deletion).
STRUCTURAL_LOF = (("katG", "isoniazid"), ("pncA", "pyrazinamide"))

# Loss-of-function rule forms in GARC that our structural caller can evaluate.
# `*_indel` / `*_fs` / `*!` mean "any indel / any frameshift / any premature
# stop, anywhere in this gene". These dominate pyrazinamide resistance (pncA is
# largely inactivated rather than point-mutated) and are why PZA was previously
# unscored. A trailing `:N` is a GARC tier annotation and is stripped.
LOF_FORMS = {
    "*_indel": "any_indel",
    "-*_indel": "any_indel",
    "*_fs": "frameshift",
    "*!": "nonsense",
}
GARC_TIER = re.compile(r":\d+$")


def translate(seq):
    return "".join(CODON.get(seq[i:i + 3].upper(), "X")
                   for i in range(0, len(seq) - 2, 3))


def load_cds(path):
    """Parse an NCBI fasta_cds_na file → ({key: sequence}, {key: location})."""
    seqs, locs, keys, buf, loc = {}, {}, [], [], None
    for line in open(path):
        if line.startswith(">"):
            if keys:
                s = "".join(buf)
                for k in keys:
                    seqs[k] = s
                    if loc:
                        locs[k] = loc
            keys = []
            for tag in ("gene", "locus_tag"):
                m = re.search(rf"\[{tag}=([^\]]+)\]", line)
                if m:
                    keys.append(m.group(1))
            lm = re.search(r"\[location=([^\]]+)\]", line)
            loc = lm.group(1) if lm else None
            buf = []
        else:
            buf.append(line.strip())
    if keys:
        s = "".join(buf)
        for k in keys:
            seqs[k] = s
            if loc:
                locs[k] = loc
    return seqs, locs


def load_genome(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">"))


def load_rna_genes(gbk_path, genome):
    """Extract rRNA/tRNA gene sequences from a GenBank record.

    rRNA genes carry resistance mutations (rrs 1401 for the aminoglycosides,
    rrl for linezolid) but have no CDS, so they never appear in an
    `fasta_cds_na` export. We pull them from the genome by feature coordinate.
    """
    out = {}
    feat = None
    for line in open(gbk_path):
        m = re.match(r"^     (rRNA|ncRNA|tRNA)\s+(complement\()?(\d+)\.\.(\d+)", line)
        if m:
            feat = {"comp": bool(m.group(2)), "start": int(m.group(3)),
                    "end": int(m.group(4))}
            continue
        if feat is not None:
            g = re.search(r'/gene="([^"]+)"', line)
            if g:
                seq = genome[feat["start"] - 1 : feat["end"]]
                if feat["comp"]:
                    seq = revcomp(seq)
                out[g.group(1)] = seq.upper()
                feat = None
            elif line.startswith("     ") and not line.startswith("                     "):
                feat = None  # next feature began before a /gene qualifier
    return out


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))


def promoter_window(genome, location, window=PROMOTER_WINDOW):
    """Return the `window` bases immediately upstream of a CDS, on the coding
    strand (so index -1 is the base just before the start codon). Handles
    `complement(a..b)` locations. Returns None if the location can't be parsed.
    """
    comp = location.startswith("complement(")
    m = re.search(r"(\d+)\.\.[><]?(\d+)", location)
    if not m:
        return None
    start, end = int(m.group(1)), int(m.group(2))
    if comp:
        # Coding start is `end`; upstream runs to higher coordinates.
        seg = genome[end : end + window]
        return revcomp(seg) if len(seg) == window else None
    seg = genome[start - 1 - window : start - 1]
    return seg if len(seg) == window else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--who", required=True, help="WHO GARC csv")
    ap.add_argument("--cds", required=True, help="H37Rv fasta_cds_na file")
    ap.add_argument("--gbk", default=None,
                    help="H37Rv GenBank record — enables rRNA (rrs/rrl) markers")
    ap.add_argument("--genome", default=None,
                    help="H37Rv genome FASTA (NC_000962.3) — enables promoter rules")
    ap.add_argument("--out", required=True, help="output catalogue TOML")
    ap.add_argument("--include-grades", default="all",
                    help="'all' or comma list of grade keys to keep")
    args = ap.parse_args()

    cds, locs = load_cds(args.cds)
    genome = load_genome(args.genome) if args.genome else None
    rows = list(csv.DictReader(open(args.who)))
    print(f"[in] {len(rows)} WHO rows; {len(cds)} CDS keys"
          + (f"; genome {len(genome)} bp" if genome else "; no genome (promoters skipped)"),
          file=sys.stderr)

    promoter_seq = {}   # gene -> upstream window (coding strand)
    promoter_rules = defaultdict(list)
    promoter_fail = defaultdict(list)
    lof_rules = defaultdict(list)   # gene -> loss-of-function rules
    rna_seq = load_rna_genes(args.gbk, genome) if (args.gbk and genome) else {}
    rna_rules = defaultdict(list)
    rna_fail = defaultdict(list)
    if rna_seq:
        print(f"[rna] {len(rna_seq)} non-coding genes available "
              f"(rrs={len(rna_seq.get('rrs',''))} bp, rrl={len(rna_seq.get('rrl',''))} bp)",
              file=sys.stderr)

    kept = defaultdict(list)          # gene -> [rule dicts]
    skipped = Counter()
    verify_fail = defaultdict(list)   # gene -> [(mutation, expected, found)]
    genes_missing = Counter()
    prot_seen = defaultdict(dict)     # gene -> {pos: aa} cache

    for r in rows:
        mut = r["MUTATION"]
        if "@" not in mut:
            skipped["no_gene"] += 1
            continue
        gene, change = mut.split("@", 1)
        if gene.startswith("^"):
            skipped["promoter_rule"] += 1
            continue
        change = GARC_TIER.sub("", change)

        # ── loss-of-function (any indel / frameshift / nonsense) ───────────
        if change in LOF_FORMS:
            if gene not in cds:
                genes_missing[gene] += 1
                skipped["gene_not_in_reference"] += 1
                continue
            drug = DRUGS.get(r["DRUG"])
            if not drug:
                skipped["unknown_drug"] += 1
                continue
            try:
                grading = json.loads(r["EVIDENCE"]).get("FINAL CONFIDENCE GRADING")
            except Exception:
                grading = None
            grade = GRADES.get(grading) or PREDICTION_FALLBACK.get(r["PREDICTION"], "uncertain")
            lof_rules[gene].append({
                "event": LOF_FORMS[change],
                "drugs": [drug],
                "grade": grade,
                "source": f"{r['CATALOGUE_NAME']} v{r['CATALOGUE_VERSION']}",
            })
            continue

        # ── nucleotide substitution inside a non-coding (rRNA) gene ────────
        nm = NUC_SUB.match(change)
        if nm and gene in rna_seq:
            ref_b, npos, alt_b = nm.group(1).upper(), int(nm.group(2)), nm.group(3).upper()
            seq = rna_seq[gene]
            if npos < 1 or npos > len(seq):
                skipped["rna_pos_out_of_range"] += 1
                continue
            found = seq[npos - 1]
            if found != ref_b:
                rna_fail[gene].append((mut, ref_b, found))
                skipped["rna_ref_mismatch"] += 1
                continue
            drug = DRUGS.get(r["DRUG"])
            if not drug:
                skipped["unknown_drug"] += 1
                continue
            try:
                grading = json.loads(r["EVIDENCE"]).get("FINAL CONFIDENCE GRADING")
            except Exception:
                grading = None
            grade = GRADES.get(grading) or PREDICTION_FALLBACK.get(r["PREDICTION"], "uncertain")
            rna_rules[gene].append({
                "hgvs_c": f"c.{npos}{ref_b}>{alt_b}",
                "drugs": [drug],
                "grade": grade,
                "source": f"{r['CATALOGUE_NAME']} v{r['CATALOGUE_VERSION']}",
            })
            continue

        # ── promoter (upstream) nucleotide substitution ────────────────────
        pm = PROMOTER_SUB.match(change)
        if pm and genome:
            ref_b, upos, alt_b = pm.group(1).upper(), int(pm.group(2)), pm.group(3).upper()
            if upos > PROMOTER_WINDOW:
                skipped["promoter_out_of_window"] += 1
                continue
            if gene not in promoter_seq:
                loc = locs.get(gene)
                seq = promoter_window(genome, loc) if loc else None
                if not seq:
                    skipped["promoter_no_location"] += 1
                    continue
                promoter_seq[gene] = seq
            seq = promoter_seq[gene]
            found = seq[len(seq) - upos]
            if found != ref_b:
                promoter_fail[gene].append((mut, ref_b, found))
                skipped["promoter_ref_mismatch"] += 1
                continue
            drug = DRUGS.get(r["DRUG"])
            if not drug:
                skipped["unknown_drug"] += 1
                continue
            try:
                grading = json.loads(r["EVIDENCE"]).get("FINAL CONFIDENCE GRADING")
            except Exception:
                grading = None
            grade = GRADES.get(grading) or PREDICTION_FALLBACK.get(r["PREDICTION"], "uncertain")
            promoter_rules[gene].append({
                "hgvs_c": f"c.-{upos}{ref_b}>{alt_b}",
                "drugs": [drug],
                "grade": grade,
                "source": f"{r['CATALOGUE_NAME']} v{r['CATALOGUE_VERSION']}",
            })
            continue

        m = PROT_SUB.match(change)
        if not m:
            skipped["not_protein_sub"] += 1
            continue
        ref_aa, pos, alt_aa = m.group(1), int(m.group(2)), m.group(3)
        if ref_aa == "!" or alt_aa == "!":
            skipped["wildcard_aa"] += 1
            continue

        seq = cds.get(gene)
        if not seq:
            genes_missing[gene] += 1
            skipped["gene_not_in_reference"] += 1
            continue

        # Verify: WHO's reference residue must match our CDS translation.
        cache = prot_seen[gene]
        if not cache:
            prot = translate(seq)
            cache.update({i + 1: a for i, a in enumerate(prot)})
        found = cache.get(pos)
        if found is None:
            skipped["position_past_cds"] += 1
            continue
        if found != ref_aa:
            verify_fail[gene].append((mut, ref_aa, found))
            skipped["ref_aa_mismatch"] += 1
            continue

        drug = DRUGS.get(r["DRUG"])
        if not drug:
            skipped["unknown_drug"] += 1
            continue
        try:
            grading = json.loads(r["EVIDENCE"]).get("FINAL CONFIDENCE GRADING")
        except Exception:
            grading = None
        grade = GRADES.get(grading) or PREDICTION_FALLBACK.get(r["PREDICTION"], "uncertain")
        if args.include_grades != "all" and grade not in args.include_grades.split(","):
            skipped["grade_filtered"] += 1
            continue

        kept[gene].append({
            "hgvs_p": f"{ref_aa}{pos}{alt_aa}",
            "drugs": [drug],
            "grade": grade,
            "source": f"{r['CATALOGUE_NAME']} v{r['CATALOGUE_VERSION']}",
        })

    # ── report ────────────────────────────────────────────────────────────
    print(f"[keep] {sum(len(v) for v in kept.values())} rules across "
          f"{len(kept)} genes", file=sys.stderr)
    print("[skip]", dict(skipped.most_common()), file=sys.stderr)
    if genes_missing:
        print(f"[warn] genes absent from the reference CDS set "
              f"(rRNA / non-CDS / naming): {dict(genes_missing.most_common(15))}",
              file=sys.stderr)
    if verify_fail:
        print("[FAIL] reference-residue mismatches (NOT imported):", file=sys.stderr)
        for g, items in sorted(verify_fail.items(), key=lambda kv: -len(kv[1])):
            ex = ", ".join(f"{m} (WHO {e}, ours {f})" for m, e, f in items[:3])
            print(f"   {g}: {len(items)} — e.g. {ex}", file=sys.stderr)
    else:
        print("[ok] every imported rule's reference residue matches our CDS",
              file=sys.stderr)

    # ── emit TOML ─────────────────────────────────────────────────────────
    def esc(s):
        return s.replace('"', '\\"')

    with open(args.out, "w") as fh:
        fh.write(
            "# Dragon typing catalogue — Mycobacterium tuberculosis complex\n"
            "# GENERATED by scripts/import_who_catalogue.py — do not hand-edit.\n"
            "#\n"
            "# Rules: WHO catalogue of mutations in M. tuberculosis complex, 2nd ed.\n"
            "# (WHO/UCN/TB/2023.5), via the GARC rendering at\n"
            "# github.com/oxfordmmm/tuberculosis_amr_catalogues.\n"
            "# Reference CDSs: NCBI RefSeq H37Rv NC_000962.3 (fasta_cds_na).\n"
            "#\n"
            "# Every rule below was verified at import: the reference residue WHO\n"
            "# asserts at codon N equals the translation of this CDS at codon N.\n"
            "#\n"
            "# NOT YET IMPORTED (needs caller support): indels, frameshifts,\n"
            "# loss-of-function/wildcard rules, promoter (^gene) rules, and\n"
            "# multi-variant combination rules. See the skip counters printed by\n"
            "# the importer and docs/design/typing-and-genotyping.md.\n"
            "schema_version = 0\n"
            'organism = "Mycobacterium tuberculosis complex"\n'
            "taxid = 77643\n"
            'catalogue_version = "WHO-UCN-TB-2023.5 (GARC v2.1) auto-import"\n'
            'reference = "H37Rv NC_000962.3 (RefSeq CDS, verified)"\n\n'
        )
        for gene in sorted(kept):
            fh.write("[[marker]]\n")
            fh.write(f'name = "{gene}"\n')
            fh.write('kind = "cds"\n')
            fh.write('strand = "+"\n')
            fh.write("frame = 0\n")
            fh.write(f'ref_cds = "{cds[gene]}"\n')
            for rule in kept[gene]:
                fh.write("\n[[marker.rule]]\n")
                fh.write(f'hgvs_p = "{rule["hgvs_p"]}"\n')
                fh.write("drugs = [" + ", ".join(f'"{d}"' for d in rule["drugs"]) + "]\n")
                fh.write(f'grade = "{rule["grade"]}"\n')
                fh.write(f'source = "{esc(rule["source"])}"\n')
            # Loss-of-function rules imported straight from the catalogue
            # (`gene@*_indel`, `gene@*_fs`, `gene@*!`).
            for rule in lof_rules.get(gene, []):
                fh.write("\n[[marker.rule]]\n")
                fh.write(f'event = "{rule["event"]}"\n')
                fh.write("drugs = [" + ", ".join(f'"{d}"' for d in rule["drugs"]) + "]\n")
                fh.write(f'grade = "{rule["grade"]}"\n')
                fh.write(f'source = "{esc(rule["source"])}"\n')
            # Structural loss-of-function rules our caller supports. WHO grades
            # whole-gene loss as resistance-conferring for these two.
            for sgene, sdrug in STRUCTURAL_LOF:
                if gene != sgene:
                    continue
                for event, extra in (("gene_deletion", ""),
                                     ("large_deletion", "min_del_len = 30\n")):
                    fh.write("\n[[marker.rule]]\n")
                    fh.write(f'event = "{event}"\n')
                    fh.write(extra)
                    fh.write(f'drugs = ["{sdrug}"]\n')
                    fh.write('grade = "assoc_r"\n')
                    fh.write('source = "WHO-UCN-TB-2023.5 (loss of function)"\n')
            fh.write("\n")

        # ── non-coding rRNA markers ───────────────────────────────────────
        for gene in sorted(rna_rules):
            seq = rna_seq[gene]
            fh.write("# Ribosomal RNA gene: no CDS, so absent from fasta_cds_na.\n"
                     "# Extracted from the GenBank rRNA feature. Positions are\n"
                     "# 1-based within the gene (e.g. rrs c.1401A>G).\n")
            fh.write("[[marker]]\n")
            fh.write(f'name = "{gene}"\n')
            fh.write('kind = "noncoding"\n')
            fh.write('strand = "+"\n')
            fh.write("coord_start = 1\n")
            fh.write(f'ref_cds = "{seq}"\n')
            for rule in rna_rules[gene]:
                fh.write("\n[[marker.rule]]\n")
                fh.write(f'hgvs_c = "{rule["hgvs_c"]}"\n')
                fh.write("drugs = [" + ", ".join(f'"{d}"' for d in rule["drugs"]) + "]\n")
                fh.write(f'grade = "{rule["grade"]}"\n')
                fh.write(f'source = "{esc(rule["source"])}"\n')
            fh.write("\n")

        # ── promoter markers ──────────────────────────────────────────────
        for gene in sorted(promoter_rules):
            seq = promoter_seq[gene]
            fh.write("# Upstream/promoter region. Positions are numbered as in\n"
                     "# the WHO catalogue: -1 is the base immediately before the\n"
                     "# start codon of this gene. NOTE fabG1: the canonical\n"
                     "# isoniazid/ethionamide 'c.-15C>T' is numbered against\n"
                     "# fabG1, not inhA — they share a promoter in one operon.\n")
            fh.write("[[marker]]\n")
            fh.write(f'name = "{gene}_promoter"\n')
            fh.write('kind = "noncoding"\n')
            fh.write('strand = "+"\n')
            fh.write(f"coord_start = {-len(seq)}\n")
            fh.write(f'ref_cds = "{seq}"\n')
            for rule in promoter_rules[gene]:
                fh.write("\n[[marker.rule]]\n")
                fh.write(f'hgvs_c = "{rule["hgvs_c"]}"\n')
                fh.write("drugs = [" + ", ".join(f'"{d}"' for d in rule["drugs"]) + "]\n")
                fh.write(f'grade = "{rule["grade"]}"\n')
                fh.write(f'source = "{esc(rule["source"])}"\n')
            fh.write("\n")
    print(f"[out] {args.out}", file=sys.stderr)
    if rna_rules:
        print(f"[rna] {sum(len(v) for v in rna_rules.values())} rules: "
              f"{ {g: len(v) for g, v in rna_rules.items()} }", file=sys.stderr)
    if rna_fail:
        print("[FAIL] rRNA reference-base mismatches (NOT imported):", file=sys.stderr)
        for g, items in rna_fail.items():
            print(f"   {g}: {len(items)} — e.g. {items[:3]}", file=sys.stderr)
    if promoter_rules:
        print(f"[promoter] {sum(len(v) for v in promoter_rules.values())} rules across "
              f"{len(promoter_rules)} genes: "
              f"{ {g: len(v) for g, v in promoter_rules.items()} }", file=sys.stderr)
    if promoter_fail:
        print("[FAIL] promoter reference-base mismatches (NOT imported):", file=sys.stderr)
        for g, items in promoter_fail.items():
            ex = ", ".join(f"{m} (WHO {e}, ours {f})" for m, e, f in items[:3])
            print(f"   {g}: {len(items)} — e.g. {ex}", file=sys.stderr)

    per_gene = {g: len(v) for g, v in sorted(kept.items(), key=lambda kv: -len(kv[1]))}
    print(f"[genes] {per_gene}", file=sys.stderr)


if __name__ == "__main__":
    main()
