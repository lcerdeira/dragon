#!/usr/bin/env python3
"""Generate the Mycoplasma typing catalogues, verifying every rule against the
real reference sequence fetched from NCBI.

Nothing here is transcribed by hand. Each rule declares the residue (or base) it
expects to find at its position, and the script refuses to emit a catalogue if
any expectation fails to match the fetched reference. That check is the whole
point: this organism group carries three numbering traps that silently produce
plausible-but-wrong catalogues.

  1. 23S rRNA positions are conventionally quoted in *E. coli* numbering, which
     for M. genitalium is offset by +13 from the organism's own coordinates
     (A2058 E. coli = 2071 here) and for M. pneumoniae by +5 — except at C2611,
     where it is +6, because an indel sits between the two regions. There is no
     single offset to apply.

  2. M. genitalium's own 23S numbering only yields 2071/2072 in the *L43967.2*
     annotation frame; RefSeq NC_000908.2 annotates the gene one base later. A
     catalogue that does not pin its accession is off by one for half its users.

  3. M. genitalium parC S83/D87 coincide numerically with *E. coli* GyrA S83/D87.
     Assuming "S83 = E. coli numbering" maps the wrong gene entirely.

Mollicutes also use NCBI translation table 4 (TGA = Trp, not stop); the emitted
catalogues declare it. M. genitalium parC carries internal TGA at codons 96 and
100, immediately downstream of the QRDR — under table 11 those read as
premature stops.

Usage:  python3 scripts/import_mycoplasma_catalogue.py --out catalogues/
"""

import argparse
import sys
import textwrap
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# NCBI translation table 4 (Mollicutes): identical to table 11 except TGA=Trp.
_BASES = "TCAG"
_AA11 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE_4 = {}
for _i, _b0 in enumerate(_BASES):
    for _j, _b1 in enumerate(_BASES):
        for _k, _b2 in enumerate(_BASES):
            _c = _b0 + _b1 + _b2
            _aa = _AA11[_i * 16 + _j * 4 + _k]
            CODON_TABLE_4[_c] = "W" if _c == "TGA" else _aa


def fetch(acc, start=None, stop=None):
    url = f"{EUTILS}?db=nuccore&id={acc}&rettype=fasta&retmode=text"
    if start and stop:
        url += f"&seq_start={start}&seq_stop={stop}"
    with urllib.request.urlopen(url, timeout=120) as fh:
        raw = fh.read().decode()
    seq = "".join(l.strip() for l in raw.splitlines() if not l.startswith(">"))
    if not seq:
        sys.exit(f"FATAL: empty sequence for {acc}")
    return seq.upper()


def translate(codon):
    return CODON_TABLE_4.get(codon.upper(), "X")


def codon_at(cds, n):
    """1-based codon number -> the 3-base codon string."""
    return cds[(n - 1) * 3 : (n - 1) * 3 + 3]


class Failure(Exception):
    pass


# --------------------------------------------------------------------------
# Rule tables. `expect` is checked against the fetched reference before output.
# --------------------------------------------------------------------------

# M. genitalium 23S rRNA. Positions are in the L43967.2 / NR_077054.1 frame.
# `ecoli` records the conventional E. coli position for provenance only.
MG_23S_RULES = [
    # (pos, expect_ref_base, alt_base, ecoli_label, grade, note, pmid)
    (2071, "A", "G", "A2058G", "assoc_r",
     "34.7% of 23S-mutant M. genitalium (435/1253)", "41900424"),
    (2071, "A", "T", "A2058T", "assoc_r",
     "11.3% (142/1253); rising 2.8%->12.9% of resistant strains, peak 28.1% in 2020",
     "36358147"),
    (2071, "A", "C", "A2058C", "assoc_r", "0.4% (5/1253)", "41900424"),
    (2072, "A", "G", "A2059G", "assoc_r",
     "52.8% (661/1253), the commonest allele", "41900424"),
    (2072, "A", "C", "A2059C", "assoc_r", "4.3% (54/1253)", "41900424"),
    # A2059T (=2072T) is on commercial assay panels but has never been observed
    # clinically (0/1253 in the largest series, PMID 41900424). Deliberately NOT
    # catalogued; listing it would assert evidence that does not exist.
    #
    # G2057A (=2070A) is likewise omitted: it exists only as an in vitro-induced
    # variant, explicitly never observed clinically (PMID 40462653).
]

# M. genitalium parC QRDR. Codon numbering is the organism's OWN.
# S83I and S83R both have a demonstrated treatment-failure association; the
# remaining variants were reported only in successfully treated infections and
# are therefore graded uncertain rather than resistance-associated.
MG_PARC_RULES = [
    # (codon, expect_ref_aa, alt_aa, grade, note, pmid)
    (83, "S", "I", "assoc_r",
     "52.2% of parC mutants; in 76.2% of moxifloxacin failures vs 7.8% of cures "
     "(P<.001). Absence of any parC S83/D87 change predicts 98.3% cure; S83I "
     "predicts 62.5% failure",
     "32031634"),
    # CORRECTED: S83R is NOT one of the variants seen only in cured infections.
    # Both S83R cases in the pooled cohort FAILED moxifloxacin (2/2, P=.0022).
    # It was graded uncertain here on a misreading; that error would have told a
    # clinician a resistant infection was treatable with moxifloxacin.
    (83, "S", "R", "assoc_r",
     "7.0% of parC mutants; significantly associated with moxifloxacin failure "
     "(2/2 cases failed, P=.0022)",
     "36722416"),
    (83, "S", "N", "uncertain",
     "11.8%; reported only in successfully treated infections", "36722416"),
    (87, "D", "N", "uncertain",
     "19.8%; reported only in successfully treated infections", "36722416"),
    (87, "D", "Y", "uncertain",
     "8.3%; raises moxifloxacin MIC in vitro but reported only in successfully "
     "treated infections", "36722416"),
    (87, "D", "H", "uncertain",
     "1.1%; reported only in successfully treated infections", "36722416"),
]

# M. genitalium gyrA QRDR. gyrA mutations essentially only co-occur with parC
# S83I and are not independently predictive, but they raise failure from 43.2%
# to 80.6% on top of it. Graded interim: real evidence, but conditional on parC.
MG_GYRA_RULES = [
    (95, "M", "I", "assoc_r_interim",
     "commonest gyrA variant; dual parC S83I + gyrA raises failure from 43.2% "
     "(16/37) to 80.6% (25/31), P=.0027. gyrA alone does not appear to confer "
     "moxifloxacin resistance",
     "36722416"),
    (95, "M", "V", "uncertain",
     "less common; potentiating effect not separately demonstrated", "29883482"),
    (99, "D", "N", "assoc_r_interim",
     "potentiates parC S83I (see M95I note); not independently predictive",
     "36722416"),
    (99, "D", "Y", "uncertain",
     "potentiating effect not separately demonstrated", "29883482"),
]

# M. pneumoniae 23S rRNA. Positions are the organism's OWN numbering (the
# literature very often mislabels these as E. coli numbering — E. coli position
# 2063 is a C, so "A2063G" is impossible in that frame).
MP_23S_RULES = [
    (2063, "A", "G", "A2058G", "assoc_r",
     "96.5% of resistant isolates (1229/1274); high-level, erythromycin MIC "
     "32->256 mg/L", "41156703"),
    (2063, "A", "T", "A2063T", "assoc_r", "2.4% (30/1274)", "41156703"),
    (2063, "A", "C", "A2063C", "assoc_r", "0.2% (3/1274)", "41156703"),
    (2064, "A", "G", "A2059G", "assoc_r",
     "0.5% (7/1274); high-level, 14- and 16-membered macrolides", "41156703"),
    # A2067G kept as uncertain but WITHOUT the earlier "low-level resistance"
    # note: the review attributed to it has no A2062G/A2067G MIC data at all
    # (the josamycin 16 mg/L figure belongs to A2058T = A2063T).
    (2067, "A", "G", "A2062G", "uncertain",
     "rare; no MIC or outcome data located for this substitution", None),
    (2617, "C", "G", "C2611G", "uncertain",
     "0.2% (2/1274); low-level, markedly lower MIC than A2063G", "41156703"),
]


def check_noncoding(seq, rules, label):
    """Every rule's expected reference base must match the fetched sequence."""
    for pos, expect, _alt, _lbl, _grade, _note, _pmid in rules:
        got = seq[pos - 1]
        if got != expect:
            raise Failure(f"{label}: position {pos} is {got}, rule expects {expect}")
    print(f"  {label}: {len(rules)} rules, all reference bases verified")


def check_coding(cds, rules, label):
    """Every rule's expected reference residue must match the translated CDS."""
    for codon, expect, _alt, _grade, _note, _pmid in rules:
        got = translate(codon_at(cds, codon))
        if got != expect:
            raise Failure(
                f"{label}: codon {codon} translates to {got} "
                f"({codon_at(cds, codon)}), rule expects {expect}"
            )
    print(f"  {label}: {len(rules)} rules, all reference residues verified")


def wrap_seq(seq):
    return "\n".join(textwrap.wrap(seq, 70))


def emit_noncoding_marker(name, seq, rules, drugs, source):
    out = [f'\n[[marker]]\nname = "{name}"\nkind = "noncoding"']
    out.append("# coord_start = 1: rule positions below are 1-based in this sequence.")
    out.append("coord_start = 1")
    out.append(f'ref_cds = """\n{wrap_seq(seq)}\n"""')
    for pos, expect, alt, ecoli, grade, note, pmid in rules:
        out.append(f"\n[[marker.rule]]")
        out.append(f'hgvs_c = "c.{pos}{expect}>{alt}"')
        out.append(f'drugs = {drugs}')
        out.append(f'grade = "{grade}"')
        out.append(f'source = "{source}"')
        if pmid:
            out.append(f'pmid = "{pmid}"')
        out.append(f'# {ecoli} in E. coli numbering. {note}')
    return "\n".join(out)


def emit_coding_marker(name, cds, rules, drugs, source):
    out = [f'\n[[marker]]\nname = "{name}"\nkind = "cds"']
    out.append(f'ref_cds = """\n{wrap_seq(cds)}\n"""')
    for codon, expect, alt, grade, note, pmid in rules:
        out.append(f"\n[[marker.rule]]")
        out.append(f'hgvs_p = "{expect}{codon}{alt}"')
        out.append(f'drugs = {drugs}')
        out.append(f'grade = "{grade}"')
        out.append(f'source = "{source}"')
        if pmid:
            out.append(f'pmid = "{pmid}"')
        out.append(f"# {note}")
    return "\n".join(out)


def build_genitalium():
    print("M. genitalium G37:")
    s23 = fetch("NR_077054.1")
    parc = fetch("NC_000908.2", 242224, 244569)
    gyra = fetch("NC_000908.2", 4812, 7322)

    check_noncoding(s23, MG_23S_RULES, "23S rRNA")
    check_coding(parc, MG_PARC_RULES, "parC")
    check_coding(gyra, MG_GYRA_RULES, "gyrA")

    # Structural sanity: the QRDR anchor motif and the table-4 TGA codons.
    motif = "".join(translate(codon_at(parc, c)) for c in range(78, 83))
    if motif != "HPHGD":
        raise Failure(f"parC: expected HPHGD at codons 78-82, got {motif}")
    tga = [c for c in range(1, len(parc) // 3) if codon_at(parc, c) == "TGA"]
    print(f"  parC: HPHGD anchor OK; internal TGA (Trp under table 4) at codons {tga}")

    header = f'''# Mycoplasmoides (Mycoplasma) genitalium — resistance catalogue
#
# GENERATED by scripts/import_mycoplasma_catalogue.py. Do not hand-edit; every
# rule below was verified against the fetched reference before this file was
# written.
#
# Reference: G37. 23S rRNA from NR_077054.1 (identical frame to L43967.2);
# parC from NC_000908.2:242224-244569; gyrA from NC_000908.2:4812-7322.
#
# NUMBERING. 23S rule positions are 1-based in the sequence below, which is the
# L43967.2/NR_077054.1 frame: A2058 in the conventional E. coli numbering is
# position 2071 here (+13). RefSeq NC_000908.2 annotates the 23S gene one base
# later than L43967.2, so a gene-relative position taken from RefSeq is off by
# one. parC and gyrA codon numbers are this organism's OWN, not E. coli's --
# note that parC S83/D87 coincide numerically with E. coli GyrA S83/D87, which
# is a standing source of gene mix-ups.
#
# TRANSLATION TABLE 4 is mandatory here: TGA encodes tryptophan, and parC has
# internal TGA codons at 96 and 100, just downstream of the QRDR.
#
# NO LINEAGE BARCODE. M. genitalium has no hierarchical SNP-barcode scheme; its
# typing is mgpB/MG309, and MG309 is a short-tandem-repeat count, which cannot
# be expressed as position+allele. Lineage is therefore out of scope here.
#
# GRADES follow the WHO 5-tier convention. Only parC S83I has a demonstrated
# treatment-failure association; the other parC variants have been found only in
# successfully treated infections and are graded uncertain rather than
# resistance-associated. gyrA variants are graded interim because their effect
# is conditional on parC S83I rather than independent.

schema_version = 0
organism = "Mycoplasmoides genitalium"
taxid = 2097
catalogue_version = "0.1.0-draft"
reference = "G37 (NC_000908.2 / L43967.2)"
translation_table = "4"
'''
    src23 = "23S rRNA domain V; frequencies from a 4,019-isolate series"
    srcq = "parC/gyrA QRDR; see catalogue notes for outcome associations"
    body = (
        emit_noncoding_marker("23S_rRNA", s23, MG_23S_RULES, '["azithromycin"]', src23)
        + emit_coding_marker("parC", parc, MG_PARC_RULES, '["moxifloxacin"]', srcq)
        + emit_coding_marker("gyrA", gyra, MG_GYRA_RULES, '["moxifloxacin"]', srcq)
    )
    return header + body + "\n"


def build_pneumoniae():
    print("M. pneumoniae M129:")
    s23 = fetch("NR_077056.1")
    check_noncoding(s23, MP_23S_RULES, "23S rRNA")

    header = f'''# Mycoplasmoides (Mycoplasma) pneumoniae — resistance catalogue
#
# GENERATED by scripts/import_mycoplasma_catalogue.py. Do not hand-edit; every
# rule below was verified against the fetched reference before this file was
# written.
#
# Reference: M129, 23S rRNA from NR_077056.1 (gene coordinates 120057-122961 in
# NC_000912.1; genome_pos = gene_pos + 120056).
#
# NUMBERING. Rule positions are this organism's OWN 23S numbering, 1-based in
# the sequence below. The literature very frequently mislabels A2063G/A2064G as
# "E. coli numbering" -- they are not: E. coli position 2063 is a C, so A2063G
# is impossible in that frame. The correspondence is A2063=A2058, A2064=A2059,
# A2067=A2062 (offset +5) but C2617=C2611 (offset +6): an indel between the two
# regions means there is NO single offset.
#
# TRANSLATION TABLE 4 (TGA = Trp) applies to this organism. No coding markers
# are catalogued yet, but the declaration must be correct for when they are.
#
# NO LINEAGE BARCODE. P1 adhesin subtyping is recombination-driven sequence
# typing, not a SNP barcode, so it is out of scope. (The closest published
# thing is three flat clade-specific SNPs within P1 type 1 -- a marker panel
# with no parent-child nesting, not a hierarchy.)
#
# SCOPE. Macrolide resistance only. This is nearly the whole clinical picture:
# A2063G alone accounts for ~96.5% of resistant isolates.

schema_version = 0
organism = "Mycoplasmoides pneumoniae"
taxid = 2104
catalogue_version = "0.1.0-draft"
reference = "M129 (NC_000912.1 / NR_077056.1)"
translation_table = "4"
'''
    src = "23S rRNA domain V; frequencies from a 1,272-isolate series"
    body = emit_noncoding_marker(
        "23S_rRNA", s23, MP_23S_RULES, '["azithromycin", "erythromycin"]', src
    )
    return header + body + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="catalogues", help="output directory")
    args = ap.parse_args()

    try:
        mg = build_genitalium()
        mp = build_pneumoniae()
    except Failure as e:
        sys.exit(f"\nFATAL — catalogue NOT written: {e}")

    for name, text in [
        ("mycoplasma_genitalium.toml", mg),
        ("mycoplasma_pneumoniae.toml", mp),
    ]:
        path = f"{args.out}/{name}"
        with open(path, "w") as fh:
            fh.write(text)
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
