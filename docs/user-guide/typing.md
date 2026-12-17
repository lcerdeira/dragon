# Resistance & lineage typing (`dragon type`)

Dragon can type an indexed genome collection for antimicrobial resistance and
lineage/genotype in a single alignment pass, using a human-readable catalogue.
This is the engine behind **Thundera**, the catalogue-driven typing tool built
on Dragon.

## The idea: the catalogue is the query

Instead of pre-compiling a probe for every catalogued allele (as k-mer panel
tools do), Dragon uses the catalogue's **reference coding sequence as the
query** and aligns it against the collection. Because the query is the reference
gene, a mismatch column is a variant of the sampled genome and its codon number
is intrinsic to the query position. A determinant such as `gyrA S83L` is
therefore a property of the alignment — resolved once and reported across every
genome carrying that allele (align-once, report-everywhere).

Adding a mutation is a single line of HGVS in a catalogue file — no probe
construction, no recompilation.

## Quick start

```bash
# type an indexed collection against a catalogue
dragon type -i my_index -c catalogues/mycobacterium_tuberculosis.toml -o result

# outputs:
#   result.typing.tsv   — per genome: lineage, resistant drugs, determinants, markers
#   result.alleles.tsv  — corpus-wide allele frequencies
```

Key flags: `--min-identity` / `--min-query-coverage` (marker-hit thresholds),
`--max-target-seqs 0` (no cap — type every carrier), `--min-chain-score 0`
(short markers such as lineage-barcode windows).

## Catalogues

One TOML file per organism defines everything; adding a pathogen means writing a
catalogue, not code. Shipped catalogues live in `catalogues/`:

| Organism | Contents |
|---|---|
| `mycobacterium_tuberculosis.toml` | WHO 2nd-ed. catalogue (2,375 rules, 20 genes) + TB-Profiler lineage barcode |
| `salmonella_typhi.toml` | CT18 QRDR + GenoTyphi lineage barcode |
| `sars_cov_2.toml` | nsp5/3CLpro (nirmatrelvir) + Spike VOC markers |
| `mycoplasma_genitalium.toml` | 23S rRNA (azithromycin) + parC/gyrA QRDR (moxifloxacin) |
| `mycoplasma_pneumoniae.toml` | 23S rRNA (macrolides) |
| `amrfinder/amrfinder_escherichia.toml` | AMRFinderPlus-derived: 1,171 acquired genes + 274 point mutations |

A catalogue declares:

```toml
[[marker]]                 # a gene/region used as a query
name = "rpoB"
kind = "cds"               # cds | noncoding
ref_cds = "ATG…"           # the reference sequence Dragon aligns with

[[marker.rule]]            # a resistance rule, keyed by HGVS
hgvs_p = "S450L"
drugs = ["rifampicin"]
grade = "assoc_r"          # WHO 5-tier grading
source = "WHO-UCN-TB-2023.5"

[[barcode]]                # a lineage-defining SNP
genotype = "4.3.1"
marker = "…"
ref_pos = 1234
alt = "T"
parent = "4.3"
```

Rules can also be non-coding (`hgvs_c`, e.g. promoter `c.-15C>T`) or structural:

| `event` | Fires when | Typical use |
|---|---|---|
| `gene_presence` | the gene aligned above threshold | acquired genes — `blaCTX-M`, `mecA`, `vanA` |
| `gene_deletion` | the gene did not align at all | loss of `katG` → isoniazid resistance |
| `large_deletion` | a `Del` run ≥ `min_del_len` | partial gene loss |
| `any_indel` | any indel inside the marker | WHO `gene@*_indel` rules (`pncA`) |
| `frameshift` | a genuine frame break | WHO `gene@*_fs` rules |
| `nonsense` | a premature stop | WHO `gene@*!` rules |

Loss-of-function is detected from the alignment, with no read mapping. Note the
asymmetry between the first two: **presence is evidence in every input mode**
(a gene that aligned is carried, however the sample was sequenced), while
**absence is only interpretable on whole-genome input** — see Input modes below.

## AMRFinderPlus / ResFinder-style catalogues

AMRFinderPlus and ResFinder/PointFinder split resistance detection in two: a
large presence/absence set of acquired genes, and a smaller set of point
mutations in chromosomal targets. They are normally run as separate tools and
the reports joined by hand. Dragon reports both from one alignment pass:

```bash
python3 scripts/import_amrfinder_catalogue.py --db <amrfinder_db> --out catalogues/amrfinder/
dragon type -i idx -c catalogues/amrfinder/amrfinder_escherichia.toml -o result
```

The importer verifies every rule against its reference — protein mutations
against the translated CDS, nucleotide mutations against the target sequence —
and rejects any whose reference residue disagrees. On the current database that
is 1,207 protein and 76 DNA mutations verified across 24 organisms, with 19
rejected.

Two limits to state wherever these results are reported: AMRFinderPlus also
screens with HMMs for distant homologs of a gene family, which nucleotide
alignment does not replicate; and a `gene_presence` call means the reference
allele aligned above threshold, not that the gene is intact or expressed.

Catalogues are generated and verified programmatically (`scripts/
import_who_catalogue.py`, `import_genotyphi.py`, `import_tb_barcode.py`): every
rule's reference residue is checked against the CDS translation at import, so
numbering-convention errors are caught rather than trusted.

## What it reports

- **Resistance** — per drug, with WHO 5-tier grade and provenance. Uncatalogued
  changes in a catalogued gene are surfaced too (a fixed-panel tool cannot).
- **Lineage / genotype** — from a hierarchical SNP barcode (GenoTyphi /
  TB-Profiler schemes), resolved to the most-derived consistent genotype.
- **Structural / loss-of-function** — nonsense, frameshift, large and whole-gene
  deletions, and Region-of-Difference presence/absence for speciation.

## Clean reports

`scripts/thundera_report.py` renders a clinician-facing HTML report per genome
(predicted resistance, determinants with grade, uncatalogued variants for
review, catalogue + engine version stamp). `desktop/thundera_app.py` wraps the
whole flow in a zero-dependency local app — pick a genome and a catalogue in the
browser, get a report; data stays on the machine.

## Input modes: assembly, amplicon, or clinical reads

Dragon indexes raw reads directly — no external assembler — so an assembly step
that can go wrong, and whose consensus discards allele-level detail, is never
forced on you. Declare what the input is at index time:

```bash
dragon index -i reads_dir -o idx --input-mode clinical
dragon type  -i idx -c catalogues/mycoplasma_genitalium.toml -o result
```

| `--input-mode` | For | min-abundance | Is marker absence evidence? |
|---|---|---|---|
| `assembly` (default) | whole-genome assemblies | 1 | **yes** — a gene that fails to align is deleted |
| `amplicon` | targeted panels | 3 | no — a gene outside the panel is silent, not absent |
| `clinical` | reads from a clinical/metagenomic specimen | 2 | no — the organism may be too sparse to cover it |

This is a correctness setting, not tuning. Whole-gene deletion is itself a
resistance mechanism (loss of *katG* confers isoniazid resistance), so on
assembly input an unaligned marker is reported as deleted. On amplicon or
clinical input that inference is invalid — silence there means "never targeted"
or "not covered" — and Dragon reports the marker under `not_assessed` instead of
manufacturing a resistance call from missing data. The mode is recorded in the
index and read back automatically by `dragon type`, so it cannot be forgotten.

`--min-abundance` (the de Bruijn multiplicity filter that removes
sequencing-error k-mers) defaults from the mode and can be overridden. Filtering
harder is not always better: on a low-biomass specimen the target organism's own
k-mers are rare too — and on a read-derived graph it will not rescue a bad
alignment either. Raising it from 2 to 5 on a CRyPTIC sample lifted unitig N50
from 49 bp to 5,169 bp and moved *katG* identity from 0.528 to 0.487, i.e.
nowhere. If read-mode identity looks wrong, graph quality is not the lever.

### How read input is typed

The two input kinds take different routes inside the aligner, and the reason is
worth knowing if you are reading identities.

Dragon stores one unitig path per input **file**, walked in input order. For an
assembly that walk reconstructs the genome, so a reference window can be cut
straight out of it. For a FASTQ it is a concatenation of thousands of read-paths
in read order — not a genome — so a window cut from it splices unrelated
fragments together. On read input Dragon therefore builds the reference from the
unitigs the query's seeds hit, each placed at the position its own seed implies
in query coordinates, using no stored path at all.

Two consequences you will see in the output:

- **Identity tracks read evidence.** A marker with unitig evidence over 70% of
  its length reports ~0.70 identity, because uncovered positions are held as
  `N` rather than filled in with whatever sat next to them in the file. A low
  identity on read input is a statement about coverage, not necessarily about
  the allele.
- **Ambiguity is a no-call, not a guess.** Where several unitigs cover one
  position, the base is decided by a vote weighted by how many query bases
  matched each unitig exactly. A tie stays `N`, an `N` codon translates to an
  undetermined residue, and an undetermined residue matches no catalogue rule —
  so a gap or a tie can never produce a false resistance call. This is also why
  read input sometimes returns a parent lineage where an assembly resolves a
  sublineage: the deeper barcode positions had no decisive evidence.

### Reads vs assembly, measured

24 CRyPTIC samples with paired reads, assemblies and plate phenotypes, each
typed from both inputs with the same catalogue:

| | VME | ME | extra calls/sample | lineage = assembly |
|---|---|---|---|---|
| reads | 42.9% | 0.5% | 1.2 | 21/24 |
| assembly | 42.9% | 0.5% | 1.2 | (reference) |

**Drug calls from reads were identical to the same sample's assembly for 24 of
24 samples.** The three lineage differences were less-resolved rather than
wrong. The pooled very-major rate is a property of this small cohort's drug
mix — it includes the new-drug classes that are not validated here — not of the
read path, which is exactly what comparing both inputs on the same samples
shows.

Use `--min-identity 0.60 --min-query-coverage 0.40` on read input, as that
cohort did. The defaults are tuned for assemblies and will filter out a marker
whose partial read evidence you would rather see reported as partial.

## A clean report, in four languages

```bash
python3 desktop/thundera_web.py      # then open http://127.0.0.1:8750/
```

A local web interface in English, Portuguese (Brazil), Spanish and French,
standard library only — no package manager needed, which matters on a machine
that holds patient sequence. It binds to loopback, so nothing is served to the
network. The report separates predicted resistance, graded determinants,
**markers that could not be assessed**, and uncatalogued variants for review.
That third section is deliberate: "we could not look" and "we looked and it is
absent" are clinically different, and a report that conflates them is dangerous.

## Validation

The method has been validated against large public truth sets:

- **M. tuberculosis (CRyPTIC, 10,584 genomes):** rifampicin 96.4% / 95.9%
  sensitivity/specificity, isoniazid 91.9% / 95.7%; specificity ≥95.5% across
  eight first/second-line drugs. On par with TB-Profiler run on the same
  assemblies.
- **S. Typhi (Typhoid Genomics Consortium, 12,845 genomes):** every QRDR
  determinant at 95.7–100% sensitivity, ≥99.5% specificity; lineage matches
  Mykrobe for 95.9% of genomes.
- **SARS-CoV-2:** every variant-defining Spike substitution recovered at
  92.7–100% per lineage (all five BA.1 markers and three of four Gamma markers
  at 100%), concordant with deposited Pango lineage — one tool spanning
  bacteria and viruses.

See `docs/design/typing-and-genotyping.md` for the design and
`docs/manuscript/` for the full results.
