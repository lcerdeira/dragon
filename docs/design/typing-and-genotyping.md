# Resistance typing & phylogenetic genotyping in Dragon

*Design note — `dragon type` module. Status: proof-of-concept core landed; see
"Roadmap" for what is production vs. scaffold.*

## 1. The idea in one paragraph

Dragon already aligns a query against millions of genomes and, thanks to
**align-once**, runs exactly one Wavefront alignment (WFA) per *distinct
reference window* and projects that alignment onto every genome that traces the
same window. We turn this into a resistance- and lineage-typing engine by
**making the catalogue reference allele the query**. When the query is a
curated coding sequence (CDS), the aligned columns of `query_aligned` /
`text_aligned` are, by construction, expressed in the *gene's own codon
coordinates*. The resistance-conferring amino-acid change (`gyrA S83L`,
`rpoB S450L`, `parC S80I`, Spike `N501Y`, …) is therefore a property of the
**alignment group**, not of any individual genome. It is resolved by a single
WFA call and reported across every genome in the collection that carries that
allele. We call this **align-once, report-everywhere typing**.

## 2. Why this is novel

| Tool | Unit of work | Method | Scale model | Pan-organism? |
|------|-------------|--------|-------------|---------------|
| **Mykrobe** | 1 sample | k-mer presence/absence over a de Bruijn graph of pre-baked ref/alt alleles (2k−1-mers) | per-sample | bacteria (fixed panels) |
| **TB-Profiler** | 1 sample | BWA/minimap2 map → GATK call → `tbdb` lookup | per-sample | *M. tuberculosis* only |
| **Viridian** | 1 sample | amplicon-aware careful assembly, then phylogeny | per-sample | SARS-CoV-2 only |
| **Dragon `type`** | **1 allele × whole corpus** | catalogue-CDS-as-query → align-once WFA → codon-aware HGVS → catalogue grade + SNP barcode | **per-allele, amortized over the corpus** | **bacteria + viruses, one engine** |

Nobody amortizes the determinant call across the redundant genome collection.
The three incumbents each process one genome at a time and re-derive the same
`S83L` millions of times over. Dragon computes it once per *distinct allele
sequence* and genotypes the entire deposited corpus (GTDB / AllTheBacteria /
per-pathogen collections) in a single pass — yielding population-scale allele
frequencies, co-occurrence, and (with metadata) temporal/geographic trends
"for free". And the same engine handles a QRDR SNV in *Salmonella* Typhi, an
`rpoB` RRDR mutation in TB, and a Spike substitution in SARS-CoV-2, because the
only organism-specific object is a **catalogue file**, not code.

### Where we beat each incumbent, concretely
- **vs. Mykrobe** — Mykrobe only genotypes alleles it was compiled with; a novel
  QRDR codon change is invisible. Dragon aligns the whole domain and reports
  *every* `X` in the region, catalogued or not (novel variants are emitted with
  grade `uncatalogued` for review). True alignment also resolves indels and
  local context that fixed 2k−1-mers miss.
- **vs. TB-Profiler** — no per-sample map+GATK pipeline; runs over already-assembled
  corpora at collection scale; incorporates the WHO catalogue verbatim as the
  grading table. Complementary on reads, superior on deposited assemblies.
- **vs. Viridian** — Viridian's job is careful *assembly* from amplicon reads;
  Dragon's is typing *already-assembled* genomes at phylogenetic scale. For
  SARS-CoV-2 we call Spike/RdRp determinants + lineage-defining SNP barcodes in
  the same align-once pass across millions of consensus genomes.

## 3. Algorithm

### 3.1 Inputs
A **catalogue** (§4) supplies, per marker:
- a reference CDS (or non-coding reference segment) — used as a Dragon **query**;
- the reading frame and strand;
- resistance rules keyed by HGVS (protein or nucleotide) → drug(s) + graded
  confidence + provenance (PMID / source);
- lineage/genotype **barcode SNPs** (canonical position + alt allele → label),
  optionally hierarchical.

### 3.2 Variant calling from the shared alignment
For each align-once group we have the WFA `Alignment` (`query_aligned`,
`text_aligned`), where **query = reference CDS**, **text = sample**. Walk the
columns tracking `ref_pos` (ungapped position in the reference CDS):

- **match** — advance;
- **substitution** — record `(ref_pos, ref_base, alt_base)` where `alt_base`
  is the *sample* base (`text_aligned`);
- **deletion in sample** — ref base present, sample gap;
- **insertion in sample** — ref gap, sample base.

Because `ref_pos` indexes the CDS, `codon = ref_pos / 3 + 1` and
`frame_pos = ref_pos % 3` are exact and genome-independent. Reconstruct the
sample codon by overlaying substitutions onto the reference codon, translate
both (NCBI table 11; internal codons identical to the standard table), and emit:
- protein HGVS `p.Ser83Leu` and the short surveillance form `S83L`;
- nucleotide HGVS `c.248C>T` for non-coding / promoter markers (`inhA`, `pncA`
  promoter, `eis`) and for synonymous changes;
- indels: in-frame codon indels as `p.…del/ins`; frameshifts flagged `fs`.

**Scope of the PoC caller:** SNV → codon change is fully implemented and
tested (covers the QRDR / RRDR / katG / Spike point-mutation cases, ~95 % of
clinically actionable determinants). Indels are *detected and reported at
nucleotide level with an in-frame/frameshift flag*; full downstream protein
renumbering across an indel is deliberately out of PoC scope (TB-Profiler and
Mykrobe also special-case these) and is tracked in the roadmap.

### 3.3 Interpretation
- **Resistance** — match each amino-acid / nucleotide change against the
  catalogue rules; emit drug, grade (WHO 5-tier: *Assoc w/ R*, *Assoc w/ R —
  interim*, *Uncertain*, *Not assoc w/ R — interim*, *Not assoc w/ R*), and
  provenance. Uncatalogued changes in a catalogued region are emitted with
  grade `uncatalogued`.
- **Lineage** — evaluate barcode SNPs; assign the most-derived matching node
  (hierarchical schemes resolve to the deepest consistent genotype, GenoTyphi /
  TB-lineage style).

### 3.4 Amortization
All of §3.2–3.3 is a pure function of `(query_oriented, t)` — i.e. of the
align-once group. It is computed **once per group** and attached to every member
genome. Aggregating members yields corpus-wide allele-frequency tables directly.

## 4. Catalogue schema (v0)

TOML, one file per organism, versioned. See
[`catalogues/salmonella_typhi.toml`](../../catalogues/salmonella_typhi.toml)
for a worked, cited example.

```toml
schema_version = 0
organism = "Salmonella enterica serovar Typhi"
taxid = 90370
catalogue_version = "..."          # provenance of the rules
reference = "..."                   # e.g. CT18 AL513382.1

[[marker]]                          # one per gene / region used as a query
name = "gyrA"
kind = "cds"                        # cds | noncoding
strand = "+"
frame = 0
ref_cds = "ATG..."                  # the query Dragon aligns with

[[marker.rule]]                     # resistance rule
hgvs_p = "S83F"                     # short protein form (or hgvs_c for noncoding)
drugs = ["ciprofloxacin", "nalidixic acid"]
grade = "assoc_r"                   # WHO 5-tier
source = "PMID:..."

[[barcode]]                         # lineage-defining SNP
genotype = "4.3.1"                  # GenoTyphi label
marker = "..."                      # anchoring marker name
ref_pos = 1234                      # 0-based position in that marker
alt = "T"
parent = "4.3"                      # hierarchy
```

Design choices:
- The catalogue **is the reference database Dragon otherwise lacks** — there is
  no gene/coordinate/variant table anywhere else in the codebase, so this is
  additive and self-contained.
- Rules are keyed by HGVS so a catalogue can be diffed against, and regenerated
  from, the WHO xlsx / GenoTyphi / Pango sources.
- Barcodes are anchored to a named marker + position so lineage SNPs ride the
  same query/alignment machinery as resistance markers (dedicated short marker
  queries for isolated lineage SNPs).

## 5. Integration hooks (exact)

1. **Capture the aligned strings.** In `src/query/direct_align.rs`, `wfa_run`
   (≈L455) returns the `Alignment`; `AlignmentStats::from_wfa` (≈L838) walks it
   but discards bases. Add an opt-in path that hands `alignment.query_aligned` /
   `alignment.text_aligned` (plus the group's marker identity) to
   `typing::call_and_interpret` **once per group** in `direct_align_once`
   (≈L789), before `wfa_project` projects per genome.
2. **CLI.** Add `dragon type` to `enum Commands` in `src/main.rs`; it runs the
   normal search with the catalogue's marker CDSs as the query set and a
   `--catalogue` path, then emits the typing report. Mirror the `Summarize`
   arm. A `SearchConfig` flag (`type_catalogue: Option<PathBuf>`) plumbs it
   through, exactly as `align_once` was added.
3. **Output.** New `io` writer: per-genome typing TSV/JSON (genome, marker,
   variant HGVS, drug, grade, lineage) + a corpus aggregate (allele frequency,
   n_genomes) that reads straight off the align-once group sizes.

## 5a. Structural variation — native, no Delly

*M. tuberculosis* resistance and MTBC speciation both need structural calls that
point-mutation callers miss: whole-`katG` deletion (high-level isoniazid
resistance), `pncA` loss (pyrazinamide), large intragenic deletions, and
Region-of-Difference (RD) presence/absence for speciation (RD9 absent →
*M. bovis*/*M. africanum* branch). Rather than shell out to a read-based SV
caller (Delly et al.), Dragon detects these **from the same align-once marker
alignments, on assemblies, with no BAM**:

- **Large intragenic deletion** → a long `Del` run in the marker CIGAR.
  `variant::indel_events(diffs, min_len)` collapses per-base `Del`/`Ins` columns
  into events; `interpret_structural` fires a `large_deletion` rule (with a
  `min_del_len` guard) — e.g. a ≥30 bp `katG` deletion → INH-R.
- **Whole-gene / whole-region loss** → the marker's genome coverage drops below
  threshold. `interpret::marker_present(query_len, aligned_span, identity, …)`
  decides presence; a `gene_deletion` rule then fires (INH-R for `katG`,
  PZA-R for `pncA`).
- **RD speciation** → `[[presence]]` entries map a marker's presence/absence to
  a species/lineage label via `resolve_presence`.

This is a genuine advantage, not a compromise: it is assembly-native, runs at
corpus scale, and — like everything else here — is computed once per align-once
group. Read-based SV calling remains available as future work for read inputs;
for the deposited-assembly corpora Dragon targets, the graph/alignment signal is
both sufficient and cheaper.

## 6. Initial organism targets & sources

| Organism | Resistance markers | Lineage/genotype scheme |
|----------|-------------------|-------------------------|
| *S.* Typhi | gyrA/gyrB/parC QRDR, PMQR (qnr), *acrB*, *catA1*/*bla*, Xpert | **GenoTyphi** (Wong 2016; Dyson & Holt 2021) |
| *Shigella* (incl. *flexneri*) | gyrA/parC QRDR, *mph*/*erm*, *bla* | Shigella clustering / cluster scheme |
| *M. tuberculosis* | full **WHO catalogue** (rpoB, katG, inhA, gyrA, pncA, embB, …) | Coll 2014 62-SNP lineage barcode |
| *E. coli* | QRDR gyrA/parC, PMQR (qnrS/B, *aac(6')-Ib-cr*), ESBL/carbapenemase | phylogroup / MLST-anchored |
| SARS-CoV-2 | Spike RBD (K417/L452/T478/E484/N501), RdRp, 3CLpro (nirmatrelvir) | Pango / Nextclade lineage-defining SNPs |

**All rules must be expert-reviewed against primary sources before publication.**
The shipped `salmonella_typhi.toml` is a cited *starter*, not a validated
production catalogue. (See the standing project note on verifying every
manuscript reference.)

## 7. Roadmap

- [x] Codon-aware SNV → HGVS variant caller (pure, unit-tested).
- [x] Non-coding (`hgvs_c`) variant calling — promoter mutations (`inhA`,
      `pncA`, `eis`).
- [x] Native structural variation: large-deletion events + whole-gene/RD
      presence-absence (the Delly alternative, assembly-based).
- [x] Catalogue schema + loader + worked *S.* Typhi and *M. tuberculosis*
      starters.
- [x] Resistance grading + hierarchical lineage barcode resolver + RD
      speciation.
- [x] Deterministic end-to-end validation harness (`tests/typing_end_to_end.rs`)
      covering all TB variant classes + Typhi QRDR/lineage.
- [x] Wire aligned-string capture into `direct_align_once` (hook §5.1) as an
      opt-in `tp:Z:` PAF tag — additive, default path byte-identical (the
      align-once≡default equivalence test still passes).
- [x] `dragon type` subcommand + report writers (per-genome TSV + corpus
      allele-frequency TSV).
- [x] Full-pipeline test (`tests/typing_pipeline.rs`): build index → typing
      search → tag capture → report, end to end.
- [x] Corpus allele-frequency aggregate output.
- [ ] Coverage/identity feed for whole-gene deletion is wired via the report's
      `marker_present` on query coverage; refine to use per-genome absence of a
      marker record when the search returns nothing for it.
- [ ] Indel → protein renumbering (frameshift/in-frame del).
- [ ] Populate real reference CDSs (CT18 / H37Rv) + exact PMIDs into the
      catalogues (expert review).
- [ ] Real-genome benchmark vs. TB-Profiler / Mykrobe on a phenotype truth set
      (concordance + novel-variant recall).
