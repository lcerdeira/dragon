# Overnight session report — 6 December 2026

Written while you slept, so you can pick up without reconstructing anything.
Everything below is measured unless explicitly marked as pending.

---

## 1. The SARS-CoV-2 bug is closed

Re-ran all 900 genomes in **one index** with the fixed binary (job 8050922) and
compared against the per-genome run. Across all 25 variant-defining
substitutions the batch result **matches** per-genome, and is marginally
*better* in five of them (89.2% vs 88.5%; 91.9% vs 91.2%; 99.3% vs 98.7%).

So the entire batch-versus-per-genome gap was the frameshift-suppression bug.
**There is no residual multi-genome effect.** Three consequences:

- The align-once path is correct, so the surveillance-scale claim stands.
- The manuscript should report **batch** numbers, which is the real use case.
- `docs/design/BUG-path-reconstruction-similar-genomes.md` can be closed. Note
  the history it records: the reconstruction was blamed first (refuted by test),
  then N-masking (refuted on-cluster), before the typing caller turned out to be
  at fault. Worth keeping so nobody re-opens those two lines.

## 2. The Mycoplasma catalogues are validated — 100%

They shipped verified against the *reference* but had never been exercised on a
sampled genome. Fixed, on real public genomes, with truth read from each
genome's own sequence (unique 40 bp reference anchor, both strands tried):

| | comparisons | agreement | false neg | false pos |
|---|---|---|---|---|
| *M. genitalium* (80 genomes) | 1,014 | **100.00%** | 0 | 0 |
| *M. pneumoniae* (300 genomes) | 1,464 | **100.00%** | 0 | 0 |

Observed prevalence is epidemiologically plausible — *M. pneumoniae* A2063G in
56.0% against 54.1% reported for Japan in 2024; *parC* S83R in 2 genomes (2.5%),
matching its rarity.

**Caveat to carry:** 186 and 336 comparisons were *skipped* because the anchor
was not unique (~15–19%). The 100% is over the comparisons that could be made.

## 3. A clinical grading error of mine, corrected

Independent re-verification of all 12 citations behind these catalogues found no
fabricated references — but caught a real error. I had graded *parC* **S83R** as
`uncertain`, on the claim it was among the variants "found only in successfully
treated infections". The source cohort says the opposite: **both S83R cases
failed moxifloxacin** (2/2, P=.0022).

I had graded a resistance-associated variant as uncertain — wrong in the single
direction that harms a patient. Now `assoc_r`, pinned by a regression test with
a comment explaining why, so it cannot be "simplified" back. Three smaller
corrections in the same pass (an unsupported MIC claim removed, a denominator
fixed to 1274, per-rule denominators added), plus a `pmid` field with a test
requiring every graded rule to carry a citation.

## 4. AMRFinderPlus mode — genes *and* mutations in one pass

What you asked for: report acquired resistance genes **and** the mutations that
confer resistance, as ResFinder and PointFinder do separately.

New structural event **`gene_presence`**, the inverse of `gene_deletion`. The
asymmetry matters and is tested: **presence is evidence in every input mode**
(a gene that aligned is carried however the sample was sequenced), while
**absence is only interpretable on whole-genome input**.

Verified on import: **1,207 protein mutations + 76 DNA mutations across 24
organisms**, with **19 rejected** because their reference residue disagreed with
the fetched CDS. Those 19 are the point of the check.

One obstacle worth knowing: AMRFinderPlus ships only *protein* sequence for its
267 chromosomal mutation targets, and `efetch -format fasta_cds_na` returns
empty for the `WP_` non-redundant accessions it uses. The working route is the
coordinates in `ReferenceGeneCatalog.txt`; 238 of 267 have usable ones.

Ships the complete *Escherichia* catalogue (1,206 markers) as catalogue and test
fixture; the other 23 organisms are one command away rather than ~40 MB of
committed TOML.

**Two limits written into every generated catalogue header,** because they belong
wherever these results are reported: AMRFinderPlus also screens with HMMs for
distant homologs, which nucleotide alignment does not replicate; and a
`gene_presence` call means the allele aligned above threshold, not that the gene
is intact or expressed.

## 5. Web interface, four languages

`python3 desktop/thundera_web.py` — standard library only, no package manager,
loopback only. English, Portuguese (Brazil), Spanish, French; 37 strings each,
no gaps, in one flat file per language so a translator never reads code.

Two clinical decisions are carried in the design rather than hidden:

- The input-mode question is asked in plain language **and its consequence
  explained inline**, because choosing wrongly changes whether a missing gene
  reads as deleted or as not assessed.
- **"Not assessed" is a visually distinct section from "no resistance found".**
  Conflating "we could not look" with "we looked and it is absent" is the most
  dangerous misreading of a report like this, and the wording in all four
  languages was chosen so it cannot read as a negative result.

## 6. The ethambutol gap, quantified

The one drug where TB-Profiler clearly wins. Of 249 missed resistant isolates:

- **64.3%** carry an *embB* change Dragon **did** detect and report, which the
  WHO catalogue does not grade as resistance-conferring (89 of them an *embB*
  indel — a loss-of-function signal).
- **35.7%** carry nothing in the queried genes: the genuine detection gap,
  consistent with ethambutol resistance being polygenic.

So most of the headline difference is the measurable cost of reporting WHO
grades faithfully, not a detection deficit. The actionable third is a catalogue
change — adding the *embA* promoter, *embC*–*embA* intergenic region and *ubiA* —
testable against this same truth set. Full analysis:
`docs/design/ethambutol-gap-analysis.md`.

## 7. Reads mode is still broken, and I know why now

This remains **a blocker for the manuscript**: reads↔assembly equivalence
cannot be claimed.

My first hypothesis was wrong. I assumed a 2 kb gene could not reach the
coverage gate from a fragmented graph. The diagnostic measured the opposite —
coverage is **1.000** for every marker. The gate that rejects is **identity**:

| marker | coverage | identity |
|---|---|---|
| katG (2,223 bp) | 1.000 | **58%** |
| rpoB (3,519 bp) | 1.000 | **56%** |
| rpsL (375 bp) | 1.000 | 74% |
| katG_promoter (200 bp) | 1.000 | 85% |

Lowering the coverage gate 0.6 → 0.1 recovers nothing. The read graph is a
hairball: **456,833 unitigs, N50 = 49 bp**, zero unitigs ≥ 2 kb, and 22.2 Mb of
unitig sequence for a 4.4 Mb genome — 5× inflation from surviving error
branches. The aligner spans the gene by chaining unitigs but takes wrong turns,
so the reconstruction is only ~57% identical. Short markers fit inside one
unitig, which is exactly why **lineage works and resistance does not**.

It is also pathologically slow there: one sample's `dragon type` ran **1h56m**
against a fragmented graph versus ~15 min normally.

This implicates my own defaults. I set `clinical = --min-abundance 2` by
reasoning ("filter gently to keep low-coverage targets"); for a 50–100× sample
that is far too permissive. **Job 8051732** tests it directly: one sample across
abundance 2/3/5/10/20, reporting graph N50 and *katG* identity side by side, so
cause and effect are visible. If identity rises with graph quality, the fix is a
parameter. If it stays ~57% however clean the graph gets, the limitation is path
reconstruction through a read graph and no parameter will fix it.

## 8. A fix I attempted and reverted

The ethambutol analysis surfaced 72 isolates with spurious first-codon calls
(`embB_M1T`, `T2R`, `Q3R`), every one co-occurring with an *embB* indel and none
alone — artefacts of a gap at the marker's 5′ end, not start-codon mutations.

I implemented a fix and **reverted it**. Padding and a leading biological indel
are *structurally identical* in the aligned strings, leaving run length as the
only discriminator, which is not sound. The existing padding regression test
caught it immediately: the rule suppressed a real `S3F` call. That test exists
because this logic has regressed three times before; this was the fourth, and
the guard worked.

The artefact costs report noise (graded `Uncatalogued`, so no false resistance);
the fix can cost a true call. Bad trade. Doing it properly means threading the
window's pad size from the aligner into the typing layer so padding is *known*
rather than inferred.

---

## Still running

| Job | What it answers |
|---|---|
| 8051693 `dragon-tb-refix` | Re-types all 10,584 TB genomes with the fixed binary → **manuscript Table 1 must come from shipped code** |
| 8051694 `dragon-typhi-refix` | Same for 13,840 Typhi → Table 2 |
| 8051731 `dragon-scaling` | Wall time, genomes/hour and peak RSS at 1/4/16/32/64 CPUs |
| 8051732 `dragon-ab-sweep` | Whether a cleaner read graph fixes reads-mode identity |

Pre-fix outputs are archived as `*.prefix`, and each job prints a side-by-side
diff, so the comparison is auditable rather than lost.

## Two things I deliberately did not do

- **No `git push`.** It is an outward-facing action you never authorised. Nine
  commits are local on `feat/typing-input-modes-mycoplasma`.
- **No ATB index build.** It does not exist on the cluster and is ~8 TB and days
  of shared-cluster time. Instead the scaling job measures throughput on the
  real 10,584-genome index and the ATB figure is a stated extrapolation. Also:
  **Dragon has no GPU code**, and the cluster's `gpu` partition is one 32-CPU
  node against 192-CPU/1 TB nodes on `normal`/`amd` — for this workload the GPU
  node is the *weakest* option available. GPU support would be a research
  project, not a flag.

## Test status

**293 passing, 0 failures**, verified on both your machine and the HPC
toolchain. Along the way I fixed two end-to-end tests that were genuinely
flaky — they asserted a forward-only k-mer search, which a canonical de Bruijn
index does not guarantee, because GGCAT's choice of unitig orientation is not
stable across runs.
