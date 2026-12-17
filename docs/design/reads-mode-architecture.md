# Reads mode cannot work as architected, and the reason is structural

**Status: measured and explained. This is a design finding, not a bug to patch,
and it blocks any claim of reads↔assembly equivalence.**

## The symptom

Typing a genome from raw reads recovers **lineage correctly** but **misses
resistance entirely**. On CRyPTIC SAMEA7544134 (reads ERR4811074), whose
assembly calls `katG_S315T` + `rpsL_K43R` and whose phenotype is
isoniazid-resistant, reads-mode returns `lineage2.2.1` (correct) and **zero
resistance calls**.

## Two wrong explanations, both measured and discarded

**1. "The coverage gate is too strict for a long gene."** Wrong. Coverage is
**1.000** for every marker; the gate that rejects is *identity*:

| marker | coverage | identity |
|---|---|---|
| katG (2,223 bp) | 1.000 | 58% |
| rpoB (3,519 bp) | 1.000 | 56% |
| rpsL (375 bp) | 1.000 | 74% |
| katG_promoter (200 bp) | 1.000 | 85% |

Sweeping the coverage gate 0.6 → 0.1 recovers nothing.

**2. "The read graph is too fragmented."** Also wrong, and this one took a
proper experiment to kill. Raising `--min-abundance` cleans the graph
dramatically — and identity does not follow:

| `--min-abundance` | unitigs | N50 | unitigs ≥2 kb | **katG identity** |
|---|---|---|---|---|
| 2 | 456,833 | 49 bp | 0 | 0.528 |
| 3 | 82,038 | 203 bp | 16 | 0.490 |
| 5 | **15,177** | **5,169 bp** | **644** | **0.487** |

At `--min-abundance 5` the graph is excellent: N50 of 5.2 kb, and 644 unitigs
long enough to contain all of katG in one piece. Identity does not improve. It
gets marginally *worse*.

So graph quality is not the constraint, and no parameter is going to fix this.

## The actual reason

A reads index reports:

```
genomes:            1          ← the whole FASTQ is ONE "genome"
unitigs:            456,833
total unitig bases: 22,257,907 ← 22.2 Mb for a 4.4 Mb organism
paths.bin:          87 MB
```

Dragon stores **one path per input file**, and that path is the walk through
unitigs *in the order the input was traversed*. For an assembly that is exactly
right: the path reconstructs the genome, because the contigs are the genome in
order. For a FASTQ it is meaningless — the "path" is a concatenation of
thousands of independent read-paths, in read order, not genome order.

`extract_sequence_window(genome, start, end)` therefore returns a window of
*that concatenation*. The aligner spans it happily (hence coverage 1.000) and
the content is a chimera of unrelated read fragments (hence ~50% identity).
Cleaning the graph changes which fragments are stitched, not the fact that they
are stitched in read order — which is precisely why `--min-abundance` moved N50
by a factor of 100 and moved identity by nothing.

**And it explains why lineage works.** Barcode markers are 100–300 bp, short
enough to sit inside a single unitig. A jumbled path still contains that unitig
intact somewhere, so the aligner finds it. Full-length genes span many unitigs
and must rely on the path order, which is wrong.

This is the same shape of error as the SARS investigation: the window
*coordinates* are fine and the window *content* is wrong. The difference is
that there it was a caller bug with a real fix, and here the genome path is a
concept that does not apply to the input.

## What would actually fix it

Not a parameter. The options, in order of how principled they are:

1. **Align against unitigs, not against a reconstructed genome path.** For a
   read-derived graph the unitig set *is* the evidence. A marker should be
   aligned to unitigs and its calls assembled from unitig-level hits, with
   coverage reported per marker. This is the honest model of what reads tell
   you, and it also gives allele fractions for free, since unitig abundance is
   already in the graph.

2. **Assemble first.** Correct but defeats the purpose: the reason to index
   reads directly was to avoid an assembly step that can be done wrong and that
   discards allele-level detail.

3. **Order the unitigs by graph traversal rather than read order.** This is
   assembly by another name, with the same failure modes.

Option 1 is the design worth doing, and it is a real piece of engineering, not
a patch.

## What must not be claimed meanwhile

That reads-mode typing is equivalent to assembly typing. It is not, for
anything larger than a single unitig. Lineage from reads is sound and
measurable; resistance from reads is not, and the manuscript must say so
plainly rather than omitting the comparison.

---

# Resolution (17 December 2026)

Option 1 was implemented. Reads now reproduce the same sample's assembly drug
calls for **24 of 24** paired CRyPTIC samples, with identical pooled VME
(42.9%), ME (0.5%) and extra calls per sample, and the same lineage for 21 of
24 — the three differences being a parent lineage where the assembly resolved a
sublineage, not a wrong call. The paragraph above about what must not be
claimed is therefore superseded, and is kept because the reasoning that led
here is worth preserving.

Getting there took three corrections, not one. Each is recorded because two of
them were mistakes of mine made while fixing the first.

**1. The chimera** — the problem this document diagnosed. The reference for a
read-derived index is now assembled from the unitigs the query's seeds hit,
each placed at the query-space position its seed implies (`q - o`), using no
stored path. `direct_align::unitig_local_reference`.

**2. The seed cap, and the wrong way to fix it.** Coverage was capped by
`(query_len/16).max(64)` seeds per genome, filled in query order, so a full
bucket kept a PREFIX of the gene: *katG* saw 833 of 2,223 bp of a gene the
graph held whole. Removing the cap worked and was wrong — with no bound, one
sample spent over an hour in a single typing run, because each marker then
placed thousands of unitigs. The budget is now spent *evenly*: containment
already samples at most `TARGET_SAMPLES` query positions, so each gets a fixed
seed allowance and the bucket is sized to match, which means it cannot fill
early. Within a position the allowance goes to the most specific seeds first
(smallest `sa_count`).

**3. First-write-wins on contested positions, also mine.** Several unitigs
routinely cover one position — 153% of query length on a short barcode marker —
and taking the first writer made the base depend on unitig *numbering*, a coin
flip on a barcode SNP. The signature was diagnostic: resistance right, lineage
wrong on every sample, because long genes have sparse coverage and few
collisions. Positions are now decided by a vote weighted by exactly-matched
query bases per unitig, and ties stay `N`.

## Two things that make this safe rather than merely working

**A gap cannot invent resistance.** Uncovered and tied positions are held as
`N`; an `N` codon translates to an undetermined residue; an undetermined
residue matches no catalogue rule. Verified in `typing/genetic_code.rs` before
relying on it, because this is the one direction of error that harms a patient.

**The route exists on both alignment paths.** Typing sets `align_once: true`, so
the first version of this fix — present only on the default path — worked in
`dragon search` and never touched `dragon type`. A fix that appears to work in
the wrong place is worse than no fix.

## What is still open

Read input needs lower floors than assembly input (`--min-identity 0.60
--min-query-coverage 0.40`), because identity on a read graph tracks unitig
coverage: a marker with evidence over 70% of its length scores ~0.70. The
defaults remain tuned for assemblies. Whether the floors should instead default
from `--input-mode`, as `--min-abundance` already does, is not yet decided.
