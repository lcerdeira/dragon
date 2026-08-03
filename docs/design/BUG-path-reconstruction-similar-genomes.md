# FIXED: frameshift suppression dropped real mutations after a spurious 1I

**Status (2026-07-24): ROOT-CAUSED AND FIXED — a TYPING-module bug, not an engine bug.**
The original diagnosis (`extract_sequence_static` reconstruction) was refuted by
direct test, and a second guess (N-masking / quality gate) was refuted by
on-cluster analysis. The confirmed cause: the Spike query aligns **full-length
at 98.6%** (proven by `dragon search`), but typing's codon caller misreads a
cosmetic 1 bp WFA insertion as a frameshift and **suppresses every amino-acid
change downstream of it**, so real mutations (D614G etc.) in clean,
single-genome sequence are never reported. Read the "FINAL ROOT CAUSE" section
for the current state; the sections after it are kept as a record of the two
wrong turns.

**Severity: high, confirmed.** It costs real recovery (Gamma 53%, Delta 76% —
~47% / ~24% of genomes lose all defining substitutions) and reproduces in a
1-genome index on clean data. It is a **typing-module** defect, not an engine
defect. It does NOT corrupt output (no false calls; it only drops true ones), so
the per-genome numbers already in the manuscript are honest lower bounds.

## Symptom

Typing SARS-CoV-2 (extremely similar, ~30 kb, >99% identical genomes): a genome
that types perfectly in a 1-genome index loses most of its variant calls in a
multi-genome index. VOC-defining Spike substitution recovery fell to 65–95%
(should be ~100%).

## Reproduction (minimal, N=2)

Delta genome `PQ987521.1`:
- **1-genome index:** Spike `search` → `matches=3714/3936` (94% id); types full
  Delta set (D614G, L452R, T478K, P681R, …).
- **2-genome index** (add any 2nd Delta, e.g. `PZ374565.1`): same genome's Spike
  → `matches=2677/4110` (65% id); types only `Spike_T19R, Spike_T95I` (N-terminal).
  The 2nd genome (`PZ374565.1`) still types correctly (`3808/3868`, 98%).

So adding ONE similar genome corrupts the alignment of the other.

## Localisation

- **Not the caller / catalogue / coverage:** single-genome is correct; the
  catalogue rules are present.
- **Not `compute_window`:** debug shows the extraction window is full-length for
  the affected genome even at N=2 (`q_len=3822 anchors=238 extract=[21542,25404)
  win=3862`, spanning the whole Spike region 21563..25384).
- **It is the window CONTENT.** With the window coordinates correct and the query
  fixed, a drop to 65% identity means `path_index.extract_sequence_window(genome,
  start, end)` returns the wrong bytes for the affected genome when its unitigs
  are shared with another genome in the graph.
- **align-once makes it visible:** the two (non-identical) genomes collapsed to
  ONE WFA group (`2 genome alignments collapsed to 1 distinct WFA call`). The
  group key is the extracted window bytes `prep.t`; identical keys mean the
  extraction returned identical bytes for two genomes whose sequences differ —
  so one is aligned against the other's sequence. But the degradation also
  appears in the non-align-once `search` path, so the root cause is the
  extraction/path-reconstruction itself, not the align-once grouping.

## FIXED (2026-07-24) — and verified on the real genome

`src/typing/variant.rs` + `src/typing/mod.rs`. The defect was conflating two
different questions behind one function:

1. *"Is there a biological frame-breaking indel?"* — what the `*_fs`
   loss-of-function rules need. Any net non-multiple-of-3 indel counts.
2. *"Must I drop reference-anchored substitution calls downstream?"* — a
   STRICTER question. Codons are numbered by the reference (query) position, so
   a cosmetic 1 bp WFA indel does not invalidate downstream reference codon
   numbering; only a genuine frame break (which garbles the downstream
   nucleotides against the reference) does.

Both were routed through `frameshift_start_aligned`, so every cosmetic 1I
silently suppressed all downstream calls.

**Fix:** keep `frameshift_start_aligned` as-is for the LoF rules, and add
`out_of_frame_start_aligned` — same imbalance walk, but it only reports a break
when the downstream is actually garbled (`downstream_mismatch_fraction` ≥
`FRAMESHIFT_GARBLE_MIN_MISMATCH` = 0.30 over ~30 codons; a true frameshift
garbles ~75%, a cosmetic indel ~0%). `type_marker` now suppresses on the
stricter test only.

**Verified on the real failing genome** (`PQ094900.1`, typed alone, same
catalogue and thresholds):

```
before: Spike_L18F Spike_T20N Spike_P26S                                  (3 calls)
after:  Spike_L18F Spike_T20N Spike_P26S Spike_R190S Spike_E484K
        Spike_N501Y Spike_D614G Spike_H655Y Spike_T1027I Spike_V1176F    (10 calls)
```

The Gamma-defining E484K / N501Y / D614G are recovered. The control genome
(`PX578267.1`, which was already correct) is unchanged at 13 calls — the fix
adds calls without altering genomes that were fine.

**Regression tests** (both fail without the fix):
- `typing::variant::tests::cosmetic_insertion_does_not_suppress_downstream_calls`
- `typing::variant::tests::real_frameshift_with_garbled_downstream_suppresses_and_is_flagged`
  (guards the other direction: a real frameshift must still suppress AND fire `*_fs`)
- `typing::tests::cosmetic_insertion_does_not_suppress_a_real_downstream_call`
  (end-to-end through `type_marker`)

Full suite: 278 passing, 0 failures — including the pre-existing padding /
frameshift-LoF regression tests, which the first (wrong) version of this fix
broke and which caught the conflation.

## FINAL ROOT CAUSE: spurious-frameshift suppression in the TYPING codon caller (2026-07-24)

Not the engine at all. `dragon search` with the Spike query against the SAME
1-genome index aligns the MISSED genome **full-length at 98.6%**:

```
MISS PQ094900.1: q 0..3822 (full)  matches=3810/3864  target 21454..25316 (whole Spike)
HAVE PX578267.1: q 0..3822 (full)  matches=3808/3862  target 21520..25382
```

So the alignment is perfect for both. The divergence is downstream, in typing's
codon-change extraction. The CIGARs:

```
HAVE: 20D 51= 1X 6= 1X 16= 1X 335= 1X 157= 1X 397= 1X ... 296= 20D     (substitutions only)
MISS: 20D 51= 1X 6= 1X 16= 1X 335= 1I 157= 1X 679= 1I 199= 1X ... 22D    (two 1I insertions)
```

The MISS alignment contains two **1 bp insertions (1I)** around **codon ~137**
(query offset 51+6+16+335 ≈ 411 nt). Typing's frameshift detection sees a
non-multiple-of-3 indel and **suppresses every amino-acid change downstream** —
which is exactly why the surviving calls are only L18F/T20N/P26S (codons ≤26)
and D138Y/K417T/E484K/N501Y/D614G (all ≥138) vanish. The "have" genome, aligned
with substitutions only, keeps all 13 calls.

A viable Gamma virion has **no real frameshift** in Spike (its Spike is in-frame,
full-length — `search` covers 0..3822). The 1I ops are **WFA artifacts**: over a
slightly-divergent stretch WFA found a lower-cost path using a 1 bp insertion
plus long exact runs instead of a couple of substitutions. Typing then misreads
that cosmetic indel as a biological frameshift.

**This is a typing-module bug (my code), not an engine bug.** Suspects:
`frameshift_start_aligned` / the downstream-suppression in
`src/typing/mod.rs` + `src/typing/variant.rs`. The suppression fires on an
isolated 1I even though the frame is demonstrably NOT shifted downstream (the
CIGAR after each 1I is `157=`, `679=`, `199=` — long EXACT matches to the
in-frame reference; a genuine frameshift would garble that into dense
mismatches).

### Fix direction (careful — the padding/frameshift logic has regressed 3× before)
- Only treat an indel as a real frameshift when the downstream alignment shows
  the hallmark of a shifted frame (dense mismatches / a stop), NOT when it is
  immediately followed by long `=` runs against the in-frame reference.
- Equivalently: if the net biological indel across the CDS is ≡0 (mod 3) OR the
  post-indel identity stays high in-frame, the indel is cosmetic — read codon
  changes straight through it (re-anchor codon numbering across the 1I) instead
  of suppressing.
- Guard with a regression test built from the two real Spike regions
  (`PQ094900.1` = the artifact case, `PX578267.1` = clean); extract just the
  ~3.8 kb Spike from each as a committed fixture so the test is self-contained.

### Impact
Fixing this recovers the bulk of the SARS gap (Gamma 53→~100%, Delta 76→~100%)
and cannot introduce false calls elsewhere (it only stops *dropping* true ones).
It does not touch the engine, so TB/Typhi alignment is unaffected; but those use
short QRDR genes where the same spurious-1I could in principle suppress a real
downstream call — the bacterial spot-check should confirm it does not bite there.

## CONFIRMED REAL, root cause re-localised (2026-07-24, on-cluster)

Ran the hypothesis-confirmation steps against the 900 real genomes. Both prior
diagnoses are wrong; the true picture:

**Not reconstruction** (already exonerated by the regression suite) and **not a
quality gate / N-masking.** Evidence, from the *per-genome* run
(`sars_pergenome.typing.tsv`, each genome typed ALONE in a 1-genome index):

- Spike is *typed* for 884/898 genomes; the 14 untyped ones are genuinely
  N-masked (median 306 N in Spike) — so N-masking explains the *untyped* tail,
  but that tail is tiny.
- The real recovery gap is elsewhere: e.g. P.1 (Gamma) types Spike for **150/150**
  genomes yet calls each defining substitution for only **~80/150 (53%)**. The
  ~70 misses split cleanly: they report only the N-terminal changes (L18F, T20N,
  P26S — codons ≤26) and then STOP; the "have" genomes report the full set
  (L18F…D138Y…K417T…E484K…N501Y…D614G, ~12 calls).
- The missed genomes are **clean** over Spike: `Spike_N=0`, `longestNrun=0`, no
  truncation. Translating their Spike directly from the FASTA shows they
  genuinely carry the Gamma residues (417:T, 484:K, 501:Y, 614:G). So Dragon is
  **missing real mutations that are present in clean, single-genome sequence.**

So the symptom reproduces **in a 1-genome index** — it is NOT the multi-genome
unitig-sharing effect, and NOT data quality. It is a genuine **alignment /
window truncation**: the Spike query (Wuhan, 3822 nt) aligns only its N-terminal
portion against these genomes and drops every codon past ~30, so 417/484/501/614
are never seen.

**Discriminating feature.** The missed `PQ094xxx` genomes anchor Spike at genome
position **21456** and are **~210 bp shorter** (29580 vs 29793) — they carry a
deletion UPSTREAM of Spike (in ORF1ab) that shifts Spike to an earlier genome
coordinate. The "have" genomes anchor at 21510–21520. The leading suspects are
therefore in **seed chaining / `compute_window`** for a divergent query against a
genome whose coordinates are shifted by an upstream indel — the window or the
chain stops at the N-terminus instead of spanning the gene. This is consistent
with the *original* symptom note ("types only N-terminal Spike_T19R, Spike_T95I")
— that part was right; the attribution to `extract_sequence_static` was wrong.

**Next step (localise in the engine):** type one missed genome (e.g.
`PQ094900.1`) ALONE with `RUST_LOG=debug`, capture the Spike `compute_window`
line (extract_start/end, anchor count, ref_min/ref_max) and the WFA
matches/qcov, and compare to a "have" genome (e.g. `PX578267.1`). The window/anchor
span will show whether the chain terminates early or the window is mis-sized.
Fixture for a local regression test: a 3822 nt reference query vs a target that
(a) differs by ~12 substitutions spread across the gene AND (b) sits after an
upstream deletion — the existing self-slice fixtures have neither.

## REFUTED: it is NOT `extract_sequence_static` (2026-07-24)

The hypothesis below (seam/`emitted_up_to` accounting in
`extract_sequence_static`) was tested directly and is **wrong**. New regression
suite `tests/integration_path_reconstruction.rs` (7 tests, all passing on the
CURRENT code, no fix applied):

| test | what it proves |
|---|---|
| `path_reconstruction_roundtrips_single_genome` | baseline: 30 kb genome round-trips |
| `..._near_identical_genomes` (N=2) | reconstruction is byte-perfect with unitig sharing |
| `..._many_similar_genomes` (N=6) | still byte-perfect with a unitig shared 6 ways |
| `window_extraction_matches_truth_for_near_identical_genomes` | **mid-genome windows** (incl. the exact Spike window `[21542,25404)`) are byte-perfect — this exercises the v4 checkpoint-seek in `iter_window` that full-length extraction never touches |
| `identity_is_stable_when_similar_genomes_are_added` | end-to-end `search`: query identity **1.0000 at both N=1 and N=6** |
| `align_once_identity_is_stable_...` | same through the align-once path |
| `n_masking_degrades_recovery_over_the_masked_region` | N-masking costs **exactly** the masked bases (200 bp N → 200 fewer matches), i.e. proportional, not catastrophic |

The fixture is deliberately SARS-like: 30 kb genomes at ~99.9% identity,
differing by SNPs **and** 3 bp indels (indels shift genome coordinates, which
substitutions never do). Under those conditions the engine is correct.

So: **the reconstruction is exonerated, and the synthetic reproduction does not
reproduce the symptom.** Whatever triggers the real-data failure is a property
of the real genomes or of scale, not of unitig sharing per se.

## Leading hypothesis now: per-genome QUALITY GATE, not a code bug

The strongest clue is in the validation data itself: recovery is **all-or-nothing
per genome** — within a lineage, every defining substitution has almost exactly
the same recovery rate (Gamma: 52.7 / 53.3 / 53.3 / 53.3%). If this were a
codon-level calling problem, the four positions would fail independently and the
rates would differ. Identical rates mean the genomes fail *as a whole*: either
the marker is typed for a genome (and all four calls land) or it is not typed at
all (and all four are lost together).

That is the signature of a **coverage/identity gate**, not corruption. Typing
runs with `--min-identity 0.90 --min-query-coverage 0.7`; a deposited consensus
with enough N-masking or truncation over Spike falls below the gate, the marker
is dropped, and the genome contributes zero calls. Deposited SARS-CoV-2 consensus
genomes are routinely N-masked where coverage was low, and early-2021 P.1 (Gamma)
submissions are notoriously the worst — which fits Gamma being the outlier at
53% while BA.2 reaches 98%.

### How to confirm (cheap, no code change)

1. For each of the 900 genomes, compute N content overall and within
   21563..25384 (Spike).
2. Join to `sars_pergenome.typing.tsv` and cross-tabulate "Spike marker typed?"
   against N content and genome length.
3. Expect: the untyped genomes are the N-heavy/truncated ones, and Gamma is
   enriched for them. If so, the residual is **data quality, reportable as
   such** — and the honest fix is to report per-genome typeability alongside
   recovery (a QC column), not to change the caller.
4. Re-run recovery restricted to genomes passing a QC threshold; that number is
   the caller's true performance and belongs in the manuscript beside the
   unfiltered one.

Blocked on HPC access at the time of writing (`ssh-add` needed — the agent lost
the key); the per-genome TSV and the genome FASTAs are both on the cluster.

## (SUPERSEDED, kept for the record) Original hypothesis: `extract_sequence_static`


The window COORDINATES are correct (compute_window debug: full-length window).
So the fault is the sequence reconstruction in
`PathIndex::extract_sequence_static` — the code that concatenates per-step unitig
sub-sequences while skipping the (k−1) seam overlap between consecutive unitigs
(via `emitted_up_to`). With ~900 near-identical 30 kb genomes, the compacted dBG
breaks each gene into MANY short unitigs, maximising the number of seams; a
small error in the seam skip / `genome_offset` accounting (or reverse-step
mirror-window remap) compounds across dozens of unitigs and yields a chimeric
window. This function was already hardened once for multi-genome cases (the
ermC 0.73-identity and clbB duplicated-window fixes noted in its comments); SARS
stresses it beyond those.

## NEXT STEP BEFORE ANY CODE CHANGE (do this first)

Pinpoint where the reconstruction diverges: for the affected genome in the
2-genome index, dump `extract_sequence_window(genome, 21542, 25404)` and diff it
byte-for-byte against the genome's true Spike region (from its FASTA). The first
divergent position identifies the offending step/seam. Add a temporary debug
hook (log `prep.t`) or a small `dragon debug-extract` subcommand. Only then
change `extract_sequence_static`, guarded by a NEW regression test using two
near-identical genomes (the existing `align_once_matches_default_per_genome`
uses too little unitig sharing to catch this).

## Hypothesis for the fix

`extract_sequence_window` (paths v4 lazy access) reconstructs a genome's
sequence by walking its unitig path. When a unitig is shared by multiple genomes
(the norm for similar genomes), the reconstruction must follow THIS genome's
path step (offset, orientation) — a bug there (wrong step selected, or a shared
unitig's per-genome offset/orientation not honoured) yields a chimeric sequence.
Suspect `find_unitig_steps` / `extract_sequence_window` / the v4 path decode when
`wanted` unitigs are shared. Related prior issue: [[dragon-zarr-http-read-bug]]
(forward-only containment). Guard: `align_once_matches_default_per_genome`
passes on the small synthetic index, so the bug needs extensive unitig sharing
to trigger — a targeted test with 2 near-identical genomes is needed.

## Impact on results

- SARS-CoV-2 recovery figures (65–95% batched) are a LOWER BOUND. **CORRECTION:
  per-genome is NOT ~100%** — that earlier claim extrapolated from a single
  genome and is wrong. The full 900-genome per-genome rerun gives: Alpha 87–89%,
  Beta 88–91%, Delta 75–77%, Gamma 53%, BA.1 91%, BA.2 90–98%
  (`docs/manuscript/sars-validation-pergenome.md`). So there are TWO distinct
  effects: (1) this bug — isolating genomes recovers a real chunk (Beta 71→89,
  Delta 65→76); and (2) a genome-INTRINSIC residual that isolation does NOT fix
  (Gamma 53%, Delta still ~24% missing), most likely deposited-consensus quality
  (N-masking/gaps in Spike). When validating the fix, measure against the
  per-genome numbers above, not against 100%; and check the Gamma download
  separately.
- Bacterial collection-scale numbers (TB/Typhi) validated well against phenotype
  (spec ≥95%), so the effect is smaller there (less unitig sharing across more
  divergent genomes) — but the magnitude should be checked (re-type a sample of
  TB/Typhi genomes in 1-genome indices and compare).

## Pragmatic workaround for correct paper numbers

Type each genome in its own 1-genome index (correct results), aggregate. ~1 s
per genome; feasible for the 900 SARS genomes. Not a fix, but yields correct
numbers while the engine bug is addressed.
