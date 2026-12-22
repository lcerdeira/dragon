# Scaling limit: what is measured, what is refuted, what is still open

Dragon's typing throughput does not improve with thread count. This note is the
experimental record for that: what was measured, which explanations are dead
and why, and what has not been shown. It is deliberately explicit about the
difference between an observation and an inference, because three successive
inferences here turned out to be wrong.

## Status

**The curve is measured. The mechanism is not.** A mechanism claim published on
19 December — that concurrency inflates the cost of the work — was withdrawn the
same day: the measurement behind it was wall-clock time where it needed to be
processor time, which made it algebraically the same quantity it was supposed to
corroborate.

Operation counters on an idle machine have since eliminated two of the three
branches. Every counted quantity — index lookups, colour lookups, alignments and
the 4.82 billion alignment cells that dominate the cost — is identical to the
digit from one thread to sixteen, so the work does not grow under concurrency.
Processor time per query rises 1.63x over the same range, so the threads are not
idle or descheduled either: they are on core, performing identical operations
more slowly. What remains open is which shared resource they are contending for
— the memory hierarchy, or a spin-waiting software resource such as the
scheduler or the allocator. That distinction needs hardware counters, which this
cluster does not provide, and it is not asserted here.

A separate question opened by the same sweep is now closed. Index construction
is **not byte-reproducible**: two builds from identical input differ. It *is*
content-reproducible — both builds hold the same 9,404,196 canonical 31-mers,
with none unique to either — and the difference is representational, 11.19% of
unitigs written on the opposite strand plus six that take a different path
through a k-mer-identical tangle. It reaches 0.0386% of marker-genome pairs, all
in the 119–120 bp barcode class, and **no lineage, speciation or resistance call
changed across 500 genomes**. See the section below for the margin, which is
thinner than that summary sounds.

That difference does belong to the build. The control that should have come
first has now run (job 8235891): one index, three typings, two of them at `-j 16`
with byte-identical invocations and one at `-j 1`, and all three outputs are
byte-identical. The query stage is deterministic given a fixed index, at either
thread count, so the moving pairs are the build's and unitig order is the only
candidate left — by elimination, with nothing positive shown about it.

The cause of the non-reproducibility is now located outside Dragon. Thread
count, input order and the output path are each eliminated by measurement (jobs
8216621 and 8236197): four builds that handed GGCAT identical paths, identical
sorted input and the same thread count produced four distinct `unitigs.fa`, with
the same 211,007 unitigs, the same 15,734,406 bases and the same 157,244 colour
subsets in each. The variability is GGCAT 2.0.0's, and job 8248227 now
locates it positively rather than by elimination: with identical input and an
identical bucket count (1024/64 in every run, so the bucket hypothesis was wrong
at its premise), the assembler's bucketing phase emits a different chunk count
run to run — 3,072 to 3,076 across four runs. Fixing `-b` and `-w` changes
nothing. So the defensible claim is content reproducibility plus a bounded,
measured effect on output, and the remedy for a user who needs bit-identical
results is to distribute the index with a checksum rather than rebuild it.

Those same logs carry an unrelated fact worth more than the reproducibility
question: **GGCAT is 1% of an index build.** Of 1,148 s for 500 genomes, the
assembler takes 11 s and Dragon's path index takes 1,119 s (97.5%). Every
"twenty-minute build" quoted in this document was measuring the path index, and
its construction time has never been profiled.

### The curve, on a node with no other jobs

500 *M. tuberculosis* genomes, 1,112 markers, node-local index, all 192 logical
CPUs allocated, zero neighbours.

| `-j` | wall | speedup | efficiency | `N / speedup` |
|------|------|---------|-----------|---------------|
| 1  | 3,195.9 s | 1.00x | 100% | 1.00x |
| 2  | 2,055.4 s | 1.55x |  78% | 1.29x |
| 4  | 1,237.2 s | 2.58x |  65% | 1.55x |
| 8  | 1,178.0 s | 2.71x |  34% | 2.95x |
| 16 | 1,122.3 s | 2.85x |  18% | 5.61x |

Peak RSS 1.8–2.4 GB throughout. **These wall times and speedups stand.**

### Why the last column proves nothing

It was published as "implied work inflation per thread", with the argument that
under a serial-fraction model it would stay at 1.00x. That argument is false.
Under Amdahl with serial fraction `f`:

```
S_N = 1 / (f + (1-f)/N)   =>   N / S_N = 1 + (N - 1)f
```

so the ratio **rises linearly with N even when the total work is exactly
constant**. It measures nominal allocated capacity, part of which simply sits
idle; it does not measure work performed. With `f = 0.35` Amdahl predicts 1.35,
2.05, 3.45 and 6.25 at 2, 4, 8 and 16 threads against the 1.29, 1.55, 2.95 and
5.61 observed — the column is *consistent with* Amdahl, not evidence against it.

### Why the per-query measurement was not independent

Per-query timing summed over all 1,112 markers gave 7,466.6 s at one thread and
16,003.9 s at four, reported as a direct 2.14-fold measurement of work
inflation. It is neither direct nor independent, because the timer is
`std::time::Instant` — **wall-clock, not processor time**. Summing wall-clock
durations of queries running on `N` threads recovers approximately `N x` the
wall time of the loop, by construction:

```
sum at J=4 = 16,003.9 s  ->  loop wall = 16,003.9 / 4 = 4,001.0 s
speedup on that node     = 7,466.6 / 4,001.0 = 1.87x
N / speedup              = 4 / 1.87 = 2.14x
```

The 2.14x *is* `N / speedup`, arrived at by a longer route. It carries no
information the table above does not, and inherits the same ambiguity.

### What the per-query data does establish

**Load imbalance is excluded**, and this part does not depend on wall-versus-CPU
time, because it is a share within one run. The distribution is flat at both
thread counts: the slowest single query is 0.3% of the run at one thread and
0.2% at four, the ten slowest under 2%, 1,112 queries at a 6.7 s mean. The
longest query alone sets a floor of 23.1 s against a perfectly-balanced
four-thread time of 1,867 s. The work divides almost ideally and still does not
scale, so rayon's scheduling is not the limit.

**Setup is excluded.** Index load 0.3 s, k-mer cache 0.6 s, every other setup
phase rounds to zero — 0.03% of a run. All the rest is the query loop.

**Shared-filesystem I/O is excluded.** Staging the whole index to node-local
disk left the curve unchanged.

### So the honest position

Sub-linear scaling is demonstrated. Whether the cause is a serial section, work
that grows under concurrency, or threads stalling on memory while performing
identical work, is **not** determined by anything measured so far. The three
remain live, and no mechanism should be asserted in the README, the
documentation or the manuscript until one is distinguished.

### The measurement that would distinguish them

Two instruments, neither needing hardware counters, since `perf` is unavailable
here:

1. **Per-thread processor time** (`CLOCK_THREAD_CPUTIME_ID`) alongside wall time
   per query. Summed CPU time that stays constant while wall time rises means
   threads are idle or descheduled; summed CPU time that rises means they are on
   core.
2. **Operation counters** — backward-search steps and bitmap deserialisations
   per query. This is the one that actually separates the remaining two, because
   processor time counts stalled cycles and so cannot tell "more work" from "the
   same work waiting on memory". A constant operation count with rising
   per-query processor time is a stall. A rising count is redundant work.

### The counters, first half: two of the three layers do constant work

Run of 19 December 2026 (job 8202253), 1,112 typing queries, node c36, sixteen
cores of ninety-six, **twenty-two other jobs resident**, three and a half hours.

| `-j` | wall | speedup | CPU per query | index lookups | colour lookups |
|---|---|---|---|---|---|
| 1 | 3,979.2 s | 1.00x | 3.5501 s | 230,674 | 39,021 |
| 2 | 2,841.6 s | 1.40x | 4.6950 s | 230,674 | 39,021 |
| 4 | 2,042.8 s | 1.95x | 5.4221 s | 230,674 | 39,021 |
| 8 | 2,320.1 s | 1.72x | 8.1161 s | 230,674 | 39,021 |

**What this establishes.** The operation counts are identical bit for bit at
every thread count: 207.4 index lookups and 35.1 colour lookups per query,
unchanged from one thread to eight. An operation count is a property of the
computation, not of the machine it ran on, so this result survives the
twenty-two neighbours entirely. The index and colour layers do not recompute,
retry, or duplicate work per thread. Of the three live explanations, *redundant
computation in those two layers* is now excluded by measurement rather than by
argument. It is the first finding in this investigation that is not a timing
artefact.

**What it does not establish, and why the sweep is being repeated.** The
alignment counter read **zero** at every thread count, which is a counter fault,
not an absence: it sat on one of `wfa_run`'s three call sites instead of on
`wfa_run` itself. That is the same error as the colour counter two runs earlier
— counting where a function is called rather than where it is entered — and a
counter in the wrong place reads exactly like work that never happens.

This matters because the unmeasured layer is the expensive one. At one thread,
3.5501 s of processor time against 207.4 index lookups is **17 ms per lookup**,
which no bounded binary search over a suffix array costs. The time is in the
aligner, and the aligner is precisely what went uncounted.

**The processor-time column is also confounded**, and should not be read as
evidence on its own. The four points ran sequentially over three and a half
hours on a node shared with twenty-two other jobs, so neighbour load differed
between the first point and the last; processor time counts stalled cycles,
which neighbours inflate. The job's own wall curve shows the contention plainly
— 1.72x at eight threads here against 2.71x on the clean node — so the rise from
3.55 s to 8.12 s per query cannot be separated from the machine it was measured
on.

Job 8211508 repeats the sweep with the counter at the aligner's entry, verified
before submission by a unit test that fails if it ever moves back to a call
site. The decisive column is **alignment cells per query**: constant across
thread counts means the threads perform identical work, and the remaining
explanation is a stall or a scheduling effect; rising means they genuinely do
more.

### The counters, second half: the work is identical, and that is now measured

Run of 19 December 2026 (job 8211508), the same 1,112 typing queries, counter at
the aligner's entry this time, node c34, sixteen cores of ninety-six, eighteen
other jobs resident, two hours forty-six.

| `-j` | wall | speedup | CPU per query | index lookups | colour lookups | alignments | alignment cells |
|---|---|---|---|---|---|---|---|
| 1 | 3,465.7 s | 1.00x | 3.0964 s | 230,674 | 39,021 | 26,333 | 4,817,172,083 |
| 2 | 2,388.5 s | 1.45x | 4.0162 s | 230,674 | 39,021 | 26,333 | 4,817,172,083 |
| 4 | 1,508.9 s | 2.30x | 4.4232 s | 230,674 | 39,021 | 26,333 | 4,817,172,083 |
| 8 | 1,528.9 s | 2.27x | 4.8680 s | 230,674 | 39,021 | 26,333 | 4,817,172,083 |

**Every counted quantity is identical at every thread count** — not close,
identical to the digit, including the 4.82 billion alignment cells that are the
bulk of the cost. Of the three explanations for the plateau, *work that grows
under concurrency* is now excluded by measurement in all three layers, the
dominant one included. Operation counts do not depend on the machine, so the
eighteen neighbours do not touch this conclusion.

What remains is that the same work takes more processor time per query as
threads are added: 3.0964 s to 4.8680 s, a factor of **1.57** from one thread to
eight. Threads are on core — processor time is accruing, not waiting in a run
queue — and they are performing a bit-identical set of operations more slowly.
That is the signature of a stall.

**Two cautions before that is read as the mechanism.**

The "CPU ns per alignment cell" column in the job output carries no information
beyond the processor-time column. Cell count is constant by construction, so
dividing by it only rescales: the ratio across thread counts is 1.572 either
way, to three decimals. It is a readability aid, not a second witness. Nor is a
"cell" an operation performed — wavefront alignment visits O(n·s) cells for edit
distance s, not the whole query-by-reference box the counter records, so the
absolute 715 ns is a normalisation against a bounding box and not a per-operation
cost.

And the processor-time column is still measured on a shared node. Co-tenancy
moves this quantity: the same J=1 configuration read 3.5501 s per query on c36
with twenty-two neighbours and 3.0964 s on c34 with eighteen, a 15% spread from
neighbour load alone. The 57% rise is larger than that drift, but it is not
separated from it. **Job 8211637 repeats this sweep on an exclusive node**, J up
to sixteen, which is the measurement that would let the stall be stated as the
mechanism rather than as the reading most consistent with the evidence.

Until it returns, the claim this record supports is the negative one, and it is
a strong one: Dragon's query loop performs identical work at one thread and at
eight, so nothing about the plateau is explained by redundant computation.

### The counters on a clean machine: what is now settled, and what is not

Run of 19-20 December 2026 (job 8211637), the same 1,112 typing queries, node
c26, **all 192 logical CPUs allocated, zero other jobs**, three hours fifty-one.
This is the run the processor-time column needed.

| `-j` | wall | speedup | efficiency | CPU per query | alignments | alignment cells |
|---|---|---|---|---|---|---|
| 1 | 4,398.1 s | 1.00x | 100% | 3.9405 s | 26,262 | 4,815,833,296 |
| 2 | 3,014.2 s | 1.46x | 73% | 5.1010 s | 26,262 | 4,815,833,296 |
| 4 | 1,960.7 s | 2.24x | 56% | 5.6767 s | 26,262 | 4,815,833,296 |
| 8 | 1,902.9 s | 2.31x | 29% | 6.3741 s | 26,262 | 4,815,833,296 |
| 16 | 1,852.9 s | 2.37x | 15% | 6.4346 s | 26,262 | 4,815,833,296 |

Index lookups (230,674) and colour lookups (39,021) are likewise identical at all
five thread counts.

**Two of the three candidates are now eliminated by measurement.**

*Work that grows under concurrency* is excluded: every counted quantity is
identical to the digit across five thread counts on a machine with no other
tenant, the 4.82 billion alignment cells included. The query loop performs the
same operations at sixteen threads as at one.

*Threads idle or descheduled* is excluded: processor time per query **rises**,
3.9405 s to 6.4346 s, a factor of 1.63. A serial section in the sense of threads
waiting their turn would show processor time flat while wall time rose. It does
the opposite. The threads are on core, and they are accruing processor time
while performing a bit-identical set of operations.

It saturates, too: between eight and sixteen threads processor time per query
moves 0.9% (6.3741 s to 6.4346 s) and wall time 2.6%. Whatever is being
contended for is already fully contended at eight.

**What is still not distinguished, and must not be asserted.** "On core but not
making progress" covers two different mechanisms, and this measurement does not
separate them:

1. Stalls in the memory hierarchy — bandwidth, cache capacity, cross-socket
   placement. Processor time accrues while the core waits on data.
2. Spin-waiting on a shared software resource. Rayon's work-stealing scheduler
   spins before yielding, and allocator contention spins. Both burn processor
   time without performing counted operations, and both look exactly like a
   memory stall in this instrument.

The one piece of evidence bearing on the second is weak and negative: replacing
the allocator with mimalloc made the plateau *worse*, 15-17% slower at two
threads and above. That argues against allocator contention, but it was measured
before the thread-pool defect was found, so both binaries ran at the same
effective thread count, and it does not settle the question.

Separating these needs hardware performance counters — stalled cycles against
retired instructions — and `perf` is not available on this cluster. Until then
the record says: **the work is identical and the extra time is spent executing,
not waiting; which shared resource is being contended for is open.**

### Two loose ends from these runs, recorded rather than explained

**Counts are reproducible within a job and not between jobs — and it is not the
machine.** The c34 run counted 26,333 alignments and 4,817,172,083 cells at
every thread count; c26 counted 26,262 and 4,815,833,296 at every thread count.
Identical to the digit within each job, 0.27% apart between them, from the same
binary and scripts differing only in SLURM directives (verified by diff).

An earlier revision of this note filed that under machine-dependence. That was
wrong, and the script says why: each job **builds its own index** from
`find … | head -500` before entering the thread loop. One index per job is
exactly the shape of the observation — one build shared by every thread count
within a job, a fresh build between jobs. The genome selection is not the
variable: `find` returns the same 500 paths in the same order on repeated
invocations and the source directory has not changed since July 2026.

That leaves the build itself. Dragon's `-j` for indexing is passed through to
**GGCAT**, an external parallel assembler (`src/index/dbg.rs`), and both sweeps
built with `-j 16` — so the question is not whether thread count changes the
output but whether GGCAT is reproducible at a *fixed* thread count. Its
documentation does not say.

**It is not reproducible, and not because of threads.** Job 8216476 built the
same 500 genomes four times in one job, on one node, from one input list
(md5 `7072c682…`, 500 files copied each time):

| build | `-j` | index size | matches |
|---|---|---|---|
| A | 16 | 198,614,419 B | — |
| B | 16 | 198,609,270 B | differs from A |
| C | 1 | 198,581,053 B | differs from A |
| D | 1 | 198,580,521 B | **differs from C** |

Seven of ten index files differ between the two sixteen-thread builds, including
GGCAT's own `unitigs.fa`, and six of ten differ between the two *single-thread*
builds. A serial build repeated on the same machine with the same input does not
reproduce itself, so this is not thread scheduling and `-j 1` is not a
workaround. The thread count does shift the result systematically as well — both
`-j 16` builds come out about 30 KB larger than both `-j 1` builds — but that is
on top of run-to-run variation, not the cause of it.

Since `unitigs.fa` is GGCAT's direct output, the non-reproducibility originates
there rather than in Dragon's post-processing. Note also that Dragon hands GGCAT
a temp directory under the *output* path (`src/index/dbg.rs`), so each build gets
a different temp path; whether that is the lever is not yet known. (It is not —
job 8236197 below.)

Job 8216569 asks the two questions that follow. Whether it is the same unitig
multiset in a different order or genuinely different unitigs — record count,
total bases, and a hash of the sequences sorted with headers discarded, against
the raw hash. And, the one that matters, whether any typing **call** moves: the
catalogue typed against two independently built indexes, calls sorted and
diffed.

If the index is not reproducible, the consequence worth reporting is not the
alignment count but whether any **call** changes: 71 alignments in 26,262 is an
internal quantity, and what matters is whether a drug or lineage call moves with
it. That is the follow-up, and it bears directly on what the validation figures
mean.

**Errata: job 8216569 answered neither question.** Its log ends with `CALLS
IDENTICAL`, and that line is worthless. `dragon type -o PREFIX` writes
`PREFIX.typing.tsv` and `PREFIX.alleles.tsv` (`src/main.rs`); the comparison
listed and read the bare prefix, which is neither a file nor a directory. Two
empty files compared equal and the script said so. The typing itself ran for
2,034 s and 1,972 s and exited cleanly — the work happened, the instrument was
pointed somewhere else.

That is the third time in this investigation that a measurement was placed
where the work does not appear: the colour counter on `deserialize_from`
instead of `get_colors`, the alignment counter on one call site of an entry
point with three, and now an output path that never existed. It is the same
family as the thread flag that never reached the pool, one section up. The
pattern is specific enough to name: **an instrument in the wrong place is
indistinguishable from work that never happened**, and both read as a clean,
quiet, reassuring result. Job 8216621 is
the rerun, and it asserts that each output file exists and has data lines
*before* it compares anything — a missing or empty output is a failure there,
never a match.

What 8216569 did establish, from the part of it that was pointed correctly: the
two builds produced **211,007 unitigs and 15,734,406 bases each, identical to
the digit**, with different raw hashes *and* different sorted-sequence hashes.
Same count, same total bases, different sequences is the signature of a
reverse-complement flip, not of a different graph. 8216621 separates the two by
canonicalising each unitig (the lexicographic minimum of the sequence and its
reverse complement) before hashing: a flip changes the sorted-sequence hash and
leaves the canonical hash alone, while genuinely different sequences change
both. The discriminator was tested on constructed inputs before the job was
submitted.

## The index is content-reproducible and not byte-reproducible (job 8216621)

Two builds from the same 500 genomes on the same node, then the TB catalogue
typed against each. This is the answer, and it is layered.

**The graph is identical.** Both builds contain **9,404,196 distinct canonical
31-mers, with zero present in only one of them.** As a de Bruijn graph the two
indexes are the same object. Nothing is lost or gained between builds.

**The representation differs, in two ways and only two.**

| | A | B |
|---|---|---|
| unitigs | 211,007 | 211,007 |
| bases | 15,734,406 | 15,734,406 |
| identical as written | 187,388 (88.81%) | |
| identical after canonicalising orientation | 211,001 (99.997%) | |

So **11.19% of unitigs differ only in which strand they were written on** —
GGCAT emits a unitig forward in one build and reverse-complemented in the
other. That accounts for almost the whole difference, and it explains why
record count and total bases were conserved to the digit: a flip changes
neither.

The residue is **six unitigs** (lengths 329, 408, 783, 1,177, 1,311, 2,540 —
the same six lengths on both sides). They are not flips and not rotations, and
as strings they mismatch at about 75% of positions. But **every one of their
31-mers is shared, pairwise and exactly**: 299/299, 378/378, 753/753,
1,147/1,147, 1,281/1,281, 2,510/2,510. They are alternative Eulerian paths
through k-mer-identical subgraphs — the same content, traversed in a different
order through a tangle.

**What reaches the output.** Of 549,200 marker-genome pairs, **212 move
(0.0386%)**, concentrated on 15 of the 1,112 markers, and 185 of the 212 on
`tbbc_0327` alone. Every mover is in the 119–120 bp lineage-barcode class; no
gene or promoter marker moved. Since barcodes are 97% of the catalogue, "no
gene marker moved" is weak on its own at the marker level — but gene markers
are 2.8% of the *pairs*, so roughly six would be expected under a uniform rate
and none was seen. The mechanism argues the same way: a 119 bp marker spans 89
of the 31-mers and a median gene marker 645, so a gene has far more seeds to
survive a change in how the locus is laid out across unitigs.

**No call moved.** Across all 500 genomes, `lineage`, `speciation`,
`resistant_drugs`, `resistance_calls` and `not_assessed` are identical, and
`outA.alleles.tsv` and `outB.alleles.tsv` are **byte-identical**. Only
`markers_typed` differs, for 197 of 500 genomes.

### Why the calls held, and why that is not a guarantee

A `[[barcode]]` rule fires on an *alt base at a given position* in the marker,
not on the marker being typed at all. Appearing in `markers_typed` means the
locus aligned well enough to be inspected; the call still needs the variant.
`tbbc_0327`, the 185-genome mover, serves `lineage5.1.4`, and this panel is
403 lineage-4, 66 lineage-2, 28 lineage-3 and 3 lineage-1 genomes — no
lineage-5 at all. For most of the rest the moving marker serves a genotype the
genome does not belong to.

One case is not like that. **`SAMEA104362102.fa` is called `lineage4.4.1.1` in
both builds, and `tbbc_0226` — which serves `lineage4.4.1.1.1`, the direct
child of its own call — was typed in build B and not in build A.** The call
held because the genome carries the reference base at that position. Had it
carried the alt, build B would have refined the call to `lineage4.4.1.1.1` and
build A would not: two builds of the same index, same input, different reported
lineage. The mechanism is live in this cohort; it just did not fire.

So the correct statement is the narrow one. **Across these 500 genomes no call
changed, which was measured rather than assumed; and the margin by which it did
not change is one base in one genome.** Deeper barcodes — the ones that refine
a call rather than establish it — are the exposure, and a panel of lineages
whose refining barcodes sit in that 0.04% would test it. This one did not.

### The lever that was proposed, and the control that withdrew it

The proposal was to canonicalise unitig orientation when the index is written —
store the lexicographic minimum of the sequence and its reverse complement —
since that collapses 211,001 of 211,007 records to matching and makes the index
byte-comparable between builds. **The control says that would be mostly
cosmetic, and it was not run before the proposal was made.**

For each of the 15 markers that moved, and for 120 randomly sampled barcode
markers that did not, the unitigs carrying the marker's 31-mers were classified
as same-as-written, strand-flipped, or path-divergent. The two framings
disagree:

- **By marker**, flipped contact is enriched in the movers: 13/15 against 60/120
  of the controls, Fisher one-sided *p* = 0.0061. The movers span a median of
  **one** unitig against three for the controls, so the enrichment survives that
  confound in the conservative direction.
- **By marker-genome pair**, 191 of the 212 moving pairs (**90.1%**) sit on
  markers whose carrier unitigs are **byte-identical as written in both
  builds**. `tbbc_0327`, 185 pairs on its own, is carried by three unitigs of
  identical length (37, 61, 135 bp), identical as written, at different file
  positions.

So canonicalising orientation would make the file hashes agree while leaving
roughly nine tenths of the behavioural difference in place — a reproducibility
claim backed by a hash that no longer tracks the behaviour, which is worse than
the present state where the hash at least reveals that something moves. None of
the six path-divergent unitigs carries any moving marker either.

This section's earlier recommendation is withdrawn.

### Colour is not the other suspect: errata, and the separation

Two further differences were recorded as the remaining suspects, order and
colour assignment. **The colour half of that was my misreading of a header.**
The `C:<hex>:<count>` tags are *subset indices* — `u32` indices into the table
of distinct colour subsets, range `[0, subsets_count)` — and not genome
identifiers; `src/index/ggcat_colors.rs` says so in its own module
documentation, citing GGCAT's source. `C:1c:8` against `C:18:8` is therefore not
"genome-to-colour numbering ordered differently". Dragon does not parse these
tags at all: colours come from the binary colormap (`unitigs.colors.dat`) via
`build_color_drgn_direct`.

Measured, rather than inferred from the doc comment. Both builds hold exactly
157,244 distinct subset IDs. Of the 211,001 unitigs matched 1:1 by canonical
sequence, only 1.3% carry the same subset IDs — but the renumbering is a **pure
bijection**:

- A map derived only from the 182,789 unitigs carrying exactly one subset (where
  the correspondence is unambiguous) gives **51,757 ID correspondences, zero
  conflicts, injective**.
- Applied to the multi-subset unitigs it covers, it reproduces their subset sets
  exactly: **1,335 consistent, 0 inconsistent**.
- Every matched unitig carries the identical multiset of counts: 211,001 of
  211,001, **100.000%**.

So colour *content* is unchanged between builds and only the numbering is
permuted. **Colour is eliminated.** The three carriers of `tbbc_0327` carry the
same colour subsets as well as being byte-identical as written; they differ only
in where they sit in the file.

That leaves **unitig order** — and it survives by elimination, which is the
reasoning that produced three wrong answers earlier in this document. Nothing
positive has been shown about order. Removing candidate caps cannot be the test,
because the runs already had them off (`--max-target-seqs 0`, and
`candidate_target: Some(u64::MAX)` on the typing path).

### The control that should have come first (job 8235891)

Every comparison so far attributed the difference to the *build*, which assumes
the query stage is deterministic given a fixed index — never tested. Job 8235891
builds **one** index and types against it three times: twice at `-j 16` with
byte-identical invocations, once at `-j 1`. If the two identical runs differ, the
build-reproducibility framing is misdirected and the 212 moving pairs were never
evidence about the index at all. No change to the index code before that reads
out.

**It read out clean, and with no margin.** On c34, 16 CPUs allocated (shared
node, 100 GB), one index built in 1,227 s and typed three times against it:
2,788 s at `-j 16`, 2,850 s at the same `-j 16` with a byte-identical
invocation, 4,147 s at `-j 1`. All three `*.typing.tsv` are **byte-identical**
— one md5, `03d19cbe11821b05af72fa1cb656e70c`, for the three of them — and so
are the three allele tables, at `f2d40c5c215832f835c0baaff5e9e8b3`, which is the
same md5 both builds of job 8216621 produced. The column comparison agrees:
0 of 500 genomes differ in `lineage`, `speciation`, `resistant_drugs`,
`resistance_calls`, `markers_typed` or `not_assessed`, and 0 of 549,000
marker-genome pairs move, in both R1-vs-R2 and R1-vs-R3. The tables are not
trivially small: 500 genomes, 1,098 markers typed per genome on average
(947 to 1,112), 533,683 of the 549,000 pairs on barcode markers.

Three things follow.

*The build framing survives.* The query stage is deterministic given a fixed
index — over these three runs, at two different thread counts — so the 212
moving pairs of job 8216621 are a property of the build and not of the search.
Nothing above needs retracting on that account.

*Wall time and output variance are different quantities.* Two invocations that
differ in no byte of their arguments, against the same index on the same node,
differ by 2.2% in wall time and by nothing at all in output. Run-to-run timing
noise was never evidence about reproducibility, in either direction.

*Unitig order still survives only by elimination.* Colour content is unchanged
(the section above), the graph is identical, the query is deterministic — so
order is what is left, and nothing positive has been shown about it. That is the
same shape of reasoning that produced three wrong answers in this document
already, and it is recorded here as a candidate, not a finding.

**A thread-scaling figure comes out of it, as a side effect.** R1/R2 against R3
is the first `-j 1` against `-j 16` pair on the same node, the same index and
the same 500 genomes: 2,819 s mean at sixteen threads against 4,147 s at one, a
speedup of **1.47x** and a parallel efficiency of **9.2%**. It is one run at one
thread, and it carries two confounds the clean-node sweep does not: the
allocation was 16 CPUs rather than the whole node, so sixteen worker threads had
no slack for the main thread or for rayon's spinning, and it was not exclusive,
so neighbours are not excluded. Both show in the absolute numbers — against the
clean-node sweep the one-thread run is 1.30x slower (4,147 s against 3,195.9 s)
while the sixteen-thread run is 2.51x slower (2,819 s against 1,122.3 s), which
is the direction contention predicts but is not an experiment that was designed
to measure it. So it does not replace the clean-node sweep; what it does is put
the plateau on the real workload rather than on the abstract one, with the index
and the input held fixed by construction. No serial fraction is fitted from it: per
the identity `N/S_N = 1 + (N-1)f`, a single point admits a value of f but says
nothing about whether the shortfall is serialisation, stall or redundant work.

**Clean-node wall times differ by node.** Single-thread time was 3,195.9 s on
c33 and 4,398.1 s on c26 for identical work, both exclusive. c26 carries 764 GB
of memory against 1,020 GB on c33, c34 and c36, which is a candidate given
everything above — but the two runs used different builds *and*, per the item
above, independently built indexes, so the comparison establishes nothing on its
own. The practical reading is narrower and safe: these absolute times are
node-dependent, and only within-run comparisons should be quoted.

### The output path is eliminated too (job 8236197)

Dragon hands GGCAT a temp directory, an input list and an output file that all
sit under the output path, so job 8216621's two builds — written to two
different directories — differed in every path GGCAT saw. Job 8236197 removes
that variable: four builds from one genome copy, one input list, one binary, all
`-j 16`, where A, B and D write to the **same** output path one after another
(each after `rm -rf`) and only C writes elsewhere. D goes last so that "the first
two runs agreed and the third drifted" cannot be read as a path effect.

| build | `-o` | `unitigs.fa` md5 | colormap md5 | wall |
|---|---|---|---|---|
| A | `idx`       | `06e42445…` | `4d0e1fb8…` | 1,253 s |
| B | `idx`       | `3c0a39e8…` | `6f754be2…` | 1,195 s |
| C | `idx_other` | `149c7bcf…` | `07bf532f…` | 1,257 s |
| D | `idx`       | `f6362e6b…` | `ed951cb6…` | 1,183 s |

All eight checksums are distinct. **A, B and D do not reproduce each other even
though every path they handed GGCAT was identical.** The output path is not the
lever, and the paragraph above that raised it is answered: no.

What the four pairwise comparisons show is that the phenomenon is a stable
statistic of the build rather than a drift:

| pair | same path | exact match | canonical match | opposite strand | same position |
|---|---|---|---|---|---|
| A vs B | yes | 88.789% | 211,001/211,007 | 11.21% | 1.910% |
| A vs D | yes | 88.802% | 211,001/211,007 | 11.19% | 1.500% |
| B vs D | yes | 88.647% | 211,002/211,007 | 11.35% | 1.524% |
| A vs C | no  | 88.802% | 211,001/211,007 | 11.20% | 1.472% |

Every pair holds 211,007 unitigs, 15,734,406 bases, 298,062 colour tags and
157,244 distinct colour subsets. Every pair flips about 11.2% of unitigs onto
the opposite strand and leaves five or six — never more — taking a different
path through a k-mer-identical tangle. The same-path pairs and the
different-path pair are indistinguishable on every column, the 1.5–1.9%
positional agreement included.

So three candidate causes are now eliminated by measurement: **thread count**
(two `-j 1` builds differ from each other, section above), **input order** (the
list Dragon writes is sorted — `files.sort()` in `src/io/fasta.rs`), and the
**output path** (this job). The remaining nondeterminism is inside GGCAT 2.0.0,
given identical input, identical paths and a single thread, and it is not
something Dragon can fix from the call site.

`ggcat build --help` offers no seed and no determinism flag. It does expose
`--hash-type` (default `auto`) and `--buckets-count-log`, which Dragon leaves
unset — if GGCAT derives the bucket count from memory available at launch, two
builds minutes apart on a shared node would bucket differently and emit a
different order and a different subset numbering from the same graph, which is
the shape of everything measured here. That is a hypothesis with an obvious test
(fix `-b` and `-w`, build twice) and no evidence yet. (It was tested and it is
wrong — job 8248227 below, where the bucket count turns out to have been
identical in every run all along.)

**What follows for the paper.** The reproducibility claim that is defensible is
the one the measurements support: the index is reproducible in *content* —
identical k-mer set, identical unitig count and bases, identical colour content
— and not in *bytes*, the cause sits in an external assembler rather than in
Dragon, and the effect on output is bounded and measured (0.0386% of
marker-genome pairs, no lineage, speciation or resistance call changed across
500 genomes). The remedy for a user who needs bit-identical results is to
distribute the index as an artefact with a checksum rather than to rebuild it,
which is what a published catalogue index is for anyway.

### The bucket count was never the variable (job 8248227)

The hypothesis above — that GGCAT sizes its buckets from memory available at
launch, so two builds minutes apart bucket differently — is **wrong, and its
premise was wrong**. Job 8248227 called GGCAT directly, with the arguments taken
from a real `dragon index` run rather than guessed (`-k 31 -j 16 --colors -s 1`,
Dragon's own `input_files.txt` reused verbatim, one output and temp path for all
arms): twice with nothing added, twice with `-b 10 -w seq-hash`.

| arm | extra | `unitigs.fa` md5 |
|---|---|---|
| N1 | none | `c08f35bb…` |
| N2 | none | `434be84f…` |
| F1 | `-b 10 -w seq-hash` | `26ef5429…` |
| F2 | `-b 10 -w seq-hash` | `9250efde…` |

Four distinct checksums. Fixing the bucket count and the hash changes nothing:
N1 vs N2 and F1 vs F2 are the same picture as every pair before them — 211,007
unitigs, 15,734,406 bases, 157,244 colour subsets, 11.24% and 11.33% written on
the opposite strand, six unitigs on a different path, positional agreement
around 2%.

The logs say why the premise was wrong, and they say something better than the
elimination. **Every arm reports the same `Buckets count: 1024/64`** — the
default, the Dragon build and both fixed arms alike. The bucket count never
varied, so it could not have been the cause. What *does* vary run to run, with
identical input and an identical bucket count, is the **chunk count**: 3,072,
3,074, 3,075 and 3,076 across the four arms, and 3,072 in the Dragon build. GGCAT
also mints a fresh UUID subdirectory under whatever temp path it is given
(`build_graph_4120cd3e-…`), so a per-run random value exists inside the tool
regardless of what Dragon passes. The nondeterminism is in the bucketing phase
itself, which is now a positive observation rather than a leftover candidate,
and nothing at the call site reaches it.

That closes the question of what Dragon can do about it: nothing, short of
replacing or patching the assembler. The claim the measurements support is
unchanged — content-reproducible, not byte-reproducible, with a bounded and
measured effect on output — and the remedy for bit-identical results is to
distribute a checksummed index rather than rebuild one.

### Where the index build time actually goes

The same logs answer a question nobody had asked. `dragon index` on these 500
genomes took **1,148 s**, and GGCAT's share of it is **11 s**:

| phase | duration | share |
|---|---|---|
| GGCAT (bucketing + k-mer merge + unitigs) | 11 s | 1.0% |
| colormap parse, FM-index, k-mer table | 18 s | 1.6% |
| **path index** | **1,119 s** | **97.5%** |
| metadata | 11 s | 0.9% |

Timestamps from the build log: graph out at 13:21:07, k-mer table (9,404,196
distinct canonical 31-mers from 211,007 unitigs) at 13:21:14, path index saved
at 13:39:53. The four direct GGCAT arms confirm it independently — 10, 11, 10
and 11 s wall each for the whole assembler.

So the "about twenty minutes per build" in the jobs above was never measuring
graph construction; it was measuring Dragon's path index, and any work on build
time belongs there. The compression levers measured earlier for the path
index were about its *size*; its construction time is 97% of a build and has not
been profiled at all.

One detail worth recording so it is not misread later: the job printed "input
list: 499 paths" for a 500-genome directory. That is a counting artefact, not a
missing genome — `build_with_ggcat` joins the paths with `"\n"` and writes no
trailing newline, so `wc -l` undercounts by one. The k-mer and unitig totals are
identical to every earlier build, which is what settles it.

### Hardware, corrected

Earlier revisions described the node as "192 cores, 32 MB L3". Both figures were
misread. The processor is an AMD EPYC 9654P: **96 physical cores, 192 hardware
threads, 384 MB total L3**. `nproc --all` reports logical CPUs, not cores, and
`lscpu` on these machines reports L3 **per core-complex**, not per machine — the
login node of the same cluster shows "16384K" for an EPYC 7352 whose total L3 is
128 MB, the same error in the same place.

This is not cosmetic. The abstract benchmark's store sizes were chosen to
bracket a 32 MB cache; against 384 MB, the 24 MB and 196 MB stores both fit in
L3 and only the 978 MB store exceeds it, so that sweep tested far less about
cache residency than was claimed for it.

### Practical consequence

Unaffected, since it rests on the wall times. Four threads is the default and
the best value: 2.58x at 65% efficiency against 2.85x at 18% for sixteen. Extra
threads past four are wasteful but not harmful. Independent samples scale across
processes, and that remains the way to use a large machine.

### Superseded figures, listed so none is quoted again

The "~1.1x plateau from 2 to 32 threads" (the thread flag never reached the
pool). The single-core "1,778 s in 2.7 GB" for 500 genomes (a 64-thread run with
that inert flag; 4,532 s on a shared node, 3,196 s on a clean one). The claim
that `-j 16` is slower than `-j 4` (shared-node artefact). The 47% and 35%
serial fractions (fitted on invalid curves). The "2.14x work inflation" and the
mechanism attributed to it (wall time mistaken for processor time). The node
description "192 cores, 32 MB L3" (96 cores, 384 MB). The "10,584 genomes in
18,875 s, 93.6 GB peak" figure stands, its core count having been enforced by
the scheduler rather than the flag.

## How this got past three rounds of diagnosis

Worth recording, because the failure was methodological rather than technical.
Each round asked "what is the cause of the plateau" and none asked "is the
plateau real". The plateau was an artefact of a flag that never reached the
thread pool, so every point ran the same way. The CPU-occupancy figures made
thread count look controlled, but those came from a *different* job set in which
each point had its own `--cpus-per-task`, so the cgroup -- not the flag -- was
doing the limiting. Mixing figures from two job designs is what hid the defect.

The practice that caught it, and that any future sweep should keep: record the
achieved occupancy on every point and refuse to interpret a row where it does
not track the request. Verify the knob moves before interpreting what it moves.

## Keep these four quantities apart

Conflating them is what produced two of the wrong diagnoses, so they are
reported separately here and should be in any future run.

| quantity | what it answers | how it is obtained |
|---|---|---|
| **wall time** | how long the run took | elapsed clock |
| **CPU occupancy** | whether the threads were on-core at all | accumulated process CPU time ÷ wall time |
| **computational cost** | how much work was actually performed | operation counters, or `perf stat` instructions retired |
| **parallel efficiency** | whether the threads bought anything | speedup ÷ thread count |

The trap worth naming: **CPU time counts stalled cycles.** A run that burns
224 CPU-hours where one thread burns 3.6 has not necessarily done more work —
it may have done identical work while waiting on memory. CPU time cannot tell
those apart. Instructions retired, or a direct count of the operations
performed, can.

## The measurement

Identical workload throughout: 1,112 catalogue markers against one index of 500
*M. tuberculosis* genomes (190 MB), one node, index on node-local disk, only
the thread count varied. Both allocator variants ran back to back in a single
job so that nothing but the allocator differed.

| threads | wall (system alloc) | speedup | efficiency | peak RSS |
|---------|--------------------|---------|-----------|----------|
| 1  | 2620.0 s | 1.00x | 100% | 2.4 GB |
| 2  | 2383.5 s | 1.10x |  55% | 2.3 GB |
| 4  | 2345.4 s | 1.12x |  28% | 2.3 GB |
| 8  | 2357.4 s | 1.11x |  14% | 2.4 GB |
| 16 | 2407.1 s | 1.09x |   7% | 2.1 GB |
| 32 | 2381.9 s | 1.10x |   3% | 2.1 GB |

Six points, 3% spread from 2 threads on. A plateau, not a decline — an earlier
single observation of 0.74x at four threads came from a node shared with other
jobs and did not reproduce.

**CPU occupancy, measured separately.** Accumulated process CPU time ÷ wall
time gives 0.99, 3.93, 15.4, 31.1 and 61.1 cores in use when 1, 4, 16, 32 and
64 are requested. The threads are on-core. This rules out idle threads and
blocking, and rules out nothing else.

**Full-scale anchor.** The complete CRyPTIC collection (10,584 genomes, same
catalogue) types in 18,875 s on a single core — 2,018 genomes/hour — with a
93.6 GB peak resident set.

## Hypotheses tested before the flag defect was found

These were aimed at a plateau that did not exist, so none of them explains the
real curve above. Two of the three still stand as mechanism checks, because
they were settled by reading the code or changing the storage rather than by
the broken sweep. The allocator A/B does not: it compared two allocators that
both ran on the same default pool.

1. **Shared filesystem I/O.** The index was read over NFS. Copying all 79 GB to
   node-local disk (3.5 TB of real local ext3 per node) first left the curve
   unchanged.

2. **Nested rayon parallelism.** The hypothesis was that the outer `par_iter`
   over markers spawned inner parallel work, thrashing a shared pool. It does
   not: the only inner `par_iter`s are in `KmerCache::build`, which runs once
   per shard *before* the query loop. There is one level of parallelism.

3. **Allocator serialisation.** The per-query path allocates a fresh
   `RoaringBitmap` per distinct matched unitig and holds no `Mutex`, `RwLock`
   or atomic anywhere. Switching the global allocator to mimalloc made it
   *slower*:

   | threads | system | mimalloc |
   |---------|--------|----------|
   | 1 | 2620.0 s | 2599.5 s (tie — the control) |
   | 2 | 2383.5 s | 2745.5 s (15% slower) |
   | 4 | 2345.4 s | 2736.6 s (17% slower) |

   Plateau 0.95x against 1.10–1.12x, with peak RSS up from 2.4 to 3.1 GB. The
   tie at one thread is the control: with a single thread there is no allocator
   contention to remove, so the two must agree there, and they do. mimalloc was
   reverted.

## Indirect evidence, labelled as such

mimalloc allocates from per-thread arenas, which spreads allocations over more
pages, and it both slowed down and used more memory. That is *consistent with*
a locality or bandwidth limit. It is not a demonstration of one: several other
mechanisms would produce the same sign. Recorded as a lead, not a conclusion.

## Open: separating the pattern from the biology

`src/bin/contention_microbench.rs` reproduces only the per-query access pattern
— read a byte range from a large shared immutable buffer, deserialise a roaring
bitmap, intersect, accumulate into a per-query map — with no index, catalogue,
alignment or I/O, and counts the operations it performs so that work and stall
stay distinguishable.

At a 24 MB store on a laptop it **scales**: 1.84x at two threads and 3.10x at
four (92% and 78% efficiency) with the deserialisation count constant across
thread counts. So the access pattern is not inherently unscalable, and the
remaining question is what differs at the real scale.

The sweep that answers it varies **store size** at each thread count. If
scaling degrades as the shared buffer grows past cache while the operation
count stays constant, the limit is memory locality or bandwidth. If it
plateaus at every size, the limit is in the pattern and index size is
incidental. Pair with `perf stat -e instructions,cycles,cache-misses,
LLC-load-misses`: a flat instruction count with falling IPC is a stall, a
rising instruction count is redundant work, and the two call for different
fixes.

## What this means for users today

Run one sample per process. The contention is *within* a process, so
independent samples scale linearly across processes: a 24-sample validation
cohort took roughly ten hours as a serial loop and about thirty minutes as 24
concurrent single-sample jobs on eight cores each. Do not reserve a large node
for a single `dragon type` run; two cores and a few GB get the same throughput
as sixty-four.
