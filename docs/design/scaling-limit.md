# Scaling limit: what is measured, what is refuted, what is still open

Dragon's typing throughput does not improve with thread count. This note is the
experimental record for that: what was measured, which explanations are dead
and why, and what has not been shown. It is deliberately explicit about the
difference between an observation and an inference, because three successive
inferences here turned out to be wrong.

## Status

**Mechanism measured, 19 December 2026.** `dragon type` gains about 2.9x from
threads. The cause is not a serial section: it is that **the same work costs more
when threads run concurrently**. This is now a direct measurement rather than an
inference, and it replaces the Amdahl reading published on 18 December.

### The curve, on a node with no other jobs

500 *M. tuberculosis* genomes, 1,112 markers, node-local index, 192 of 192 cores
allocated, zero neighbours.

| `-j` | wall | speedup | efficiency | implied work inflation per thread |
|------|------|---------|-----------|-----------------------------------|
| 1  | 3,195.9 s | 1.00x | 100% | 1.00x |
| 2  | 2,055.4 s | 1.55x |  78% | 1.29x |
| 4  | 1,237.2 s | 2.58x |  65% | 1.55x |
| 8  | 1,178.0 s | 2.71x |  34% | 2.95x |
| 16 | 1,122.3 s | 2.85x |  18% | 5.61x |

The last column is `N / speedup`. Under a serial-fraction model it would stay at
1.00x and the speedup would flatten for a different reason. It does not stay at
1.00x, and that is the finding.

### The direct measurement

Per-query timing, same workload, same job, summed over all 1,112 markers:

| | queries | summed per-query work |
|---|---|---|
| `-j 1` | 1,112 | 7,466.6 s |
| `-j 4` | 1,112 | **16,003.9 s** |

The identical queries consume **2.14x more CPU-seconds at four threads than at
one**. Each thread runs at 47% of its solo speed. Nothing was added to the work;
concurrency made the same work cost more. (That run shared its node, which is
why its 2.14x exceeds the 1.55x implied by the exclusive curve: its neighbours
pile on top of Dragon's own threads. The two agree in kind, and the kind is what
is being established.)

### What this rules out

**Load imbalance is dead.** The per-query distribution is remarkably flat at
both thread counts: the slowest single query is 0.3% of the work at `-j 1` and
0.2% at `-j 4`, the top ten together under 2%, 1,112 queries at a 6.7 s mean.
The longest query sets a floor of 23.1 s against a perfectly-balanced
four-thread time of 1,867 s. The work divides almost ideally and still does not
scale, so rayon's scheduling is not the problem.

**The serial-fraction model is wrong**, including the 35% figure published a day
earlier and the 47% before it. Both were asymptote-fitting that assumed a serial
section existed; per-query work inflation explains the same curve without one,
and is measured rather than fitted.

**Setup is not involved**, as phase timing already showed: index load 0.3 s,
k-mer cache 0.6 s, every other setup phase rounding to zero — 0.03% of a run.

### What it points to

Contention in the memory hierarchy is now the leading candidate, and for the
first time on direct evidence rather than the indirect mimalloc result. Work
inflation under concurrency with a constant instruction workload is what cache,
TLB and memory-latency contention look like from the outside.

One detail sharpens it. At `-j 1` the most expensive queries are long genes —
`embB` 3,297 bp at 23.1 s, `fbiC` 2,571 bp at 22.3 s. At `-j 4` the top of the
list is taken over by `tbbc_*` **lineage barcode markers of 119 bp** carried by
nearly every genome, which rise from about 10 s to 25 s. Short queries with many
carriers degrade worst. Those are precisely the queries that do the least
sequence work per unit of index traversal, i.e. the most index lookups per base,
which is consistent with the contended resource being index access rather than
alignment.

**A gap in the abstract benchmark, now visible.**
`src/bin/contention_microbench.rs` scales to 16.3x on 32 threads and is
insensitive to store size from 24 MB to 978 MB, which was read as ruling the
access pattern out. It models the bitmap half of the per-query path — read a
byte range, deserialise, intersect — but **not** the FM-index backward search,
which is dependent pointer-chasing over a large structure and latency-bound
rather than bandwidth-bound. That omission is the likely reason it scales where
Dragon does not. Extending it to include a backward search is the next
measurement.

### Practical consequence

Unchanged, and now better founded. Four threads is the default and the best
value: 2.58x at 65% efficiency, against 2.85x at 18% for sixteen. Extra threads
past four are wasteful but not harmful. Independent samples scale across
processes, and that remains the way to use a large machine.

### Superseded figures, listed so none is quoted again

The "~1.1x plateau from 2 to 32 threads" (the thread flag never reached the
pool). The single-core "1,778 s in 2.7 GB" for 500 genomes (a 64-thread run with
that inert flag; 4,532 s on a shared node, 3,196 s on a clean one). The claim
that `-j 16` is slower than `-j 4` (shared-node artefact; speedup rises to
sixteen). The 47% and 35% serial fractions (wrong model, not merely wrong
numbers). The "10,584 genomes in 18,875 s, 93.6 GB peak" figure stands, its core
count having been enforced by the scheduler, though it too shared its node.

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
