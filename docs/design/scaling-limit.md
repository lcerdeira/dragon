# Scaling limit: what is measured, what is refuted, what is still open

Dragon's typing throughput does not improve with thread count. This note is the
experimental record for that: what was measured, which explanations are dead
and why, and what has not been shown. It is deliberately explicit about the
difference between an observation and an inference, because three successive
inferences here turned out to be wrong.

## Status

**Measured on an exclusive node, 18 December 2026.** `dragon type` gains about
2.9x from threads and no more. 500 *M. tuberculosis* genomes, 1,112 markers,
node-local index, 192 of 192 cores allocated and zero other jobs on the machine.

| `-j` | wall | speedup | efficiency |
|------|------|---------|-----------|
| 1  | 3,195.9 s | 1.00x | 100% |
| 2  | 2,055.4 s | 1.55x |  78% |
| 4  | 1,237.2 s | 2.58x |  65% |
| 8  | 1,178.0 s | 2.71x |  34% |
| 16 | 1,122.3 s | 2.85x |  18% |

Speedup rises monotonically and flattens near 2.85x. Taking the asymptote as the
serial time gives a serial fraction of 35% — about 1,120 s of the 3,196 s
single-thread run — which caps speedup at 1/0.35 = 2.85x, the measured
asymptote. Fitted against the whole curve the model is within 5% at J=2 and
within 10-15% at J=8 and 16, and underestimates J=4 by 25%, so it describes the
shape rather than every point.

**Why the node had to be exclusive, and what that corrected.** The same
workload gave three different answers according to who else was on the machine:

| allocation | four-thread speedup |
|---|---|
| 32 cores of a 192-core node | 2.20x |
| 8 cores of a 64-core node, 3+ neighbours | 3.35x |
| **192 of 192, no neighbours** | **2.58x** |

A neighbouring job's memory traffic appears in none of the counters a job can
read about itself, so there is no way to detect or correct for it after the
fact. Two things published from the shared-node runs were wrong and are now
withdrawn: the 47% serial fraction (it is 35%), and the claim that `-j 16` is
*slower* than `-j 4`. It is not; speedup rises all the way to sixteen. That
claim appeared in the README and the performance guide for two commits.

A detail of this run disclosed for completeness: the binary was rebuilt while
the job was between points, so J=1, 2 and 4 ran the build before per-query
timing was added and J=8 and 16 ran the one after. The difference is one
`Instant::now` and one filtered log call per query, microseconds across 1,091
queries, and cannot account for a step of this size — but it was careless and
the next sweep should not repeat it.

**Phase timing: the serial part is not setup.** Index load 0.3 s, k-mer cache
0.6 s at most, every other setup phase rounds to zero — 0.03% of the run
together. Everything else is the query loop. Whatever does not parallelise is
inside the per-query work, not in loading, parsing or output assembly, which is
where this investigation had spent three rounds looking.

**Open: where inside the query loop.** Per-query timing is instrumented and
logs on the `phase` target; the distribution distinguishes the two remaining
explanations. A few dominant queries mean load imbalance, which caps speedup
with no serial code anywhere. A flat distribution means the limit is inside the
per-query work itself. That run has not happened yet.

**Practical consequence.** Four threads is the default and the best value: 2.58x
at 65% efficiency, against 2.85x at 18% for sixteen. Extra threads are wasteful
past four but not harmful. Independent samples still scale across processes, and
that remains the way to use a large machine.

**Superseded figures, listed so none is quoted again.** The "~1.1x plateau from
2 to 32 threads" (the thread flag never reached the pool). The single-core
"1,778 s in 2.7 GB" for 500 genomes (a 64-thread run with that inert flag; the
true figure for that node class was 4,532 s, and on a clean node 3,196 s). The
47% serial fraction and the "`-j 16` is slower than `-j 4`" claim (both from
shared nodes). The "10,584 genomes in 18,875 s, 93.6 GB peak" figure stands,
since its run was limited to one core by the scheduler rather than by the flag,
though it too shared its node and would likely be faster on a clean one.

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
