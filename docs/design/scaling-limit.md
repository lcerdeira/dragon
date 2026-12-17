# Scaling limit: what is measured, what is refuted, what is still open

Dragon's typing throughput does not improve with thread count. This note is the
experimental record for that: what was measured, which explanations are dead
and why, and what has not been shown. It is deliberately explicit about the
difference between an observation and an inference, because three successive
inferences here turned out to be wrong.

## Status

**RETRACTED, 17 December 2026.** Everything this note previously reported about
thread scaling was measured with an instrument that did not vary what it
claimed to vary. `--threads`/`-j` was parsed, stored in `SearchConfig::threads`
and **never read**: there was no `ThreadPoolBuilder` and no `RAYON_NUM_THREADS`
anywhere in the source, so query and typing work always ran on rayon's default
pool of one thread per visible core. Running `-j 1` through `-j 32` inside a
single 32-core SLURM allocation therefore ran the *same configuration* thirty-two
times. The "~1.1x plateau" was that artefact and nothing else.

The flag now sizes the global pool (`install_thread_pool`, `src/main.rs`), and
the sweep is being repeated.

**What survives the retraction**, because it never depended on the thread count:

- Single-core performance and footprint, **but only where the core count was
  enforced by the scheduler rather than by the flag**: 10,584 genomes against
  1,112 markers in 18,875 s with a 93.6 GB peak (that run had
  `--cpus-per-task=1`, so the cgroup did the limiting and the figure stands).
  The companion "500 genomes in ~1,780 s in 2.7 GB" did **not** survive: that
  run had `--cpus-per-task=64` with `-j 1`, so it was a 64-thread run wearing a
  single-core label. Re-measured after the fix, with `cores_used` verified at
  1.00: **4,532 s in 1.8 GB**. The true single-core time is 2.5x the figure
  previously published, and the memory is lower.
- Independent samples scale across *processes*: a 24-sample cohort took ~10 h as
  a serial loop and ~30 min as 24 concurrent single-sample jobs.
- The abstract access-pattern benchmark (below), which sets its own pool
  explicitly with `ThreadPoolBuilder` and so was never affected.

**What does not survive**: the plateau, the inference that the limit is
contention inside the process, and the three "refutations" below insofar as they
were refutations *of that plateau*. NFS and nested rayon remain genuinely ruled
out as mechanisms — the first by a direct storage change, the second by reading
where the inner `par_iter`s live — but neither was ever tested against a real
variation in thread count. The allocator A/B is the clearest casualty: both
binaries ran on the same default pool, so it compared allocators at one
effective thread count and not across several.

**Not claimed anywhere.** No multicore speedup claim appears in the README,
documentation or manuscript; all three now say the behaviour is unmeasured.

## How this got past three rounds of diagnosis

Worth recording, because the failure was methodological rather than technical.
Each round asked "what is the cause of the plateau" and none asked "is the
plateau real". The CPU-occupancy figures (0.99, 3.93, 15.4, 31.1, 61.1 cores in
use) made it look as though thread count was under control, but those came from
a *different* job set in which each point had its own `--cpus-per-task`, so the
cgroup — not the flag — was doing the limiting. Mixing figures from two job
designs is what hid the defect. Any future sweep must verify that the knob moves
before interpreting what it moves.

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

## Refuted, with the measurement that refuted each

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
