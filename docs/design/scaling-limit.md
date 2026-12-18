# Scaling limit: what is measured, what is refuted, what is still open

Dragon's typing throughput does not improve with thread count. This note is the
experimental record for that: what was measured, which explanations are dead
and why, and what has not been shown. It is deliberately explicit about the
difference between an observation and an inference, because three successive
inferences here turned out to be wrong.

## Status

**Measured, 17 December 2026, after fixing the flag that made the earlier sweeps
meaningless.** `dragon type` scales to about four threads and then stops. The
limit is a serial fraction, not contention.

| `-j` | wall | speedup | cores actually used | peak RSS |
|------|------|---------|---------------------|----------|
| 1  | 4,532.1 s | 1.00x | 1.00 | 1.8 GB |
| 2  | 3,093.2 s | 1.47x | 1.87 | 1.8 GB |
| 4  | 2,058.5 s | 2.20x | 3.15 | 2.0 GB |
| 8  | 2,152.6 s | 2.11x | 3.09 | 2.1 GB |
| 16 | 2,347.2 s | 1.93x | 3.00 | 2.3 GB |
| 32 | 2,148.4 s | 2.11x | 3.12 | 2.4 GB |

500 *M. tuberculosis* genomes, 1,112 markers, one node, node-local index, one
job, only the thread count varied. Core occupancy was recorded per point, which
is what makes this sweep readable where the previous two were not.

**Provisional, pending an exclusive node.** Neither this sweep nor the phase
timing had a node to itself, and they disagree. The sweep ran on 32 cores of a
**192-core** node -- the "32 cores visible" its script printed was the control
group's view, not the machine's -- leaving 160 cores to other jobs. The phase
run had 8 cores of a 64-core node with at least three other eight-core jobs
alongside it. The same workload gave a four-thread speedup of 2.20x in the first
and 3.35x in the second, so the ratios here are uncertain to tens of per cent
and the 47% serial fraction derived from them is equally uncertain. An
exclusive-node run is queued. The wall times are what was observed; it is the
ratios between nodes that do not hold.

**Phase timing settles one thing regardless, because it is an absolute
measurement and not a ratio.** There is no serial setup phase. Index load takes
0.3 s, the k-mer cache 0.6 s at most, and every other setup phase rounds to
zero: 0.009% of a single-thread run. All the rest is the query loop. So whatever
does not parallelise is *inside* the per-query work, not in loading, parsing or
output assembly -- which is where this investigation had been expecting to find
it.

**The reading, and a correction to how the guard reported it.** The run carried
a check that flags a point whose occupancy does not track `-j`, and it fired on
J=8, 16 and 32 with the label "knob not moving". That label is wrong, and the
distinction matters. The flag *is* reaching the pool — occupancy tracks the
request exactly at J=1, 2 and 4 (1.00, 1.87, 3.15), which is the fix working.
What saturates at J>=8 is occupancy, at about 3.1 cores: the pool is the right
size and the workload cannot fill it. "The knob is not connected" and "the work
cannot turn the knob" are different diagnoses and the guard conflated them.

**Amdahl, not contention.** Taking the asymptote as the serial time gives a
serial fraction of 47%: about 2,150 s of the 4,532 s single-core run does not
parallelise, which caps speedup at 1/0.47 = 2.11x at any core count. The
measured asymptote is 2.11x. Fitted against the whole curve the model is within
a few per cent at J=1, 16 and 32 and underestimates J=4 by 25%, so it is a good
first-order description and not an exact one.

This also explains why the abstract access-pattern benchmark scales to 16.3x on
32 threads while Dragon does not. The benchmark reproduces the *parallel* half
and leaves the serial half out, so it was never going to reproduce the ceiling.
That is a limitation of that benchmark rather than a contradiction: it rules the
access pattern out as the cause, which is what it was built to do, and it says
nothing about the serial half.

**Open: which phase is serial.** Roughly half the run is, and it has not been
located. Candidates are index and path-index loading, catalogue parsing, and
output assembly, none of which has been timed separately. Per-phase timing is
the next measurement, and it is cheap: the phases are already logged, they just
are not timed.

**Practical consequence.** Four threads is the default and is right. `-j 16` is
slower than `-j 4` on the same work, so a larger `-j` is not merely wasteful but
counterproductive. Independent samples still scale across processes.

**Superseded figures.** Two earlier sweeps are void and their numbers should not
be quoted: the "~1.1x plateau from 2 to 32 threads", and the single-core
"1,778 s in 2.7 GB" for 500 genomes, which was a 64-thread run with an inert
flag. The true single-core figure for that workload is 4,532 s in 1.8 GB. The
"10,584 genomes in 18,875 s, 93.6 GB peak" figure stands, because its run was
limited to one core by the scheduler's control group rather than by the flag.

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
