# Performance tuning

## Hardware recommendations

| Component | Minimum | Recommended | Notes |
|-----------|---------|-------------|-------|
| RAM (query) | 4 GB | 8 GB | Dragon stays <4 GB; extra for OS |
| RAM (index build) | 8 GB | 32-64 GB | SA-IS construction |
| Storage | SSD | NVMe SSD | Memory-mapped access; HDD 5-10x slower |
| CPU | 2 cores | 2 cores | See "Threads" below — more cores do **not** make `dragon type` faster |

## SSD vs HDD

Dragon's index is memory-mapped, so I/O speed directly affects performance:

| Storage | Single gene query | Batch (1000 genes) |
|---------|-------------------|-------------------|
| NVMe SSD | ~1 second | ~5 minutes |
| SATA SSD | ~3 seconds | ~15 minutes |
| HDD | ~15 seconds | ~2 hours |

**Recommendation**: use SSD whenever possible. If using HDD, increase `--max-ram` to keep more index pages resident.

## Tuning parameters

### For maximum sensitivity

```bash
dragon search \
  --min-seed-len 12 \
  --max-seed-freq 50000 \
  --min-chain-score 20 \
  --max-target-seqs 500
```

### For maximum speed

```bash
dragon search \
  --min-seed-len 21 \
  --max-seed-freq 1000 \
  --min-chain-score 100 \
  --max-target-seqs 10 \
  --threads 16
```

### For low-memory machines (4 GB total RAM)

```bash
dragon search \
  --max-ram 2.0 \
  --threads 2
```

## Threads: what `-j` does and does not buy

**What `-j` did before version 0.1.1: nothing.** It was parsed, stored in the
search configuration and never read. Query and typing work ran on rayon's
default pool — one thread per core the process could see — so the flag changed
no behaviour at all. Only `dragon index` honoured it, because it passes the
value to the graph builder directly. This is fixed: `-j` now sizes the thread
pool for every command.

**How `dragon type` scales with threads: up to four, then it stops.**

```{warning}
The speedup figures in this table are provisional. The run that produced them
shared its node with other jobs (32 cores of a 192-core node), and a second run
of the same workload on a differently-shared node gave 3.35x where this one
gives 2.20x. An exclusive-node measurement is in progress; treat the ratios as
uncertain to tens of per cent until it lands. The wall times and memory
footprints are what was observed and are not in question.
```

Measured after the fix, 500 *M. tuberculosis* genomes against the 1,112-marker catalogue,
one node, index on node-local disk, with the achieved core occupancy verified on
every point:

| `-j` | wall time | speedup | cores actually used | peak RAM |
|------|-----------|---------|---------------------|----------|
| 1  | 4,532 s | 1.00x | 1.00 | 1.8 GB |
| 2  | 3,093 s | 1.47x | 1.87 | 1.8 GB |
| 4  | **2,058 s** | **2.20x** | 3.15 | 2.0 GB |
| 8  | 2,153 s | 2.11x | 3.09 | 2.1 GB |
| 16 | 2,347 s | 1.93x | 3.00 | 2.3 GB |
| 32 | 2,148 s | 2.11x | 3.12 | 2.4 GB |

Four threads is the sweet spot and is the default. Past four the pool is sized
correctly — the flag works — but the run cannot keep more than about 3.1 cores
busy, so the extra threads sit idle and `-j 16` is actually *slower* than `-j 4`.

The shape is Amdahl's law, not contention. Fitting the asymptote gives a serial
fraction of about 47%: roughly 2,150 s of the 4,532 s single-core run is work
that does not parallelise, which caps speedup at 2.11x however many cores are
given. The measured asymptote is 2.11x. Which phase that serial half is has not
been identified yet; see [the scaling note](../design/scaling-limit.md).

**What is measured, and does not depend on threading:**

- A full species-scale collection (10,584 genomes, 1,112 markers) types in 5.2 h
  on a *single* core with a 93.6 GB peak; 500 genomes of it take 75 min on one
  core in 1.8 GB. Both figures are from runs where the core count was enforced
  by the scheduler's cgroup, not by the (then inert) `-j` flag, and the second
  has been re-measured since the flag was fixed.
- **Independent samples scale across processes.** A 24-sample validation cohort
  took roughly ten hours as a serial loop and about thirty minutes as 24
  concurrent single-sample jobs on eight cores each. Whatever the within-process
  answer turns out to be, one sample per job is a sound way to parallelise.

## Scaling guidelines

### Number of genomes vs resources

| Genomes | Index disk | Query RAM | Build time |
|---------|-----------|-----------|------------|
| 100 | 200 MB | <500 MB | 5 seconds |
| 1,000 | 1 GB | <500 MB | 30 seconds |
| 10,000 | 5 GB | 1 GB | 10 minutes |
| 100,000 | 20 GB | 2 GB | 2 hours |
| 1,000,000 | 60 GB | 3 GB | 8 hours |
| 2,340,000 | 100 GB | 3.5 GB | 12 hours |

### Query length vs performance

| Query length | Seeds found | Chaining time | Total time |
|-------------|-------------|---------------|------------|
| 150 bp | ~5 | <1 ms | ~0.1 s |
| 1,000 bp | ~30 | ~5 ms | ~0.5 s |
| 10,000 bp | ~300 | ~50 ms | ~2 s |
| 100,000 bp | ~3,000 | ~500 ms | ~15 s |

## Distributing pre-built indices

Since index construction is expensive but only done once, consider:

1. **Build once on a server** with sufficient RAM
2. **Distribute the index** to query machines (e.g., via rsync, S3, or shared filesystem)
3. **Query on laptops** with just 4 GB RAM

```bash
# On build server
dragon index -i all_genomes/ -o dragon_index/ -j 32

# Transfer to query machine
rsync -avP dragon_index/ user@laptop:~/dragon_index/

# On laptop
dragon search -i ~/dragon_index/ -q my_query.fa -o results.paf
```
