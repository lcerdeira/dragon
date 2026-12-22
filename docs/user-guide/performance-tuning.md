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

**How `dragon type` scales with threads: to about 2.9x, and no further.**
Measured on a node with nothing else running on it — 500 *M. tuberculosis*
genomes against the 1,112-marker catalogue, node-local index, only the thread
count varied:

| `-j` | wall time | speedup | efficiency |
|------|-----------|---------|-----------|
| 1  | 3,196 s | 1.00x | 100% |
| 2  | 2,055 s | 1.55x |  78% |
| 4  | 1,237 s | 2.58x |  65% |
| 8  | 1,178 s | 2.71x |  34% |
| 16 | 1,122 s | 2.85x |  18% |

Speedup rises all the way and flattens near 2.9x. Four threads is the default
and the best value for money: it buys 2.58x at 65% efficiency, where sixteen
buys 2.85x at 18%. More threads do not *hurt* — an earlier version of this page
said `-j 16` was slower than `-j 4`, which was an artefact of sharing a node,
not a property of Dragon.

Why it stops is narrowed but not settled. Load imbalance is excluded — the
slowest single query is 0.3% of the run and the ten slowest under 2%, so the
work divides almost ideally — and so are setup and filesystem I/O.

Operation counters on an idle node exclude two more candidates. Dragon performs
an *identical* set of operations at sixteen threads and at one: 230,674 index
lookups, 39,021 colour lookups, 26,262 alignments and 4,815,833,296 alignment
cells, the same to the digit at every thread count. So it is not doing extra
work under concurrency — an earlier version of this page asserted that and was
wrong. Nor are the threads idle: processor time per query *rises* 1.63x over the
same range, which is the opposite of what threads waiting their turn would show.

What is left is that the threads are on core, performing the same operations,
and each takes longer. Whether they are stalling on the memory hierarchy or
spin-waiting on a shared software resource is not distinguished — both burn
processor time without performing counted operations — and separating them needs
hardware counters this cluster does not offer. See [the scaling
note](../design/scaling-limit.md) for the full elimination.

**Measuring this yourself:** ask for the whole node (`--exclusive` under SLURM).
Three runs of this identical workload gave 2.20x, 3.35x and 2.58x at four
threads purely according to who else was on the machine, and a neighbour's
memory traffic shows up in none of the counters a job can read about itself.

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
