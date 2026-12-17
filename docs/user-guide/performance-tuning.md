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

Raising `-j` does not make a typing run faster. Measured on one node, one
staged index, 500 *M. tuberculosis* genomes against the 1,112-marker catalogue,
with only the thread count changed:

| `-j` | wall time | speedup | peak RAM |
|------|-----------|---------|----------|
| 1 | 2,620 s | 1.00x | 2.4 GB |
| 2 | 2,384 s | 1.10x | 2.3 GB |
| 4 | 2,345 s | 1.12x | 2.3 GB |
| 8 | 2,357 s | 1.11x | 2.4 GB |
| 16 | 2,407 s | 1.09x | 2.1 GB |

Throughput plateaus at roughly 1.1x from two cores on. The cores are genuinely
busy — per-process CPU accounting shows 0.99, 3.93, 15.4, 31.1 and 61.1 cores
in use when 1, 4, 16, 32 and 64 are requested — so this is contention inside
the process, not idle threads and not I/O: staging a 79 GB index from shared
NFS onto node-local disk left the curve unchanged. We are working on it.

**What this means for you:**

- **Do not reserve a large node for `dragon type`.** Two cores and a few GB of
  RAM get you the same throughput as sixty-four. A full species-scale
  collection (10,584 genomes, 1,112 markers) types in 5.2 h on a *single* core
  in 93.6 GB; a 500-genome collection in 30 min in under 3 GB.
- **Scale out, not up.** Independent samples are independent work. Running one
  sample per job (a SLURM array, say) does scale linearly, because the
  contention is within a process rather than between them. A 24-sample
  validation cohort that took ~10 h as a serial loop finished in ~30 min as 24
  concurrent single-sample jobs on 8 cores each.
- `dragon index` is a different matter and does use `-j` effectively; the
  figures below are index-build figures.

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
