# HPC benchmark jobs

Everything the manuscript needs to *measure* rather than assert. Written for
`loginhpc`, SLURM, and the layout under `~/dragon_work`.

## Where things live

| what | where |
|---|---|
| your main checkout (has your own WIP — untouched) | `~/dragon` |
| this branch, as a git worktree | `~/dragon_work/dragon-wt` |
| built binaries | `~/dragon_work/dragon-wt/target/release/` |
| an older detached worktree with 2 uncommitted files | `~/dragon_work/wt-perf` |
| that work saved as a patch, in case it is lost | `~/dragon_work/wt-perf-uncommitted.patch` |

The worktree was created from a git bundle, not a push, so nothing left the
machine. To refresh it after new commits land locally:

```bash
git bundle create /tmp/d.bundle feat/index-compression   # on the laptop
scp /tmp/d.bundle loginhpc:~/dragon_work/
ssh loginhpc 'cd ~/dragon && git fetch ~/dragon_work/d.bundle \
  feat/index-compression:feat/index-compression && \
  cd ~/dragon_work/dragon-wt && git checkout feat/index-compression -- . && \
  cargo build --release'
```

## Data on the cluster

| set | path | n |
|---|---|---|
| S. aureus assemblies (complete) | `~/dragon_work/atb_saureus` | 127,016 `.fa.gz` |
| S. aureus re-fetched after the cleanup | `~/dragon_work/atb_saureus_refill` | 1,459 |
| Dragon shards (all v2) | `~/dragon_work/saureus_idx_b1..b8` | 8 × 15,877 = 127,016 |
| Dragon 8,323 index (v4) | `~/dragon_work/saureus_index_batch7` | 12.94 GB |
| GTDB r220 representatives | `~/dragon_work/gtdb_genomes/.../database` | 113,104 `.fna` |
| paired set A (symlinks) | `~/dragon_work/paired_sets/saureus_8323` | 8,323 |
| paired set B (symlinks) | `~/dragon_work/paired_sets/gtdb_18851` | 18,851 |
| LexicMap binary | `~/miniconda3/envs/aligners/bin/lexicmap` | v0.9.0 |

The path index is **83%** of the S. aureus catalogue: 636 GB of 767 GB across
the eight shards.

**The LexicMap index no longer exists.** `saureus_lexicmap.lmi` was deleted;
only `~/aligner_cmp/kpneumo.lmi` (169 GB) survives, as a size reference.
Rebuild before the sensitivity job:

```bash
"$LEXICMAP" index -I ~/dragon_work/atb_saureus -r '\.fa\.gz$' \
  -O ~/dragon_work/saureus_lexicmap_127k.lmi -j 32
```

Note the `.fa.gz` pattern. The original build used `\.fa$` while the download
was still in progress and captured only 104,323 genomes — which is why the
published figures say 104K and the text says 127,016.

## Constraints that bit us

* **Quota, not disk.** 11.5 TB used of a 12 TB quota; the filesystem itself has
  50 TB free, so `df` looks reassuring and is misleading. The jobs stage by
  symlinking and check free space before starting.
* **No GNU time** on login or compute nodes. `lib_measure.sh` polls `VmHWM`.
* **SLURM copies the batch script** to its spool directory, so helpers must be
  resolved via `SLURM_SUBMIT_DIR`.

## Jobs, in the order to run them

```bash
cd ~/dragon_work
sbatch v4_shard_validation.sh     # 1. cheapest, changes the paper's argument
#    then rebuild LexicMap (above)
sbatch sensitivity_127k.sh        # 2. regenerates Fig 2 and 9-12 data at 127K
bash prepare_paired_sets.sh       # 3a. one-off; already run, sets are ready
sbatch paired_resources.sh        # 3b. the referee's blocking comparison
```

1. **`v4_shard_validation.sh`** — what the v4 path encoding buys on a real
   shard, on disk and inside a Zarr store, plus the `/paths` share of the
   store. Fails non-zero if search output differs on any of the three paths
   (local, `--align-once`, `search-zarr`). Defaults to shard `b5`, the
   smallest.
2. **`sensitivity_127k.sh`** — the detection head-to-head on all 127,016
   genomes, three seeded replicates, written as a TSV that
   `generate_fig2_headtohead.py` consumes. Aborts if the LexicMap index is
   missing.
3. **`paired_resources.sh`** — Dragon and LexicMap over identical genome sets,
   same node, build and query cost, replicated. Set A is redundant
   (S. aureus), set B is diverse (GTDB) and is the honest counter-case.

`prepare_paired_sets.sh` resolves both sets from the genome names in the Dragon
indexes and aborts below 99% coverage, because a paired benchmark over a
silently truncated set is not paired.

## Still to confirm

`minimap2` and `blastn` are not on `PATH`. The `blast_env` and `blastbench`
conda environments exist; the sensitivity job needs whichever provides them.
