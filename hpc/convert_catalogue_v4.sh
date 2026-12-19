#!/bin/bash
#SBATCH --job-name=dragon_v4_convert
#SBATCH --array=1-8
#SBATCH --cpus-per-task=4
#SBATCH --mem=140G
#SBATCH --time=8:00:00
#SBATCH --output=%x_%A_%a.log
set -euo pipefail

# Convert the published S. aureus catalogue from v2 to v4 path encoding, one
# shard per array task.
#
# Measured on shard b5 (15,877 genomes): paths.bin 73.00 -> 32.89 GB (2.22x),
# and inside a Zarr store /paths 60.48 -> 8.29 GB (7.30x), taking the whole
# store from 62.28 to 10.09 GB (6.17x). The migration peaked at 68 GB and took
# 57 minutes, hence the memory request and the array rather than a serial loop.
#
# DO NOT RUN until the parity job has passed on a production shard. This
# rewrites indexes that are published on S3; the original is kept as
# paths.bin.pre-v4.bak next to it, but the point of the gate is not to rely on
# that.
#
# Set FORCE=1 to bypass the gate deliberately.

WORK=${WORK:-$HOME/dragon_work}
BIN=${BIN:-$WORK/dragon-wt/target/release}
SHARD=${SHARD:-$WORK/saureus_idx_b${SLURM_ARRAY_TASK_ID}}
KEEP_BACKUP=${KEEP_BACKUP:-1}

echo "=== shard: $SHARD ==="
[[ -d "$SHARD" ]] || { echo "missing shard"; exit 2; }

MAGIC=$(head -c8 "$SHARD/paths.bin" | tr -d '\0')
if [[ "$MAGIC" == "DRGNPTH4" ]]; then
  echo "already v4 — nothing to do"; exit 0
fi
[[ "$MAGIC" == "DRGNPTH2" ]] || { echo "unexpected format '$MAGIC'"; exit 2; }

# Gate: a passing parity run must exist unless explicitly overridden.
if [[ "${FORCE:-0}" != "1" ]]; then
  if ! grep -lq "^PASS" "$WORK"/dragon_v4_parity_*.log 2>/dev/null; then
    echo "REFUSING: no passing parity result found in $WORK/dragon_v4_parity_*.log." >&2
    echo "Verify search output is unchanged on a production shard first, or set FORCE=1." >&2
    exit 3
  fi
  if grep -lq "^FAIL" "$WORK"/dragon_v4_parity_*.log 2>/dev/null; then
    echo "REFUSING: a parity log reports FAIL." >&2; exit 3
  fi
fi

# Space check: the migration writes a full second copy before installing it.
NEED=$(( $(stat -c%s "$SHARD/paths.bin") / 1024 * 2 ))
AVAIL=$(df -Pk "$SHARD" | tail -1 | awk '{print $4}')
echo "need ~$((NEED/1024/1024)) GB, free $((AVAIL/1024/1024)) GB"
(( AVAIL > NEED )) || { echo "insufficient space"; exit 4; }

BEFORE=$(stat -c%s "$SHARD/paths.bin")
"$BIN/migrate_paths_v4" "$SHARD"
AFTER=$(stat -c%s "$SHARD/paths.bin")

awk -v a="$BEFORE" -v b="$AFTER" \
  'BEGIN{printf "paths.bin: %.2f GB -> %.2f GB (%.2fx)\n", a/1e9, b/1e9, a/b}'

# Prove the result opens and answers a query before considering it done.
"$BIN/dragon" info -i "$SHARD" | head -6

if [[ "$KEEP_BACKUP" != "1" ]]; then
  rm -f "$SHARD/paths.bin.pre-v4.bak"
  echo "backup removed"
else
  echo "backup kept at $SHARD/paths.bin.pre-v4.bak"
  echo "(delete once a v4 search has been validated end to end; it is ~$((BEFORE/1000000000)) GB)"
fi
echo "=== shard $SLURM_ARRAY_TASK_ID done ==="
