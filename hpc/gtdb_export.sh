#!/bin/bash
#SBATCH --job-name=gtdb-export
#SBATCH --partition=normal
#SBATCH --array=2-6
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --tmp=400G
#SBATCH --output=/home/lshlt19/dragon_work/gtdb_export_%a.log
#
# Export the already-built GTDB raw indexes (batches 2-6) to Zarr and upload to S3.
# batch1 is already published (s3://dragon-zarr/gtdb_batch1.zarr). No rebuild — the raw
# indexes exist in ~/dragon_work/gtdb_index_batchN. Resumable: skips a batch already on S3.

export PATH=$HOME/.cargo/bin:$HOME/miniforge3/bin:$PATH
DRAGON=$HOME/dragon/target/release/dragon
AWS=$HOME/miniforge3/bin/aws
REGION=eu-west-2
B=$SLURM_ARRAY_TASK_ID
IDX=$HOME/dragon_work/gtdb_index_batch$B
S3=s3://dragon-zarr/gtdb_batch${B}.zarr

# resume: skip if this batch's zarr prefix already has content on S3
if $AWS s3 ls "$S3/" --region $REGION 2>/dev/null | grep -q .; then
  echo "gtdb_batch$B already on S3 — skip"; exit 0
fi
[ -d "$IDX" ] || { echo "missing index $IDX"; exit 1; }

WORK=${TMPDIR:-/tmp}/gtdbexp_${SLURM_JOB_ID}_$B
mkdir -p "$WORK"; trap 'rm -rf "$WORK"' EXIT

echo "=== export gtdb_batch$B from $IDX on $(hostname) $(date) ==="
t0=$(date +%s)
"$DRAGON" export-zarr -i "$IDX" -o "$WORK/gtdb_batch${B}.zarr"
rc=$?
echo "export rc=$rc size=$(du -sh "$WORK/gtdb_batch${B}.zarr" 2>/dev/null|cut -f1) wall=$(( $(date +%s)-t0 ))s"
[ $rc -ne 0 ] && { echo "EXPORT FAILED"; exit 1; }

"$AWS" s3 cp --recursive --only-show-errors "$WORK/gtdb_batch${B}.zarr" "$S3" --region $REGION
urc=$?
echo "=== batch$B upload rc=$urc total=$(( $(date +%s)-t0 ))s $(date) ==="
