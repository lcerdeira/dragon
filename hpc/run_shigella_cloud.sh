#!/bin/bash
#SBATCH --job-name=shigella-cloud
#SBATCH --partition=normal
#SBATCH --array=1-3%3
#SBATCH --cpus-per-task=32
#SBATCH --mem=700G
#SBATCH --time=4-00:00:00
#SBATCH --tmp=400G
#SBATCH --output=/home/lshlt19/dragon_work/shigella_logs/cloud_%a.log
#
# Build a Dragon index of HQ Shigella genomes (AllTheBacteria), 3 shards -> S3.
# Input: ~/dragon_work/atb_shigella/*.fa.gz (from download_shigella.sh).
# Mirrors run_ecoli_cloud.sh; --time=4d avoids the 48h-kill seen on the E. coli run.

export PATH=$HOME/.cargo/bin:$HOME/miniforge3/bin:$PATH
DRAGON=$HOME/dragon/target/release/dragon
AWS=$HOME/miniforge3/bin/aws
S3=s3://dragon-zarr/shigella
REGION=eu-west-2
SRC=$HOME/dragon_work/atb_shigella
NUM_BATCHES=3
BATCH=$SLURM_ARRAY_TASK_ID

# resume: skip if this batch is already on S3
if $AWS s3 ls "$S3/b${BATCH}.zarr/zarr.json" --region $REGION >/dev/null 2>&1; then
  echo "batch $BATCH already on S3 — skip"; exit 0
fi

WORK=${TMPDIR:-/tmp}/shigella_${SLURM_JOB_ID}_${BATCH}
mkdir -p "$WORK/genomes"
trap 'rm -rf "$WORK"' EXIT

# deterministic, reproducible slice of the genome list (sorted)
mapfile -t ALL < <(find "$SRC" -maxdepth 1 -name '*.fa.gz' | sort)   # find (não glob: 57k arquivos estouram ARG_MAX)
TOTAL=${#ALL[@]}
[ "$TOTAL" -eq 0 ] && { echo "NO INPUT in $SRC — run download_shigella.sh first"; exit 1; }
BSZ=$(( (TOTAL + NUM_BATCHES - 1) / NUM_BATCHES ))
START=$(( (BATCH-1)*BSZ )); END=$(( BATCH*BSZ )); [ $END -gt $TOTAL ] && END=$TOTAL
echo "=== batch $BATCH: genomes [$START,$END) of $TOTAL on $(hostname) $(date) ==="

for ((i=START; i<END; i++)); do
  f="${ALL[$i]}"; out="$WORK/genomes/$(basename "$f" .gz)"   # SAMD....fa
  gunzip -c "$f" > "$out" 2>/dev/null || echo "WARN gunzip $f" >&2
done
NG=$(find "$WORK/genomes" -maxdepth 1 -name '*.fa' | wc -l)
echo "genomes descompactados: $NG"; df -h "$WORK" | tail -1

t0=$(date +%s)
"$DRAGON" index -i "$WORK/genomes" -o "$WORK/idx" -k 31 --threads 32 --low-memory --max-ram 500
rc=$?
rm -rf "$WORK/genomes"
echo "batch $BATCH: index rc=$rc wall=$(( $(date +%s)-t0 ))s size=$(du -sh "$WORK/idx" 2>/dev/null|cut -f1)"
[ $rc -ne 0 ] && { echo "INDEX FAILED"; exit 1; }

"$DRAGON" export-zarr -i "$WORK/idx" -o "$WORK/b${BATCH}.zarr" 2>&1 | grep -iE "genome names|complete|error" | tail -3
"$AWS" s3 cp --recursive --only-show-errors "$WORK/b${BATCH}.zarr" "$S3/b${BATCH}.zarr" --region $REGION
urc=$?
echo "=== batch $BATCH: upload rc=$urc total wall=$(( $(date +%s)-t0 ))s $(date) ==="
