#!/bin/bash
#SBATCH --partition=normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=6:00:00
#SBATCH --tmp=100G
#SBATCH --output=/home/lshlt19/dragon_work/refdb_%x_%j.log
#
# Build a per-GENE-coloured Dragon index of a reference gene DB → S3.
# dragon index colours per FILE, so we split the DB multi-FASTA into one file per gene
# (filename = first header token = gene id), giving per-gene colours (search → which gene).
#
# Usage: sbatch --job-name=<dbname> build_refdb_index.sh <dbname> <input_fasta>
set -uo pipefail
DB="$1"; FASTA="$2"; EXTRA="${3:-}"   # EXTRA = optional extra `dragon index` flags (e.g. "--low-memory --max-ram 220" for big DBs)
export PATH=$HOME/.cargo/bin:$HOME/miniforge3/bin:$PATH
DRAGON=$HOME/dragon/target/release/dragon
AWS=$HOME/miniforge3/bin/aws
REGION=eu-west-2
S3=s3://dragon-zarr/$DB

[ -s "$FASTA" ] || { echo "missing input $FASTA"; exit 1; }
# resume: skip if already on S3
if $AWS s3 ls "$S3/" --region $REGION 2>/dev/null | grep -q .; then
  echo "$DB already on S3 — skip"; exit 0
fi

WORK=${TMPDIR:-/tmp}/refdb_${DB}_${SLURM_JOB_ID:-$$}
mkdir -p "$WORK/genes"; trap 'rm -rf "$WORK"' EXIT

echo "=== $DB: sanitise to ASCII + split $FASTA into per-gene files on $(hostname) $(date) ==="
# Strip non-printable / non-ASCII bytes: VFDB etc. carry non-UTF-8 chars in headers
# (accented strain names), which break dragon's genome-name embedding (UTF-8 error).
LC_ALL=C tr -cd "\11\12\15\40-\176" < "$FASTA" > "$WORK/clean.fas"
# One file per gene; rewrite a clean ">id" header so the embedded genome name == gene id.
awk -v dir="$WORK/genes" '
  /^>/ { if (f) close(f);
         id=$1; sub(/^>/,"",id); gsub(/[^A-Za-z0-9._-]/,"_",id);
         if (id=="") id="seq";
         if (seen[id]++) id=id"_" seen[id];
         f=dir"/"id".fa";
         print ">"id > f; next }
  { print > f }
' "$WORK/clean.fas"
NG=$(find "$WORK/genes" -maxdepth 1 -name "*.fa" | wc -l)
echo "genes/files: $NG"
[ "$NG" -eq 0 ] && { echo "SPLIT FAILED"; exit 1; }

echo "=== dragon index ($NG gene colours) ==="
t0=$(date +%s)
"$DRAGON" index -i "$WORK/genes" -o "$WORK/idx" -k 31 --threads 16 $EXTRA
rc=$?
echo "index rc=$rc wall=$(( $(date +%s)-t0 ))s size=$(du -sh "$WORK/idx" 2>/dev/null|cut -f1)"
[ $rc -ne 0 ] && { echo "INDEX FAILED"; exit 1; }

"$DRAGON" export-zarr -i "$WORK/idx" -o "$WORK/${DB}.zarr"
[ $? -ne 0 ] && { echo "EXPORT FAILED"; exit 1; }
"$AWS" s3 cp --recursive --only-show-errors "$WORK/${DB}.zarr" "$S3" --region $REGION
echo "=== $DB DONE: upload rc=$? -> $S3 ($NG genes) total=$(( $(date +%s)-t0 ))s $(date) ==="
