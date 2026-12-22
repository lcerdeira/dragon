#!/bin/bash
#SBATCH --job-name=dragon_v4_shard
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.log
set -euo pipefail
# SLURM copies the batch script into its spool dir, so BASH_SOURCE does not
# point at the submission directory; resolve the helper explicitly.
_LIBDIR="${SLURM_SUBMIT_DIR:-$(dirname "${BASH_SOURCE[0]}")}"
[[ -f "$_LIBDIR/lib_measure.sh" ]] || _LIBDIR="${HOME}/dragon_work"
source "$_LIBDIR/lib_measure.sh"

# Measure, on ONE real S. aureus shard, what the v4 path encoding actually buys
# — on local disk and inside a Zarr store — and prove search output is
# unchanged. Everything the manuscript will claim about index size has to come
# from this job rather than from the 24-strain laptop panel it was projected on.
#
# Projection being tested (from the laptop panel, 531k unitigs):
#   local paths.bin   1.98x smaller
#   Zarr /paths       ~5x smaller (step blobs 5.01x; CSR amortises away at
#                     this scale, it was 38% of a 24-genome store)
#
# Deliberately does NOT rebuild the index: the v2 -> v4 migration re-encodes an
# existing paths.bin, so this costs one pass over the file instead of a full
# graph construction.

WORK=${WORK:-$HOME/dragon_work}
SRC_IDX=${SRC_IDX:-$WORK/saureus_idx_b5}     # 15,877 genomes; smallest v2 shard (82 GB)
OUT=${OUT:-$WORK/v4_validation}
QUERY=${QUERY:-$WORK/align_once/qtest.fa}
BIN=${BIN:-$WORK/dragon-v4/target/release}

mkdir -p "$OUT"
cd "$OUT"

echo "=== provenance ==="
"$BIN/dragon" --version || true
git -C "$WORK/dragon-v4" rev-parse --short HEAD 2>/dev/null || true
echo "source index: $SRC_IDX"
df -h "$OUT" | tail -1

# ---------------------------------------------------------------------------
# 1. Stage without duplicating the index.
#
#    The home filesystem is close to quota (11.5 of 12 TB at the time of
#    writing) and a S. aureus shard is 80-115 GB, so copying it twice is not
#    affordable. Only paths.bin changes between the two arms, so the v4 arm is
#    a directory of symlinks to the shared components plus its own re-encoded
#    paths.bin. Extra space used is one paths.bin, not one index.
# ---------------------------------------------------------------------------
echo; echo "=== 1. staging (symlinked; only paths.bin is duplicated) ==="
IDX_V2="$SRC_IDX"                 # read-only; never modified
IDX_V4="$OUT/idx_v4"
rm -rf "$IDX_V4"; mkdir -p "$IDX_V4"
for f in "$SRC_IDX"/*; do
  [[ "$(basename "$f")" == "paths.bin" ]] && continue
  ln -s "$f" "$IDX_V4/$(basename "$f")"
done

MAGIC=$(head -c8 "$SRC_IDX/paths.bin" | tr -d '\0')
echo "source paths.bin format: $MAGIC"
if [[ "$MAGIC" != "DRGNPTH2" ]]; then
  echo "ERROR: expected a v2 source to convert; got '$MAGIC'." >&2
  echo "Pick a v2 shard (saureus_idx_b1..b8 are v2; saureus_index_batch1/7 are already v4)." >&2
  exit 2
fi

AVAIL=$(df -Pk "$OUT" | tail -1 | awk '{print $4}')
NEED=$(( $(stat -c%s "$SRC_IDX/paths.bin") / 1024 * 2 ))   # v4 + transient tmp
echo "free: $((AVAIL/1024/1024)) GB | need ~$((NEED/1024/1024)) GB"
if (( AVAIL < NEED )); then
  echo "ERROR: not enough free space for the conversion." >&2; exit 3
fi

# ---------------------------------------------------------------------------
# 2. Convert paths.bin to v4 and measure local disk
# ---------------------------------------------------------------------------
echo; echo "=== 2. v2 -> v4 conversion ==="
cp "$SRC_IDX/paths.bin" "$IDX_V4/paths.bin"
measure_log "v2->v4 migration" "$BIN/migrate_paths_v4" "$IDX_V4" 2>&1 | tee "$OUT/migrate.log"
rm -f "$IDX_V4/paths.bin.pre-v4.bak"      # reclaim the migration backup

P2=$(stat -c%s "$SRC_IDX/paths.bin")
P4=$(stat -c%s "$IDX_V4/paths.bin")
awk -v a="$P2" -v b="$P4" 'BEGIN{printf "local paths.bin: %.2f GB -> %.2f GB = %.2fx\n", a/1e9, b/1e9, a/b}'

# Share of the whole index that paths.bin represents — the manuscript asserts
# the path index dominates for redundant collections but never quantifies it.
TOT=$(du -sb --dereference "$SRC_IDX" | cut -f1)
awk -v p="$P2" -v t="$TOT" 'BEGIN{printf "paths.bin is %.0f%% of the v2 index (%.1f GB of %.1f GB)\n", p/t*100, p/1e9, t/1e9}'

# ---------------------------------------------------------------------------
# 3. Export both to Zarr — this is the number the manuscript quotes for S3
# ---------------------------------------------------------------------------
echo; echo "=== 3. Zarr export ==="
for V in v2 v4; do
  SRC=$([[ $V == v2 ]] && echo "$SRC_IDX" || echo "$IDX_V4")
  rm -rf "$OUT/zarr_$V"
  measure_log "export-zarr $V" "$BIN/dragon" export-zarr -i "$SRC" -o "$OUT/zarr_$V" \
    > "$OUT/export_$V.log" 2>&1
  echo "$V store:  $(du -sb "$OUT/zarr_$V"        | cut -f1) B total, \
$(du -sb "$OUT/zarr_$V/paths" | cut -f1) B in /paths"
done

python3 - "$OUT" <<'PY'
import os, subprocess, sys
o = sys.argv[1]
b = lambda p: int(subprocess.check_output(['du','-sb',p]).split()[0])
t2, t4 = b(f"{o}/zarr_v2"), b(f"{o}/zarr_v4")
p2, p4 = b(f"{o}/zarr_v2/paths"), b(f"{o}/zarr_v4/paths")
print(f"\nZarr /paths : {p2/1e9:8.2f} GB -> {p4/1e9:8.2f} GB = {p2/max(p4,1):.2f}x")
print(f"Zarr store  : {t2/1e9:8.2f} GB -> {t4/1e9:8.2f} GB = {t2/max(t4,1):.2f}x")
print(f"/paths share of the v2 store: {p2/t2*100:.0f}%   "
      "<- the fraction the manuscript currently only asserts qualitatively")
PY

# ---------------------------------------------------------------------------
# 4. Correctness: v4 must not change a single output record
# ---------------------------------------------------------------------------
echo; echo "=== 4. search parity ==="
FLAGS="-f blast6 --max-target-seqs 100 --min-identity 0.5 --min-query-coverage 0.3"
for V in v2 v4; do
  "$BIN/dragon" search -i "$([[ $V == v2 ]] && echo "$SRC_IDX" || echo "$IDX_V4")" -q "$QUERY" $FLAGS > "$OUT/local_$V.b6" 2>/dev/null
  RUST_LOG=info "$BIN/dragon" search -i "$([[ $V == v2 ]] && echo "$SRC_IDX" || echo "$IDX_V4")" -q "$QUERY" $FLAGS --align-once \
    > "$OUT/ao_$V.b6" 2> "$OUT/ao_$V.log"
done
# search-zarr takes a smaller flag set than the binary path
for V in v2 v4; do
  measure "$OUT/zarr_$V.time" -- "$BIN/dragon" search-zarr --zarr "$OUT/zarr_$V" \
    --query "$QUERY" --format blast6 > "$OUT/zarr_$V.b6" 2>/dev/null
done

status=0
for pair in "local_v2 local_v4" "ao_v2 ao_v4" "zarr_v2 zarr_v4"; do
  set -- $pair
  if diff -q "$OUT/$1.b6" "$OUT/$2.b6" >/dev/null; then
    echo "PASS  $1 == $2  ($(wc -l < "$OUT/$1.b6") records)"
  else
    echo "FAIL  $1 != $2"; diff "$OUT/$1.b6" "$OUT/$2.b6" | head -20; status=1
  fi
done

echo; echo "=== align-once collapse (v4) ==="
grep -o '[0-9]* genome alignments collapsed to [0-9]* distinct WFA calls' "$OUT/ao_v4.log" | tail -3 || true

echo; echo "=== peak RSS ==="
for t in "$OUT"/*.time; do [[ -f "$t" ]] && awk -v f="$(basename "$t" .time)" -F'\t' '{printf "  %-14s %7.1f s  peak %.2f GB\n", f, $1, $2/1048576}' "$t"; done

echo; echo "=== DONE (exit $status) ==="
exit $status
