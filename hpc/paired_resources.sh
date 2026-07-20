#!/bin/bash
#SBATCH --job-name=dragon_paired
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=%x_%j.log
set -euo pipefail
# SLURM copies the batch script into its spool dir, so BASH_SOURCE does not
# point at the submission directory; resolve the helper explicitly.
_LIBDIR="${SLURM_SUBMIT_DIR:-$(dirname "${BASH_SOURCE[0]}")}"
[[ -f "$_LIBDIR/lib_measure.sh" ]] || _LIBDIR="${HOME}/dragon_work"
source "$_LIBDIR/lib_measure.sh"

# Paired resource benchmark: Dragon vs LexicMap built over the SAME genome
# sets, on the same node, with the same query workload and replicated timing.
#
# Why: this is the referee's blocking objection. Table 3 compared Dragon on
# 127,016 S. aureus genomes against LexicMap's published numbers for a 2.34M
# all-bacteria index, and Table 4 compared a Dragon S. aureus index against a
# LexicMap GTDB index. Neither is a like-for-like comparison, so no claim about
# relative disk, memory or speed currently survives scrutiny. Every number this
# job emits is measured here, on matched databases.
#
# Two scales, chosen to span the regime where the method should and should not
# win: a redundant single-species set, and a diverse representative set.
#   A) 8,323 S. aureus genomes   — high redundancy, the regime Dragon targets
#   B) 18,851 GTDB representatives — low redundancy, the honest counter-case
#
# Deliberately reports build cost as well as query cost: an index that is small
# but takes a week to build is not a practical win, and the referee asked for
# CPU-hours.

WORK=${WORK:-$HOME/dragon_work}
BIN=${BIN:-$WORK/dragon-v4/target/release}
OUT=${OUT:-$WORK/paired}
N_REP=${N_REP:-3}
THREADS=${SLURM_CPUS_PER_TASK:-8}
LEXICMAP=${LEXICMAP:-$HOME/miniconda3/envs/aligners/bin/lexicmap}

SET_A=${SET_A:-$WORK/genomes_saureus_8323}
SET_B=${SET_B:-$WORK/genomes_gtdb_18851}
QUERY=${QUERY:-$WORK/paired/queries_500bp_x200.fa}

mkdir -p "$OUT"; cd "$OUT"
TSV="$OUT/paired_resources.tsv"
echo -e "set\tn_genomes\ttool\tphase\trep\twall_s\tpeak_rss_kb\tbytes" > "$TSV"

# GNU time is unavailable on this cluster; lib_measure.sh polls VmHWM instead.
run() {  # run <set> <n> <tool> <phase> <rep> -- <cmd...>
  local set=$1 n=$2 tool=$3 phase=$4 rep=$5; shift 6
  local tf; tf=$(mktemp)
  measure "$tf" -- "$@" >/dev/null 2>&1 || true
  local w r
  IFS=$'\t' read -r w r < "$tf"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t\n" "$set" "$n" "$tool" "$phase" "$rep" "${w:-}" "${r:-}" >> "$TSV"
  rm -f "$tf"
}

size_row() {  # size_row <set> <n> <tool> <path>
  printf "%s\t%s\t%s\tindex_size\t0\t\t\t%s\n" "$1" "$2" "$3" "$(du -sb "$4" | cut -f1)" >> "$TSV"
}

for PAIR in "A:$SET_A:8323" "B:$SET_B:18851"; do
  IFS=: read -r TAG GDIR NG <<< "$PAIR"
  [[ -d "$GDIR" ]] || { echo "SKIP set $TAG: $GDIR missing"; continue; }
  echo "=== set $TAG ($NG genomes) ==="

  # ---- build (once each; build is deterministic, timing it 3x is wasteful) ----
  DIDX="$OUT/dragon_$TAG"; LIDX="$OUT/lexicmap_$TAG.lmi"
  rm -rf "$DIDX" "$LIDX"
  DRAGON_PATHS_V4=1 run "$TAG" "$NG" Dragon build 1 -- \
    "$BIN/dragon" index -i "$GDIR" -o "$DIDX" -k 31 --threads "$THREADS"
  run "$TAG" "$NG" LexicMap build 1 -- \
    "$LEXICMAP" index -I "$GDIR" -O "$LIDX" -j "$THREADS"

  size_row "$TAG" "$NG" Dragon   "$DIDX"
  size_row "$TAG" "$NG" LexicMap "$LIDX"
  # Component breakdown for Dragon — the manuscript claims the path index
  # dominates for redundant sets, and this is where that is demonstrated.
  for f in fm_index.bin colors.drgn paths.bin specificity.bin; do
    [[ -f "$DIDX/$f" ]] && printf "%s\t%s\tDragon\tcomponent_%s\t0\t\t\t%s\n" \
      "$TAG" "$NG" "$f" "$(stat -c%s "$DIDX/$f")" >> "$TSV"
  done

  # ---- query, replicated ----
  for REP in $(seq 1 "$N_REP"); do
    run "$TAG" "$NG" Dragon query "$REP" -- \
      "$BIN/dragon" search -i "$DIDX" -q "$QUERY" -f blast6 \
        --min-identity 0.70 --min-query-coverage 0.50 --threads "$THREADS"
    run "$TAG" "$NG" LexicMap query "$REP" -- \
      "$LEXICMAP" search -d "$LIDX" "$QUERY" -o /dev/null -i 70 -q 50 -j "$THREADS"
  done
done

echo; echo "=== summary ==="
python3 - "$TSV" <<'PY'
import csv, sys, statistics as st
from collections import defaultdict
rows=list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
sz={(r['set'],r['tool']):int(r['bytes']) for r in rows if r['phase']=='index_size' and r['bytes']}
print("index size, matched databases:")
for (s,t),b in sorted(sz.items()):
    print(f"  set {s}  {t:9} {b/1e9:8.2f} GB")
for s in sorted({k[0] for k in sz}):
    d,l=sz.get((s,'Dragon')),sz.get((s,'LexicMap'))
    if d and l: print(f"  set {s}  Dragon/LexicMap = {d/l:.2f}x  "
                      f"({'Dragon smaller' if d<l else 'LexicMap smaller'})")
q=defaultdict(list)
for r in rows:
    if r['phase']=='query' and r['wall_s']:
        q[(r['set'],r['tool'])].append(float(r['wall_s']))
print("\nquery wall time (median over replicates):")
for k,v in sorted(q.items()):
    print(f"  set {k[0]}  {k[1]:9} {st.median(v):7.1f} s   (n={len(v)}, range {min(v):.1f}-{max(v):.1f})")
PY
echo; echo "TSV: $TSV"
