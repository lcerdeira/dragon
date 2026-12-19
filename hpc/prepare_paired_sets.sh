#!/bin/bash
set -euo pipefail

# Materialise the two paired-benchmark genome sets as directories of SYMLINKS
# to assemblies already on disk. Nothing is downloaded and nothing is copied:
# the home filesystem is near quota, and both collections are already present.
#
# The sets are defined by the Dragon indexes the manuscript reports, so the
# LexicMap index built from them is over exactly the same genomes — which is
# the whole point of the paired benchmark.
#
#   set A  8,323 S. aureus       from saureus_index_batch7  -> atb_saureus/*.fa.gz
#   set B  18,851 GTDB reps      from gtdb_index_batch1     -> gtdb_genomes/.../database
#
# Fails loudly if a set cannot be resolved to near-completeness: a LexicMap
# index built over a silently truncated set would reintroduce exactly the
# unmatched-database problem this benchmark exists to remove.

WORK=${WORK:-$HOME/dragon_work}
BIN=${BIN:-$WORK/dragon-ao/target/release}
OUT=${OUT:-$WORK/paired_sets}
MIN_FRAC=${MIN_FRAC:-0.99}          # abort below this resolution rate

ATB=$WORK/atb_saureus
GTDB=$WORK/gtdb_genomes/gtdb_genomes_reps_r220
mkdir -p "$OUT"

names_of() {  # names_of <index_dir> -> newline-separated accessions
  "$BIN/dragon" dump-names -i "$1" 2>/dev/null \
    | tr ',' '\n' | tr -d '[]"' | sed '/^$/d'
}

report() {  # report <set> <linked> <total>
  awk -v s="$1" -v l="$2" -v t="$3" 'BEGIN{
    f = (t>0) ? l/t : 0
    printf "%-8s %6d / %6d resolved (%.1f%%)\n", s, l, t, f*100
  }'
}

# ---------------------------------------------------------------- set A
echo "=== set A: 8,323 S. aureus ==="
A="$OUT/saureus_8323"; rm -rf "$A"; mkdir -p "$A"
names_of "$WORK/saureus_index_batch7" > "$OUT/A.names"
TA=$(wc -l < "$OUT/A.names")
while read -r b; do
  # atb_saureus is the complete 127,016-genome collection; the other paths are
  # fallbacks for accessions that predate it.
  for cand in "$ATB/$b.fa.gz" "$ATB/$b.fa" \
              "$WORK/atb_saureus_refill/$b.fa.gz" \
              "$WORK/saureus_genomes/$b.fa"; do
    [[ -f "$cand" ]] && { ln -sf "$cand" "$A/$b.fa.gz"; break; }
  done
done < "$OUT/A.names"
LA=$(find "$A" -type l | wc -l)
comm -23 <(sort "$OUT/A.names") \
         <(find "$A" -type l -printf '%f\n' | sed 's/\.fa\.gz$//' | sort) \
  > "$OUT/A.missing" || true
[[ -s "$OUT/A.missing" ]] && echo "  unresolved accessions listed in $OUT/A.missing"
report "set A" "$LA" "$TA"

# ---------------------------------------------------------------- set B
echo "=== set B: 18,851 GTDB representatives ==="
B="$OUT/gtdb_18851"; rm -rf "$B"; mkdir -p "$B"
names_of "$WORK/gtdb_index_batch1" > "$OUT/B.names"
TB=$(wc -l < "$OUT/B.names")
# genome_paths.tsv maps "<file>.fna.gz <relative dir>"; build a lookup once
# rather than stat-ing a deep tree 18,851 times.
awk '{print $1"\t"$2}' "$GTDB/genome_paths.tsv" > "$OUT/gtdb_map.tsv"
python3 - "$OUT/B.names" "$OUT/gtdb_map.tsv" "$GTDB" "$B" <<'PY'
import os, sys
names, mapf, root, dest = sys.argv[1:5]
loc = {}
for line in open(mapf):
    f, d = line.rstrip("\n").split("\t")[:2]
    loc[f.replace(".fna.gz", "")] = d.strip()
n = ok = 0
for acc in open(names):
    acc = acc.strip()
    if not acc:
        continue
    n += 1
    d = loc.get(acc)
    if not d:
        continue
    # genome_paths.tsv lists .fna.gz but the tree on disk was decompressed,
    # so accept either form and link under the name that actually exists.
    for ext in (".fna.gz", ".fna"):
        src = os.path.join(root, d, acc + ext)
        if os.path.isfile(src):
            os.symlink(src, os.path.join(dest, acc + ext))
            ok += 1
            break
print(f"  python linked {ok}/{n}")
PY
LB=$(find "$B" -type l | wc -l)
report "set B" "$LB" "$TB"

# ---------------------------------------------------------------- verdict
echo
python3 - "$LA" "$TA" "$LB" "$TB" "$MIN_FRAC" <<'PY'
import sys
la, ta, lb, tb, mf = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
bad = []
for tag, l, t in (("A", la, ta), ("B", lb, tb)):
    if t == 0 or l / t < mf:
        bad.append(f"set {tag}: {l}/{t}")
if bad:
    print("INCOMPLETE — a paired benchmark on a truncated set is not paired:")
    for b in bad:
        print("  " + b)
    print("Resolve the missing accessions (or lower MIN_FRAC deliberately) before building LexicMap.")
    sys.exit(1)
print("Both sets resolved. Ready for paired_resources.sh:")
print(f"  SET_A=$OUT/saureus_8323  ({la} genomes)")
print(f"  SET_B=$OUT/gtdb_18851    ({lb} genomes)")
PY
