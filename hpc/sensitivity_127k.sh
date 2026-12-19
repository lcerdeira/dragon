#!/bin/bash
#SBATCH --job-name=dragon_sens127k
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=%x_%j.log
set -euo pipefail

# Re-run the detection-sensitivity head-to-head on the FULL 127,016-genome
# S. aureus catalogue.
#
# Why: Figures 2 and 9-12 were measured on 104,323 genomes (jobs 6097176 /
# 6097684, 2026-06-03) but the manuscript states 127,016 throughout. The
# figures cannot simply be relabelled — the number has to be measured on the
# database the text claims. This job produces that measurement.
#
# It also fixes a reproducibility gap the referee raised: results are written
# as a TSV that the figure scripts read, instead of being hard-coded as arrays
# with no link to their source.
#
# Replication: N_REP independent query sets (different seeds), so the figures
# can carry dispersion rather than a single value.

WORK=${WORK:-$HOME/dragon_work}
BIN=${BIN:-$WORK/dragon-v4/target/release}
OUT=${OUT:-$WORK/sens127k}
SHARDS=${SHARDS:-$(ls -d $WORK/saureus_idx_b[1-8] 2>/dev/null | tr '\n' ' ')}
LEXICMAP=${LEXICMAP:-$HOME/miniconda3/envs/aligners/bin/lexicmap}
LM_INDEX=${LM_INDEX:-$WORK/saureus_lexicmap_127k.lmi}
SRC_GENOMES=${SRC_GENOMES:-$WORK/atb_saureus}   # 127,016 *.fa.gz
N_REP=${N_REP:-3}
THREADS=${SLURM_CPUS_PER_TASK:-8}

mkdir -p "$OUT"; cd "$OUT"
TSV="$OUT/sensitivity.tsv"
echo -e "rep\tdivergence\ttool\tdatabase\tn_queries\tn_recovered\trecall\twall_s" > "$TSV"

echo "=== provenance ==="
"$BIN/dragon" --version || true
git -C "$WORK/dragon-v4" rev-parse --short HEAD 2>/dev/null || true
echo "shards: $SHARDS"
[[ -d "$LM_INDEX" ]] || { echo "ERROR: LexicMap index $LM_INDEX missing. Build it first:"; echo "  \"$LEXICMAP\" index -I $SRC_GENOMES -r '\\.fa\\.gz$' -O $LM_INDEX -j $THREADS"; exit 2; }
N_GENOMES=$(for s in $SHARDS; do "$BIN/dragon" info -i "$s" 2>/dev/null \
             | grep -oE '[0-9]+ genomes' | grep -oE '[0-9]+'; done | paste -sd+ | bc)
echo "TOTAL GENOMES INDEXED: $N_GENOMES   <-- must be 127,016 for the manuscript"

for REP in $(seq 1 "$N_REP"); do
  # 100 source genomes per replicate, drawn with a different seed each time.
  QDIR="$OUT/queries_rep$REP"; mkdir -p "$QDIR"
  python3 "$WORK/scripts/make_divergent_queries.py" \
      --genomes "$SRC_GENOMES" --n-source 100 --length 1000 \
      --divergences 0,1,3,5,10,15 --seed "$REP" --out "$QDIR"

  for DIV in 0 1 3 5 10 15; do
    Q="$QDIR/div${DIV}.fa"
    NQ=$(grep -c '^>' "$Q")

    # --- Dragon: searches all shards in one invocation ---
    S=$(date +%s)
    "$BIN/dragon" search $(printf -- '--shard %s ' $SHARDS) -q "$Q" -f blast6 \
        --min-identity 0.70 --min-query-coverage 0.50 --max-target-seqs 10 \
        --threads "$THREADS" > "$OUT/dragon_r${REP}_d${DIV}.b6" 2>/dev/null
    T=$(( $(date +%s) - S ))
    NR=$(cut -f1 "$OUT/dragon_r${REP}_d${DIV}.b6" | sort -u | wc -l)
    printf "%s\t%s\tDragon\t%s\t%s\t%s\t%.4f\t%s\n" \
      "$REP" "$DIV" "$N_GENOMES" "$NQ" "$NR" "$(echo "$NR/$NQ" | bc -l)" "$T" >> "$TSV"

    # --- LexicMap: same database, same thresholds, same machine ---
    S=$(date +%s)
    "$LEXICMAP" search -d "$LM_INDEX" "$Q" -o "$OUT/lexicmap_r${REP}_d${DIV}.tsv" \
        -i 70 -q 50 -j "$THREADS" >/dev/null 2>&1
    T=$(( $(date +%s) - S ))
    NR=$(tail -n +2 "$OUT/lexicmap_r${REP}_d${DIV}.tsv" | cut -f1 | sort -u | wc -l)
    printf "%s\t%s\tLexicMap\t%s\t%s\t%s\t%.4f\t%s\n" \
      "$REP" "$DIV" "$N_GENOMES" "$NQ" "$NR" "$(echo "$NR/$NQ" | bc -l)" "$T" >> "$TSV"

    # --- minimap2 / blastn: cannot index 127K genomes. They are run against
    #     the 100 source genomes only and reported as an ORACLE CEILING, which
    #     is a strictly easier task. Labelled as such in the TSV so no figure
    #     can present them as a like-for-like comparison.
    S=$(date +%s)
    minimap2 -x asm20 -t "$THREADS" --secondary=no "$QDIR/source_genomes.fa" "$Q" \
        > "$OUT/mm2_r${REP}_d${DIV}.paf" 2>/dev/null
    T=$(( $(date +%s) - S ))
    NR=$(cut -f1 "$OUT/mm2_r${REP}_d${DIV}.paf" | sort -u | wc -l)
    printf "%s\t%s\tminimap2 (oracle)\t100\t%s\t%s\t%.4f\t%s\n" \
      "$REP" "$DIV" "$NQ" "$NR" "$(echo "$NR/$NQ" | bc -l)" "$T" >> "$TSV"

    S=$(date +%s)
    blastn -query "$Q" -db "$WORK/sablast/source100" -outfmt '6 qseqid pident length' \
        -num_threads "$THREADS" -evalue 1e-5 > "$OUT/blastn_r${REP}_d${DIV}.tsv" 2>/dev/null
    T=$(( $(date +%s) - S ))
    NR=$(awk -F'\t' '$2>=70 && $3>=500 {print $1}' "$OUT/blastn_r${REP}_d${DIV}.tsv" \
         | sort -u | wc -l)
    printf "%s\t%s\tblastn (oracle)\t100\t%s\t%s\t%.4f\t%s\n" \
      "$REP" "$DIV" "$NQ" "$NR" "$(echo "$NR/$NQ" | bc -l)" "$T" >> "$TSV"

    echo "[rep $REP div $DIV] done"
  done
done

echo; echo "=== summary (median recall over $N_REP replicates) ==="
python3 - "$TSV" <<'PY'
import csv, sys, statistics as st
from collections import defaultdict
d=defaultdict(list)
for r in csv.DictReader(open(sys.argv[1]), delimiter='\t'):
    d[(r['tool'], int(r['divergence']))].append(float(r['recall']))
print(f"{'tool':20}{'div':>5}{'median':>9}{'min':>8}{'max':>8}")
for (t,v),vals in sorted(d.items(), key=lambda k:(k[0][0],k[0][1])):
    print(f"{t:20}{v:>5}{st.median(vals):>9.3f}{min(vals):>8.3f}{max(vals):>8.3f}")
PY
echo; echo "TSV written to $TSV — feed this to generate_fig2_headtohead.py"
