#!/bin/bash
#SBATCH --job-name=dragon-india-pza
#SBATCH --partition=normal
#SBATCH --cpus-per-task=32
#SBATCH --mem=400G
#SBATCH --time=1-00:00:00
#SBATCH --output=/home/lshlt19/dragon_work/typing_bench/india_pza_%j.log
#
# Pyrazinamide validation on the India nationwide collection
# (BioProject PRJNA1155695, Front Microbiol 2025; 2,207 phenotyped isolates,
# assemblies via AllTheBacteria).
#
# CRyPTIC carries no PZA phenotype (excluded from the UKMYC5 plate — PZA only
# acts at acidic pH), so this is the only route to a per-isolate PZA benchmark.
#
# TWO MODES:
#   * default  — index + type + report the pncA variant spectrum. Runs today.
#   * TRUTH=…  — if an isolate-level phenotype table is supplied (requested from
#                the authors), additionally score per-genome sens/spec/VME.
#                Expected columns: a sample id column and `pyrazinamide` (R/S).
set -euo pipefail

export PATH=$HOME/.cargo/bin:$HOME/miniforge3/bin:$PATH
DRAGON=$HOME/dragon_typing/target/release/dragon
BENCH=$HOME/dragon_work/typing_bench/typing_benchmark.py
BASE=$HOME/dragon_work/typing_bench/india_pza
GENOMES=$BASE/genomes
IDX=$BASE/idx
CAT=$HOME/dragon_typing/catalogues/mycobacterium_tuberculosis.toml
TRUTH=${TRUTH:-}
ID_COL=${ID_COL:-sample}

echo "[$(date)] genomes: $(ls $GENOMES/*.fa.gz | wc -l)"

if [[ ! -f "$IDX/paths.bin" ]]; then
  echo "[$(date)] building index…"
  "$DRAGON" index -i "$GENOMES" -o "$IDX" -j "${SLURM_CPUS_PER_TASK:-32}"
fi

echo "[$(date)] typing…"
"$DRAGON" type -i "$IDX" -c "$CAT" -o "$BASE/india_pza" \
  -j "${SLURM_CPUS_PER_TASK:-32}" --max-target-seqs 0 \
  --min-identity 0.85 --min-query-coverage 0.6

echo "[$(date)] pncA variant spectrum (top 30):"
awk -F'\t' 'NR>1{n=split($5,a,";"); for(i=1;i<=n;i++) if(a[i] ~ /^pncA/) print a[i]}' \
  "$BASE/india_pza.typing.tsv" | sed 's/(.*//' | sort | uniq -c | sort -rn | head -30

echo "[$(date)] genomes with any pyrazinamide call:"
awk -F'\t' 'NR>1 && $4 ~ /pyrazinamide/' "$BASE/india_pza.typing.tsv" | wc -l

if [[ -n "$TRUTH" ]]; then
  echo "[$(date)] scoring against isolate-level phenotype…"
  python3 "$BENCH" \
    --dragon "$BASE/india_pza.typing.tsv" \
    --truth "$TRUTH" \
    --id-col "$ID_COL" \
    --drug-map 'pyrazinamide=pyrazinamide' \
    --out "$BASE/india_pza_benchmark.md" \
    --json "$BASE/india_pza_benchmark.json"
  cat "$BASE/india_pza_benchmark.md"
else
  echo "[$(date)] no TRUTH table supplied — spectrum only."
  echo "  Re-run with: TRUTH=/path/to/phenotypes.csv ID_COL=<col> sbatch $0"
fi

echo "[$(date)] done"
