#!/bin/bash
#SBATCH --job-name=dragon-pilot-typhi
#SBATCH --partition=normal
#SBATCH --cpus-per-task=32
#SBATCH --mem=250G
#SBATCH --time=12:00:00
#SBATCH --output=/home/lshlt19/dragon_work/typing_bench/pilot_typhi_%j.log
#
# Pilot validation of `dragon type` on a balanced Salmonella Typhi subset from
# the Typhoid Genomics Consortium (Carey et al. 2023, eLife 12:e85867):
# 500 genomes carrying >=1 QRDR mutation + 500 carrying none.
#
# Scored at the VARIANT level — the consortium table has per-mutation truth
# columns (gyrA_S83F, parC_S80I, …) matching our catalogue rules one-for-one.
# Note: those are genomically *predicted* calls (GenoTyphi/Pathogenwatch), not
# phenotypic DST — this measures agreement with the established tools.
set -euo pipefail

export PATH=$HOME/.cargo/bin:$HOME/miniforge3/bin:$PATH
DRAGON=$HOME/dragon_typing/target/release/dragon
BENCH=$HOME/dragon_work/typing_bench/typing_benchmark.py
BASE=$HOME/dragon_work/typing_bench
GENOMES=$BASE/typhi/pilot_genomes
IDX=$BASE/typhi/pilot_idx
CAT=$HOME/dragon_typing/catalogues/salmonella_typhi.toml

VARIANTS='gyrA_S83F,gyrA_S83Y,gyrA_D87G,gyrA_D87N,gyrA_D87Y,gyrA_D87A,gyrA_D87V,gyrB_S464F,parC_S80I,parC_E84K'

echo "[$(date)] genomes: $(ls $GENOMES/*.fa.gz 2>/dev/null | wc -l)"

if [[ ! -f "$IDX/paths.bin" ]]; then
  echo "[$(date)] building index…"
  "$DRAGON" index -i "$GENOMES" -o "$IDX" -j "${SLURM_CPUS_PER_TASK:-32}"
else
  echo "[$(date)] index exists — skipping"
fi

echo "[$(date)] typing…"
"$DRAGON" type \
  -i "$IDX" \
  -c "$CAT" \
  -o "$BASE/typhi/pilot_typhi" \
  -j "${SLURM_CPUS_PER_TASK:-32}" \
  --max-target-seqs 0 \
  --min-identity 0.90 \
  --min-query-coverage 0.8

echo "[$(date)] typing rows: $(wc -l < $BASE/typhi/pilot_typhi.typing.tsv)"

echo "[$(date)] scoring (variant level)…"
python3 "$BENCH" \
  --dragon "$BASE/typhi/pilot_typhi.typing.tsv" \
  --truth "$BASE/typhi/pilot_typhi_truth.csv" \
  --id-col sample \
  --variant-cols "$VARIANTS" \
  --out "$BASE/typhi/pilot_typhi_variants.md" \
  --json "$BASE/typhi/pilot_typhi_variants.json"

echo "[$(date)] done"
cat "$BASE/typhi/pilot_typhi_variants.md"
