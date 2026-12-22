#!/bin/bash
#SBATCH --job-name=dragon-full-typhi
#SBATCH --partition=normal
#SBATCH --cpus-per-task=32
#SBATCH --mem=700G
#SBATCH --time=2-00:00:00
#SBATCH --output=/home/lshlt19/dragon_work/typing_bench/full_typhi_%j.log
#
# Full Typhoid Genomics Consortium validation: ~12.9k S. Typhi assemblies
# (AllTheBacteria) typed against the CT18 QRDR catalogue and scored at the
# VARIANT level against the consortium's per-mutation truth columns.
set -euo pipefail

export PATH=$HOME/.cargo/bin:$HOME/miniforge3/bin:$PATH
DRAGON=$HOME/dragon_typing/target/release/dragon
BENCH=$HOME/dragon_work/typing_bench/typing_benchmark.py
BASE=$HOME/dragon_work/typing_bench
GENOMES=$BASE/typhi/full_genomes
IDX=$BASE/typhi/full_idx
CAT=$HOME/dragon_typing/catalogues/salmonella_typhi.toml

VARIANTS='gyrA_S83F,gyrA_S83Y,gyrA_D87G,gyrA_D87N,gyrA_D87Y,gyrA_D87A,gyrA_D87V,gyrB_S464F,parC_S80I,parC_E84K'

echo "[$(date)] genomes: $(ls $GENOMES/*.fa.gz | wc -l)"

if [[ ! -f "$IDX/paths.bin" ]]; then
  echo "[$(date)] building index (long step)…"
  "$DRAGON" index -i "$GENOMES" -o "$IDX" -j "${SLURM_CPUS_PER_TASK:-32}"
fi

echo "[$(date)] typing…"
"$DRAGON" type -i "$IDX" -c "$CAT" -o "$BASE/typhi/full_typhi" \
  -j "${SLURM_CPUS_PER_TASK:-32}" --max-target-seqs 0 \
  --min-identity 0.90 --min-query-coverage 0.8

echo "[$(date)] scoring (variant level)…"
python3 "$BENCH" \
  --dragon "$BASE/typhi/full_typhi.typing.tsv" \
  --truth "$BASE/typhi/typhi_truth.csv" \
  --id-col sample \
  --variant-cols "$VARIANTS" \
  --lineage-cols "Final_genotype,Mykrobe_genotype" \
  --out "$BASE/typhi/full_typhi_variants.md" \
  --json "$BASE/typhi/full_typhi_variants.json"

echo "[$(date)] done"
cat "$BASE/typhi/full_typhi_variants.md"
