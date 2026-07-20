#!/bin/bash
#SBATCH --job-name=dragon-pilot-rif
#SBATCH --partition=normal
#SBATCH --cpus-per-task=32
#SBATCH --mem=250G
#SBATCH --time=12:00:00
#SBATCH --output=/home/lshlt19/dragon_work/typing_bench/pilot_rif_%j.log
#
# Pilot validation of `dragon type` on a balanced CRyPTIC rifampicin subset
# (500 R + 500 S by design; 974 assemblies actually available in AllTheBacteria).
#
# Chain: build index -> type against the WHO-graded TB catalogue -> score
# concordance vs CRyPTIC binary phenotype.
set -euo pipefail

export PATH=$HOME/.cargo/bin:$HOME/miniforge3/bin:$PATH
DRAGON=$HOME/dragon_typing/target/release/dragon
BENCH=$HOME/dragon_work/typing_bench/typing_benchmark.py
BASE=$HOME/dragon_work/typing_bench
GENOMES=$BASE/pilot_genomes
IDX=$BASE/pilot_idx
CAT=$HOME/dragon_typing/catalogues/mycobacterium_tuberculosis.toml

echo "[$(date)] genomes: $(ls $GENOMES/*.fa.gz | wc -l)"

# 1. Index
if [[ ! -f "$IDX/paths.bin" ]]; then
  echo "[$(date)] building index…"
  "$DRAGON" index -i "$GENOMES" -o "$IDX" -j "${SLURM_CPUS_PER_TASK:-32}"
else
  echo "[$(date)] index exists — skipping"
fi

# 2. Type
echo "[$(date)] typing…"
"$DRAGON" type \
  -i "$IDX" \
  -c "$CAT" \
  -o "$BASE/pilot_lof" \
  -j "${SLURM_CPUS_PER_TASK:-32}" \
  --max-target-seqs 0 \
  --min-identity 0.85 \
  --min-query-coverage 0.6

echo "[$(date)] typing rows: $(wc -l < $BASE/pilot_lof.typing.tsv)"

# 3. Score
echo "[$(date)] scoring…"
python3 "$BENCH" \
  --dragon "$BASE/pilot_lof.typing.tsv" \
  --truth "$BASE/pilot_RIF_truth.csv" \
  --id-col sample \
  --drug-map 'rifampicin=rifampicin,isoniazid=isoniazid,ethambutol=ethambutol,levofloxacin=levofloxacin,moxifloxacin=moxifloxacin,pyrazinamide=pyrazinamide,ethionamide=ethionamide,streptomycin=streptomycin,amikacin=amikacin,kanamycin=kanamycin' \
  --out "$BASE/pilot_lof_benchmark.md" \
  --json "$BASE/pilot_lof_benchmark.json"

echo "[$(date)] done"
cat "$BASE/pilot_lof_benchmark.md"
