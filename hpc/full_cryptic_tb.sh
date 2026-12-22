#!/bin/bash
#SBATCH --job-name=dragon-full-tb
#SBATCH --partition=normal
#SBATCH --cpus-per-task=32
#SBATCH --mem=700G
#SBATCH --time=2-00:00:00
#SBATCH --output=/home/lshlt19/dragon_work/typing_bench/full_tb_%j.log
#
# Full CRyPTIC validation: ~10.7k M. tuberculosis assemblies (AllTheBacteria)
# typed against the imported WHO 2nd-ed catalogue, scored on CRyPTIC binary
# phenotypes for all 13 drugs.
set -euo pipefail

export PATH=$HOME/.cargo/bin:$HOME/miniforge3/bin:$PATH
DRAGON=$HOME/dragon_typing/target/release/dragon
BENCH=$HOME/dragon_work/typing_bench/typing_benchmark.py
BASE=$HOME/dragon_work/typing_bench
GENOMES=$BASE/full_tb_genomes
IDX=$BASE/full_tb_idx
CAT=$HOME/dragon_typing/catalogues/mycobacterium_tuberculosis.toml

DRUGMAP='rifampicin=rifampicin,isoniazid=isoniazid,ethambutol=ethambutol,levofloxacin=levofloxacin,moxifloxacin=moxifloxacin,pyrazinamide=pyrazinamide,ethionamide=ethionamide,amikacin=amikacin,kanamycin=kanamycin,streptomycin=streptomycin,bedaquiline=bedaquiline,clofazimine=clofazimine,delamanid=delamanid,linezolid=linezolid'

echo "[$(date)] genomes: $(ls $GENOMES/*.fa.gz | wc -l)"

if [[ ! -f "$IDX/paths.bin" ]]; then
  echo "[$(date)] building index (this is the long step)…"
  "$DRAGON" index -i "$GENOMES" -o "$IDX" -j "${SLURM_CPUS_PER_TASK:-32}"
fi

echo "[$(date)] typing…"
"$DRAGON" type -i "$IDX" -c "$CAT" -o "$BASE/full_tb" \
  -j "${SLURM_CPUS_PER_TASK:-32}" --max-target-seqs 0 \
  --min-identity 0.85 --min-query-coverage 0.6

echo "[$(date)] scoring…"
python3 "$BENCH" \
  --dragon "$BASE/full_tb.typing.tsv" \
  --truth "$BASE/cryptic_truth.csv" \
  --id-col sample \
  --drug-map "$DRUGMAP" \
  --out "$BASE/full_tb_benchmark.md" \
  --json "$BASE/full_tb_benchmark.json"

echo "[$(date)] done"
cat "$BASE/full_tb_benchmark.md"
