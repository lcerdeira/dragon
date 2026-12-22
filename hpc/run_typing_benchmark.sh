#!/bin/bash
#SBATCH --job-name=dragon-typing-bench
#SBATCH --partition=normal
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --time=1-00:00:00
#SBATCH --output=/home/lshlt19/dragon_work/typing_logs/bench_%j.log
#
# Validation run for `dragon type`: build an index over a truth-set genome
# collection, type it against a catalogue, and score concordance vs phenotype.
#
# Storage is HPC-only, so everything stays under $HOME/dragon_work.
#
# ── Inputs you must set ─────────────────────────────────────────────────────
#   GENOMES : directory of assemblies (*.fa / *.fa.gz), one file per genome.
#             NOTE: Dragon names each genome from the FASTA *filename stem*,
#             not the record header — so name files by their accession
#             (e.g. ERR1234567.fa) so they join to the truth table.
#   TRUTH   : phenotype/genotype table (CSV/TSV) — see docs/design/
#             typing-validation-data.md for CRyPTIC / TyphiNET recipes.
#   CATALOGUE / DRUG_MAP / ID_COL : organism-specific, examples below.
#
# ── Example: M. tuberculosis (CRyPTIC) ──────────────────────────────────────
#   GENOMES=$HOME/dragon_work/cryptic/genomes
#   TRUTH=$HOME/dragon_work/cryptic/truth.csv
#   CATALOGUE=$HOME/dragon/catalogues/mycobacterium_tuberculosis.toml
#   ID_COL=UNIQUEID
#   DRUG_MAP='rifampicin=RIF_BINARY_PHENOTYPE,isoniazid=INH_BINARY_PHENOTYPE,ethambutol=EMB_BINARY_PHENOTYPE,levofloxacin=LEV_BINARY_PHENOTYPE'
#
# ── Example: S. Typhi (TyphiNET) ────────────────────────────────────────────
#   GENOMES=$HOME/dragon_work/typhi/genomes
#   TRUTH=$HOME/dragon_work/typhi/typhinet.csv
#   CATALOGUE=$HOME/dragon/catalogues/salmonella_typhi.toml
#   ID_COL=Genome_Name
#   DRUG_MAP='ciprofloxacin=cipro_pred'   # confirm column names in the export
#   LINEAGE_COL=GENOTYPE
# ───────────────────────────────────────────────────────────────────────────
set -euo pipefail

export PATH=$HOME/.cargo/bin:$HOME/miniforge3/bin:$PATH
DRAGON=$HOME/dragon/target/release/dragon
BENCH=$HOME/dragon/scripts/typing_benchmark.py

: "${GENOMES:?set GENOMES to the assembly directory}"
: "${TRUTH:?set TRUTH to the phenotype table}"
: "${CATALOGUE:?set CATALOGUE to the organism catalogue TOML}"
: "${DRUG_MAP:?set DRUG_MAP, e.g. rifampicin=RIF_BINARY_PHENOTYPE}"
ID_COL=${ID_COL:-sample}
LINEAGE_COL=${LINEAGE_COL:-}
LABEL=${LABEL:-typing_bench}

WORK=$HOME/dragon_work/${LABEL}_${SLURM_JOB_ID:-local}
IDX=$WORK/idx
mkdir -p "$WORK"
echo "[$(date)] work dir: $WORK"
echo "[$(date)] genomes:  $(ls "$GENOMES" | wc -l) files"

# 1. Build the Dragon index over the truth-set genomes.
if [[ ! -f "$IDX/paths.bin" ]]; then
  echo "[$(date)] building index…"
  "$DRAGON" index -i "$GENOMES" -o "$IDX" -j "${SLURM_CPUS_PER_TASK:-32}"
else
  echo "[$(date)] index exists — skipping build"
fi

# 2. Type every genome against the catalogue (align-once typing search).
echo "[$(date)] typing…"
"$DRAGON" type \
  -i "$IDX" \
  -c "$CATALOGUE" \
  -o "$WORK/result" \
  -j "${SLURM_CPUS_PER_TASK:-32}" \
  --max-target-seqs 0

# 3. Score concordance vs the truth table.
echo "[$(date)] scoring…"
LINEAGE_ARG=()
[[ -n "$LINEAGE_COL" ]] && LINEAGE_ARG=(--lineage-col "$LINEAGE_COL")
python3 "$BENCH" \
  --dragon "$WORK/result.typing.tsv" \
  --truth "$TRUTH" \
  --id-col "$ID_COL" \
  --drug-map "$DRUG_MAP" \
  "${LINEAGE_ARG[@]}" \
  --out "$WORK/benchmark.md" \
  --json "$WORK/benchmark.json"

echo "[$(date)] done."
echo "  per-genome typing : $WORK/result.typing.tsv"
echo "  allele frequencies: $WORK/result.alleles.tsv"
echo "  benchmark report  : $WORK/benchmark.md"
