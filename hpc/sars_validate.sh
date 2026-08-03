#!/bin/bash
#SBATCH --job-name=thundera-sars
#SBATCH --partition=normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=8:00:00
#SBATCH --output=/home/lshlt19/dragon_work/typing_bench/sars/sars_%j.log
#
# Pan-organism validation: type public SARS-CoV-2 genomes of KNOWN Pango lineage
# and confirm Thundera calls the variant-of-concern-defining Spike substitutions
# expected for each lineage. Lineage label is requested from NCBI, so this is a
# controlled co-occurrence check (not a lineage-assignment claim).
set -uo pipefail

export PATH=$HOME/miniforge3/bin:$PATH
source $HOME/miniforge3/etc/profile.d/conda.sh
DRAGON=$HOME/dragon_typing/target/release/dragon
CAT=$HOME/dragon_typing/catalogues/sars_cov_2.toml
BASE=$HOME/dragon_work/typing_bench/sars
GEN=$BASE/genomes
N=${N:-200}           # genomes per lineage
GEO=${GEO:-Portugal}  # modest-volume country to bound downloads
mkdir -p "$GEN" "$BASE/dl"
: > "$BASE/truth.csv"; echo "sample,lineage" >> "$BASE/truth.csv"

# lineage -> VOC label
declare -A VOC=( [B.1.1.7]=Alpha [B.1.351]=Beta [P.1]=Gamma [B.1.617.2]=Delta [BA.1]=Omicron_BA1 [BA.2]=Omicron_BA2 )

for LIN in "${!VOC[@]}"; do
  echo "[$(date)] downloading $LIN (${VOC[$LIN]})…"
  conda run -n ncbi datasets download virus genome taxon 2697049 \
     --lineage "$LIN" --host human --complete-only --geo-location "$GEO" \
     --filename "$BASE/dl/$LIN.zip" --no-progressbar 2>/dev/null || { echo "  dl failed $LIN"; continue; }
  rm -rf "$BASE/dl/$LIN"; unzip -oq "$BASE/dl/$LIN.zip" -d "$BASE/dl/$LIN" 2>/dev/null
  FNA="$BASE/dl/$LIN/ncbi_dataset/data/genomic.fna"
  [ -s "$FNA" ] || { echo "  no fna $LIN"; continue; }
  # split into per-accession files, cap at N
  awk -v dir="$GEN" -v lin="$LIN" -v n="$N" -v truth="$BASE/truth.csv" '
    /^>/{ if(c>=n) {stop=1} acc=$1; sub(/^>/,"",acc); if(!stop){ c++; f=dir"/"acc".fa"; print $0 > f; print acc","lin >> truth } next }
    !stop { print >> f }
  ' "$FNA"
  echo "  kept up to $N of $(grep -c '>' "$FNA") $LIN genomes"
done

echo "[$(date)] genomes staged: $(ls $GEN/*.fa | wc -l)"

# index (SARS genomes are 30 kb; k=31 fine)
rm -rf "$BASE/idx"
"$DRAGON" index -i "$GEN" -o "$BASE/idx" -j "${SLURM_CPUS_PER_TASK:-16}"

# type
"$DRAGON" type -i "$BASE/idx" -c "$CAT" -o "$BASE/sars" \
   -j "${SLURM_CPUS_PER_TASK:-16}" --max-target-seqs 0 \
   --min-identity 0.90 --min-query-coverage 0.7

echo "[$(date)] typing rows: $(wc -l < $BASE/sars.typing.tsv)"

# co-occurrence check
python3 "$HOME/dragon_work/typing_bench/sars_cooccurrence.py" \
   --typing "$BASE/sars.typing.tsv" --truth "$BASE/truth.csv" \
   --out "$BASE/sars_validation.md"
echo "=== RESULT ==="; cat "$BASE/sars_validation.md"
echo "[$(date)] done"
