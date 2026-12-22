#!/bin/bash
#SBATCH --job-name=head2head
#SBATCH --partition=normal
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --output=/home/lshlt19/dragon_work/typing_bench/head2head_%j.log
#
# Head-to-head: run TB-Profiler and Mykrobe on the SAME assemblies Dragon typed,
# so all three can be scored against the same CRyPTIC phenotype.
#
# Assemblies: the 974-genome pilot set (pilot_genomes/*.fa.gz).
# Both tools accept FASTA assemblies (no reads needed).
set -uo pipefail

export PATH=$HOME/miniforge3/bin:$PATH
source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate headtohead

BASE=$HOME/dragon_work/typing_bench
GEN=$BASE/pilot_genomes
TBP=$BASE/h2h/tbprofiler
MYK=$BASE/h2h/mykrobe
mkdir -p "$TBP" "$MYK" "$BASE/h2h/tmp"
NPROC=${SLURM_CPUS_PER_TASK:-32}

echo "[$(date)] tb-profiler $(tb-profiler version 2>&1 | head -1); mykrobe $(mykrobe --version 2>&1 | head -1)"
echo "[$(date)] genomes: $(ls $GEN/*.fa.gz | wc -l)"

# ---- TB-Profiler (FASTA mode) ----
run_tbp() {
  local f="$1" s; s=$(basename "$f" .fa.gz)
  [ -s "$TBP/results/$s.results.json" ] && return 0
  local fa="$BASE/h2h/tmp/$s.fa"
  gzip -dc "$f" > "$fa"
  tb-profiler profile --fasta "$fa" --prefix "$s" --dir "$TBP" --threads 1 \
     --no_trim >/dev/null 2>&1 || echo "TBP_FAIL $s" >&2
  rm -f "$fa"
}
export -f run_tbp; export TBP BASE
echo "[$(date)] running TB-Profiler…"
ls $GEN/*.fa.gz | xargs -P "$NPROC" -I{} bash -c 'run_tbp "$@"' _ {}
echo "[$(date)] TB-Profiler done: $(ls $TBP/results/*.results.json 2>/dev/null | wc -l) results"

# Mykrobe is NOT run on assemblies here: it is a read-based caller and returns
# empty susceptibility on assemblies (species coverage gates out at ~65%,
# median depth 1). The fair Dragon-vs-Mykrobe comparison for resistance would
# need reads; the Typhi lineage head-to-head (consortium Mykrobe calls) already
# provides a clean Mykrobe comparison. TB-Profiler is the assembly-native,
# WHO-catalogue comparator used here.

echo "[$(date)] all done"
