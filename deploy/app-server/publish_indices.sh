#!/usr/bin/env bash
# Publish the species indices from the HPC to S3, so the application server can
# sync them down. Run this on the HPC (it has the indices; the app server does
# not).
#
# Deliberately excludes the source genomes and GFFs: the server needs the index
# and the annotation lookup, not the assemblies they were built from. That is
# ~2.9 GB instead of ~30 GB, which is the difference between a small EBS volume
# and a large one.
set -euo pipefail

SRC="${SRC:-$HOME/dragon_work/species}"
DEST="${1:-}"
[[ -n $DEST ]] || { echo "usage: $0 s3://bucket/prefix" >&2; exit 2; }

command -v aws >/dev/null || { echo "aws cli not found" >&2; exit 1; }

total=0
for d in "$SRC"/*/; do
  s=$(basename "$d")
  [[ -f "$d/idx/fm_index.bin" ]] || { echo "skip $s (no index)"; continue; }
  size=$(du -sm "$d/idx" | cut -f1)
  total=$((total + size))
  echo "== $s (${size} MB)"
  aws s3 sync "$d/idx" "$DEST/$s" \
      --exclude "*/genomes/*" --exclude "*/gff/*" \
      --exclude "unitigs.fa" --exclude "*.ggcat_temp/*" \
      --only-show-errors
done
echo ""
echo "published ${total} MB to $DEST"
echo "the application server picks these up with:"
echo "  aws s3 sync $DEST /srv/thundera/indices"
