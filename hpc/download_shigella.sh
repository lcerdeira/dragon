#!/usr/bin/env bash
# download_shigella.sh — fetch Shigella genomes from AllTheBacteria via S3.
#
# Uses `aws s3 cp --no-sign-request` rather than curl: on this HPC, plain HTTPS egress is
# node-dependent (some compute nodes have no internet), but the S3 route works on ALL nodes
# (proven by the E. coli build's S3 uploads). The allthebacteria-assemblies bucket is public.
#
# Manifest format: <sample_accession>\t<https_url>, produced from atb_index.sqlite:
#   SELECT sample_accession, aws_url FROM samples
#   WHERE scientific_name LIKE 'Shigella%' AND CAST(asm_fasta_on_osf AS INT)=1 AND aws_url<>'';
#
# Idempotent (skips existing), parallel. Exits non-zero only if it downloaded nothing.
set -uo pipefail

MANIFEST="${1:-$HOME/dragon_work/shigella_all_urls.tsv}"
OUT="${2:-$HOME/dragon_work/atb_shigella}"
PAR="${PAR:-24}"
AWS="${AWS:-$HOME/miniforge3/bin/aws}"

[ -s "$MANIFEST" ] || { echo "manifest vazio/ausente: $MANIFEST" >&2; exit 1; }
mkdir -p "$OUT"
echo "Baixando $(wc -l < "$MANIFEST") genomas via aws s3 -> $OUT (parallel=$PAR) $(date)"

cut -f2 "$MANIFEST" \
 | sed 's#^https://allthebacteria-assemblies\.s3\.eu-west-2\.amazonaws\.com/#s3://allthebacteria-assemblies/#' \
 | xargs -P "$PAR" -I{} sh -c '
     s3="$1"; f="'"$OUT"'/$(basename "$s3")"
     [ -s "$f" ] && exit 0
     '"$AWS"' s3 cp --no-sign-request --quiet --region eu-west-2 "$s3" "$f.part" && mv "$f.part" "$f" || { echo "FAIL $s3" >&2; rm -f "$f.part"; }
   ' _ {}

have=$(find "$OUT" -maxdepth 1 -name '*.fa.gz' | wc -l); want=$(wc -l < "$MANIFEST")
echo "concluído $(date): $have/$want arquivos em $OUT"
[ "$have" -eq 0 ] && { echo "ERRO: nenhum arquivo baixado" >&2; exit 1; }
[ "$have" -lt "$want" ] && echo "AVISO: faltam $(( want - have )) — re-rode (idempotente)" >&2
exit 0
