#!/usr/bin/env bash
# Stage 1: stream the PanCanAtlas germline VCF once per chromosome and write
#   sites/<chrom>.tsv   one row per ALT-bearing site, with cohort counts rebuilt from the genotypes
#
# Why genotypes are counted here: the source VCF is a union of per-sample calls.
# Non-carriers are "./." (never "0/0"), and INFO/AC and INFO/AN describe a single source record,
# so cohort counts have to be recomputed from the sample columns with +fill-tags.
# Symbolic alleles (Pindel <DEL> records spanning megabases) are excluded; germline CNVs need another method.
#
# Controlled-access data: outputs go under data/controlled_derived (mode 700) and must stay on this machine.
#
# Usage: scripts/01_extract_sites.sh CHROM [CHROM ...]
#   env: THREADS (default 2)   OUT (default data/controlled_derived/stage1)
# Columns: CHROM POS REF ALT AC NS AC_Het AC_Hom SF QUAL
#   AC      ALT alleles among carriers (comma list for multi-allelic sites)
#   NS      samples with a called (carrier) genotype
#   SF      source-file code in the VCF (0 = SNV callers, 1/2 = indel callers)

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
VCF="$ROOT/data/controlled_access/PCA.r1.TCGAbarcode.merge.tnSwapCorrected.10389.vcf.gz"
OUT="${OUT:-$ROOT/data/controlled_derived/stage1}"
THREADS="${THREADS:-2}"

mkdir -p "$OUT/sites" "$OUT/logs"
chmod 700 "$ROOT/data/controlled_derived" "$OUT"

[[ $# -ge 1 ]] || { echo "usage: $0 CHROM [CHROM ...]" >&2; exit 2; }

for CHROM in "$@"; do
  if [[ -f "$OUT/sites/$CHROM.done" ]]; then
    echo "chr$CHROM already done"
    continue
  fi
  echo "chr$CHROM start $(date +%H:%M:%S)"
  rm -f "$OUT/sites/$CHROM.tsv" "$OUT/sites/$CHROM.tsv.tmp"
  bcftools view --threads "$THREADS" -r "$CHROM" -e 'ALT~"<"' -Ou "$VCF" 2>"$OUT/logs/$CHROM.view.log" \
    | bcftools +fill-tags -Ou -- -t AN,AC,NS,AC_Het,AC_Hom 2>"$OUT/logs/$CHROM.fill.log" \
    | bcftools query \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/NS\t%INFO/AC_Het\t%INFO/AC_Hom\t%INFO/SF\t%QUAL\n' \
        > "$OUT/sites/$CHROM.tsv.tmp" 2>"$OUT/logs/$CHROM.query.log"
  mv "$OUT/sites/$CHROM.tsv.tmp" "$OUT/sites/$CHROM.tsv"
  touch "$OUT/sites/$CHROM.done"
  echo "chr$CHROM done $(date +%H:%M:%S): $(wc -l < "$OUT/sites/$CHROM.tsv") sites"
done
