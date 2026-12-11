#!/usr/bin/env bash
# Stage 2: lift the stage-1 site tables to GRCh38, check REF against the reference, left-align, and merge.
#
# Output: data/controlled_derived/stage2/sites_grch38.vcf.gz (+ .tbi), with ID = 37:CHROM:POS:REF:ALT of the source site.
# Sites whose REF allele disagrees with GRCh38 after liftover are dropped by `bcftools norm -c x` and counted in the log.
#
# Usage: scripts/02_run_liftover.sh
#   env: GRCH38_FASTA  GRCh38 reference FASTA with its .fai index next to it (default: the fastVEP checkout of scripts/README.md).
#                      One variable for the whole stage: bcftools norm -f reads the FASTA, 02_liftover_sites.py reads "$GRCH38_FASTA.fai".
#        JOBS          chromosomes lifted at the same time (default 2)
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
S1="$ROOT/data/controlled_derived/stage1/sites"
S2="$ROOT/data/controlled_derived/stage2"
CHAIN="$ROOT/data/public/reference/liftover/GRCh37_to_GRCh38.chain.gz"
# Fallback for sites that the Ensembl chain does not lift (it has no block for hg19 chr17:33,998,439-36,998,008, 17q12)
FALLBACK="$ROOT/data/public/reference/liftover/hg19ToHg38.over.chain.gz"
GRCH38_FASTA="${GRCH38_FASTA:-$HOME/Projects/fastVEP/test_data/organisms/human/Homo_sapiens.GRCh38.dna.primary_assembly.fa}"
PY="$ROOT/.venv/bin/python"
JOBS="${JOBS:-2}"

[[ -f $GRCH38_FASTA && -f $GRCH38_FASTA.fai ]] || { echo "GRCh38 FASTA or its .fai index not found: $GRCH38_FASTA (set GRCH38_FASTA)" >&2; exit 1; }
mkdir -p "$S2/lifted" "$S2/logs"
chmod 700 "$S2"

lift_one() {
  set -euo pipefail  # a function run by `bash -c` does not inherit the options of this script; a failed step must fail the stage
  c="$1"
  "$PY" -I "$ROOT/scripts/02_liftover_sites.py" "$CHAIN" "$S1/$c.tsv" "$S2/lifted/$c.vcf" "$S2/lifted/$c.unlifted.tsv" "$FALLBACK" \
    > "$S2/logs/lift.$c.log" 2>&1
  bcftools sort -Ou "$S2/lifted/$c.vcf" 2>"$S2/logs/sort.$c.log" \
    | bcftools norm -f "$GRCH38_FASTA" -c x -Oz -o "$S2/lifted/$c.norm.vcf.gz.tmp" 2>"$S2/logs/norm.$c.log"
  mv "$S2/lifted/$c.norm.vcf.gz.tmp" "$S2/lifted/$c.norm.vcf.gz"
  tabix -f -p vcf "$S2/lifted/$c.norm.vcf.gz"
  rm -f "$S2/lifted/$c.vcf"
  echo "chr$c: $(cat "$S2/logs/lift.$c.log")"
}
export -f lift_one
export ROOT S1 S2 CHAIN FALLBACK GRCH38_FASTA PY

printf "%s\n" $(seq 1 22) X Y | xargs -P "$JOBS" -I{} bash -c 'lift_one {}'

LIFTED=()
for c in $(seq 1 22) X Y; do LIFTED+=("$S2/lifted/$c.norm.vcf.gz"); done
bcftools concat -Oz -o "$S2/sites_grch38.vcf.gz.tmp" "${LIFTED[@]}"
mv "$S2/sites_grch38.vcf.gz.tmp" "$S2/sites_grch38.vcf.gz"
tabix -f -p vcf "$S2/sites_grch38.vcf.gz"
echo "merged: $(bcftools index -n "$S2/sites_grch38.vcf.gz") sites"
# Alleles lifted by the fallback chain, before and after the reference check (a lift to a wrong position fails the check three times in four)
fb_lifted=$(cat "$S2"/logs/lift.*.log | sed -n 's/.*, \([0-9]*\) by the fallback chain.*/\1/p' | paste -sd+ - | bc)
fb_kept=$(bcftools view -H -i 'INFO/LIFTFB=1' "$S2/sites_grch38.vcf.gz" | wc -l | tr -d ' ')
echo "fallback chain: $fb_lifted alleles lifted, $fb_kept kept after the reference check (before left-alignment duplicates are merged)"
echo "REF mismatches dropped by norm:"
grep -h -i "mismatch\|skipped\|removed" "$S2"/logs/norm.*.log | sed 's/^/  /' | head -30 || true
