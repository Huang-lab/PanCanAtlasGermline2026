#!/usr/bin/env bash
# Stage 3: annotate the GRCh38 cohort sites with fastVEP (Ensembl 115 consequences, HGVS, ClinVar, gnomAD v4.1, REVEL,
# SpliceAI, PhyloP, ClinGen gene-disease validity, gnomAD constraint) and run the ACMG/AMP classifier.
#
# Only sites seen in at most MAX_AC cohort alleles are annotated: a pathogenic allele with cohort frequency above 1% is not
# plausible, and the rest of the table would be common variation.
#
# Usage: scripts/03_annotate_sites.sh [INPUT.vcf.gz] [OUT.vcf.gz]
#   env: MAX_AC (default 200)  FASTVEP (binary)  STACK (SA dir)  EXTRA (extra fastvep flags)
#        HUMAN (directory with the Ensembl 115 GFF3 and the GRCh38 FASTA)
#        FASTVEP and HUMAN default to the sibling fastVEP checkout of scripts/README.md.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
IN="${1:-$ROOT/data/controlled_derived/stage2/sites_grch38.vcf.gz}"
OUT="${2:-$ROOT/data/controlled_derived/stage3/sites_grch38.annotated.vcf.gz}"
MAX_AC="${MAX_AC:-200}"
FASTVEP="${FASTVEP:-$HOME/Projects/fastVEP/target/release/fastvep}"
STACK="${STACK:-$ROOT/data/public/reference/fastvep_stack}"
HUMAN="${HUMAN:-$HOME/Projects/fastVEP/test_data/organisms/human}"
GFF3="$HUMAN/Homo_sapiens.GRCh38.115.gff3"
FASTA="$HUMAN/Homo_sapiens.GRCh38.dna.primary_assembly.fa"

mkdir -p "$(dirname "$OUT")"
chmod 700 "$(dirname "$OUT")"
RARE="$(dirname "$OUT")/sites_rare.vcf.gz"

bcftools view -i "INFO/AC<=$MAX_AC" -Oz -o "$RARE.tmp" "$IN"
mv "$RARE.tmp" "$RARE"
echo "rare sites to annotate: $(bcftools index -n "$RARE" 2>/dev/null || bcftools view -H "$RARE" | wc -l)"

# fastVEP version and input hashes go next to the output, so the run can be reproduced.
{
  echo "date: $(date -u +%FT%TZ)"
  echo "fastvep: $("$FASTVEP" --version) sha256 $(shasum -a 256 "$FASTVEP" | cut -d' ' -f1)"
  echo "fastvep repo commit: $(git -C "$(dirname "$(dirname "$(dirname "$FASTVEP")")")" rev-parse --short HEAD 2>/dev/null || echo unknown)"
  echo "stack: $STACK"
  echo "max_ac: $MAX_AC"
  echo "gff3: $GFF3"
} > "$(dirname "$OUT")/annotate_provenance.txt"

# One consequence per variant and gene (--pick-allele-gene), not one per variant (--pick): with --pick a neighbouring gene's upstream,
# downstream or intronic entry could stand for a variant that is a frameshift, stop or splice change in a panel gene.
# Stage 4 chooses the entry (scripts/annot_lib.choose_entry). The output is written to a temporary file and renamed, so a failed run
# leaves no truncated file that a rerun would take for finished work.
# shellcheck disable=SC2086
"$FASTVEP" annotate -i "$RARE" --gff3 "$GFF3" --fasta "$FASTA" --sa-dir "$STACK" \
  --acmg --pick-allele-gene --hgvs --output-format vcf ${EXTRA:-} 2> "$(dirname "$OUT")/annotate.stderr.log" \
  | bgzip -c > "$OUT.tmp"
mv "$OUT.tmp" "$OUT"
tabix -f -p vcf "$OUT"
echo "annotated: $(bcftools index -n "$OUT") records -> $OUT"
