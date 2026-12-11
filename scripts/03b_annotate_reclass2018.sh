#!/usr/bin/env bash
# Stage 3b: annotate the GRCh38 sites of the 1,393 prioritized variants of the 2018 table (data/controlled_derived/reclass2018/sites38.vcf.gz)
# with the same fastVEP settings as stage 3, for analysis/A2_reclassify_2018.py.
# sites38.vcf.gz and mapping.tsv (2018 row to VCF allele) come from lifting the 2018 table; the code that made them is not in scripts/.
#
# Usage: scripts/03b_annotate_reclass2018.sh
#   env: FASTVEP, STACK and HUMAN, as in scripts/03_annotate_sites.sh (FASTVEP and HUMAN default to the fastVEP checkout of scripts/README.md)
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
D="$ROOT/data/controlled_derived/reclass2018"
FASTVEP="${FASTVEP:-$HOME/Projects/fastVEP/target/release/fastvep}"
STACK="${STACK:-$ROOT/data/public/reference/fastvep_stack}"
HUMAN="${HUMAN:-$HOME/Projects/fastVEP/test_data/organisms/human}"
"$FASTVEP" annotate -i "$D/sites38.vcf.gz" --gff3 "$HUMAN/Homo_sapiens.GRCh38.115.gff3" --fasta "$HUMAN/Homo_sapiens.GRCh38.dna.primary_assembly.fa" \
  --sa-dir "$STACK" --acmg --pick-allele-gene --hgvs --output-format vcf 2> "$D/annotate.err" | bgzip -c > "$D/sites38.annotated.vcf.gz.tmp"
mv "$D/sites38.annotated.vcf.gz.tmp" "$D/sites38.annotated.vcf.gz"
tabix -f -p vcf "$D/sites38.annotated.vcf.gz"
echo "annotated: $(bcftools index -n "$D/sites38.annotated.vcf.gz") records"
