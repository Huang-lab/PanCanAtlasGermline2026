#!/usr/bin/env bash
# Stages 3 to 5 in order: annotate the lifted sites, select candidates, extract their carriers, classify and QC the carriers.
# Needs stage 2 (data/controlled_derived/stage2/sites_grch38.vcf.gz), and for stages 3 and 3b the fastVEP checkout of scripts/README.md.
# Stages 3, 4a, 4b and 3b skip work whose output exists; stage 5 has no such test and always reruns, rewriting stage5/ from the stage 4 files.
# Every output is written to a temporary file and renamed, so an interrupted run leaves nothing that looks finished.
# After a change of code or annotation settings, delete the stage directory (or the file) that should be redone.
#
# env: JOBS (default 2)  chromosomes that stage 4b reads at the same time; each is a bcftools pass over the 28 GB VCF with its own memory
#                        and disk use, so raise it only on a machine that has both to spare
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
D=data/controlled_derived
PY=".venv/bin/python -I"
JOBS="${JOBS:-2}"

[[ -f $D/stage3/sites_grch38.annotated.vcf.gz.tbi ]] || ./scripts/03_annotate_sites.sh
echo "stage 3 done $(date +%H:%M:%S)"
[[ -f $D/stage4/candidates.tsv.gz ]] || $PY scripts/04_select_candidates.py $D/stage3/sites_grch38.annotated.vcf.gz $D/stage4
echo "stage 4a done $(date +%H:%M:%S)"
[[ -f $D/stage4/carriers.tsv.gz ]] || $PY scripts/05_extract_carriers.py $D/stage4/candidates.tsv.gz $D/stage4 "$JOBS"
echo "stage 4b done $(date +%H:%M:%S)"
$PY scripts/08_classify_carriers.py $D/stage4/candidates.tsv.gz $D/stage4/carriers.tsv.gz $D/stage5
echo "stage 5 done $(date +%H:%M:%S)"
# The 1,393 variants of the 2018 table, annotated the same way, for analysis/A2_reclassify_2018.py
[[ -f $D/reclass2018/sites38.annotated.vcf.gz.tbi ]] || ./scripts/03b_annotate_reclass2018.sh
echo "stage 3b done $(date +%H:%M:%S)"
