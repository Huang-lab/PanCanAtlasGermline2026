#!/usr/bin/env bash
# Run every analysis on the final carrier table, then the sensitivity analyses and the figures.
# Needs stage 5 (data/controlled_derived/stage5/carriers_classified.tsv.gz) and the tumor tables (scripts/06_prepare_tumor_tables.py).
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
PY="${PY:-.venv/bin/python -I}"   # set PY to use another interpreter, for example PY="$HOME/venv312/bin/python -I"
T=main
mkdir -p logs

# The primary gene set (version 2) is a table built by rule from the panel and the ClinGen export.
$PY analysis/primary_gene_set.py > logs/primary_gene_set.log

# A0b does not need bcftools (reads the pre-extracted recovery table). A0, A0c, A2 and A18 need bcftools.
$PY analysis/A0b_recovery_2018.py > logs/A0b.log
SKIPPED=""
if command -v bcftools > /dev/null; then
  $PY analysis/A0_pipeline_counts.py > /dev/null
  $PY analysis/A0c_liftover_vs_crossmap.py > logs/A0c.log
  $PY analysis/A2_reclassify_2018.py > /dev/null
else
  SKIPPED="A0, A0c, A2, A18"
  echo "WARNING: bcftools not found; A0, A0c, A2 and A18 will be skipped and downstream steps will read earlier files" >&2
fi
$PY analysis/A2b_reclass_primary_set.py > logs/A2b.log
$PY analysis/A2c_new_alleles.py > logs/A2c.log
$PY analysis/A3_gene_cancer_burden.py --tag $T > logs/A3_$T.log
$PY analysis/A4_second_hits.py --tag $T > logs/A4_$T.log
$PY analysis/A4b_loh_allele_retention.py > logs/A4b.log
$PY analysis/A4c_loh_gene_variant.py --tag $T > logs/A4c_$T.log
$PY analysis/A5_expression.py --tag $T --second-hits results/A4_second_hits_$T.tsv > logs/A5_$T.log
$PY analysis/A6_A7_phenotypes.py --tag $T --second-hits results/A4_second_hits_$T.tsv > logs/A6_A7_$T.log
$PY analysis/A6b_loh_matched_phenotype.py --tag $T > logs/A6b.log
$PY analysis/A8_exomewide_lof.py --tag $T > logs/A8_$T.log
$PY analysis/A9_actionability.py --tag $T > logs/A9_$T.log
$PY analysis/A10_vus_nomination.py --tag $T > logs/A10_$T.log
$PY analysis/A11_compare_2018.py --tag $T > logs/A11_$T.log
$PY analysis/A12_recessive_biallelic.py --tag $T > logs/A12_$T.log

# Sensitivity analyses of the gene-by-cancer burden
$PY analysis/A3_gene_cancer_burden.py --tag lenient --qc qc_lenient > logs/A3_lenient.log
$PY analysis/A3_gene_cancer_burden.py --tag engine --track engine > logs/A3_engine.log
$PY analysis/A3_gene_cancer_burden.py --tag clinvar --track clinvar > logs/A3_clinvar.log
$PY analysis/A3_gene_cancer_burden.py --tag genes2018 --genes-2018 > logs/A3_genes2018.log
$PY analysis/A3_gene_cancer_burden.py --tag all_moi --moi AD,AR,XL > logs/A3_all_moi.log
$PY analysis/A3_gene_cancer_burden.py --tag all_genes --all-genes > logs/A3_all_genes.log
# The gene set of the first analysis (2018 labels and inheritance, no allele rule), for comparison
PCA_PRIMARY_SET=v1 $PY analysis/A3_gene_cancer_burden.py --tag panel_v1 > logs/A3_panel_v1.log

$PY analysis/A13_replication_by_centre.py > logs/A13.log
$PY analysis/A14_export_catalog.py > logs/A14.log
$PY analysis/A15_prospective_validation.py > logs/A15.log
$PY analysis/A16_functional_validation.py > logs/A16.log
$PY analysis/A5b_expr_gene_variant.py --tag $T > logs/A5b_$T.log   # reads the MaveDB-matched variants that A16 writes
$PY analysis/A10b_loh_lr_baseline.py --tag $T > logs/A10b.log
$PY analysis/A17_engine_benchmark.py > logs/A17.log
if command -v bcftools > /dev/null; then
  $PY analysis/A18_variant_excess.py > logs/A18.log
fi
$PY analysis/A19_gene_cancer_counts.py > logs/A19.log
$PY analysis/A20_control_sensitivity.py > logs/A20.log

# 2026 Phase 1-4 multi-omic, AI/VCEP/MAVE, structural, proteogenomic, external replication & community resource modules
$PY analysis/A4d_epigenetic_three_hit.py --tag $T > logs/A4d.log
$PY analysis/A6c_mutational_signatures.py --tag $T > logs/A6c.log
$PY analysis/A6d_subtypes_epistasis_immune.py --tag $T > logs/A6d.log
$PY analysis/A20b_subancestry_founders_chip.py > logs/A20b.log
$PY analysis/A16b_mave_calibrated_track.py > logs/A16b.log
$PY analysis/A17b_vcep_ai_benchmark.py > logs/A17b.log
$PY analysis/A5c_structure_ddg_and_splicing.py > logs/A5c.log
if [[ -f analysis/tables/cptac_proteomics_panel.parquet ]]; then
  $PY analysis/A5d_cptac_proteogenomics.py --tag $T > logs/A5d.log
else
  SKIPPED="${SKIPPED:+$SKIPPED, }A5d"
  echo "WARNING: analysis/tables/cptac_proteomics_panel.parquet not found (scripts/12_fetch_cptac_tcga_ms.py); A5d is skipped" >&2
fi
$PY analysis/A10c_bayesian_tumor_acmg_v4.py --tag $T > logs/A10c.log
if [[ -f data/public/external_cohorts/msk_impact_2021/figure2_data.tsv && -f data/public/external_cohorts/msk_impact_2021/Figure4A_B_C_data.txt ]]; then
  $PY analysis/A13b_external_replication.py > logs/A13b.log
else
  SKIPPED="${SKIPPED:+$SKIPPED, }A13b"
  echo "WARNING: the MSK-IMPACT files of data/public/external_cohorts/msk_impact_2021 are missing; A13b is skipped and A21 needs its earlier result" >&2
fi
$PY analysis/A21_exomewide_loh_atlas.py > logs/A21.log
$PY analysis/A14b_export_enriched_catalog_2026.py > logs/A14b.log
# The comprehensive variant-level tables for the public release (release/data/, gitignored; uploaded by scripts/zenodo_release.py)
$PY analysis/A22_export_comprehensive_reclassification.py --scope all > logs/A22.log
$PY portal/build_portal_data.py > logs/portal_build.log

# Figures, supplemental tables and manuscript are built from the result tables; the manuscript build fills every number into the template
# and stops when a rerun no longer supports a sentence.
PY="$PY" submission/build.sh > logs/build_submission.log 2>&1 || { echo "submission build failed: see logs/build_submission.log" >&2; exit 1; }
$PY scripts/check_no_case_identifiers.py
if [[ -n "$SKIPPED" ]]; then
  # the manuscript and the catalog still read the files of these steps, which are the ones of the last run that did not skip them
  echo "WARNING: skipped steps: $SKIPPED. Their result files are from an earlier run" >&2
fi
echo "analyses done"
