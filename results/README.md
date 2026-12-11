# Results index

Tag `main` is the primary analysis: the rule-based dominant gene set of 89 dominant predisposition genes with its allele rule (`analysis/primary_gene_set.py`) and strict read-level QC.
Other tags are sensitivity analyses: `lenient` (the 2018 read criteria), `engine` and `clinvar` (one evidence track each), `genes2018` (genes of the 2018 panel only), `all_moi` (all inheritance classes), `all_genes` (every dominant-class gene of the panel), `panel_v1` (the gene set of the first analysis, without the allele rule).
The results of the first analysis are in `archive/v1_2026-11-26/results/`.
Every `.json` file is strict JSON (written by `common.write_json`): a number that is undefined, such as the p value of an empty test, or infinite, such as an odds ratio with a zero cell, is `null`.
A count of carriers is exact from 3; a count of 1 or 2 is binned (`1-2`) or left blank wherever a table could be tied to a variant or to a case.
The exception is a count of some carriers of an allele that has at least 3 carriers (the carriers with LOH of a type or a somatic hit, and the cancer types among them): `A4c_variant_second_hits_main.tsv`, `A5b_rppa_variant_main.tsv` and `A5b_variant_expression_main.tsv` give it exactly, and it can be 1 or 2.

The comprehensive variant-level tables for the public release are not in this directory.
`analysis/A22_export_comprehensive_reclassification.py` writes every evaluated candidate allele (with binned carrier counts, no case identifiers) and the classification of the gnomAD v4.1 reference variants to `release/data/`, and `scripts/zenodo_release.py` uploads them to Zenodo; see the main README, section "Public data release".

## Controlled-access tables: keep on the machine that holds the dbGaP approval

These are per-case tables derived from controlled-access genotypes. They hold case barcodes.

| File | Content |
| --- | --- |
| `A2_reclassification_variants.tsv` | The 2018 catalog call by call with its 2026 classification |
| `A4_second_hits_main.tsv` | Tumor copy number and somatic hits per carrier |
| `A5_carrier_expression_main.tsv` | Expression percentile per carrier |
| `A12_biallelic_cases_main.tsv` | Cases with two P/LP alleles of a recessive-class gene |

`submission/build_supplementary_tables.py` reads none of them and stops if a barcode appears in its output.
These four files are in `.gitignore` and are not published with the repository; `scripts/check_no_case_identifiers.py` checks the files that git tracks.

## Aggregate tables: nothing here identifies a case

| File | Content |
| --- | --- |
| `A0_pipeline_counts.json` | Counts at each step of the pipeline, including the alleles lifted by the fallback chain and the panel genes without a lifted site (none), and the composition of the analysed cohort (`cohort`: cases, tumor sample types, ancestry groups, sequencing-centre groups) |
| `A1_carrier_frequency_<tag>.tsv` | Carrier frequency per cancer, gnomAD expectation, excess, recessive-gene calibration |
| `A1_gene_excess_<tag>.tsv` | Carriers observed and expected per gene across all cancers |
| `A2_reclassification_summary.json`, `A2_transition_matrix.tsv` | Reclassification of the 2018 catalog as variants |
| `A2b_reclass_primary_set.json`, `.tsv`, `A2b_variant_fate.tsv` | The 2018 catalog as dominant predisposition alleles; variant-level table without identifiers (the number of calls of a variant is binned `1-2`, `3-4`, `5+`) |
| `A2c_new_alleles.json`, `.tsv` | The 2026 P/LP carrier alleles by their status in the 2018 table, so the alleles that the 2026 rules add; counts only |
| `A3_gene_cancer_<tag>.tsv`, `A3_summary_<tag>.json` | Gene-by-cancer tests within TCGA (stratified by centre and ancestry) and against gnomAD |
| `A4_second_hit_summary_main.tsv`, `A4_gene_loh_main.tsv`, `A4b_loh_retention.tsv` | Second hits by class and by gene (carriers without a copy-number segment are left out); allele retained at LOH in the 2018 catalog |
| `A4c_gene_second_hits_main.tsv`, `A4c_gene_cancer_second_hits_main.tsv`, `A4c_variant_second_hits_main.tsv`, `A4c_summary_main.json` | WGD-stratified LOH, LOH subtypes (deletion/copy-neutral/amplified), and exact empirical biallelic second hits across AD/AR genes, AD gene-cancer pairs, and recurrent variants (`>= 3` evaluable carriers; no single-carrier cancer linkage; the dual-call-set columns of a row are blank when fewer than 3 tumors were assayed by both call sets) |
| `A5_summary_main.json`, `A5_gene_regression_main.tsv` | Expression of the gene in carrier tumors (within-cancer percentiles and z-scores) |
| `A5b_gene_expression_main.tsv`, `A5b_gene_cancer_expression_main.tsv`, `A5b_variant_expression_main.tsv`, `A5b_nmd_validation_main.tsv`, `A5b_rppa_gene_main.tsv`, `A5b_rppa_variant_main.tsv`, `A5b_summary_main.json` | Copy-number- and purity-adjusted rank-INT RNA expression (including LOH-stratified cis effects), MANE CDS NMD-escape validation, SpliceAI VUS RNA dose-response, and RPPA cis/trans-heterodimer/variant protein expression (`>= 3` assayed carriers for variant tables; `carriers_cn`, the carriers of the copy-number-adjusted model, is blank when fewer than 3 entered it) |
| `A6_phenotype_main.tsv`, `A6b_loh_matched_main.tsv` | Tumor phenotype by gene set; carriers against non-carriers with the same LOH state at the locus |
| `A7_age_main.tsv`, `A7_survival_main.tsv` | Age at diagnosis and survival |
| `A8_*` | Exome-wide loss-of-function scan with permutation calibration |
| `A9_actionability_main.tsv` | Actionable fractions per cancer |
| `A10_*` | Tumor evidence per variant: calibration (`A10_calibration_<tag>.json`, `A10_evidence_calibration_<tag>.tsv`), and sanitized variant tables (`A10_variant_evidence_main.tsv`, `A10_nominated_vus_main.tsv`, with binned carrier counts `1-2`/`3-4`/`5+` and suppressed tumor flags for `< 3` carriers; full internal tables stay in gitignored `analysis/tables/`). Per-centre runs write aggregate calibration summaries only |
| `A10b_loh_baseline_main.tsv`, `A10b_summary_main.json` | Likelihood ratio of LOH within five strata of the locus baseline; out-of-time folds with variant-level bootstrap CIs and exact p values |
| `A11_*` | Comparison with the 2018 Tables S3A and S3B |
| `A12_recessive_biallelic_main.tsv` | Recessive-class genes: heterozygous carriers, biallelic cases, and ancestry-stratified Wahlund expectations per gene |
| `A13_*` | Replication across sequencing centres (centre 08 against the others, with split-specific non-carrier LOH baselines and expression ranks) |
| `A15_*` | Out-of-time test against later ClinVar classifications; `A15_variant_labels.tsv` holds binned carrier counts with flags suppressed for `< 3` carriers (full internal table in `analysis/tables/`) |
| `A16_*` | Tumor evidence against MaveDB functional assays in nine genes (continuous CHEK2 RCS scores, HC3 SEs); `A16_matched_variants.tsv` holds binned carrier counts with flags suppressed for `< 3` carriers |
| `A17_*` | The ACMG engine against ClinVar assertions of two or more stars (including PS1/PM5 ablation and ClinVar VUS counts) |
| `A18_variant_excess.json`, `.tsv` | Alleles and pooled multi-allelic sites of the dominant gene set carried by three or more cases: observed carriers, gnomAD expectation (with raw VCF fallback for non-PASS alleles) and status in the 2018 table; counts only |
| `A0b_recovery_2018.json`, `A0c_liftover_vs_crossmap.json` | Checks of the pipeline: the 2018 variants found again in the call file, and the lifted coordinates against CrossMap on a random sample of sites; counts only |
| `A20_*` | Sensitivity of the excess (fifth and sixth reviews): by ancestry, centre, normal DNA analyte (`A20_analyte.tsv`), age, sample-level outlier/swap sensitivity, founder alleles above 0.5%, alleles held and not held by gnomAD, read-level QC with and without the recurrent-site rule, the non-UK-Biobank reference and uncertainty of the calibrated excess; counts only (a founder allele carried by 1 or 2 cases is given as `1-2`) |
| `A19_gene_cancer_counts.json`, `.tsv` | Every dominant gene in every cancer type: cases, carriers, gnomAD expectation and the A3 test results where a pair was tested; the table behind Figure 4; counts only |
| `A4d_*` | Somatic DDR promoter hypermethylation mutual exclusivity (`BRCA1`, `RAD51C`, `MLH1`), three-hit summary, and phenocopy-cleaned LOH-matched HRD / PARPi-7 / RPS (`A4d_epigenetic_exclusivity_main.tsv`, which lists no row with fewer than 3 assayed carriers, `A4d_phenocopy_clean_hrd_main.tsv`, `A4d_summary_main.json`) |
| `A5c_*` | AlphaFold DB (model v6) / cryo-EM 3D structural burial vs in vivo TCGA RPPA missense protein stability, MaveDB abundance vs activity, and ClinVar >=2* 3D enrichment (`A5c_structural_protein_stability.tsv`, `A5c_clinvar_3d_enrichment.tsv`, `A5c_summary.json`) |
| `A5d_*` | Matched CPTAC-TCGA mass-spectrometry proteogenomics (225 tumors x 157 proteins): cis depletion (`NBN`, `BRCA1`, pan-class) and multiprotein complex trans-depletion (`A5d_cptac_ms_cis_main.tsv`, `A5d_cptac_ms_complex_trans_main.tsv`, `A5d_summary_main.json`) |
| `A6c_*` | Copy-number-independent COSMIC v3.4 SBS3/SBS_MMR & ID6/MSI indel signatures, MMR non-LOH decomposition, and somatic-LOH unmasking of recessive BER signatures (`MUTYH` SBS36, `NTHL1` SBS30, `MBD4` CpG>T; `A6c_loh_matched_signatures_main.tsv`, `A6c_recessive_mechanism_signatures_main.tsv`, `A6c_summary_main.json`) |
| `A6d_*` | Molecular subtype tropism, TMB-adjusted somatic driver epistasis, tumor immune microenvironment (160 signatures + leukocyte fraction), and biallelic vs monoallelic Cox survival (OS/PFI/DSS; `A6d_*_main.tsv`, `A6d_summary_main.json`) |
| `A10c_*` | Calibrated context-gated Bayesian ACMG SVC v4.0 tumor criteria and validation on singletons, out-of-time ClinVar 2018->2026 missense, and 16-gene MaveDB SGE (`A10c_tumor_criteria_lr_table_main.tsv`, `A10c_bayesian_model_validation_main.tsv`, `A10c_summary_main.json`) |
| `A13b_*` | External replication in 17,152 MSK-IMPACT tumors (497,003 germline calls): 5-stratum baseline LOH LR (`Any LOH` vs `Loss_of_WT` vs `Loss_of_Mut`), gene-level correlation, and lineage second-hit replication (`A13b_msk_*`, `A13b_summary.json`) |
| `A16b_*` | 17-gene / 21-assay MaveDB (>151k variants) ClinGen SVI Brnich `OddsPath` (`PS3/BS3`) calibration, tumor-evidence validation of the MaveDB-matched variants, and in vitro *PTEN* VAMP-seq vs in vivo RPPA correlation (`A16b_*`) |
| `A17b_*` | 2026 engine comparison (`AlphaMissense` 2025 SVI + 16 ClinGen Cancer VCEPs + MANE NMD-escape `PVS1` + ACMG SVC v4.0 + 17-gene MaveDB vs generic v2), symmetric TCGA excess, and SVC v4.0 VUS sub-tier resolution (`A17b_*`) |
| `A20b_*` | Continuous admixture & ASJ/FIN sub-ancestry sensitivity, Tier-2 predisposition architecture (*CHEK2* c.1100delC, *BRCA2* c.5946delT, *HOXB13* p.G84E, *MITF* p.E318K, *POT1*, X-linked), and blood-vs-tissue normal CHIP audit (`A20b_*`) |
| `A21_summary.json` | Summary statistics of the exome-wide 17,402-gene x 33-cancer TCGA background LOH atlas and WGD-stratified 184-gene panel prior lookup |
| `catalog/germline_plp_catalog_2026.tsv` | Locked v2 variant-level catalog of re-curated P/LP, off-mechanism and prioritized-VUS alleles with binned carrier counts; the file meant for sharing (Data S1) |
| `catalog/germline_variant_atlas_2026_enriched.tsv` | Enriched 2026 variant atlas adding AlphaMissense, 17-gene MaveDB, AlphaFold 3D burial, MANE NMD, and ClinGen VCEP / ACMG SVC v4.0 continuous points (Data S2) |
| `catalog/tcga_panel_loh_wgd_lookup_2026.tsv` | WGD-stratified locus background LOH prior and calibrated ACMG SVC v4.0 tumor-evidence lookup across 184 panel genes x 33 cancers (17,496 strata; Data S3) |
| `catalog/tcga_exomewide_loh_background_atlas_2026.tsv.gz` | Complete exome-wide locus background LOH prior atlas across 17,402 human protein-coding genes x 33 TCGA cancers (551,804 rows; strictly aggregate, zero case identifiers) |

Figures are built into `submission/figures/`: `make_figures.py` writes Figures 1 to 6 and 8, `make_expansion_figures.py` writes Figures 7 and 9 and Figures S3 and S7, and `supp_figures.py` writes Figures S1, S2, S4 to S6, S8, and S9 (`figure_data.py` holds the data that the scripts share).
The figures of the first manuscript (version v1) are in `archive/v1_2026-11-26/results/figures/` only.
