# Versions: what is current and what is superseded

This folder was called `PCAGermline2018v2026` until 2026-11-26 and is now `2026PCAGermline2018`.
Provenance fields inside generated result files (for example `carriers_file` in `results/A3_summary_*.json`) are paths relative to the project.
They are rewritten when the analysis is rerun.

## The two versions

| | v2 (current) | v1 (superseded) |
| --- | --- | --- |
| Run | 2026-11-25 to 2026-11-28, rebuilt end to end by `analysis/run_all.sh` | 2026-11-25 |
| Status | The analysis and manuscript to use and to cite | Kept for the record only; its numbers are not the current numbers |
| Gene set | 89 dominant predisposition genes defined by rule (ClinGen and ACMG), with an allele rule per mechanism; 54 recessive-class negative-control genes | 119 genes taken from the 2018 gene labels and inheritance, no allele rule |
| Carriers in the dominant gene set | 706 of 10,380 cases (6.8%) against 4.2% expected from gnomAD, excess 2.6 per 100 cases (2.9 calibrated) | 8.0% against 5.9% expected |
| Tumor evidence | Likelihood ratio of LOH within five strata of the locus baseline (1.6 for all pathogenic variants) | Composite likelihood ratio of 5.2 and an HRD shift of 0.83 SD, both confounded |
| Added in v2 | Rule-based gene set, allele rule, baseline-adjusted likelihood ratios, LOH-matched HRD comparison, out-of-time and functional validation, engine benchmark, alleles added relative to 2018 (A2c), the excess by allele (A18), the complete gene-by-cancer table (A19), control and analyte sensitivities (A20), gene/gene-by-cancer/variant second hits with WGD & empirical biallelic baselines (A4c), and CN-adjusted rank-INT RNA/RPPA expression with MANE NMD-escape rules (A5b) | |
| Manuscript | `submission/` | `archive/v1_2026-11-26/manuscript/` |
| Results | `results/` | `archive/v1_2026-11-26/results/` |
| Code | `analysis/`, `scripts/`, `tests/` | `archive/v1_2026-11-26/analysis/`, `scripts/`, `tests/` |

Why v2 replaced v1 is recorded in `analysis/REVIEW.md`, third review.
v2 itself was rerun five times: four times from an upstream stage and the last time from the analyses.
The first rerun, from the liftover stage on 2026-11-26 after the fourth review (annotation per gene, ClinVar modifiers, one tumor sample type per patient, the 17q12 liftover gap), is described with its before and after numbers in the fourth review.
The second, from the carrier extraction (stage 4b) on 2026-11-27 after the fifth review (allele depths of VarScan and merged multi-allelic records, 695 to 704 carriers, mutation burden of the chosen tumor sample type), is described in the fifth review.
The third, from Stage 4a/5/6 and all analyses A0 to A20 on 2026-11-28 after the sixth review (monotonic het VAF rule, EGFR/GREM1/HNF1A mechanism and MOI fixes, true non-carrier LOH baselines, full pre-specified BH family size, multi-allelic site pooling, analyte stratification and outlier removal in A8, continuous CHEK2 scores with HC3 SEs in A16, and privacy sanitization of tracked per-variant tables), is described in the sixth review.
The fourth, from the candidate table (stage 4a) on 2026-12-07 after the ninth review (the allele-frequency, SpliceAI and tier rules of the sixth review had not reached the candidate table), with the carriers of 39 added alleles extracted separately, stage 5, the control table and all analyses A0 to A21, is described in the ninth review.
The fifth, of all analyses A0 to A21 with the export, the portal and the submission on 2026-12-10 after the tenth review, started from the analyses: the changes of that review to the stages before them concern the documentation, the failure messages and the merge of the carrier files, and leave the candidate and carrier tables as they were.
It is described in the tenth review (`analysis/REVIEW.md`).
Nothing in the repository describes the numbers of the run before the first rerun.
The second review of the same file records the errors that were already fixed inside v1 before it was archived.

## Where the word "v1" still appears in the current code

In the current code "v1" means the gene-set definition of the first analysis, not the whole first version.
It is kept as a sensitivity analysis so that the two definitions can be compared.

- `PCA_PRIMARY_SET=v1` selects the first gene set in `analysis/common.py`.
- The tag `panel_v1` names the result files made with it (`results/A1_*_panel_v1.tsv`, `results/A3_*_panel_v1.*`).
- The columns `primary_v1` and `primary_v2` in `analysis/gene_panel/primary_set_v2.tsv` give the two definitions per gene.
- Figure S2B and Figure S1A call it "the first-analysis gene set".

## What to edit and what is generated

| Path | Role |
| --- | --- |
| `submission/manuscript.template.md` | The manuscript text. Edit this file |
| `submission/build.sh`, `build_manuscript.py`, `build_supplementary_tables.py`, `figures/make_figures.py`, `figures/make_expansion_figures.py`, `figures/supp_figures.py`, `figures/figure_data.py` | Code that builds the submission from `results/` (`build.sh` runs the others in order) |
| `submission/manuscript.md` | Generated. The submission text with legends at the end and no images |
| `submission/manuscript_with_figures.md`, `manuscript.docx`, `manuscript.pdf` | Generated (the Word and PDF files are not tracked by git). The reading version: each main figure and its legend sit where the text first cites it, and each supplemental figure sits with its legend at the end |
| `submission/figures/Figure*.png` and `.pdf`, `Supplemental_Tables_S1-S8.xlsx`, `DataS1_variant_catalog.tsv` | Generated |
| `results/` | Generated by `analysis/run_all.sh`. Files that hold case identifiers are listed in `results/README.md` |
| `submission/BUILD.txt` | Written by every build: date, interpreter and checksums of the inputs and outputs |

`results/A0_*`, `results/A0b_*`, `results/A0c_*`, `results/A2_*` and `results/A18_*` need bcftools, and A0, A0b and A2 the controlled-access data.
`analysis/run_all.sh` skips them when bcftools is missing and keeps the files that are there.

## Items removed from the working tree on 2026-11-26

The first manuscript (`manuscript/`), its figures (`results/figures/`, files `fig2_*` to `fig8_*`) and its two scripts (`analysis/figures.py`, `analysis/check_manuscript_numbers.py`) were removed from the working tree.
Each was byte-identical to its copy in `archive/v1_2026-11-26/`, which was checked before removal.
The files named `fig3_reclassification` and `fig2_carrier_frequency` of the first manuscript are not Figures 2 and 3 of the current manuscript.
