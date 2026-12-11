# Pathogenic germline variants in 10,389 TCGA cancers revisited (2026 re-analysis)

This is version v2, the current one.
`VERSIONS.md` says how it differs from the superseded first version (v1, in `archive/`), which files are generated and which to edit.

This project redoes the analysis of Huang et al., Cell 173:355 (2018) with current classification tools, current databases and ancestry-matched controls.
The 2018 study found 853 pathogenic or likely pathogenic variants in 8% of 10,389 cases of 33 cancer types.
This re-analysis keeps its cohort (10,389 cases, of which 9 whose "normal" sample is a primary tumor are excluded) and its germline calls and replaces what ageing has made the weakest parts.

## About this repository

This repository holds the code, the unit tests, the aggregate result tables, the manuscript build and the manuscript itself.
It does not hold controlled-access data (dbGaP phs000178) or anything that links a case to a germline variant.
Left out, and listed in `.gitignore`: all of `data/` except `data/README.md`, the intermediate tables of `analysis/tables/`, the four per-case result tables named in `results/README.md`, the per-case tables of the archived first version, the run logs, and the Word and PDF builds of the manuscript.
The variant-level tables that are tracked (`results/A10_*`, `results/A15_*`, `results/A16_*`, `submission/DataS1_variant_catalog.tsv`) hold no case identifier, bin carrier counts (`1-2`, `3-4`, `5+`), and suppress per-variant tumor flags for variants with fewer than 3 carriers; `results/A18_*`, `results/A4c_variant_*`, and `results/A5b_*variant*` list recurrent alleles (`>= 3` evaluable/assayed carriers) only.
`scripts/check_no_case_identifiers.py` refuses any tracked or staged file (`.tsv`, `.csv`, `.gz`, `.xlsx`, `.docx`, `.pdf`, `.parquet`, etc.) that holds a TCGA barcode, a short cohort identifier or a per-case column; run it before every push (`.venv/bin/python -I scripts/check_no_case_identifiers.py --staged`); enable the tracked hook once per clone with `.githooks/install.sh`; CI runs the guard on every push (`.github/workflows/privacy-guard.yml`).
Without the controlled data the analyses and the manuscript build cannot be rerun from a fresh clone; the tracked tables and manuscript are the products of the commit.
`analysis/REVIEW.md` records ten code and method reviews, including the pipeline reruns and every error or limitation resolved.

## What changed

| 2018 | 2026 |
| --- | --- |
| CharGer v1, ClinVar 2016, ExAC r0.3.1, SIFT and PolyPhen | fastVEP ACMG/AMP engine, ClinVar of 2026-11-22, gnomAD v4.1, calibrated REVEL, SpliceAI, ClinGen validity |
| Candidates pre-filtered and reviewed by hand in IGV | Automated, rule-based selection and read-level QC that anyone with access to the data can rerun |
| Most severe consequence over all transcripts | One consequence per gene on the MANE Select or MANE Plus Clinical transcript (entries of alternative isoforms of such genes are not used), so short non-canonical transcripts no longer create loss-of-function calls and a neighboring gene's entry no longer stands for a variant |
| 152 genes, dominant and recessive together | 186 genes; 89 dominant predisposition genes by rule with an allele rule per mechanism; 54 recessive-class genes as negative control |
| Other TCGA cancers, plus ExAC for single variants, as controls | Ancestry-stratified exact tests within TCGA and against the ancestry-matched gnomAD expectation, with the gnomAD alleles classified by the same engine |
| LOH from read counts for prioritized variants only | ABSOLUTE allele-specific copy number for every carrier (one tumor sample type per case: primary, else blood-derived or metastasis), with WGD-stratified baselines, LOH subtype decomposition (deletion/CN-LOH/amplified), and empirical biallelic modeling at class, gene, gene-by-cancer, and variant levels |
| Expression only (within-cancer percentiles) | Copy-number- and purity-adjusted rank-INT RNA and RPPA protein expression (cis, trans-heterodimer, and MANE NMD-escape rules), homologous recombination deficiency, mutation burden, aneuploidy, age at onset, and survival |

## Layout

```
data/               inputs (controlled-access data is under controlled_access/ and controlled_derived/, mode 700)
scripts/            numbered pipeline stages, 2026 reference fetchers, and GDC companion table builder (see scripts/README.md)
analysis/           analysis plan (PLAN.md), the analyses A0 to A22 (including 2026 multi-omic, AI/VCEP/MAVE, structural, proteogenomic, and MSK-IMPACT replication modules), the rule-based dominant gene set, and review record (REVIEW.md)
results/            result tables and public de-identified catalogs (results/README.md says which are controlled-access)
portal/             serverless interactive PanCanGermline 2026 Web Atlas & Research-Use Tumor-Evidence Calculator (`portal/index.html`)
submission/         the current manuscript: template, build scripts, figures (Figure 1-9, S1-S9), supplemental workbook (70 worksheets: Contents and 69 tables), and Data S1-S3 (see submission/README.md)
tests/              unit tests
release/            built Zenodo release (gitignored): public tables of analysis/A22 and the files that scripts/zenodo_release.py uploads
archive/            superseded: code, results and manuscript of the first analysis (v1, archive/v1_2026-11-26/), before the gene set was redefined
VERSIONS.md         which version is current, what changed, what is generated
logs/               run logs
```

## Reproducing

1. Download the controlled-access files with `scripts/download_gdc_controlled.sh` (needs a GDC token tied to a dbGaP authorization for phs000178) and the open files with `scripts/download_open_pancanatlas.py`.
2. Create the environment with `uv venv .venv` and `uv pip install -r requirements.txt` (Python 3.12).
3. Run the stages listed in `scripts/README.md` (stage 2 needs the two chain files described in `data/README.md`; after a change of code or settings, delete the stage directory that should be redone).
4. Run `analysis/run_all.sh`. It builds the dominant gene set, runs every analysis and sensitivity analysis, and then calls `submission/build.sh`, which builds the figures, the supplemental tables and the manuscript (Markdown; Word and PDF need pandoc and a LaTeX engine such as tectonic on the PATH). The run stops with an error when a statement of the manuscript template is no longer supported by the results.
5. Run the tests with `.venv/bin/python -m pytest tests` and the linter with `uvx ruff check .` (configuration in `ruff.toml`).

Set `PY` to use another interpreter, for example `PY="$HOME/venv312/bin/python -I" analysis/run_all.sh`.
The first manuscript, its figures and its two scripts are in `archive/v1_2026-11-26/` only.

The controlled-access genotypes and everything derived from them stay on the machine that holds the dbGaP approval.
Only aggregate results and the variant-level catalog without individual identifiers are meant to leave it; `results/README.md` lists the per-case tables.

## Public data release

The comprehensive reclassification tables are too large for git and are not committed.
`analysis/A22_export_comprehensive_reclassification.py` writes them to `release/data/` without any case identifier.
Its default is `--scope all`: every candidate allele that the 2026 engine evaluated, in the panel genes and in the exome-wide loss-of-function and ClinVar P/LP candidates of the other genes.
`--scope panel` keeps the panel genes only, and the release build refuses such tables unless `--allow-panel-scope` says that this is a rehearsal.
`tcga_candidate_reclassification_2026.tsv.gz` gives each allele its ACMG/AMP call and criteria, final tier, 2018 class and a carrier bin of `0`, `1-2`, `3-4` or `5+`.
`gnomad_v4.1_panel_reclassification_2026.tsv.gz` has the gnomAD v4.1 exome variants of the panel windows classified by the same engine; it is the population reference and holds public data only.
`data_dictionary.tsv` describes every column, and `provenance.json` records the checksums, the counts at each filter, the commit and the annotation record.
No exact carrier count below 3 is published for any allele: a count of 1 or 2 is given as the bin `1-2` or left blank, and exact counts appear only from 3 carriers on.
Three tables of results list alleles with at least 3 carriers only (`A4c_variant_second_hits_main.tsv`, `A5b_rppa_variant_main.tsv`, `A5b_variant_expression_main.tsv`), and count in addition the carriers of an allele whose tumor shows a feature (LOH of a type, a somatic hit) and the cancer types among them.
These parts of a group of 3 or more carriers can be 1 or 2.
The per-case tables and the annotated site-level VCF are not released.

`scripts/zenodo_release.py` turns these tables, together with a `git archive` of one commit, into a Zenodo record.
A draft reserves the DOI of its record, so the README of the record can name that DOI only after the draft exists; the order is therefore:

1. `python3 -I analysis/A22_export_comprehensive_reclassification.py` (after the commit to release: the build refuses tables exported from another commit or from a tree with uncommitted changes)
2. `python3 -I scripts/zenodo_release.py build --version 2.0.0` (the first build names no DOI)
3. `ZENODO_SANDBOX_TOKEN=... python3 -I scripts/zenodo_release.py upload --version 2.0.0 --sandbox` (a rehearsal on sandbox.zenodo.org)
4. `ZENODO_TOKEN=... python3 -I scripts/zenodo_release.py upload --version 2.0.0` (creates a draft on zenodo.org and prints the DOI it reserved; nothing is published)
5. `python3 -I scripts/zenodo_release.py build --version 2.0.0 --doi 10.5281/zenodo.NNNNNNNN --force` (the same release, now naming that DOI)
6. `ZENODO_TOKEN=... python3 -I scripts/zenodo_release.py upload --version 2.0.0 --deposition-id <id of the draft>` (replaces README.md, provenance.json and MANIFEST.sha256)
7. `python3 -I scripts/zenodo_release.py publish --version 2.0.0 --yes` (after reviewing the draft at the printed link; registers the DOI and cannot be undone)

`--sandbox` uses sandbox.zenodo.org with its own token (`ZENODO_SANDBOX_TOKEN`), its own DOIs and its own state file; a draft id belongs to the site that created it.
`--deposition-id` names the draft to continue; a release that names a DOI is never uploaded into a new draft, because that draft would reserve another DOI.
`--deposition-id` cannot be combined with `--new-version-of`.
`upload` and `publish` re-read the deposition and refuse unless it reserved the DOI that the README names; `publish` also requires the files on Zenodo to equal the local files.
A later version is a new build without `--doi` (`build --version 2.1.0`), uploaded with `--new-version-of <id of the published record>`; steps 5 to 7 then follow for its draft.
A published version is never uploaded again.
The token needs the scopes `deposit:write` and `deposit:actions`.
It is read from the environment or from `~/.config/zenodo/token` (`token.sandbox` for the sandbox; mode 600), is sent only to the Zenodo host and never on a redirect, and is never printed or stored.
The record metadata is `.zenodo.json`.
The `submission/` directory (the manuscript text, its figures and supplemental tables, and the code that builds them) is left out of the source archive, because the manuscript goes to bioRxiv separately; `build --include-manuscript` keeps it.
The Data S1 to S3 files of that directory are byte copies of the files in `results/catalog/`, which stay in the archive.
The `archive/` directory (the superseded first version, with its first manuscript and variant tables from before the privacy sanitization) is never released.

`build`, `upload` and `publish` scan every file and every archive member with `scripts/check_no_case_identifiers.py` and audit every table of variants.
The guard refuses a TCGA barcode (also written with dots, underscores, spaces, other dashes, look-alike letters or zero-width characters), a short cohort identifier from `data/controlled_derived/samples.txt`, a per-case column (patient, case, sample, participant, aliquot, barcode) in any header position, and file or member names that hold an identifier.
It opens zip, tar, gzip, bzip2 and xz files by their content (nested, and whatever the name says), `.xlsx`, `.docx`, `.pdf` and `.parquet` files, and it refuses what it cannot open.
The audit refuses any integer-valued column of a table of variants that holds the exact count 1 or 2, except the few columns documented as no counts of the cohort (`EXEMPT_COLUMNS` in `scripts/zenodo_release.py`).
The one other exception is the parts of a group of the three tables named above (`GROUP_PARTS`): a 1 or 2 there is accepted only in a row where the group column of the same table (`carriers_seg`, `carriers_dual` or `carriers`) shows 3 or more.
These commands refuse to run without the cohort list unless `--no-cohort-list` says that the short-id layer may stay inactive.
`.githooks/install.sh` (once per clone) sets `core.hooksPath` to `.githooks`, so that `.githooks/pre-commit` runs the guard on the staged files of every commit.
`.github/workflows/privacy-guard.yml` runs it on every push and pull request with `--no-cohort-list`, because the cohort list is controlled-access data: the short-id layer is inactive in CI and the log says so.
The short-id layer therefore runs on the maintainer's machine, in the hook and in `scripts/zenodo_release.py`.

## The manuscript

`submission/manuscript.template.md` is the text to edit.
Numbers are placeholders in braces that `submission/build_manuscript.py` fills in from `results/`; the build also checks the statements that depend on a number without quoting it and stops when a rerun no longer supports one.
Items the authors still have to supply are marked `[TO COMPLETE: ...]` and are listed at the end of every build.

## Main results (details in `submission/manuscript.md`)

- Of the 853 pathogenic or likely pathogenic calls of 2018, 77% hold as variants and 56% are dominant predisposition alleles; a fifth of the losses are loss-of-function calls on a non-MANE transcript. Of the prioritized VUS, 54% are now pathogenic, 84% of those as carrier alleles of recessive-class genes.
- The 2026 rules also add alleles: of 731 P/LP carrier alleles in the dominant predisposition genes, 281 (38%) were never in the 2018 table, 95 of them in genes that were not on the 2018 panel; 38% of carrier cases have no allele that 2018 listed, and the looser frequency ceiling of 2026 explains only 6 of the 281 (`results/A2c_new_alleles.*`).
- In 89 dominant predisposition genes defined by rule, 6.8% of cases (706 of 10,380) carry a pathogenic allele against 4.2% expected from ancestry-matched gnomAD exomes classified by the same rules: an excess of 2.6 per 100 cases (2.3 to 2.9 calibrated across definitions; 2.9 with a 95% interval of 2.3 to 3.5 that includes the error of the calibration), 23.2 in pheochromocytoma and paraganglioma and 17.7 in ovarian cancer. Seventeen genes carry it, 61% of their carriers beyond the population frequency, and recurrent alleles carry a minority of it.
- Nineteen gene-cancer pairs exceed gnomAD at FDR 0.05 (over all 89 dominant genes × 33 cancers) and 11 are also enriched within TCGA after stratifying by sequencing centre and ancestry; four further established pairs (TP53 in adrenocortical carcinoma with p.R337H, RB1 in sarcoma, BRCA2 in pancreatic cancer, and PALB2 in stomach cancer) are suggestive at FDR 0.07 to 0.13.
- Carrier tumors show LOH at the locus 1.57 times the non-carrier baseline in dominant loss-of-function genes (1.56x after WGD stratification, gene log-fold r = 0.967; 1.64x for exact empirical biallelic hits) and not for VUS, benign variants, or recessive-class genes. Gene-, gene-by-cancer-, and variant-resolved second-hit scans (`A4c`) identify 9 dominant biallelic genes pan-cancer (rescuing MSH2), 14 significant within-cancer biallelic pairs (including 6 outside A3 burden FDR < 0.05, led by 6/6 LOH for CHEK2 in BRCA vs 3/23 outside BRCA, Fisher p = 1.8e-4, plus VHL in PCPG, NF1 in SARC, ATM in BRCA/LUAD/PRAD, PALB2 in STAD/BRCA, and BRCA2 in PAAD), and a variant-specific amplified-LOH hit at the recessive Slavic founder NBN c.657_661del (6/12 LOH, 7.35x, FDR = 0.0016; 5/6 amplified 8q21 LOH with deep NBN mRNA depletion -1.75 SD proving mutant-allele retention and amplification).
- Copy-number- and purity-adjusted rank-INT RNA and RPPA protein analyses (`A5b`) detect significant cis RNA shifts in 20/40 dominant and 13/34 recessive genes (separating constitutive heterozygous NMD from LOH-amplified depletion, uncovering CN-independent FH missense silencing and opposing PALB2 tissue shifts in STAD vs BRCA), validate 3'-UTR-intron-aware MANE 5'/3'/single-exon NMD-escape rules pan-panel (p = 2.3e-7 AD, 2.5e-8 AR) and within BRCA1 (c.5266dup and c.68_69del escape decay despite 88% LOH vs internal NMD alleles), demonstrate a monotonic SpliceAI VUS RNA dose-response, and use RPPA proteomics to expose missense protein destabilization in MSH2 and CHEK2, asymmetric MutS-alpha trans-depletion (MSH2 P/LP depletes MSH6 protein at -1.78 SD, p = 1.6e-9, while MSH6 P/LP spares MSH2), and two protein-depleting prioritized VUS (CHEK2 p.R474H, independently damaging in MaveDB, and ATM p.R2912G, both prioritized-VUS FDR = 0.0058).
- Tumors of BRCA1, BRCA2, PALB2, RAD51C, RAD51D and BRIP1 carriers are homologous recombination deficient when the tumor has LOH at the locus (+1.07 SD against tumors with the same LOH state) and not otherwise (+0.07); 39% have no LOH.
- As evidence for classifying a variant, LOH has a likelihood ratio of 2.4 as observed and 1.4 to 1.6 within five strata of the locus baseline; later ClinVar classifications reproduce an enrichment of about 1.5. The composite of four evidence lines (5.7 as observed, 4.2 between missense variants) is 2.2 within genes overall (1.7 in loss-of-function genes, 1.6 against ClinVar benign missense, 1.4 without the frequency line, and 1.0 for missense variants seen once), does not separate later-pathogenic from later-benign variants within genes, and does not track MaveDB functional assay damage scores.
- After excluding 14 extreme WGA/sequencing constrained-pLoF outlier normals and stratifying by centre, ancestry, and normal DNA analyte, the exome-wide scan finds no convincing novel predisposition gene (2 pairs at p < 0.001 vs 1.5 expected under permutation, empirical FDR 75%; the sole non-panel FDR < 0.05 hit is a single-allele NBPF1 call in a segmentally duplicated family).
- The excess is not portable: it falls with age at diagnosis (6.0 per 100 under 45, none at 75 and over), is absent in East Asian cases, differs between sequencing centres and normal-sample analytes (recessive factor 0.97 in genomic DNA vs 0.67 in WGA, p = 0.005), and shifts by 0.12 per 100 with the choice of gnomAD subset (UK Biobank supplies 57% of the exomes). Continuous per-gene allele-frequency admixture and Ashkenazi Jewish / Finnish sub-ancestry modeling shifts calibrated excess by <=0.05 per 100 (`A20b`), and cancer-stratified CMH blood-vs-tissue normal auditing confirms strict VAF >=0.30 QC removes age-shifted low-VAF CHIP (canonical CHIP low-VAF CMH OR = 3.59, p = 0.0009; cancer+sex-adjusted +9.3 yr, p = 1.6e-23 vs strict TP53 CMH OR = 0.51, -6.0 yr).
- **2026 AI + ClinGen VCEP + 17-gene MaveDB upgrade (`A16b`, `A17b`)**: Combining calibrated AlphaMissense (Bergquist & Pejaver 2025), 16 ClinGen Cancer VCEPs, MANE NMD-escape PVS1 attenuation, ACMG SVC v4.0 points, and 21 strict 5-fold out-of-fold Brnich OddsPath-calibrated MaveDB assays (capped at Strong +/-4 pts; >151k variants) boosts ClinVar-independent missense recall >4x (12.2% -> 50.9% overall at 99.65% precision; 59.4% at 0/629 benign FP in 16 MAVE genes; 31.6%/42.2% completely Zero-ClinVar without PS1/PM5) while downgrading 52.3% (3,234/6,180) of the VUS of dominant genes to LB/B.
- **Mutational signatures, epigenetics, 3D structural proteomics, CPTAC mass spectrometry, subtypes & epistasis (`A4d`, `A5c`, `A5d`, `A6c`, `A6d`)**: Sequence-only ID6/SBS3 validates LOH-dependent HRD without copy-number circularity (+1.13 SD ID6, p = 5.8e-17; HR-other and NBN 657del5 are null), non-parametric tests confirm somatic-LOH unmasking of recessive base-excision repair signatures (MUTYH + 1p34 LOH C>A MWU p = 5.5e-5, FDR = 0.0005; SBS36 14.6% vs 0.82% without LOH, MWU p = 0.011, FDR = 0.037; MBD4 + 3q21 LOH CpG>T MWU p = 0.015, FDR = 0.045), BRCA1 germline P/LP shows 0/61 somatic promoter hypermethylation (p = 0.036; LoF-phenocopy-cleaned HRD +1.21 SD and LOH-dependent PARPi-7 +0.30 SD, p = 0.0035), AlphaFold 3D buried-core localization drives in vivo missense RPPA protein destabilization after CN+purity+geneFE+variant-clustered adjustment (-0.84 SD, p = 0.0078; 1-obs/variant p = 0.0011), matched CPTAC-TCGA mass spectrometry (225 tumors x 157 proteins) confirms cis depletion pan-class (-0.74 SD, p = 0.0095) and in RPPA-absent amplified-8q21 NBN (-1.72 SD, FDR = 0.014; BRCA1 nominal FDR = 0.073), and PanCanAtlas subtype/epistasis modeling identifies 7 subtype associations and 2 TMB-adjusted Firth epistasis pairs at FDR < 0.05 (BRCA1 with PIK3CA in breast cancer and MSH6 with CIC in endometrial cancer; three more breast cancer pairs lie between 0.05 and 0.10) (while immune and biallelic survival panels are null after FDR).
- **Constructive ACMG v4 tumor model, 17,152-patient MSK-IMPACT external replication, and community resources (`A10c`, `A13b`, `A21`, `portal/`)**: Evaluated strictly within shared genes via Mantel-Haenszel pooling, calibrated context-gated Bayesian tumor criteria (>= +2 pts) achieve Moderate strength across all LoF (MH LR 4.42), missense (6.31), singletons (10.46), out-of-time ClinVar missense (7.35, AUC 0.71), and 16-gene MaveDB missense (7.08). In 17,152 MSK-IMPACT patients (497,003 germline calls), exact Gene x Cancer MH replicates segment-level Any LOH (LR 1.41), upgrades allele-specific Loss_of_WT to 2.10 (yet >60% background stays neutral at 1.42), confirms benign-leaning Loss_of_Mut (LR 0.59), and replicates breast-specific CHEK2 selection (30/49 Loss_of_WT, 3.85x vs non-breast het p = 2.5e-4) and biallelic MMR MSI-H (80.0% vs 3.1%, p = 9.4e-15). Public community resources include the 17,402-gene x 33-cancer TCGA exome-wide LOH background atlas, enriched 2026 variant atlas, interactive `portal/index.html`, and local dbGaP companion builder `scripts/build_gdc_case_catalog_2026.sh`.

Ten reviews of the code and the method found and resolved real errors, with full pipeline reruns after the fourth to the tenth review; the fixes are covered by unit tests, and the full audit record is in `analysis/REVIEW.md`.
