# Analysis plan: pathogenic germline variants in 10,389 TCGA cancers, 2026 re-analysis

This plan was written before any carrier-level result was inspected.
Choices that depend on results are marked as sensitivity analyses and reported as such.

## Why redo the 2018 study

The 2018 study (Huang et al., Cell 173:355) found 853 pathogenic or likely pathogenic (P/LP) variants in 8% of 10,389 cases.
Its main limits, and what this re-analysis changes, are below.

| 2018 limitation | 2026 response |
| --- | --- |
| Classification by CharGer v1 with ClinVar of 2016 and ExAC r0.3.1 (about 60,000 exomes) | ACMG/AMP classification by fastVEP with ClinVar of November 2026, gnomAD v4.1 (about 730,000 exomes), calibrated REVEL, SpliceAI, ClinGen gene-disease validity and gene constraint |
| Candidate set pre-filtered to a cancer-relevant list and then manually reviewed in IGV, which cannot be reproduced | Fully automated, rule-based selection and QC that anyone with the controlled-access VCF can rerun |
| 152 genes | 187 genes: the 152, ClinGen-curated hereditary cancer genes, ACMG secondary-findings cancer genes and further established genes |
| Gene-cancer association used other TCGA cancers as controls and ExAC only for single variants | Ancestry-adjusted Firth regression within TCGA plus ancestry-matched gnomAD v4.1 controls classified with the same engine, then combined |
| Loss of heterozygosity (LOH) from tumor and normal read counts, available only for prioritized variants | Allele-specific copy number from ABSOLUTE for every carrier, with the 2018 read-count calls as validation |
| Germline variants in blood or adjacent-normal DNA were not modelled for mosaicism | Allele-balance model that flags clonal hematopoiesis and tumor-contaminated adjacent normal samples |
| No tumor phenotype beyond expression | Homologous recombination deficiency scores, tumor mutation burden, aneuploidy, immune and survival endpoints |

## Data

- Germline calls: PanCanAtlas germline release 1.1 (GRCh37, GATK, VarScan2 and Pindel union), 10,389 cases, controlled access.
- Clinical: TCGA Clinical Data Resource (Liu et al., Cell 2018), including curated survival endpoints.
- Ancestry: genetic ancestry admixture fractions and exome principal components (Carrot-Zhang et al., Cancer Cell 2020).
- Tumor genome: ABSOLUTE purity, ploidy and allele-specific segments, MC3 somatic mutations, homologous recombination deficiency scores (Knijnenburg et al. 2018), mutation load, aneuploidy score.
- Expression: batch-corrected RNA-seq (EB++) and RPPA.
- Controls: gnomAD v4.1 exomes, ancestry-specific allele counts.

## Pipeline stages

1. Cohort sites: cohort allele counts rebuilt from genotypes because the source VCF lists carriers only.
2. Liftover to GRCh38, with reference-allele check and left-alignment.
3. Annotation with fastVEP (Ensembl 115) and supplementary databases, followed by candidate selection.
4. Carrier extraction for candidate sites, with read-level QC.
5. ACMG/AMP classification and a ClinVar evidence track, combined into a final tier.
6. Association, second-hit, phenotype and survival analyses.

## Definitions

- Final tier. A variant is P/LP when the engine calls it P or LP, or when ClinVar holds a P/LP assertion with at least two review stars and no conflicting interpretation.
  A variant that ClinVar calls B/LB with at least two stars is excluded even if the engine calls it P/LP, and the discordance is reported.
- Prioritized VUS. An engine VUS with at least one pathogenic strong or moderate item, or a ClinVar P/LP assertion of one star, in a panel gene.
- Carrier. A case with at least one P/LP allele that passes read-level QC (alternate reads at least 5, allele balance consistent with a heterozygous germline state, depth at least 10).
- Mosaic or contaminant flag. Allele balance below 0.30, or a binomial test against 0.5 with p below 1e-4 at depth above 30.
  Flagged variants are shown and analyzed separately, and the main tables exclude them.

## Pre-specified analyses

- A1. Carrier frequency per cancer type, with exact binomial confidence intervals, for the 2018 definition and the 2026 definition.
- A2. Reclassification of the 1,393 variants of 2018: engine call, ClinVar status then and now, gnomAD frequency, and reasons for any change.
- A3. Gene-by-cancer burden of P/LP carriers.
  Test 1: Firth logistic regression, cancer type versus all other TCGA cases, adjusted for sex and ten exome principal components.
  Test 2: gene-level aggregate allele frequency against gnomAD v4.1 non-Finnish European controls for the European-ancestry cases, using the same classification engine on both sides.
  Genes and cancers with fewer than three carriers are not tested.
  Multiple testing: Benjamini-Hochberg across all tested gene-cancer pairs, reported at 0.05 and 0.15 as in 2018.
- A4. Second hits.
  Loss of heterozygosity from ABSOLUTE allele-specific copy number at the variant locus, copy-neutral and deletion types, and biallelic inactivation with a MC3 somatic truncating or missense mutation.
  Enrichment against a null of germline heterozygous variants in genes outside the panel matched by cancer type.
  Concordance with the 2018 read-count LOH calls is reported.
- A5. Expression and protein effects in carriers, adjusted for purity and copy number, within cancer type.
- A6. Tumor phenotype: homologous recombination deficiency, mutation burden and aneuploidy by gene class.
- A7. Age of onset and overall and progression-free survival of carriers, stratified by cancer type, adjusted for sex, stage and ancestry.
- A8. VUS nomination: engine VUS with two or more independent lines of tumor evidence, namely second hit, low expression, and case enrichment.

## What would change the conclusions

- If the engine P/LP set is not mostly concordant with ClinVar on known variants, the engine track is reported with that discordance and the ClinVar track becomes the primary one.
- If gnomAD controls and TCGA controls disagree on a gene-cancer association, the association is called replicated only when both reach nominal significance in the same direction.
- Associations driven by a single recurrent variant are labelled as variant-level.
