# Code and method reviews

The second review describes version v1 as it was before it was archived, and the third review describes the change to the current version v2 (see `VERSIONS.md`).
The fourth review describes the fixes after which the whole of v2 was rerun from the liftover stage; it lists the numbers before and after, and the numbers of the earlier reviews describe the earlier runs.
The fifth review (2026-11-27) found one more code error, reran v2 from the carrier extraction, and changed how several results are reported.
The sixth review (2026-11-28) conducted a line-by-line four-stream audit across every script, analysis, figure, supplemental table, manuscript sentence, test, and privacy guard, fixed every code, statistical, methodological, visual, and privacy defect, reran Stages 4a/5/6 and all analyses A0 to A20, and rebuilt the entire submission package.
In the second review, `manuscript/`, `results/figures/`, `analysis/figures.py` and `analysis/check_manuscript_numbers.py` mean the first manuscript and its files, which are now only in `archive/v1_2026-11-26/`.
The current manuscript is checked by `submission/build_manuscript.py`, which stops when a result no longer supports a sentence.
The tenth review (2026-12-10) read the whole repository, found errors that changed results, reran every analysis from `A0` to `A22`, and rebuilt the portal, the submission and the release tables.
Numbers of supplemental figures and tables in the reviews are those of the manuscript at the time of each review.
On 2026-12-11 the supplemental items were renumbered in the order of their first citation: figures S6, S8, S3, S7, S9, S2 and S4 became S2, S3, S4, S6, S7, S8 and S9, and tables S8, S5 and S7 became S5, S7 and S8.

## Second review, 2026-11-25

This records the second review of the code and the scientific method, what was found, and what was changed.
The first review is summarized in the Discussion of the manuscript.
Every number in `results/` and `manuscript/` was regenerated with `analysis/run_all.sh` after the fixes, and `analysis/check_manuscript_numbers.py` (86 checks) confirms the manuscript text matches the results.

### Errors that changed results

1. The primary-tumor "normals" were never excluded.
   `normal_type` is the TCGA sample-type code.
   `pandas.read_csv` turned `"01"` into the integer 1, so the filter `astype(str) != "01"` kept all of them.
   Nine cases have a primary tumor as the "normal" aliquot, eight of them carried P/LP calls (51 rows, for example MLH1 and a PIK3CA hotspot allele in one case), which are somatic.
   The methods already said these cases were excluded.
   Fixing this moved the cohort from 10,389 to 10,380 cases; the carrier frequency is 834 of 10,380 (8.03%) against 5.93% expected, and no significant gene-cancer pair changed.
   They are now dropped from the cohort (`load_samples`) and from the carriers (`load_carriers`), so the analysed cohort is 10,380 cases.
2. One allele could give two carrier rows for the same case, because the source VCF is a union of callers (364 duplicated rows).
   `A10` counted each row as a carrier, so a single carrier could satisfy the two-carrier frequency line.
   `load_carriers` now keeps one row per allele and case, preferring the row that passes QC.
3. The A10 frequency line expected `f * n` carriers for allele frequency `f`, where a person carries with probability about `2f`.
   It now uses `stats_lib.carrier_enrichment_p`.
4. A MC3 "somatic hit" at the carrier's own germline variant counted as a second hit (5 of 69 carrier-gene pairs, three of them in the primary-tumor "normal" case or equivalent).
   A4 now removes MC3 calls at the carrier's own site.
5. A1 compared the sum over genes of carrier probabilities with the number of people who carry at least one allele.
   It now uses the probability of at least one carrier.

### Scientific confounding that the headline likelihood ratio did not address

The tumor-evidence likelihood ratio of 4.9 compared 653 pathogenic variants, 80% of them truncating, with 2,816 benign-like variants, all missense.
Truncating alleles lose expression and are called pathogenic for reasons unrelated to tumor evidence, so the ratio mixes variant class with pathogenicity.
After the fixes the all-variant ratio is 5.2 (4.3 to 6.3).
Among missense variants alone it is 3.3 (2.0 to 4.9), and comparing singletons with singletons (the lines other than frequency have more chances to fire in a variant with more carriers) it is 1.6 (0.6 to 2.9), which the data cannot separate from no information.
`A10` now reports both matched ratios (also per sequencing centre in A13), and the manuscript, abstract and README state the matched ratio as the one that applies to a missense variant of uncertain significance and downgrade the proposal to supporting-level evidence at most.
In the out-of-time validation (A15) dropping the frequency line changes nothing (AUC 0.72 either way), so it is not circular with the ClinVar benign labels, but the missense result rests on 37 later-pathogenic variants, and among rare missense variants seen once, without the frequency line, it is 2.0 (0.4 to 14.1) with AUC 0.58.
`A15` now reports these sensitivity sets.

### Smaller changes

- `A4b` tested retained against all LOH tumors, including those at 0.4 to 0.6 that carry no information about the retained allele; it now tests retained against retained plus lost.
- `A9` counted monoallelic MUTYH carriers as ACMG secondary findings, which ACMG returns only for biallelic carriers.
- `08_classify_carriers.py` reused the name `multi` for two different things; renamed (output verified identical).
- `05_fetch_gnomad_panel.sh` let `tabix` write 24 remote index files into the project root; it now runs in `data/public/reference/gnomad_v4.1_panel/tbi_cache`.
- New tests: primary-tumor normals read back as integers, one row per allele and case, cohort exclusion, and the carrier expectation.

### Checked and found correct

Liftover logic and the chain-file block rules, the final-tier rule (PM2 is emitted as `PM2_Supporting`, so it never counts as moderate), Benjamini-Hochberg with a fixed family size, the stratified exact test and the Poisson-binomial tail (both covered by tests), the gnomAD controls (no multi-allelic records; PM2 fires on rare gnomAD variants too, so cases and controls are not classified asymmetrically; only 24 of 154 engine-only carriers depend on PM2), A12 (no biallelic cases, 0.2 expected), and the gene-cancer associations (the significant pairs are the textbook ones).
The somatic second hit is weaker than the first version claimed: 1.28 (p = 0.047) after the same-site fix, and 1.24 (p = 0.06) when the expectation is matched on tumor mutation burden (new in A4); the manuscript now says LOH is the second-hit signal that holds.

### Open items

- An independent cohort with germline and tumor data remains the main missing replication.
- The ABSOLUTE LOH baseline and the somatic baseline condition on cancer type, not on purity or ploidy.
- About 3.8% of P/LP carrier rows sit at ambiguous multi-allelic sites and are dropped, which biases the excess over gnomAD downward (the gnomAD side keeps every allele).
- In the 2018 catalog the variant allele is retained at LOH in 78% of tumors even for variants no longer P/LP, so that statistic does not separate pathogenic from non-pathogenic alleles, and the 2018 selection may have used tumor evidence.

## Third review, 2026-11-26: gene set, mechanism, and the validations of the tumor evidence

This review was made while the manuscript was assembled for submission.
It changed the primary analysis set and removed two results of the first manuscript.
The results of the first manuscript are kept in `archive/v1_2026-11-26/`, and the Linux environment used here reproduced all 63 of its result files before any code was changed.
Every number in `submission/manuscript.md` is filled in from `results/` by `submission/build_manuscript.py`, which also stops when a rerun no longer supports a sentence.

### Errors and design flaws that changed results

1. The primary "established dominant" gene set was not a set of dominant predisposition genes.
   A gene entered it when the 2018 table called it a tumor suppressor or an oncogene, and inheritance was read from the 2018 table before ClinGen.
   FANCM and COL7A1 (recessive by ClinGen; the methods said COL7A1 was excluded), MPL and TSHR (their pathogenic alleles here are carrier alleles of recessive non-cancer disease) and others were counted as dominant, about 150 of 834 carriers.
   The set is now built by rule (`analysis/primary_gene_set.py`, `analysis/gene_panel/primary_set_v2.tsv`): 89 genes, 32 removed and 2 added.
   Carriers are 671 of 10,380 (6.46%) against 3.98% expected; the excess is 2.49 per 100 (2.77 calibrated), against 2.11 (2.74) for the first set, which is kept as the sensitivity tag `panel_v1`.
2. Loss-of-function alleles were counted in genes that predispose through gain of function or through domain-specific missense alleles (ALK 5 of 5 alleles, POLE 15 of 16), because the engine applies PVS1 without a mechanism check.
   `common.off_mechanism` now gives such alleles their own tier, in the cases and in the gnomAD controls alike; it removes 1,251 of 7,328 engine P/LP calls in primary-set genes in gnomAD.
   The mechanism labels of RUNX1, GATA2, ETV6, CEBPA, PAX5 and TERT (loss of function, not gain of function) were corrected.
3. The out-of-time validation (A15) and the functional-assay validation (A16) were inflated by a scoring gap.
   The second-hit table (A4) held only variants of P/LP, prioritized VUS or VUS tier, so a variant with a benign final tier had "no LOH" and "no somatic hit" by construction, and the variants that ClinVar later called benign are mostly of that tier.
   A4 now scores benign variants too.
   The out-of-time likelihood ratio of two or more lines went from 11.4 to 3.6 (2.3 to 5.3) for all SNVs and from 12.6 to 1.5 (0.2 to 3.2) between missense variants; among missense variants the association of LOH with assay damage went from +0.29 SD (p = 0.004) to +0.17 (p = 0.09) and that of a somatic hit from +0.43 (p = 0.025) to +0.04 (p = 0.81).
4. The likelihood ratio of LOH did not account for where pathogenic variants sit.
   The baseline LOH rate at the locus in non-carrier tumors of the same cancer type averages 31% for tumors with a pathogenic variant and 18% for tumors with a benign-like variant.
   `A10b_loh_lr_baseline.py` reports the ratio within strata of the baseline: 1.67 (1.50 to 1.85) for all pathogenic variants, 1.54 (1.27 to 1.87) for missense and 1.44 (1.10 to 1.82) for missense variants seen in one carrier, against a crude 2.5.
   Out of time, LOH is 1.5 times its baseline for later-pathogenic variants and 1.1 for later-benign variants.
5. The HRD shift "with a second hit" was confounded by LOH itself, since the HRD score counts LOH segments.
   `A6b_loh_matched_phenotype.py` compares each carrier with non-carrier tumors of the same cancer type and the same LOH state at the same locus.
   For the six strong HR genes the matched shift is +1.09 SD with LOH and +0.06 without; for ATM, CHEK2, NBN, FANCA and FANCM it is +0.07 with LOH, so the +0.51 of the first manuscript belonged to the LOH and not to the carriers.

### Additions

- `A2b_reclass_primary_set.py`: of the 853 pathogenic calls of 2018, 654 are P/LP as variants and 479 are dominant predisposition alleles; of the 286 prioritized VUS that are now P/LP, 244 are alleles of recessive-class genes and 6 are dominant predisposition alleles.
- `A2c_new_alleles.py`: follows the 2026 P/LP carrier alleles back to the 2018 table; of 692 carrier alleles of the primary set, 270 (210 of 524 unique alleles) were never listed in 2018, 78 of them in genes that were not on the 2018 panel.
- Variants are shown with their protein change wherever they appear: `common.one_letter` turns HGVSp into one-letter form (p.Q1756Pfs*74, p.? for splice alleles), and the columns `hgvsp_one_letter` are in `results/A18_variant_excess.tsv`, the catalog (Data S1) and `results/A2b_variant_fate.tsv`; the labels of Figure 3B and the Results text use it.
- `A18_variant_excess.py`: the excess by allele; 36 P/LP alleles of the primary set recur in three or more cases (156 carriers against 48 expected from ancestry-matched gnomAD), 15 of them not in the 2018 table.
- `A19_gene_cancer_counts.py`: the complete gene-by-cancer table behind Figure 4 (343 of 2,937 combinations have a carrier, in all 33 cancer types; A3 had listed only the 114 with two or more carriers, and the earlier pair heatmap drew only the 21 at FDR 0.05); it is checked against the gene totals of A1 and the pairs of A3.
- `A17_engine_benchmark.py`: against ClinVar assertions of two or more stars the engine finds 94% of loss-of-function and 11% of missense P/LP variants and calls 4 of 30,083 benign variants P/LP.
- Gene-level observed and expected carriers (`A1_gene_excess_<tag>.tsv`); 17 genes carry the excess.
- The survival set "any dominant P/LP" now holds the primary set only (it had included the recessive-class genes of the phenotype gene sets), and A6 reports carriers without a second hit.
- New tests in `tests/test_primary_set.py`; 41 tests pass.

### Observed and left as stated limitations

- With the read criteria of 2018 the excess doubles (5.05 per 100) and the recessive-gene control rises to 1.10: the excess is conditional on read-level quality control.
- MBD4 has 17 carriers against 33 expected because two frameshift alleles at one homopolymer run, 70% of its gnomAD expectation, are absent from the TCGA calls; SDHA is also below expectation. The recessive-gene control averages over such gene-specific differences and does not remove them.
- HOXB13 and other established genes without a dominant ClinGen cancer-panel curation are outside the primary set by rule.
- The numbers carried from the first manuscript without re-derivation here are the recovery of 1,392 of 1,393 variants of 2018, the correlation of allele fractions with the 2018 read counts (r = 0.946) and the CrossMap comparison (28,282 sites); they need bcftools and the controlled-access VCF.
- `results/A2_reclassification_variants.tsv` holds case barcodes and is a controlled-access table; `results/README.md` now says so.


## Fourth review, 2026-11-26: independent read of all code, and the pipeline rerun that followed

Three reviewers read the code independently and read-only: the libraries and pipeline stages (`scripts/`, `analysis/common.py`, `analysis/primary_gene_set.py`), the analyses A0 to A12, and the analyses A10 to A19 with the submission build and the manuscript text.
The statistics of A1, A3, A4, A5, A6, A6b, A7, A8, A9, A10, A10b, A11 to A13, A15 to A19 were re-implemented or recomputed independently and agree with the result tables.
The findings that changed carrier counts were then fixed, the pipeline was rerun from stage 2, and a fourth reviewer read the fixes before the rerun was used; that reader found five further problems in the fixes, and checking the rerun found one more (non-MANE isoform entries), all fixed below.

### Effect of the fixes on the results

| | Before | After |
| --- | --- | --- |
| Carriers of the primary set | 671 of 10,380 (6.46%) | 695 (6.70%) |
| Expected from ancestry-matched gnomAD | 412.6 (3.98%) | 432.7 (4.17%) |
| Excess per 100 cases (calibrated) | 2.49 (2.77) | 2.53 (2.83) |
| Genes carrying the excess | 17 | the same 17 |
| Gene-cancer pairs above gnomAD at FDR 0.05 (also within TCGA) | 21 (11) | 22 (11), TP53 in adrenocortical carcinoma added |
| 2018 P/LP calls that hold | 654 | 656 |
| Losses of 2018 calls from a loss-of-function call only on a non-MANE transcript | 66 of 199 | 43 of 197 |
| ABSOLUTE and HRD coverage, melanoma and leukemia | 109 of 470 and 0 of 142 | 464 and 118 |

The headline excess is robust to the fixes; the gene-level picture is not identical: LZTR1 has 36 carriers (23 before), MEN1 6 (1), TP53 17 (13), CDKN2A 10 (8).
TP53 p.R337H, the founder allele of adrenocortical carcinoma, was tiered uncertain because of the "low penetrance" term in its ClinVar string; both TP53 carriers in adrenocortical carcinoma carry it.

### Fixed in this review

1. **One transcript per variant at overlapping or adjacent genes** (fastVEP `--pick`).
   fastVEP is now run with `--pick-allele-gene`, one consequence per allele and gene, and `annot_lib.choose_entry` picks the entry per variant: the entry of the gene that the 2018 call names (A2), an entry that makes the site a candidate (stage 4a), an entry of a panel gene, the most severe consequence.
   The gene-level fields (gnomAD constraint, ClinGen) are read for the chosen gene (`annot_lib.gene_entry`), not for the first gene listed; SpliceAI and ClinVar, which belong to the variant, no longer make an upstream or downstream entry of a panel gene a candidate.
   The 2018 gene decides in A2 and A2b (`resolve_gene`), so a 2018 NTHL1 call is no longer counted as TSC2.
2. **MANE rule made explicit.** With one entry per gene, a variant that lies in an exon that only an alternative isoform has (for example TP53 p.N278S on ENST00000413465, in a part of the gene with a very low allele number in gnomAD) gets an entry on that isoform.
   `annot_lib.mane_eligible` drops the entries of non-MANE transcripts of genes that have a MANE Select transcript (`analysis/gene_panel/mane_select_genes.txt`, built from the Ensembl 115 GFF3 by `scripts/00b_mane_select_genes.py`), on the case side, the gnomAD side and for the 2018 table.
   Found while checking the first rerun: TP53 had 12.4 expected carriers instead of 3.3 because of this one allele.
3. **ClinVar strings with a modifier** are read as their pathogenicity terms (`annot_lib.clinvar_class`): `%2C_low_penetrance`, `,_risk_factor` of the 2018 release, `&drug_response`, `&other`, `/Likely_risk_allele` and the rest; tests cover the TP53 string and the 2018 forms.
4. **One tumor sample type per patient** (`scripts/tumor_sample.py`): the primary tumor (01) when any open file has one, otherwise the blood-derived tumor (03, 09) or the metastasis (06), the same in ABSOLUTE, HRD, aneuploidy, RNA-seq, RPPA and MC3 (MC3 keeps the chosen type when it holds that sample and otherwise its best type).
5. **The Ensembl chain has no block for hg19 chr17:33,998,439-36,998,008** (17q12, about 50 protein-coding genes, none on the panel).
   The UCSC hg19ToHg38 chain is used as a fallback only inside that region and only for chains of score 1e9 or more; 29,119 alleles were lifted, 27,600 passed the reference check, and the records carry the INFO flag `LIFTFB`.
   Used everywhere, the fallback lifted alleles in repeats and pericentromeric sequence that pass the reference check by chance, so it is restricted.
   A0 now lists the panel genes without a lifted site (none).
6. **Failures are no longer swallowed and outputs are atomic**: `05_extract_carriers.py` checks the exit codes of bcftools, stages 2, 3, 4, 5 and the gnomAD controls write to a temporary file and rename it, the functions that `xargs bash -c` runs in `02_run_liftover.sh` and `05_fetch_gnomad_panel.sh` have `pipefail`, and `07_gnomad_controls.py` checks fastVEP.
7. **LOH and the second-hit state are missing, not false,** when the tumor has no copy-number segment at the locus (A4, A5, A6, A10).
8. **One loss-of-function definition** (whole terms; `splice_donor_region_variant` is not loss of function) in the allele rule, A10, A15, A16, A18 and A2c, and the `Very_Strong` suffix of an ACMG item is read.
9. Earlier fixes of this review: the A2b gene label, the manuscript statements that the tables did not support, the add-one A8 estimate, Firth step-halving, `run_all.sh` exiting with an error when the build fails, lint, and `scripts/check_no_case_identifiers.py`.

### Open: smaller

- `00_build_gene_panel.py` reads the ClinGen export of 2026-10-11 from `~/Projects/fastVEP`, while `primary_gene_set.py` reads the release of 2026-11-26 in `data/public/reference/clingen`; the newer one adds dominant cancer-panel curations for SCG5 and SMARCAL1, which are not on the panel.
- `seg_lib.state_at` uses a backward as-of lookup, so a long segment is hidden behind a short overlapping one (63 overlapping pairs in 1.77 million segments).
- The locus baseline of A4 and `seg_lib.baseline_loh` includes the carriers' own tumors although the text says non-carrier tumors; the effect is under about 1.5 points for recurrent alleles.
- Stage-1 and stage-4 sites with a mixed `<DEL>,G` record are dropped whole.
- A ClinVar assertion belongs to the variant, so at the edge of a gene a neighboring gene's pathogenic assertion can be credited to an intronic or untranslated entry of a panel gene; rare, and the same on the case and gnomAD sides.
- `A2_reclassify_2018.py` takes `moi_class` from the 2018 labels, so the keys `plp_2018_in_dominant_genes` and `..._still_plp` of its summary disagree with A2b and are not used in the manuscript; `plp_2018_not_in_clinvar` counts only the empty string.
- The code that lifted the 2018 table to `data/controlled_derived/reclass2018/sites38.vcf.gz` and wrote `mapping.tsv` is not in `scripts/`; only its annotation (`03b_annotate_reclass2018.sh`) is. The 2018 sites were lifted with the Ensembl chain alone.
- `A18_variant_excess.py`: alleles absent from the gnomAD table get expectation 0 and p = 0 exactly.
- `A10_vus_nomination.py`: for missense variants seen once the frequency line has no events in either set and the continuity correction gives a likelihood ratio of 23.08 (Table S7A); the figure skips it.
- `build_supplementary_tables.py`: Table S7G bins the number of carriers but leaves `p_freq` and `gnomad_max_af`, from which the exact count can be recovered for most variants; this is a count, not an identifier.
- Figure S4C derives the standard error from the p-value instead of reading it; the "n =" labels in Figure S2 D and E touch the dashed lines; Figure 5B does not draw SDHD (5 carriers, below its 8-carrier filter) that the text lists.
- `csq_entries` drops malformed CSQ entries silently (none in the gnomAD file).
- The citation of Mersch et al. 2018 for "a quarter of VUS reclassified" could not be checked offline.
The counts in this list come from the reviewers' own checks of the first run and are not regenerated by `analysis/run_all.sh`.

## Fifth review, 2026-11-27: four independent reviewers, one more code error, and what the controls and the validations support

Four reviewers worked read-only and independently: the pipeline stages and libraries (`scripts/`, `analysis/common.py`, `analysis/primary_gene_set.py`), the statistics of A0 to A9, the validations and the submission build (A10 to A19, `submission/`), and a hostile science review of the manuscript (control design, gene and pair results, tumor evidence, reclassification, citations).
Every reviewer reproduced the headline carrier count and the expectation, the 17 genes, the 22 gnomAD pairs and the 11 pairs also within TCGA.
No reviewer found a fatal flaw.
Each finding below was reproduced from the project's own tables before anything was changed.

### Effect of the rerun on the results

The rerun started at the carrier extraction (stage 4b) and went through stage 5, the sample table and every analysis.

| | Before | After |
| --- | --- | --- |
| Carriers of the primary set | 695 of 10,380 (6.70%) | 704 (6.78%) |
| Expected from ancestry-matched gnomAD | 432.7 (4.17%) | 432.7 (unchanged: the control side was not touched) |
| Excess per 100 cases (calibrated) | 2.53 (2.83) | 2.61 (2.90) |
| Recessive-gene factor | 0.928 | 0.931 |
| Genes carrying the excess, gnomAD pairs, pairs also within TCGA | 17, 22, 11 | the same |
| P/LP carrier alleles of the primary set, of them not in the 2018 table | 718, 288 | 729, 294 |
| 2018 read criteria alone: carriers, excess per 100 | 962, 5.10 | 973, 5.20 |
| HRD shift of strong HR gene carriers with LOH, without | +1.09, +0.07 | +1.07, +0.07 |

### One code error

1. **Allele depths were misread for VarScan genotypes and at merged multi-allelic records** (`scripts/05_extract_carriers.py`).
   The union VCF has three layouts of AD: GATK and Pindel (reference then one value per alternate allele), VarScan (the alternate count alone, with the reference count in RD), and merged multi-allelic records (the AD of one source record, two values, whatever allele index the genotype names).
   The parser read `AD[k]` for allele k and set both counts to -1 when it failed, so 43,303 of 264,919 carrier rows (16%) had no read counts and failed every read-level criterion, among them 40 of 141 rows at allele-consistent multi-allelic sites of the primary set.
   `read_counts` now handles the three layouts and the extraction was rerun (about 30 minutes); 9 carriers were added (695 to 704), all at multi-allelic sites, and nothing else moved.
   Four unit tests cover the layouts (`tests/test_extract_carriers.py`).

### Reported differently (results that were right as computed but said more than they support)

2. **The recurrent-allele contrast was a selection artifact** (A18, Figure 3B).
   Alleles with three or more carriers hold 163 carriers against 49 expected from their own expectations, but alleles are chosen for recurring, which selects high counts.
   Over all 7,239 P/LP alleles of the primary set that gnomAD holds, 21 alleles are expected to reach three carriers and to hold 107; 36 alleles and 157 carriers are observed.
   The recurrent alleles hold about 56 excess carriers, 21% of the 271 in excess, and not the larger share that the first wording suggested.
   A18 now computes this null, gives Benjamini-Hochberg q values over the alleles, and gives alleles absent from gnomAD the control floor instead of p = 0.
3. **The missense likelihood ratio of the composite mixed gene composition and the frequency line into the evidence** (A10).
   36% of the benign-like set sits in gain-of-function genes (POLE, SAMD9L, ALK, SAMD9, POLD1, RHBDF2) where the LOH line cannot fire, against 10% of the pathogenic missense variants, and a pathogenic call rests partly on absence from gnomAD, which the frequency line reads.
   Within genes (Mantel-Haenszel over genes, `stats_lib.mh_risk_ratio_detail`) the ratio between missense variants is 2.0 (1.1 to 3.3), 1.4 (0.6 to 2.6) without the frequency line and 1.0 (0.3 to 2.1) for variants seen once, against 4.2 (2.5 to 6.4) unadjusted.
   The conclusion that the composite is not usable as a criterion gets stronger; the baseline-adjusted LOH ratio (1.7, 1.6 within genes in a recomputation by the reviewer) is unaffected.
4. **The out-of-time composite was not tested within genes** (A15).
   Later-pathogenic variants sit in LZTR1, NF1, ATM and MBD4, later-benign ones in BRCA2, CDH1, TSC2 and PTCH1.
   A conditional logistic regression with one stratum per gene gives an odds ratio of 1.48 (0.91 to 2.42; p = 0.12; 30 genes with both outcomes) against 1.84 (1.20 to 2.81) adjusted for loss-of-function status only; the text no longer says that the composite still separates the classes.
5. **The functional validation led with two selected lines** (A16).
   The pre-specified composite is null among missense variants (+0.08 SD per line, p = 0.16); the frequency line survives Bonferroni correction for four lines (p = 0.007) and LOH does not (p = 0.14).
   The text, Figure S4C and the build guard now say so.
6. **"The excess doubles under the 2018 read criteria, which is consistent with clonal hematopoiesis" was wrong** (A20).
   Of the 340 P/LP rows that only the 2018 criteria admit, 263 sit at six alleles (RAD51D c.263+2T>G alone in 165 rows) that recur at a median allele fraction of 0.24, and 281 at sites that the recurrent-site rule of the strict criteria flags; CHIP and tumor DNA in the normal would scatter over sites and people.
   With the 2018 read criteria plus the recurrent-site rule the calibrated excess is 3.0 per 100 and the recessive-gene factor 0.98, against 2.9 and 0.93 with the strict criteria, so the excess does not depend on the allele fraction floor once recurrent sites are removed.
7. **The recessive-gene factor was described as call-set sensitivity**, and it is that and something else (A20).
   At alleles that gnomAD holds the factor is 0.83; alleles that gnomAD does not hold have an expectation of zero, and 28% of the primary-set carriers but 12% of the recessive-class carriers have one.
   Calibrated within each class the excess is 1.5 per 100 at held alleles and 1.4 at novel alleles (196 carriers against 47 implied by the recessive-class rate), 3.0 in all, which agrees with the single factor.
   The calibrated excess now has a 95% interval of 2.3 to 3.5 that includes the error of the factor.
8. **"About six in ten carriers are what the population predicts" depends on the gene list.**
   The 17 genes have 448 carriers against 173 expected (61% beyond the population frequency, from 34% for ATM to 99% for MAX); the other 67 genes have 276 against 268, a net of 32 genes 67 carriers above and 35 genes 60 below, MBD4, SDHA, DDX41 and TSC2 accounting for 32 of the deficit.
   The text gives the share per gene and says that the 17 genes were chosen for their excess.
9. **The excess is not portable**: 6.0 per 100 under 45 years and -0.2 at 75 and over, none in the 626 East Asian cases (25 against 24 expected), recessive-gene factor 0.87, 0.98 and 1.07 in the three centres (heterogeneity chi-square 4.9 on 2 df, p = 0.09 by the conditional multinomial test; the reviewer's 0.012 used a different test and is not reproduced).
   The age gradient is the opposite of what clonal hematopoiesis predicts.
10. **The controls are not cancer-free.**
    UK Biobank supplies 57% of the gnomAD v4.1 exomes (416,555 of 730,947) and gnomAD v4 has no non-cancer subset.
    For the European cases the non-UK-Biobank subset gives 4.3% expected against 4.2% and an excess of 2.7 against 2.9 per 100; the two subsets bracket the estimate.
11. **The within-TCGA test is not an independent replication.**
    It cannot see BRCA1 in breast cancer (odds ratio 1.1) because cancer type is confounded with centre; the pairs supported against gnomAD only include textbook ones, so the text calls the within-TCGA result a check that 11 pairs pass and not a quality tier.
12. **The exome-wide scan was calibrated with 20 permutations and a QQ plot against the uniform null.**
    With 1,000 permutations the empirical FDR at p < 0.0001 is 9% and not 2.5%, the observed p values lie above the permuted ones (45% against 32% below 0.05), and 7 or more pairs at p < 0.001 has a permutation probability of 0.008; five of the seven are in ovarian cancer.
    The scan is described as nominating candidates, and Figure S3 draws the QQ plot against the permuted quantiles.
13. **The 40% of added alleles are not explained by the looser frequency ceiling** (only 6 of 294 are above the 0.05% that the 2018 selection allowed, A2c); the text says so and still does not say why the 2018 table lacks them.
14. **Numbers with no script** are now computed: 1,390 of the 1,393 variants of 2018 are found again in the same case at the same position and 1,331 with the same allele (58 of the 59 others at multi-allelic records), allele fractions correlate with the 2018 read counts at r = 0.948 (`A0b_recovery_2018.py`, which replaces the unverifiable "1,392" and 0.946), and the lifted coordinates equal CrossMap's for all 29,584 sites that both lift in a random sample of 30,000 (`A0c_liftover_vs_crossmap.py`).
15. **Citations**: the gnomAD v4.1 exome counts were cited to the constraint paper of the v3.1 genomes and now cite the release notes; ACMG SF v3.3 (Genet Med 2025;27:101454) is cited next to v3.2 (no cancer gene changed); the claim of Mersch et al. that about a quarter of VUS are reclassified was checked and holds.

### Robustness

- `load_carriers` no longer falls back silently to the development table of the 2018 catalog (a path or `PCA_ALLOW_DEV_CARRIERS=1` is needed); stage 5 stops when a stage-1 site file is missing instead of treating every multi-allelic site of the chromosome as biallelic; the gnomAD controls table is written atomically and the fastVEP path can be set with `FASTVEP`; the fetch of the gnomAD panel returns an error when the move or index fails.
- The mutation load of the sample table takes the chosen tumor sample type (63 cases changed).
- `analysis/run_all.sh` runs the new analyses and warns when bcftools is missing and the files of A0, A0b, A0c, A2 and A18 are from an earlier run; A13 prints why A10 failed; `BUILD.txt` hashes every result table.
- `ruff.toml` fixes the lint rules (pycodestyle errors, pyflakes, bugbear; `uvx ruff check .` passes), `pytest` is in `requirements.txt`, and 94 tests pass (new: AD parsing, the Mantel-Haenszel ratio, `ratio_ci`, the A20 helpers).
- `stats_lib.firth_logit` is documented as unused (the within-TCGA test is the stratified exact test).

### Checked and found correct

Liftover (0 overlapping blocks in the Ensembl chain; 0 of 88,092 alleles in primary-gene spans lost to the fallback chain), extraction (allele counts equal the cohort counts for 125,955 of 126,019 alleles), symmetry of the engine on the case and control sides (17,058 variants on both sides agree in AC, AN, ACMG, ClinVar fields and tier; the entry choice differs for none of 7,241 gnomAD P/LP variants), the recurrent-site rule (13 alleles flagged, 230 rows against 1.4 expected), the carrier expectation and the Poisson-binomial tail, the Benjamini-Hochberg family (46 genes by 33 cancers, untested pairs at p = 1), the within-TCGA exact test against a 1e6-draw simulation, the gnomAD sampling error (immaterial: the same 22 pairs), LOH from ABSOLUTE (1.55 becomes 1.58 with a baseline that excludes all gene carriers; 1.57 within purity tertiles), the baseline-adjusted LOH ratio (1.6 within genes), the leakage check of the out-of-time validation (dropping the frequency line changes the AUC from 0.692 to 0.694), the sign and matching of the MaveDB scores, the engine benchmark (no PP5 or BP6 in 973,933 variants; 12% missense sensitivity is an upper bound because PS1, PM5 and PP3 read ClinVar neighbours or REVEL), and the catalog (no identifier; carrier bins 1, 2 to 4, 5 or more).

### Open

- **Decision for the repository owner**: `results/A10_variant_evidence_main.tsv` (6,172 of its 8,449 variants have one carrier, with the exact count and that carrier's LOH, expression and somatic-hit flags), `A16_matched_variants.tsv`, `A15_variant_labels.tsv` and the per-centre `A10_*` tables are tracked.
  None holds an identifier, which is the precedent of the accepted rule (variant plus cancer type without an identifier), but the first table pairs a single carrier's tumor phenotype with a variant, and the README caveat mentions only carrier counts.
  Decide before the repository is made public whether to bin the counts and drop the flags of single-carrier variants, as Table S7G and the catalog do (variants with three or more carriers only).
- The guard `scripts/check_no_case_identifiers.py` skips `.gz` and `.parquet` files and checks `.xlsx` for barcodes but not for per-case column headers; none is tracked now.
- The case-side VAF floor (0.30) is stricter than the allele balance of the gnomAD genotype rule (about 0.20); the default stays strict and A20 gives the 0.20 result with the recurrent-site rule (3.0 per 100 calibrated).
- Ancestry matching is coarse (European cases to the non-Finnish European group, no Ashkenazi or Finnish group, admixed cases to the all-population frequency); BRCA1 c.68_69del and c.5266dup are Ashkenazi founder alleles, worth at most about 5 carriers.
- Hotspot alleles of TP53 at low allele fraction (clonal hematopoiesis) are not analyzed separately; the age gradient argues against it as the main cause.
- The engine (fastVEP) is unpublished and its citation is still to be completed.
- Survival: the any-dominant-P/LP hazard ratio for the progression-free interval is 1.15 (1.01 to 1.31; p = 0.032) among 10 models, not discussed; the text says survival did not differ clearly.
- The within-TCGA test has no power for MESO (about 19 comparators in the "other" stratum); no MESO pair reached two carriers.
- Mixed `<DEL>,G` records at stage 1 and 4 were not counted (the query over the 28 GB VCF was too slow); the earlier open items of the fourth review that are not named above are unchanged.

## Sixth review, 2026-11-28: line-by-line four-stream audit across pipeline, analyses, submission, figures, and privacy

Four independent read-only audit streams reviewed every file in `scripts/`, `analysis/`, `submission/`, `tests/`, and documentation (~9,836 lines of code plus all 12 rendered figures and 37 workbook sheets).
Every finding was verified empirically on the live tables before changing code.
Stages 4a, 5, 6 (`expr`), `gnomad_gene_plp.tsv`, all analyses `A0` through `A20` (including all 8 sensitivity tags), all 12 figures, `Supplemental_Tables_S1-S8.xlsx`, `DataS1_variant_catalog.tsv`, `manuscript.md`, `manuscript_with_figures.md`, `manuscript.docx`, and `manuscript.pdf` were rebuilt end to end.

### Effect of the sixth-review rerun on the results

| | After 5th review | After 6th review | Reason for change |
| --- | --- | --- | --- |
| Primary dominant genes / recessive-class genes | 89 / 55 | 89 / 54 | `HNF1A` moved from AR to AD non-primary (ClinGen AD monogenic diabetes); `GREM1` moved to `STRUCTURAL_ONLY`; `EGFR` restricted to kinase domain (712–979) |
| Carriers of the primary set (of 10,380) | 704 (6.78%) | 706 (6.80%) | Monotonic het VAF rule rescues `RET p.Cys618Ser` & `BRCA2 c.1813dup` (+3); `EGFR p.Gly428Asp` removed as off-mechanism (−1) |
| Expected from ancestry-matched gnomAD | 432.7 (4.17%) | 432.6 (4.17%) | Symmetric `remaining`/`oth` exclusion and `EGFR`/`GREM1` allele rule |
| Excess per 100 cases: raw (calibrated; AR factor) | 2.61 (2.90; 0.931) | 2.63 (2.89; 0.938) | `HNF1A` removed from AR control; headline unchanged within 0.02 |
| P/LP carrier alleles of primary set; added vs 2018 (`A2c`) | 729; 294 (40%) | 731; 281 (38%) | 15 existing 2018 carriers at multi-allelic sites matched by `(patient, chrom37, pos37)` |
| Genes in excess (`A1`, FDR < 0.05) | 17 | 17 (identical) | Unchanged |
| Gene-cancer pairs (`A3`, gnomAD FDR < 0.05 / both) | 22 / 11 | 19 / 11 (4 suggestive at FDR 0.07–0.13) | Full pre-specified BH family `m = 89 × 33 = 2,937` (not data-dependent `46 × 33`); `TP53-ACC` (0.070), `RB1-SARC` (0.076), `BRCA2-PAAD` (0.086), `PALB2-STAD` (0.132) are suggestive |
| Recurrent alleles (`A18`, ≥3 carriers; FDR < 0.05) | 38; 14 | 41 (5 pooled multi-allelic); 11 | Site-level pooling of multi-allelic records, raw gnomAD fallback for `CHEK2 c.1263del` (`AS_VQSR`, 5.8 exp vs 3 obs), full BH family `m = 7,438` |
| Exome-wide scan non-panel `p < 0.001` (`A8`; OV hits) | 7 (5 in OV; emp. FDR 22%, tail p = 0.008) | 2 (0 in OV; emp. FDR 75%, tail p = 0.46) | Excluded 14 extreme constrained-pLoF outliers (≥10) and stratified by `centre\|ancestry\|normal_analyte`; WGA-driven OV artifact eliminated while panel controls (`BRCA1/2`, `SDHB`, `NF1`) still replicate |
| LOH fold, dominant TSG P/LP (`A4`) | 1.55x (311 / 201) | 1.57x (314 / 200) | True non-carrier LOH baseline (excluding gene carriers), `(patient, gene)` deduplication, GoF `RET` removed from `A4_gene_loh` |
| Low expression, TSG missense vs non-canonical splice/inframe (`A5`) | 33% (n = 141, pooled) | 29% true missense (n = 112, p = 0.16); 52% splice/inframe (n = 27, p = 0.002) | Separated true missense from non-canonical splice, in-frame, and intronic variants |
| Within-gene missense composite LR (`A10`, overall / LoF genes / vs ClinVar B/LB / no freq / singletons) | 2.0 / 1.7 / - / 1.4 / 1.0 | 2.2 / 1.7 / 1.6 / 1.4 / 1.0 | Off-mechanism VUS excluded symmetrically; Koopman score CIs for per-line LRs; ClinVar 2★ B/LB comparator added |
| Baseline-stratified LOH MH LR (`A10b`, all / missense / singletons) | 1.7 / 1.5 / 1.4 (4 bins) | 1.6 / 1.5 / 1.4 (5 bins) | Split top bin into `40–60%` (LR 1.6) and `>60%` (LR 1.1); variant-level bootstrap CIs and exact p values on out-of-time folds |
| Out-of-time within-gene CLogit OR (`A15`) | 1.48 (p = 0.12, 30 genes incl. separated LoF) | 1.51 (p = 0.10, 18 non-LoF genes); missense 1.20 (p = 0.68) | Fit on non-LoF variants to remove complete-separation LoF strata |
| MaveDB functional validation (`A16`, missense `n = 450`) | `E_freq` Bonf. p = 0.007, `E_loh` Bonf. p = 0.14 | Composite p = 0.29; `E_freq` p = 0.017 (Bonf. 0.069); `E_loh` p = 0.24 (Bonf. 0.97) | Replaced binary `{0, 2}` `CHEK2` score with continuous experimental `-RCS_this_SNV` and OLS SEs with HC3 robust SEs; added ClinVar-trained `TP53` sensitivity (`E_freq` Bonf. p = 0.029, `E_loh` p = 0.38) |

### Fixed in the sixth review

1. **Core libraries and pipeline (`scripts/`, `analysis/common.py`, `analysis/primary_gene_set.py`)**:
   - `scripts/08_classify_carriers.py`: replaced the non-monotonic `qc_vaf` depth cliff (`n_reads >= 30`) with a monotonic rule (`[0.30, 0.70]`, or `(0.70, 0.80]` with `n_reads >= 10` and `p_bin >= 1e-4`), rescuing `RET p.Cys618Ser` and `BRCA2 c.1813dup`; keyed `multiallelic_sites` by `(site_key, alt)` with set union so separate biallelic records cannot collide and later multi-allelic records cannot overwrite earlier ones; checked `(tier, off_mechanism, is_rare)` for sibling consistency; deduplicated `cand` on `id`; computed `site_vaf_artifact` after excluding `normal_type == "01"` and deduplicating `(id, patient)`; atomic output writes.
   - `scripts/annot_lib.py`: excluded `remaining` and `oth` in `max_af` (matching `common.gnomad_plp_alleles`), iterated comma-separated `SpliceAI` entries skipping `"."`, distinguished `engine_clinvar_0star` from `engine_clinvar_1star`, and prevented engine `B`/`LB` variants from promotion to `VUS_PRI`.
   - `scripts/seg_lib.py`: preserved `pd.NA` on missing `hscn1`/`hscn2`, handled empty queries and nested overlapping segments in `state_at()`, and added `exclude_patients_by_locus` to `baseline_loh()` for true non-carrier baselines.
   - `scripts/stats_lib.py`: added exact Koopman (1984) score intervals `risk_ratio_ci()` (no asymmetric `+0.5/(N+1)` artifact), retained `+inf` draws in `mh_risk_ratio_detail()` without `numpy.percentile` warnings while returning true shared stratum/event counts, and added NaN/empty guards to `bh_fdr`, `poisson_enrichment`, and `poisson_binomial_sf`.
   - `scripts/04a_build_sample_table.py`, `06_prepare_tumor_tables.py`, `07_gnomad_controls.py`, and `00`–`05`: recovered 3,179 dropped `molecular_subtype` rows (12-char patient slice), added `mc3_sequenced`, `mc3_nonsilent`, and `normal_analyte`, clipped negative EB++ RNA-seq values before `log2(x+1)`, routed `gnomad_gene_plp.tsv` through `common.gnomad_plp_alleles()`, fixed ClinGen `SD` MOI and default path, `snRNA`/`snoRNA` in MANE list, empty-chrom guard in `02_liftover_sites.py`, genic guard on `other_clinvar_plp` in `04_select_candidates.py`, and atomic writes across stages.
   - `analysis/common.py` & `analysis/primary_gene_set.py`: moved `GREM1` to `STRUCTURAL_ONLY`, restricted `EGFR` to kinase domain `712–979`, added `transcript_ablation` to `LOF_PATTERN`, coalesced `TNFRSF6 -> FAS` metadata in `load_panel()`, included `engine_clinvar_0star` in `gnomad_plp_alleles("engine")`, and reclassified `HNF1A` from `AR` to `AD` non-primary (54 recessive negative-control genes).
2. **Analyses (`analysis/A0`–`A20`)**:
   - `A0`/`A0b`/`A2`/`A2c`: resolved `GBA->GBA1`/`TNFRSF6->FAS`, fixed VarScan single-value & merged 2-value `AD` in `A0b` (`r = 0.950`, `1,325` pairs), aligned `A2` `moi_class` to `common.load_panel()`, and matched `multiallelic_consistent` rows by `(patient, chrom37, pos37)` in `A2c`.
   - `A3`/`A18`/`A20`: used full pre-specified BH families (`m = 2,937` in `A3`, `m = 7,438` in `A18`), sex-aware X-linked expectation and `CONTROL_FLOOR` in `A1_gene_excess`, site-level pooling of multi-allelic sites and raw gnomAD non-PASS lookup (`CHEK2 c.1263del`) in `A18`, and added `A20_analyte.tsv` (`DNA` 0.97 vs `WGA` 0.67, `p = 0.005`), sample-QC outlier/swap sensitivity (15 excluded samples, calibrated excess 2.84 vs 2.89), established vs non-cancer AR breakdown, non-double-counted novelty decomposition with delta-method CIs, and founder-allele quantification (`BRCA2 c.5946delT`, `CHEK2 c.1100delC`, `MSH2 c.942+3A>T`).
   - `A4`/`A4b`/`A5`/`A6_A7`/`A6b`/`A8`/`A12`: true non-carrier LOH baselines, MC3-sequenced somatic denominator with calibrated TMB fill, deterministic `(patient, gene)` deduplication, GoF `RET` removed from `A4_gene_loh`, primary-tumor normals excluded from `A4b`, true missense separated from non-canonical splice/inframe in `A5`, `HR_strong` carriers removed from `HR_other` reference in `A6b`, AR genes removed from `A7_age`, unpenalized Cox retaining day-0 events + BH FDR over 10 models in `A7_survival`, constrained-gene outlier filter (14 samples) + `centre|ancestry|analyte` stratification + separate non-panel BH FDR in `A8`, and ancestry-stratified Wahlund expectation in `A12`.
   - `A10`/`A10b`/`A13`/`A15`/`A16`/`A17`: excluded off-mechanism VUS and required ≥10 cases/cancer for expression ranks, Koopman score CIs + ClinVar 2★ `B/LB` comparator, 5 baseline LOH strata + out-of-time CIs/p-values, leak-free split-specific baselines and expression ranks in `A13`, non-LoF and missense-only CLogit in `A15`, continuous `CHEK2` `-RCS_this_SNV` + HC3 robust SEs + ClinVar-calibrated `TP53` sensitivity + gene-stratified CMH in `A16`, strict 186-gene genic filter + `PS1`/`PM5` ablation + ClinVar VUS counts in `A17`.
3. **Privacy and guards**:
   - Tracked `results/A10_variant_evidence_main.tsv`, `A10_nominated_vus_main.tsv`, `A15_variant_labels.tsv`, and `A16_matched_variants.tsv` now bin carrier counts (`1-2`, `3-4`, `5+`) and suppress tumor/frequency flags for `< 3` carriers (full internal tables stay in gitignored `analysis/tables/`); stale per-centre variant tables were deleted from `results/`.
   - `scripts/check_no_case_identifiers.py` now supports `--staged` (wired into `.git/hooks/pre-commit`), scans `.gz`, `.parquet`, `.xlsx` headers (rows 1–5), XML tag-stripped `.xlsx`/`.docx`, case-insensitive barcodes and underscore-separated short IDs, and fails loudly if `.pdf` is tracked without `pypdf`.
4. **Manuscript, figures, tables, and build**:
   - Fixed `"Dividing"` → `"Multiplying"` in calibration prose, ACMG SF v3.3 first author (`Lee, K.` instead of `Miller, D.T.`), rounding mismatch (`2.88` vs `2.76`, diff `0.12`), STAR Methods typo (`"tumor-evidence calibration"` not `"exome-wide scan"`), Mersch citation (`"VUS reports"`), nominal PFI survival reporting (`HR 1.16, p = 0.025, FDR = 0.25`), inverted `A8` median-p guard, duplicate age guard, and `word()` helper for 0–99.
   - Fixed `Figure 2B` bar clipped at `x = 80` (now dynamic for 90), `Figure 5B` missing `SDHD` and leaked `RET`, `Figure 5C` true missense vs splice/inframe, `Figure 5D` legend over `x = 0`, `Figure 6A` missing within-gene MH block, `Figure 6B` 5 strata, `Figure 6C` 1-decimal expectations + 95% CIs, `Figure S2` `n =` colliding with null line, `Figure S3` missing legend + uncapped y-axis, `Figure S4B` clipped lower CI, `Figure S4C` exact HC3 SEs + composite + Bonferroni p-values, and `Figure S5B` white `bbox` behind `"Progression-free interval"`. All 12 PNGs visually verified with 0 overlapping labels.
   - Fixed `build_supplementary_tables.py` list-of-dict flattening (`S3G`), workbook sheet order (`S3C`, `S4B`, `S7H`), `A20_analyte.tsv` inclusion, `'inf'` formatting, and `carriers_bin` handling in `S7G`; updated `submission/build.sh` to locate `pandoc` automatically and hash build scripts, `.xlsx`, `DataS1`, `.docx`, and `.pdf` in `BUILD.txt`.
   - Added `pyproject.toml` (`testpaths = ["tests"]`) and expanded unit tests from 94 to 111 covering all new fixes.

### Remaining documented limitations (unchanged by design)

- An independent external cohort with paired germline and tumor data remains absent (replication is across TCGA sequencing centres and out-of-time ClinVar labels).
- Major founder alleles exceeding the uniform 0.5% maximum-subpopulation AF ceiling (`BRCA2 c.5946delT`, `CHEK2 c.1100delC`) are excluded symmetrically on both case and control sides and quantified explicitly in `A20` / Table S3.
- Ancestry matching remains coarse (EUR → NFE, admixed → all populations); Ashkenazi founder alleles (`BRCA1 c.68_69del`, `c.5266dup`) are noted as a limitation.
- Large structural deletions/duplications, mixed `<DEL>,G` VCF records, and low-VAF `TP53` clonal hematopoiesis hotspots are not separately analyzed.
- `fastVEP` citation/URL and author metadata placeholders (`[TO COMPLETE: ...]`) await author completion prior to submission.

## Seventh review, 2026-11-29: audit of gene-, tissue-, and variant-level second-hit (`A4c`) and RNA/RPPA expression (`A5b`) analyses and full manuscript

Full line-by-line code review of `scripts/00c_mane_cds_nmd_rules.py`, `scripts/stats_lib.py` (`rank_int`), `scripts/seg_lib.py` (`locus_states_for_patients`), `analysis/common.py` (`classify_nmd_ptc`), `analysis/A4c_loh_gene_variant.py`, `analysis/A5b_expr_gene_variant.py`, `submission/figures/make_figures.py`, `submission/figures/supp_figures.py`, `submission/build_supplementary_tables.py`, `submission/build_manuscript.py`, and the complete rendered `submission/manuscript.md`.

### Fixed in the seventh review

1. **NMD 3' UTR intron boundary (`scripts/00c_mane_cds_nmd_rules.py`, `analysis/common.py`)**:
   - Measured `last_junction_bp` and `nmd_3p_cutoff_bp` along spliced mRNA from ATG to the **final mRNA exon-exon junction** (rather than final CDS exon-exon junction only), properly handling the 12 panel transcripts with 3' UTR introns (correcting `CDKN2A` p14ARF `ENST00000579755` `c.97dup` and `FAN1` `c.2956A>T` from `terminal_50nt_escape` to `canonical_NMD`). Added `n_mrna_exons`, `has_3utr_intron`, and `delins*` protein regex support in `classify_nmd_ptc()`.
2. **Cancer fixed effects, non-carrier NMD residualization, and exact carrier LOH (`analysis/A5b_expr_gene_variant.py`)**:
   - Added cancer-type fixed effects and within-cancer-imputed tumor purity to `_fit_carrier_models()` (and Mann-Whitney residualization), eliminating cross-cancer purity bias (`max |Δβ| = 0.073 SD` in `SDHB`/`MSH6`/`SDHD`, sharpening `MSH2` missense RPPA to `-1.93 SD, FDR = 0.0017` and prioritized-VUS RPPA hits to `FDR = 0.0058`).
   - Fit the NMD `cn_resid_int` background regression strictly on **non-carrier tumors** (with cancer fixed effects) before predicting carrier residuals, preventing attenuation.
   - Overlaid exact `A4` variant-locus LOH onto carriers in the LOH-stratified cis model (eliminating the single intragenic breakpoint discrepancy at `FANCC` in `DLBC`), switched MutS-alpha trans CN adjustment to the target protein locus (`r_cn_z.get(ab)`), and replaced the hardcoded `NBN` coordinate with dynamic lookup from `nbn_657_rna`.
3. **Multi-allelic HGVS protein formatting, dual-assayed gating, and dynamic summary fields (`A4c`, `A5b`)**:
   - Removed the spurious trailing `*` appended to multi-allelic `hgvsp_one_letter` strings (which mimicked nonsense stop codons such as `p.C618R*` and `p.R158H*` on missense sites, while `hgvsc` and `allele_status` already denote pooled multi-allelic sites).
   - Gated `biallelic_p` in `A4c` tables to `carriers_dual >= min_carriers` so pairs/variants with `< 3` dual-assayed tumors do not enter the `biallelic_fdr` family.
   - Computed `NBN c.657_661del` distinct tissue-source-site count, amplified-LOH CN range, RPPA panel gene count, and NMD transcript count dynamically in `A4c_summary_main.json` and `A5b_summary_main.json`.
4. **Figures, manuscript prose, and tests (`submission/`, `tests/`)**:
   - Fixed `"91th"` / `"92th"` percentile ordinal typo via an `ordinal()` helper in `build_manuscript.py`, stripped leading zeros from scientific p-value exponents (`1.8e-4`), resolved the 6-vs-7 outside-burden-scan counting ambiguity in Results, removed internal script/code tokens (`A3`, `VUS_PRI`) from manuscript prose and Figures 5B/6D, replaced all remaining hardcoded numbers in Figures 6B/6C/6D and the new manuscript sections with dynamic values, updated `submission/README.md` and `VERSIONS.md`, and expanded `tests/test_loh_and_expr_enhancements.py` to guard all seventh-review fixes.

## Eighth review (2026-12-02)

Full statistical, methodological, privacy, figure-legibility, and manuscript-coherence audit of all 11 Phase 1–4 2026 expansion modules (`A4d`, `A5c`, `A5d`, `A6c`, `A6d`, `A10c`, `A13b`, `A16b`, `A17b`, `A20b`, `A21`), community portal (`portal/`), and submission figures/manuscript. All 14 audited scripts, portal data, all 18 figures, supplemental workbook (69 sheets), and manuscript were rebuilt cleanly after the fixes below:

1. **In-sample leakage and single-assay strength cap in MAVE/VCEP engine benchmark (`A16b_mave_calibrated_track.py`, `A17b_vcep_ai_benchmark.py`)**:
   - *Finding*: `A16b` allowed single-assay `PS3_VeryStrong (+8 pts)` above ClinGen SVI Brnich 2020 recommendations (which cap single functional assays at Strong `+4/-4`), `A17b` evaluated MAVE `OddsPath` and thresholds in-sample on the same ClinVar `>=2*` variants used for benchmarking, and `PM2_Supporting` differed asymmetrically for singletons (`AC <= 1`) between gnomAD and TCGA.
   - *Fix*: Strictly capped `oddspath_strength()` at `PS3_Strong (+4)` / `BS3_Strong (-4)`; implemented **5-fold stratified out-of-fold (OOF)** Brnich `OddsPath` and assay threshold calibration per gene in `A17b` so zero benchmark variants leak into their own functional evidence; enforced symmetric singleton `PM2` (`AC <= 1`).
   - *Impact*: Strict 5-fold OOF ClinVar-independent missense recall remains >4× above v2 (`12.2%` -> `41.0%` +AlphaMissense -> `50.9%` full OOF at `99.65%` precision; `59.4%` at `0/629` benign FP in 16 MAVE genes; Zero-ClinVar `31.6%` / `42.2%`), while ACMG SVC v4.0 VUS resolution cleanly downgrades `44.2%` (`2,734/6,180`) of primary-set VUS to LB/B (previously `52.3%` before fixing `PM2` symmetry).
2. **Confounding, weight inflation, and within-gene validation in constructive Bayesian tumor model (`A10c_bayesian_tumor_acmg_v4.py`, `A21_exomewide_loh_atlas.py`)**:
   - *Finding*: `A10c` previously used unadjusted RPPA z-scores (vulnerable to locus copy-number/purity confounding), awarded `+2 pts` to rare-background LOH and missense RPPA even when empirical missense/pooled LRs supported `+1 pt`, and reported only crude pooled LRs rather than strict within-gene Mantel-Haenszel LRs (which had collapsed the unadjusted `A10` composite).
   - *Fix*: Residualized RPPA on exact locus `log2_cn` + `abs_purity` within each gene; tightened calibrated point weights (`+2` strictly for Core HR `LOH+ID6/SBS3` or MMR `MSI/SBS_MMR`; `+1` for `<20%` bg LOH and CN+purity-adjusted RPPA missense loss; `-1` for methylation phenocopy or Core HR no-LOH/no-HRD); added **strict within-gene Mantel-Haenszel LRs and CIs** (`mh_gene_lr_ge1pt`, `mh_gene_lr_ge2pts`) across all 7 validation benchmarks; aligned `A21` so `10–20%` `Loss_of_WT` receives conservative `+1 pt` (since MSK `LR = 4.07 < 4.33`) and `+2 pts` is reserved strictly for `<10%` (`LR = 4.59`).
   - *Impact*: At `>= +2` calibrated points, strict within-gene MH LRs achieve Moderate strength (`>= 4.33`, 95% CI lower bound `>= 2.08`) across every benchmark: all LoF (`4.38`), missense (`6.31`), singleton missense (`10.46`), out-of-time ClinVar missense (`7.35`, AUC `0.71`), and 16-gene MaveDB missense (`7.08`; all MaveDB `13.08`).
3. **Exact Gene × Cancer Mantel-Haenszel pooling and MMR MSI-H replication in MSK-IMPACT 17k (`A13b_external_replication.py`)**:
   - *Finding*: Pooling MSK-IMPACT LOH only across 5 coarse background LOH bins risked residual gene-by-cancer confounding across 128 genes × 45 lineages; MMR MSI-H biallelic vs heterozygous comparison lacked an exact Fisher p-value.
   - *Fix*: Added exact **Gene × Cancer Mantel-Haenszel** LRs (`MH Stratified (exact Gene x Cancer)`) for `Any LOH` (`1.41 [1.35–1.47]`), `Loss_of_WT` (`2.10 [1.99–2.23]`), and `Loss_of_Mut` (`0.59 [0.51–0.68]`), plus exact Fisher testing of MSK MMR MSI-H (`80.0%` [`64/80`] biallelic vs `3.1%` [`1/32`] heterozygous, `p = 9.4e-15`).
4. **Copy-number, gene fixed effects, and repeated-variant pseudoreplication in 3D structural RPPA stability (`A5c_structure_ddg_and_splicing.py`)**:
   - *Finding*: Primary buried-core vs surface/IDR RPPA contrasts previously pooled carrier tumors without adjusting for locus copy number, purity, gene fixed effects, or repeated observations of the same recurrent variant.
   - *Fix*: Upgraded primary contrast to OLS adjusting for exact locus `log2_cn`, `abs_purity`, and gene fixed effects with **variant-level (`id`) clustered standard errors** (`-0.84 SD, SE 0.32, p = 0.0078` across `102` tumors / `78` variants), alongside strictly **one-observation-per-variant** means and Welch tests (`-0.82 SD, p = 0.0011`).
5. **Small-sample inference and copy-number audit in CPTAC-TCGA mass-spectrometry proteomics (`A5d_cptac_proteogenomics.py`)**:
   - *Finding*: `NBN` (`n = 3`) and `BRCA1` (`n = 4`) used asymptotic normal p-values and lacked locus total copy-number verification; non-FDR `BRCA1` (`FDR = 0.073`) was previously emphasized alongside `NBN` (`FDR = 0.014`).
   - *Fix*: Switched OLS inference to exact small-sample `t`-distribution (`use_t=True`), added exact Mann-Whitney U `p_mwu`, and extracted locus `carrier_median_total_cn` / `carrier_min_total_cn` proving all 3 CPTAC `NBN` carriers have amplified 8q21 (`total CN = 3–5`) yet deep MS protein loss (`-1.72 SD, t-test p = 0.0035, MWU p = 0.013, FDR = 0.014`). Relegated `BRCA1` (`FDR = 0.073`) and small-N trans-depletion tests to open circles/transparent exploratory reporting.
6. **Non-parametric BER signature testing and COSMIC signature hygiene (`A6c_mutational_signatures.py`)**:
   - *Finding*: Heavy-tailed BER signature proportions (`n = 3–14`) relied solely on parametric OLS p-values, and `SBS20` (MMR-associated) was double-counted inside `SBS_POLE`.
   - *Fix*: Removed `SBS20` from `SBS_POLE`; added exact **Mann-Whitney U (`p_mwu`, `fdr_mwu`)**, **2,000-draw within-cancer permutation (`p_perm`, `fdr_perm`)**, and a `>=50`-SNV sensitivity check for `MUTYH + 1p34 LOH`. Both `MUTYH + 1p34 LOH` (`C>A MWU p = 5.5e-5, FDR = 0.00051`; `>=50 SNVs p = 4.3e-5`; `SBS36 MWU p = 0.011, FDR = 0.033`) and `MBD4 + 3q21 LOH` (`CpG>T MWU p = 0.015, FDR = 0.041`) survive non-parametric FDR, whereas `NTHL1 + 16p13 LOH` (`perm p = 0.0005`, `MWU p = 0.169`) is reported accurately as an extreme-carrier permutation signal.
7. **Complete separation in somatic epistasis and strict FDR discipline on immune/survival (`A6d_subtypes_epistasis_immune.py`)**:
   - *Finding*: Standard MLE logistic regression returned `NaN` on zero-cell `BRCA1–PIK3CA` (`0/22`), primary epistasis `fdr` used unadjusted Fisher p-values instead of TMB-adjusted p-values, and biallelic survival lacked direct within-carrier biallelic-vs-monoallelic Cox contrasts.
   - *Fix*: Replaced MLE logistic regression with **Firth penalized TMB-adjusted logistic regression (`stats_lib.firth_logit`)** across all 218 pairs and switched primary epistasis `fdr` to `fdr_tmb_adj`, cleanly identifying 5 TMB-adjusted epistasis pairs at `FDR < 0.05` (`BRCA1–PIK3CA`, `MSH6–CIC`, `BRCA1–TP53`, `BRCA2–TP53`, `BRCA2–PIK3CA`). Added direct biallelic-vs-monoallelic Cox models (`HR_strong DSS HR = 1.11, p = 0.86`) and reported both immune (`min FDR = 0.26`) and biallelic survival (`min FDR = 0.42`) strictly as null after FDR.
8. **Cancer-stratified CHIP audit, per-gene AF admixture, LoF-only HR phenocopy exclusion, and filename hygiene (`A20b_subancestry_founders_chip.py`, `A4d_epigenetic_three_hit.py`, `scripts/12_fetch_cptac_tcga_ms.py`)**:
   - *Finding*: Blood-vs-tissue normal CHIP enrichment and age shifts were unstratified by cancer type (confounding tissue-normal availability across cancer types); continuous admixture blended expected carrier probabilities rather than per-gene allele frequencies; `A4d` excluded any non-silent somatic HR mutation including passenger missense; and the initial CPTAC panel parquet filename contained a substring falsely triggering the barcode regex scanner.
   - *Fix*: Upgraded `A20b` to **cancer-stratified Cochran-Mantel-Haenszel OR** (`blood_vs_tissue_cmh_or = 3.59, p = 0.00091`) and **cancer- and sex-adjusted within-blood age regression** (`+9.3 yr, p = 1.6e-23`), blended per-gene allele frequencies (`q_g`) before Hardy-Weinberg calculation, and added 4% ASJ expectation for *BRCA2* c.5946delT; tightened `A4d` somatic HR exclusions strictly to truncating/LoF mutations (`404` phenocopies); renamed the CPTAC panel file cleanly to `cptac_proteomics_panel.parquet`.
9. **Publication-scale figure legibility and seamless manuscript coherence (`submission/figures/make_expansion_figures.py`, `submission/figures/make_figures.py`, `submission/manuscript.template.md`, `submission/build_manuscript.py`)**:
   - *Finding*: Oversized multi-panel `Figure 8` (`14.5 in`) and `Figure S8` (`13.5 in`) shrunk text to ~3.8 pt at print scale; `Figure 1` had a stale `(Figure 6)` cross-reference; and expansion analyses were appended as a separate ad-hoc final Results section.
   - *Fix*: Replaced the overcrowded sheets with focused `7.2-inch` print-width figures matching `Figures 1–6` (`>=8.0 pt` typography, `qa()` zero-overlap verified, visually inspected via PNGs), sequenced strictly in reading order (`Figure 7`: 3D structure + CPTAC MS + sequence signatures; `Figure 8`: TCGA LOH calibration; `Figure 9`: MSK-IMPACT 17k calibration + constructive ACMG v4 model + 2026 OOF AI/VCEP/MAVE benchmark; `Figure S8`: CMH CHIP + subtypes; `Figure S9`: MSK 17k lineage + VUS sub-tiers), updated `Figure 1` roadmap labels, and wove every expansion analysis seamlessly into its natural existing Results section (zero tacked-on final section; 903 placeholders, 95 guarded statements, 69 supplemental sheets).

## Ninth review (2026-12-07): audit before the first public data release

Before the first public release on Zenodo, three questions were put to the whole pipeline.
Are the committed results what the committed code produces from the controlled data?
Were the upstream stages rerun after the code that defines them changed?
Does anything in the release identify a case?

### Reproduction on a clean checkout

`analysis/run_all.sh` was run on a clean `git worktree` of commit `cac85a2`, with the data directory linked read-only, and every output was compared with the committed one.
All result tables, the 18 figures (PNG pixels), the 70 sheets of the supplemental workbook and the manuscript files were identical.
Three kinds of difference remained, and none is a change of result.
The `carriers_file` provenance string was shortened to the file name, because the checkout reached the data through a link.
One floating-point number differs in the last digit (`mean_diff_z` of `A4d`: 0.6972478317935026 against 0.6972478317935025).
Gzip, zip and PDF files store timestamps.
File modification times alone had suggested a problem: 95 result files predate the edits of `common.py`, `stats_lib.py` and `seg_lib.py` of 2026-11-29, but those edits changed no result.

### Stage 4a was older than the code that defines it

`data/controlled_derived/stage4/candidates.tsv.gz` was written on 2026-11-26.
The sixth-review changes of `scripts/annot_lib.py` and `scripts/04_select_candidates.py` (2026-11-28) never reached it, although stage 5 and every analysis read it.
Rebuilding it from the unchanged annotated VCF gave 129,693 candidate rows instead of 129,659, and these differences:

- The maximum allele frequency excluded the groups `remaining` and `oth` on the control side only, and it was written with three significant digits.
  In the old table 8,833 candidates had one of the two groups as the maximum.
  No candidate crosses the rare ceiling of 0.005 in either direction, so no burden set changes.
- Three benign or likely benign engine calls (EXT1 p.Val356Ile, DICER1 p.Glu1420del, AXIN2 p.His474dup) were promoted to `VUS_PRI` through a moderate or stronger criterion.
  They are now `VUS` (29 carrier rows).
- 80 alleles whose engine call is P/LP and whose ClinVar assertion has no star carry the label `engine_clinvar_0star` instead of `engine_clinvar_1star`.
  Both labels are in the engine track of `A3` and of `common.gnomad_plp_alleles`, so no track changes.
- Outside the panel, 39 alleles were added (38 high-confidence loss-of-function, one ClinVar P/LP only) with 208 carrier rows, and 5 ClinVar-only alleles were removed by the genic guard.
  No panel gene changes its candidate set.
- 23 carrier rows of four existing alleles changed `allele_status` because an added allele shares their site.
  19 rows outside the panel became `multiallelic_consistent`, and 4 rows of AXIN2 p.His474dup became `ambiguous`.

The fix was a rerun of everything downstream of stage 4a.
Stage 4a was rerun on the unchanged annotated VCF.
Stage 4b was rerun only for the 39 added alleles, and the rows of the 5 removed alleles were dropped, because the extraction emits rows allele by allele (re-extracting 300 randomly drawn old alleles gave the same 561 rows byte for byte); a full rerun of stage 4b was not made.
Stage 5, the control step (`scripts/07_gnomad_controls.py`, which parses the existing annotated gnomAD VCF) and every analysis were rerun.
The replaced stage 4 and 5 tables, control tables and per-case result tables are kept in `data/controlled_derived/_prev_20261207_stage4_rerun/`.

### Stages 1 to 3 were not stale

The changes of `01_extract_sites.sh` and `03_annotate_sites.sh` are atomic writes.
`02_liftover_sites.py` now applies the UCSC fallback chain only when the whole allele lies in the 17q12 gap.
None of the 27,600 alleles that the existing output lifted through the fallback breaks that rule, so the output is what the current code gives.

### fastVEP version

The cohort and the gnomAD panel variants were annotated with fastVEP 0.6.1 (repository commit d3ba803).
The build on the machine is now 0.6.2, and the fastVEP checkout has moved on.
The annotation stages must therefore not be rerun with the present build if the calls are meant to stay as they are.
Every rerun of this review parses the existing annotated VCFs and never calls fastVEP.
The release README names the version that made the tables.

### Effect of the rerun on the results

33 of the 145 result files changed, and all of the changes sit in the evidence layer for variants of uncertain significance and in the catalogs.
`A1`, `A3`, `A8`, `A12`, `A18`, `A19` and `A20` are identical, so the headline stands: 706 of 10,380 cases (6.8%) against 4.2% expected, an excess of 2.6 per 100 cases, and every gene-by-cancer result.
In the manuscript 18 printed values moved, none by more than the last reported digit or a few units of a count:

- the primary-set VUS resolved under ACMG SVC v4.0, 6,180 to 6,178, of which 2,734 to 2,730 are downgraded (still 44.2%);
- the variants behind the evidence-line calibration (5.7, 95% interval 4.6 to 7.2, now 4.5 to 7.2), the crude LOH likelihood ratio (2.4, 2.1 to 2.7, now 2.1 to 2.8), and the counts of the within-gene comparison (prioritized VUS 940 to 913, other VUS 7,682 to 7,707);
- the MaveDB composite p value of `A16b` (0.59 to 0.61);
- the share of P/LP carrier calls at multi-allelic sites that is excluded (3.8% to 3.7%);
- the unadjusted evidence screen of `A10` (403 to 407 variants with two or more lines, 22 to 23 with three or more);
- the size of the locked catalog (Data S1 and S2), 2,602 to 2,598 alleles.

`results/A2c_new_alleles.json` now splits the basis of the new panel alleles into `engine_clinvar_1star` (24) and `engine_clinvar_0star` (5) instead of 29 of the first.
The README (SVC v4.0 resolution counts) and the two allele-count labels of `portal/index.html` were updated; `portal/build_portal_data.py` now stops when those labels no longer match the bundle.

### The archived first version must not be released

`archive/v1_2026-11-26/` holds the first manuscript (text, results, methods and discussion) and the variant tables of the first analysis from before the privacy sanitization of the sixth review.
Seven of those tables give an exact carrier count of 1 for variants, and `A10_variant_evidence_main.tsv` carries per-variant tumor-evidence flags for 2,697 of its 7,840 single-carrier variants.
The first build of the release archive included the folder.
`scripts/zenodo_release.py` now never releases `archive/`, and its check refuses any table that pairs a variant key with an exact carrier count below 3 (`results/` passes: its smallest exact count is 3, and its binned tables have no flag set for 1-2 carriers).
The archived tables are still tracked in the repository, so they should be sanitized or removed before the repository is made public.

### Release tooling and its guards

`analysis/A22_export_comprehensive_reclassification.py` writes the public variant-level tables: every candidate allele that the engine evaluated (124,903: 21,495 in the panel genes and 103,408 exome-wide loss-of-function and ClinVar P/LP candidates of other genes), and the classification of the gnomAD v4.1 variants of the panel windows.
It drops exact cohort allele counts and gives the number of carriers as a bin (0, 1-2, 3-4, 5+); its output agrees with the A14 catalog on every column that the two share, for all 2,598 alleles of the catalog.
`scripts/zenodo_release.py` builds the Zenodo record (a `git archive` of one commit and the tables), scans every file and every archive member for case identifiers, uploads only a draft, and publishes only with `--yes` after comparing the checksums on Zenodo with the local files.
`scripts/check_no_case_identifiers.py` can now scan any files (`--files`), including archive members.
Its short-identifier test ignores a token that touches a plus sign: HGVS intronic offsets have the shape of a numeric short identifier, and 10 of them in the gnomAD table equalled real ones.
The check that a release holds no manuscript folder and no small exact carrier count is covered by tests; 66 tests were added in all (191 in total).

## Changes after the ninth review (2026-12-09): manuscript revision

These changes were made while the manuscript was shortened; they are not a tenth review of the code.

### Promoter methylation in the tumor point scheme is a gate, not a penalty (`A10c`)

The scheme subtracted one point when the promoter of the same gene (BRCA1, RAD51C, or MLH1) was methylated in the carrier tumor.
That weight was never calibrated: too few carrier tumors are methylated, and the likelihood ratio of methylation alone cannot be told from 1.
Dropping the rule altogether was tested and rejected, because a methylated tumor then earns the two points for LOH with a pathway phenotype, which the methylation explains without the germline variant (within-gene ratio for all variants 4.13, below moderate).
The rule is now a gate: methylation of the same gene sets the points for LOH and pathway phenotype to zero and never subtracts a point.
The change was made after the benchmarks had been seen. Its effect on the within-gene likelihood ratios for two or more points:

| Benchmark | Penalty of one point | Gate |
|---|---|---|
| All P/LP against benign-like | 4.38 (3.25 to 5.91) | 4.42 (3.27 to 5.96) |
| Classified in ClinVar after 2018, all | 3.94 (1.61 to 9.60) | 4.11 (1.67 to 10.10) |
| The five other benchmarks | unchanged | unchanged |

`analysis/A10c_bayesian_tumor_acmg_v4.py` was rerun with `--tag main` in a Linux VM (Python 3.10, pandas 2.3, scipy 1.15), not in the project environment; before the change that VM reproduced the committed A10c tables except for one confidence bound that differed in the last digit of the float.
`portal/index.html` (calculator) applies the same gate, and `portal/data/atlas_bundle.json` was rebuilt; only its `acmg_v4_validation` block changed.
The A10c tables should be rerun once in the project environment (`analysis/run_all.sh` or the A10c stage alone).

One open point: the scheme also subtracts one point for a core HR tumor with neither LOH nor an HR-deficiency phenotype, for all variant types.
The calibration supports this for missense variants (likelihood ratio 0.37 for a tumor that does not show LOH together with the HR signature) but not for all variants (0.72). The rule was left as it is and the manuscript says so (Note S7).

### POT1 was labelled as outside the primary set (`A20b`)

`A20b_subancestry_founders_chip.py` wrote the two POT1 rows of `A20b_tier2_architecture.tsv` and `A20b_summary.json` with the group `Tier2A_nonGCEP_gene`, although POT1 is in the primary set (`primary_v2` is true).
The label is now `Primary_set_gene` in the script and in the two result files. The result files were relabelled in place and not regenerated (the script needs bcftools and the controlled-access calls); no number changed.

### Founder alleles above the frequency ceiling

CHEK2 c.1100delC has 39 carriers against 43.0 expected (3 against 4.3 in breast cancer), so the best-known allele that the 0.5% ceiling excludes shows no excess, although it about doubles breast cancer risk.
The manuscript now reports this (Limitations and Note S2) and reads it as a limit of the calls or of the gnomAD expectation at this site (flagged AS_VQSR), not as evidence about the allele.
The sensitivity of the 2018 calls at this site has not been tested and should be (for example against the read data, or against the carrier frequency in the 2018 publication).

### Clonal hematopoiesis above the germline filter

An earlier draft said that the germline filter (allele fraction of at least 0.30) removes clonal hematopoiesis in the common clonal-hematopoiesis genes.
`A20b_chip_mosaicism.tsv` does not support that: above the filter, carriers in DNMT3A, TET2, ASXL1, JAK2, and PPM1D are still 8.2 years older (p = 6.7e-7).
None of these genes is in the 186-gene panel, and TP53, ATM, and CHEK2 show no excess in blood-derived normals above the filter, so no count is affected. The manuscript text was corrected.

### Manuscript and figures

The main text was shortened from about 12,300 to about 7,600 words; the detail moved to Supplemental Notes S1 to S8 of the same template.
Figure 1 was redrawn as a design diagram, and the panel titles and labels of Figures 7, 9, S8, and S9 were put into plain language; no plotted value changed except Figure 9B, which shows the new A10c ratios.
`submission/build_manuscript.py` now checks that every supplemental item is both defined and cited, and it stops when the abstract has more than 300 words (the limit of the journal).
The full list of corrections and softened claims is in `archive/manuscript_long_2026-12-08/CHANGES.md`.

### gnomAD is a population reference, not a control group (wording, 2026-12-09)

TCGA and gnomAD were sequenced, called, and filtered separately, so the manuscript, the figures, the supplemental table titles, and the portal no longer call gnomAD "controls"; it is the population reference that gives the expected number of carriers.
The recessive class is called a comparison set that gauges the difference in variant calling, and no longer a negative control: one altered copy of some recessive-class genes may carry a small risk, in which case the calibrated excess is conservative.
Every figure legend now stands alone, and the text states that all tumor comparisons are made within cancer type and then pooled (checked in `A4_second_hits.py`, `A5b`, `A6b`, `A6c`, and `A13b`).
No analysis and no number changed; column names and row labels inside the result tables keep the old words, because the build and the tests read them.

## Tenth review (2026-12-10): read of the whole repository, and the rerun that followed

The review was asked to find anything that is wrong, unused or old.
It read every analysis (`A0` to `A22`), the pipeline stages, the tests, the portal, the submission build and the release tooling, in four streams: the analyses, the pipeline scripts, the portal with the submission build, and the release tooling with its guards.
Each suspected error that could change a result was first reproduced on an isolated copy of the repository (the scripts, the analyses and the result tables copied, the intermediate tables linked), and its effect was measured there before the code was changed.
Then the analyses were rerun in the order of `analysis/run_all.sh` (44 steps from `A0` to `A21`, the sensitivity tags of `A3` included, none of them wrote to the error stream), followed by `A22`, the portal build and the submission build.
`A0b`, `A0c` and `A2` are not among the 44; this review changed them only in the window of `A0b` (indels only), the way `A0b` and `A0c` write JSON and the place of the gene rename map in `A2`, so they were rerun on an isolated copy, and their outputs are byte-identical to the files of `results/`.
`A5b` was run once more after the privacy fix described below.
The stages before the analyses were not rerun, because the changes of this review to `scripts/` concern documentation, failure messages and the merge of the carrier files, and leave the candidate and carrier tables as they were.
The numbers of the earlier reviews describe the earlier runs.

### Effect of the rerun on the results

Of the 152 files of `results/`, 109 are byte-identical to the files before the rerun.
They include the carrier frequencies of `A1`, every table and summary of the gene-by-cancer burden `A3`, and the results of `A5`, `A5c`, `A5d`, `A6`, `A6b`, `A7`, `A8`, `A9`, `A10b`, `A10c`, `A11`, `A12`, `A15`, `A16`, `A17` and `A19`.
Of the 43 that differ, one is `results/README.md` (edited by hand), three JSON files differ only because an undefined number is written as `null` now (`A13`, `A4d`, `A5c`), and the two public tables of `A10` hold the same rows in another order (sorted by gene and id).
Four files only gained a key or have renamed labels (`A0` the cohort block, `A13b` the number of MSK-IMPACT patients, `A16b` the names of the validation sets), and `A18` lost a duplicate key.
The other 32 changed as follows.

| Result | Before | After |
| --- | --- | --- |
| Primary-set VUS downgraded to likely benign or benign under SVC v4.0 (`A17b`) | 44.2% (2,730 of 6,178) | 52.3% (3,234 of 6,180) |
| Calibrated excess per 100 cases by engine track (`A17b`), T2, T3, T4, T4b, T5 | 2.39, 2.04, 2.17, 2.17, 3.00 | 2.37, 2.03, 2.26, 2.11, 2.95 |
| ClinVar benchmark of the five tracks (`A17b`) | | unchanged |
| Epistasis pairs with a TMB-adjusted Firth FDR below 0.05 (`A6d`) | 5 | 2 (BRCA1 with PIK3CA in breast cancer, MSH6 with CIC in endometrial cancer) |
| Pairs between FDR 0.05 and 0.10 (`A6d`) | 0 | 3 (BRCA1-TP53 0.057, BRCA2-TP53 0.063, BRCA2-PIK3CA 0.066, all in breast cancer); the five pairs below 0.10 are the same as before |
| TMB-matched somatic second hit in dominant tumor-suppressor P/LP carriers (`A4`), fold and p | 1.21, p = 0.082 | 1.27, p = 0.043 |
| MMR carriers without a detected second hit (`A6c`) | 34 | 29; 6 carriers whose LOH or methylation assay is missing (5 of those 34 and 1 of the 8 with a somatic hit only) are counted on their own |
| MSI indel burden of those carriers (`A6c`), Mann-Whitney p, permutation FDR | 0.0034, 0.0013 | 0.040, 0.013 |
| FDR of the recessive-mechanism family (`A6c`), MUTYH with 1p34 LOH on SBS36, MBD4 with 3q21 LOH on CpG>T | 0.033, 0.041 | 0.037, 0.045 |
| The same family, MUTYH carriers overall on SBS36, MMR with LOH on SBS_MMR | 0.046, 0.048 | 0.051, 0.052 |
| BH FDR of the gene excess (`A3`) | | up to 7% higher in the main set; 17 genes below 0.05 and 20 below 0.10 as before; one gene fewer below 0.05 in the engine, 2018-gene and all-inheritance sensitivity sets |
| Canonical clonal hematopoiesis genes, low-VAF stratum (`A20b`): blood and tissue carriers, raw odds ratio, raw p | 127 and 12, 2.19, 0.0033 | 126 and 10, 2.61, 0.0008; the cancer-stratified odds ratio and the age differences did not move |
| Points of an allele-specific loss of the wild-type copy in the lowest background bin (`A21`) | +2 | +1 |
| Points of the engine for the 2,598 alleles of Data S2 (`A14b`) | | `svc_v4_points_vcep_am_mave` changed for 779, the sub-tier for 247 |
| AlphaFold burial annotation of Data S2 (`A14b`) | 637 variants | 215 of them (the non-missense alleles) lose it |
| Rows of `A4d_epigenetic_exclusivity_main.tsv` | 20 | 16 (rows with fewer than 3 assayed carriers are not shown) |

### Errors that changed results

- `A17b` gave a carrier allele no allele count.
  The PM2 rule of the engine reads `AC <= 1` so that a gnomAD singleton is treated like a variant that no one has seen; carriers had no `AC` column, the missing column was replaced by zeros, and so every TCGA carrier allele that no frequency rule had caught received the PM2_Supporting point, while a gnomAD allele received it only when it was absent or a singleton.
  The carrier alleles now take the allele count of gnomAD for their own allele, and the scoring stops when the column is absent.
  This is the main reason for the rise of the downgraded VUS from 44.2% to 52.3%; the fewer VUS in the warm tiers (764 against 1,010) and the lower excess of the third track follow from it.
- The same function applied a SpliceAI rule on the carrier side only (the gnomAD panel table holds no SpliceAI score); both sides now use the consequence alone, which changes at most two carriers.
  The transcript for the NMD rule is read from the HGVS term on both sides.
  A gene with fewer than 15 ClinVar reference variants kept the in-sample MaveDB points in the out-of-fold benchmark; it now gets none, and the code asserts the 16 genes of the benchmark class.
- `A6d`: the restricted model of the Firth likelihood-ratio test dropped the Jeffreys penalty of the full design, so the two penalized likelihoods were not comparable, and a non-converged fit was swallowed by a bare exception.
  `stats_lib.firth_logit` now keeps the penalty of the full design in the restricted fit (two new tests fail on the old code), `A6d` uses the convergence flag, and the summary names the pairs that did not converge (none).
- `A6c`: the cache of the signature table held the old definition of the POLE composite (it still contained the mismatch-repair signature SBS20); composites are now computed from the cached per-signature columns whenever the table is loaded, so a cache cannot go stale (1,946 of 10,224 rows of two columns differed).
  An unknown LOH state or an unknown methylation assay was read as "no second hit"; the flags are three-valued now, and the carriers that cannot be classified are counted on their own (`n_mmr_unclassified_unknown_assay`).
- `A3`: the Benjamini-Hochberg family of the gene excess skipped genes with neither an observed nor an expected carrier, so its size was 83 where 89 genes were pre-specified.
  The family size is now the number of genes.
- `A4`: the somatic baseline of a gene counted the P/LP carriers of that gene and the MC3 calls that echo their germline allele, which inflates the baseline that those carriers are compared with.
  Both are excluded now.
- `A14b`: the regular expression for the AlphaFold residue also matched the HGVS terms of non-missense alleles, so 215 of 637 variants of Data S2 carried a burial class of a residue that the allele does not change.
  The join is restricted to missense alleles, the required inputs are named, and the script asserts that the 13 alleles above the frequency ceiling are the only ones without points.
- `A21`: the guidance for the lowest background bin gave +2 points to the loss of the wild-type copy, while the likelihood ratio of that bin (4.59, lower bound 1.99) earns +1 under the same table `lr_to_acmg_v4` that the other bins use.
  The points are derived from the `A13b` table now, and a test compares them with `lr_to_acmg_v4`.
- `A20b`: the clonal-hematopoiesis audit counted a case once per gene of a group that it carries, so a case with alleles in two genes of one group was counted twice.
  The odds ratios of the cancer-stratified test and the age differences did not move.
- `run_all.sh` ran `A5b` before `A16`, so on a clean run the MaveDB-matched variants that `A5b` reads did not exist and the map was silently empty.
  The order is fixed, and `A5b` stops when the table is missing.

### Counts below 3 in the public tables

The rule is that no table shows an exact carrier count below 3.
These places broke it and are fixed:

- `A2b_variant_fate.tsv` showed the number of calls per variant; it is binned now (`1-2`, `3-4`, `5+`).
- `A4c_variant_second_hits_main.tsv` and `A4c_gene_cancer_second_hits_main.tsv` showed the dual-call-set columns for 6 variants and 1 gene with fewer than 3 tumors assayed by both call sets; the columns are blank in those rows.
- `A4d_epigenetic_exclusivity_main.tsv` listed 4 rows with 1 or 2 assayed carriers; they are dropped.
- `A20_summary.json` gave one founder allele with an exact count of 1 and its net excess, which reveals it; it is `1-2` with a null excess now.
- `A5b` printed `carriers_cn`, the carriers of the copy-number-adjusted model, as 1 or 2 in 70 variant rows of the RNA table and 5 of the RPPA table (and in 8 gene rows) where the model was not fitted; it is blank unless at least 3 carriers entered the model.
  The submission agent's new check of the workbook found this one.
- The sanitized variant tables of `A10` kept the order of the private table, so the position of a row revealed which evidence count had been blanked; they are sorted by gene and id now (the rows are the same).
- One kind of count may be 1 or 2, by the decision of the authors: the parts of a group.
  `A4c_variant_second_hits_main.tsv`, `A5b_rppa_variant_main.tsv` and `A5b_variant_expression_main.tsv` list alleles with at least 3 carriers and count, per allele, the carriers whose tumor shows a feature (LOH of a type, a somatic hit) and the cancer types among them; these are 1 or 2 in 16 to 385 cells of a column.
  The release audit accepts them in these tables only (`GROUP_PARTS` in `scripts/zenodo_release.py`) and only in a row where the group column of the same table (`carriers_seg`, `carriers_dual` or `carriers`) shows 3 or more; the group columns themselves, and every other count, stay under the rule.
  A source archive of the working tree passes the audit and the guard, and a test runs the audit over the three tables as they are in the repository.
  The record and the README say that an exact count of carriers is never below 3 and that these parts of a group of 3 or more can be 1 or 2.
- `common.public_count` and `common.MIN_PUBLIC_COUNT` hold the rule in one place.

### Strict JSON

Six released summaries (`A13`, `A20b`, `A6c`, `A4d`, `A6d`, `A5c`) held the tokens `NaN` or `Infinity`, which are not JSON and which JavaScript, jq and R refuse.
`common.write_json` writes every undefined or infinite number as `null` with `allow_nan=False`, all analyses use it, and a test reads every JSON file of `results/` and of the portal with a strict parser.

### Code removed or merged

- Removed as unused, with identical outputs: `DELETION_ONLY`, the development carrier fallback `CARRIERS_DEV` and its environment switch, the never-false `final_only`, the never-passed `tier` argument of `carrier_matrix`, a dtype no-op and a dead branch of the NMD rules in `common.py`; the truncating columns of `A4` and its unread `A4_summary_main.json`; `LOH_SUBTYPES` and an unused dictionary of `A4c`; `is_truncating` of `A5`; the unused aggregates `lof` and `any_ge2_pts`, a no-op clip and the stale changelog sentences of `A10c`; `in_clinvar_2018` of `A15`; `old_site_ids`, the reassigned `alt_tag`, the duplicate key `alleles_not_in_gnomad_table` and a local copy of `short_hgvs` of `A18`; an unused parameter of `A20b`; `stats_lib.mh_risk_ratio` (only its test used it); `TWO_STAR` and `ONE_STAR` of `annot_lib`; one of the two MaveDB fetch scripts (`09_fetch_mavedb.py` and its second version are one script now).
- Merged into one place: the gene rename map (`GBA` to `GBA1`, `TNFRSF6` to `FAS`) that six scripts spelled out, `strip_prefix`, `residual_z`, `auc`, `oddspath_strength`, `oddspath_calibration` and `lr_to_acmg_v4` (several analyses had their own copy), and `short_hgvs`.
- The packages `scikit-learn` and `seaborn` are removed from `requirements.txt`; nothing imports them.
- The empty directory `analysis/dev/` is removed.

### Silent fallbacks replaced by a stop

- `common.load_variant_evidence` replaces five copies of "take the private table, else the sanitized public one", which would have given other numbers without a message (the public table has no exact counts).
- `A0` stops when a chromosome file is missing or `bcftools index` fails, `A4c` stops without the `A3` table, `A13b` checks its four inputs before it writes, `A20b` raises when a founder allele is missing from the gnomAD panel, `A8` raises when the analyte is missing (it had assumed genomic DNA), `A4d` asserts its 57 genes and keys its cache on the inputs, `A5b` stops without the MaveDB-matched table that `A16` writes.
- The blanket `warnings.filterwarnings("ignore")` of `A6d` is gone; the run writes nothing to the error stream.
- `A0b` applied its one-base window to SNVs as well as indels; the window is now for indels only (the result is identical).

### Stated more carefully

- The docstring of `A10c` said that the benchmarks were validated strictly out-of-fold.
  They are not: the benchmarks reuse variants and thresholds of the calibration of the point scheme; the rows that do not use ClinVar labels are independent of the labels but not of the thresholds.
  The text now says what is true.
- The docstrings of `A5c`, `A5d`, `A6d`, `A8`, `A9`, `A20b` and `A21`, `scripts/README.md`, `data/README.md`, `results/README.md` and the README were corrected where they named an option, a default, an output or a version that the code no longer has (AlphaFold DB model v6 and not v4, `--perms 1000`, the groups of `A9`, the figure map of `results/README.md`).

### The submission build

- `submission/build.sh` wrote the checksums of the four per-case result tables into the tracked `BUILD.txt`, where the checksum of a small table can be tested against guessed contents.
  It lists tracked public files only now, removes `BUILD.txt` first and writes it last (a failed build leaves none), and runs under the bash 3.2 of macOS, where the empty-array expansion of the old script failed.
- Figure S1 cut its axis at -3 and hid three cancer types with a negative excess (CHOL, DLBC, KICH); the limits come from the data now.
- Figure 6B drew a pair as significant by the unadjusted FDR when no copy-number-adjusted fit existed, and filled the missing adjusted estimate with the unadjusted one.
  A pair is significant there only by the adjusted FDR now; a selected pair without an adjusted fit (SDHA in SKCM, 3 carriers) is not drawn, and the legend says so.
- The titles of the supplemental workbook took counts that were typed in the code (6,180 against a table that summed to 6,178, 128 shared genes over 57 rows, a 15-gene set that has 16 genes), and 22 of them ended with an internal stage code.
  The counts come from the tables now and no title names a stage.
  Numeric columns of three sheets were stored as text because blank cells made the reader keep strings; the same blanks stopped the manuscript build with `invalid literal for int() with base 10: '7.0'`.
- The manuscript builder guards 141 statements instead of 111 (143 after the manuscript revision of 2026-12-11).
  Numbers that were typed in the template (853, 540, 1,393, 17,152, 20 shared genes, 16 MaveDB genes, 186 panel genes, four unmapped VUS) come from the results now.
  It no longer reads the gitignored tables that carry barcodes (the cohort counts come from the `cohort` block of `A0_pipeline_counts.json`), silent `.get` defaults and a `try/except ModuleNotFoundError` around the figure code became stops, and the figure widths are described as they are (canvases of 7.2 to 7.8 in, images of 7.1 to 7.9 in), not as exactly 7.2 in.
- 74 tests in five files (`tests/test_submission_*.py`) cover the build script, the figure data, the workbook and the manuscript guards.

### The portal

The committed portal was one page of 456 lines with its script inside and the likelihood ratios of the calculator typed in the script.
It is now `index.html`, `app.js` and `styles.css` with a Vercel configuration (security headers, a content-security policy that allows no inline script, a revalidation header for the data) and an allowlist `.vercelignore` that uploads nothing else.

- Three rules of the calculator were not supported by the calibrated numbers.
  Wild-type loss in the lowest background bin (below 10%) gave +2 points, the value that `A21` had; the likelihood ratio of that bin is 4.6 with a lower bound of 2.0, which is +1 by the v4.0 table.
  Loss of the inherited copy gave -1 in the two highest bins, where the likelihood ratios of `A13b` are 0.56 and 0.53 and the cut for -1 is 0.48; it is shown for information with 0 points now.
  A core HR gene without locus LOH gave -1 whenever the signature box was not ticked, which treats "not assessed" as "measured low"; the new selector starts at "Not assessed" (0 points), and -1 needs a phenotype that was measured low, as in `A10c`.
  The points per bin come from the bundle (`A21`; a test compares them with the `A13b` likelihood ratios), and the rules and thresholds equal those of `A10c` (a test reads them from its source).
  A separate Python implementation of the `A10c` rules agreed with the page in all 6 presets and in 8,000 combinations of the inputs.
- Every number on the page comes from a template that the build fills from `results/` (78 text elements); the static text keeps definitions only, and a test fails when a result numeral stands in `index.html` or `app.js`.
  Four numbers of the page moved with the rerun: unique VUS 6,178 to 6,180, VUS downgraded 44.2% to 52.3%, and the calibrated excess of the third and fourth track, 2.04 to 2.03 and 2.17 to 2.26.
- The bundle holds only the fields that the page reads, declared in a contract that the build writes and the page checks when it loads.
  Carriers are bins, and the build refuses a barcode, a per-case field, a flag of tumor evidence on a variant with 1 or 2 carriers, and a cell of the exome atlas with fewer than 5 tumors.
  Both data files are strict JSON and are written atomically; p-values and rates are rounded to 3 significant digits.
- Other changes that the review asked for: permalinks that keep the tab, the filters, the sorting and the selected gene or variant; a message instead of a stop when `localStorage` is blocked, the clipboard is refused or the browser lacks `DecompressionStream`; a pager and a note on the X chromosome for the exome table; a drawer that is inert while closed, with focus moved in and restored; and the removal of unused ids, bundle fields and constants.
  The page and the stylesheet pass a static check of accessible names, the state of toggles, the contrast of text (4.5 to 1) and of control borders (3 to 1) in both themes, computed from the palette.
- Two defects were found by the last checks and are fixed: the NMD column of the variants table shows "-" for the 1,611 non-truncating variants but sorted them among the values, and a sentence of `app.js` still called gnomAD "controls" (the test looked in `index.html` only, and looks in both files now).
- The page calls the 89 genes "dominant genes", as the manuscript does; "primary" stays for the primary classification and the primary analysis.
- `tests/test_portal.py` has 44 tests (the contract, the privacy checks, the statistics against `results/`, the calculator, the headers and the static structure) and `tests/test_expansion_2026.py` adds 10.
  The page was also run once in a scripted fake DOM (21 scenarios; 20 of 20 injected faults were caught, and the one failing scenario was the NMD sort above); that harness is not in the repository.

### Release tooling, guards and hooks

The release reviewer found 20 problems, and all of them are fixed.
The tests of the release tooling number 579 (375 for `zenodo_release.py`, 160 for the guard, 32 for `A22` and 12 for the hook and the workflow).

- The guard could be passed by a barcode in a container it did not open (zip, tar, bzip2, xz, a zip in a zip, a gzip that is not gzip), by one written with dots, spaces, other dashes, look-alike letters or zero-width characters, and by a file name.
  It opens every container by its magic bytes (nested up to 6 levels, 50,000 members and 4 GiB), normalizes the text before it matches, scans the names of files and archive members, reads the header of a table in any common layout (byte-order mark, delimiters, comment and title lines, a header row anywhere in a sheet, parquet categories), and refuses what it cannot open.
  Staged blobs go through the same code.
- The short-identifier layer needs the cohort list, which exists only on the approved machine, and used to be off without a word.
  It says so now, the release commands refuse to run without the list unless `--no-cohort-list` is given, and CI runs the guard with that flag.
- The hook lived in one clone only.
  `.githooks/pre-commit` and `.githooks/install.sh` are tracked, and `.github/workflows/privacy-guard.yml` runs the guard and the tests of the guard and the hooks on every push and pull request.
- The exact-count audit of the release works by content: every integer-valued column of a table of variants, except a short list with a reason for each entry, must not hold 1 or 2.
  The old audit knew a closed list of column names and missed `calls`, `carriers_dual`, `carriers_seg` and `carriers_assayed`.
- Zenodo client: only requests that can be repeated are retried, and a POST is reconciled with a GET before it is repeated; the token is checked for printable ASCII, never sent on a redirect and never echoed by an error; version, DOI and token are matched in full (a trailing newline passed `$`); the state of a draft is saved as soon as the draft exists, so a failed upload cannot lead to a second draft with another DOI; `upload` and `publish` refuse unless the draft reserved the DOI that the README names; `provenance.json` must describe the tables (checksums of outputs and inputs, annotation record, scope).
- The documented order of use could not be run (it built with a DOI before a draft existed to reserve one).
  The new order is in the README and in the docstring, and a test runs it against a mock server.
- `A22` exports the whole cohort by default (`--scope all`), checks that duplicate candidate rows agree (76 duplicates, none disagrees), no longer has the option that skipped the gnomAD table, ignores untracked files when it says whether the tree is dirty, and writes a gzip header without a file name and time (equal tables are equal files).
  Its tables have the same content as the export before this review, and all 2,598 alleles of the catalog agree with it on every shared column (a test).
- The record said "no exact count for any allele" although the source archive holds tables with exact counts from 3 on (`A18`, `A19`); it says "no exact count below 3" now, and it calls gnomAD a population reference.

### Checked and found correct

The Firth fit against the ordinary maximum-likelihood fit where the two must agree (a test), `lr_to_acmg_v4` against the point table of ClinGen SVC v4.0 (tests of every boundary), the five-fold out-of-fold calibration of the MaveDB points in `A17b`, the outputs of `A10c`, `A11`, `A12`, `A14`, `A15`, `A16` and `A19` (unchanged byte for byte by the rerun; `A0b`, `A0c` and `A2` are identical on the isolated copy), and every variant table of `results/` against the rule above (a scan of the columns that count carriers, cases or calls).

### Left as it is, for the authors to decide

- The ClinGen panel.
  The tracked `analysis/gene_panel/gene_panel_2026.tsv` (187 genes) was built from the export of 2026-10-11, which is not in the repository; the builder reads the export of 2026-11-26 that is, which gives 189 genes (SCG5 and SMARCAL1 added, CDKN1C moved from Strong to Definitive).
  A fresh clone therefore builds another panel.
  Either the older export is added to the repository (the results stay), or the newer one is adopted (a rerun from stage 4).
- The point scheme of `A10c` has one rule that no calibration supports: the -1 for a core HR gene with no LOH and a measured low HRD and ID6 score (the source of `A10c` says that this combined rule is not a calibrated criterion).
  The portal applies it only to a phenotype that was measured low, as `A10c` does; its other uncalibrated rule, the -1 for the loss of the inherited copy (`A13b` likelihood ratios 0.64, 0.56 and 0.53, above the 0.48 that `lr_to_acmg_v4` needs for a point), is removed.
- The RPPA adjustment for copy number and purity in `A10c` applies only where at least 15 non-P/LP tumors are assayed.
- Three confidence intervals of the Mantel-Haenszel likelihood ratio are in use: the bootstrap over variants (`A10`, `A15`), the Greenland-Robins interval (`A10c`) and the Koopman interval (`A13b`, `A10c` below 5 positive or 10 negative variants).
  The `A16b` OddsPath thresholds are calibrated in the data they are applied to, and the `A13b` intervals do not cluster by variant.
- The nominated-VUS list implies an evidence count of at least 2 for variants with 1 or 2 carriers, and `in_2018_catalog`, `in_rare_burden_set` and `n_evidence` of the public catalog repeat other columns.
- `total_cn` and `hscn1 + hscn2` differ in 149,711 of the 1,842,189 copy-number segments (8.1%); the LOH call uses only `hscn1` and `hscn2`, and 16,632 of the 459,418 LOH segments (3.6%) would change their type (deletion, copy-neutral, amplified) if the sum were used.
- The default of 6 workers of `scripts/02_run_liftover.sh` and 4 of `scripts/05_fetch_gnomad_panel.sh` exceed the 2 workers that the author's machine tolerates; the carrier extraction defaults to 2 now.
- `data/public/functional_assays/index.json` is stale (the MaveDB table has 22 sets, 17 genes and 164,277 variants), and no script builds `ensembl115_protein_coding_genes.tsv` or the inputs of the 03b annotation step.
- The `A5d` result for ovarian cancer changes only after `scripts/12_fetch_cptac_tcga_ms.py --force`, which needs the network and was not run.
- `A3` writes 21 files for its seven sensitivity tags that nothing reads.
- The untracked directory `.licenses/` (two API-terms notices) is not ignored by git; adding it to `.gitignore` is suggested.
- The archived first version `archive/v1_2026-11-26/` still has variant tables with exact counts of 1; it has to be sanitized or removed before the repository is made public.
- The release that was built on 2026-12-08 (`release/2.0.0`, from commit `0f43d29`) predates every change of this review, and the audit of this review refuses its source archive.
  Four tables of `results/` hold exact counts of carriers of 1 or 2 per allele: `A2b_variant_fate.tsv` (`calls`, 799 cells), `A4c_variant_second_hits_main.tsv` (`carriers_dual`, 6 cells) and `A5b_rppa_variant_main.tsv` and `A5b_variant_expression_main.tsv` (`carriers_cn`, 5 and 66 cells).
  The README of that release says that no exact count below 3 is given, so the files that were uploaded from it have to be replaced (a draft is changed by deleting and uploading files; for a record that is already published, a new version or a request to Zenodo support is needed).
  After the changes are committed, `analysis/A22_export_comprehensive_reclassification.py` and the release build have to be run again, in the order of the README.
- The policy of the README bins the carrier counts of variants only.
  Gene-level counts stay exact in the portal and in the tables of `results/`: 22 of the 186 genes of the portal have 1 or 2 carriers, 305 of its 362 gene-by-cancer cells have 1 or 2, and the `A5b` RPPA gene table gives 2 carriers for CDH1, CTNNA1, MET and TSC2.
  Either the policy is stated for genes as it is, or these counts are binned as well.
- The portal was not run in a real browser, with a screen reader or on Vercel, and the scripted fake-DOM harness that was used (21 scenarios) is not in the repository.
  The content-security policy allows inline styles because the page builds `style` attributes; scripts are limited to the files of the page itself.
- Typed numbers that the manuscript builder cannot tie to a file: the breakdown of the nine removed cases by cancer type and by provenance of the sample (the source is the table with barcodes), the counts by type of normal sample (only their sum is guarded), the number of VCEP genes, the region of 17q12, the UK Biobank share of the gnomAD exomes and the parameters of the Methods.
  The counts of 10 baseline Cox models, 33 cancer types and 184 genes in Data S3 are true now and unguarded.
- `submission/BUILD.txt` ends with the hashes of the untracked `manuscript.docx` and `manuscript.pdf` ("local-only products", written only when the run made them); the four lines are deleted if the file must name tracked files only.
- The metric label `Allele-specific Loss_of_WT (mutant retained!)` is a key of `A13b` that the manuscript builder, a figure script, the tests and the portal read; a rename needs all five edits at once.
