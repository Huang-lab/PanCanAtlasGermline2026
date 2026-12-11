# Pipeline scripts

Run the stages in order from the project root.
Stages 1 to 5 read the controlled-access VCF and write only under `data/controlled_derived/`, which is mode 700 and must stay on this machine.
The Python scripts run with the project environment (`uv venv .venv`, then the packages in `requirements.txt`) and are started with `python3 -I`.
`bcftools`, `bgzip` and `tabix` must be on the PATH.

File prefixes are not stage numbers.
`04_select_candidates.py` is stage 4a, `05_extract_carriers.py` is stage 4b and `08_classify_carriers.py` is stage 5.
`04a_build_sample_table.py` belongs to the tumor stage and has nothing to do with stage 4a.

## Prerequisite: the fastVEP checkout

Stages 2, 3, 3b and 7 and the two gene-list scripts `00b` and `00c` use a built checkout of fastVEP in the sibling directory `~/Projects/fastVEP`.
Nothing in this repository downloads, builds or pins that checkout.
Stage 3 writes the fastVEP version, the hash of the binary and the commit of the checkout to `annotate_provenance.txt` next to its output.
The directory `data/public/reference/fastvep_stack/` holds symbolic links with absolute paths into `~/Projects/fastVEP/data/benchmark/`, so it breaks when the checkout moves.

Each default below can be replaced by the environment variable of the third column.
`00b_mane_select_genes.py` and `00c_mane_cds_nmd_rules.py` read no environment variable and take the GFF3 as their only argument.

| What | Default | Variable | Read by |
| --- | --- | --- | --- |
| fastVEP binary | `~/Projects/fastVEP/target/release/fastvep` | `FASTVEP` | `03_annotate_sites.sh`, `03b_annotate_reclass2018.sh`, `07_gnomad_controls.py` |
| Directory with the Ensembl 115 GRCh38 GFF3 and the GRCh38 FASTA | `~/Projects/fastVEP/test_data/organisms/human` | `HUMAN` in `03_annotate_sites.sh` and `03b_annotate_reclass2018.sh`, `FASTVEP_HUMAN` in `07_gnomad_controls.py` | the same three scripts |
| GRCh38 FASTA, with its `.fai` index next to it | `Homo_sapiens.GRCh38.dna.primary_assembly.fa` in that directory | `GRCH38_FASTA` | `02_run_liftover.sh` (bcftools reads the FASTA) and `02_liftover_sites.py` (reads `$GRCH38_FASTA.fai`) |
| Ensembl 115 GRCh38 GFF3 | `Homo_sapiens.GRCh38.115.gff3` in that directory | first argument | `00b_mane_select_genes.py`, `00c_mane_cds_nmd_rules.py` |
| Supplementary annotation directory | `data/public/reference/fastvep_stack` | `STACK` | `03_annotate_sites.sh`, `03b_annotate_reclass2018.sh` (stage 7 always reads the default directory) |

The directory variable and `GRCH38_FASTA` are independent.
Set both when the checkout lives elsewhere.
The two names of the directory variable (`HUMAN` and `FASTVEP_HUMAN`) are historical.

## Rerunning a stage

`run_stage3_to_5.sh` runs stages 3, 4a, 4b, 5 and 3b.
It skips stages 3, 4a, 4b and 3b when their output exists, and it always runs stage 5 again, which rewrites `stage5/` from the stage 4 files.
Delete the output of a stage to redo it, and everything after it that depends on it.
Each of these stages writes its main output to a temporary file and renames it at the end, so an interrupted run leaves nothing that looks finished.
Stage 1 skips a chromosome whose `.done` marker exists.
Stage 2 and the other scripts have no skip test and run again from the start.
Stage 7 reuses `gnomad_panel.pass.vcf.gz` and `gnomad_panel.annotated.vcf.gz` when they exist.
The 2026 fetchers (`09` to `12`) keep the downloads that they already hold and do not fetch them again; `12_fetch_cptac_tcga_ms.py` fetches again only with `--force`.

## Environment variables

| Variable | Default | Script and meaning |
| --- | --- | --- |
| `JOBS` | 2 | `run_stage3_to_5.sh`: chromosomes that stage 4b reads at the same time, each a bcftools pass over the 28.6 GB VCF |
| `JOBS` | 2 | `02_run_liftover.sh`: chromosomes lifted at the same time |
| `JOBS` | 2 | `05_fetch_gnomad_panel.sh`: chromosomes fetched at the same time |
| `THREADS` | 2 | `01_extract_sites.sh`: bcftools threads |
| `OUT` | `data/controlled_derived/stage1` | `01_extract_sites.sh`: output directory |
| `MAX_AC` | 200 | `03_annotate_sites.sh`: sites seen in more cohort alleles than this are not annotated |
| `EXTRA` | none | `03_annotate_sites.sh`: extra flags for fastVEP |
| `GDC_CONNECTIONS` | 16 | `download_open_pancanatlas.py` and `download_gdc_controlled.sh`: parallel connections |

Raise `JOBS` only on a machine that has memory and disk to spare for that many processes.

## Public inputs from scratch

`download_open_pancanatlas.py` fetches 29 open-access files from the GDC, in two sets that the pipeline reads from two directories.
Each set has its own `SHA256SUMS`, because the GDC publishes no checksum for these files.

| Set | Directory | Files |
| --- | --- | --- |
| `main` | `data/public/pancanatlas/` | 9: RNA-seq, RPPA, the ABSOLUTE segment and call tables, MC3, TCGA-CDR, clinical data, sample quality, SNP6 segments |
| `ancillary` | `data/public/pancanatlas_ancillary/` | 20: ancestry (CCG-AIM-2020), DNA damage repair, immune landscape, aneuploidy, HRD and purity resources |

```
python3 scripts/download_open_pancanatlas.py             # both sets
python3 scripts/download_open_pancanatlas.py ancillary   # one set
python3 scripts/download_open_pancanatlas.py TCGA-CDR-SupplementalTableS1.xlsx   # one file, into the directory of its own set
```

`04a_build_sample_table.py` and `tumor_sample.py` (which `06_prepare_tumor_tables.py` imports as well) read both directories, so a fresh checkout needs both sets.
The reference downloads of `data/README.md` (ClinVar, ClinGen, the liftover chains) are fetched by hand and are not scripted here.
`analysis/gene_panel/ensembl115_protein_coding_genes.tsv` is a tracked input of `05_fetch_gnomad_panel.sh` and `10_fetch_alphamissense_panel.py`, and no script of this directory rebuilds it.

## Stages

| Stage | Script | What it does |
| --- | --- | --- |
| download | `download_gdc_controlled.sh` | Token-based, resumable, MD5-verified download of the three controlled-access files |
| download | `download_open_pancanatlas.py` | Parallel ranged download of the 29 open PanCanAtlas files in two sets (`main`, `ancillary`), with one SHA-256 list per set |
| panel | `00_build_gene_panel.py` | Merge the 2018 genes, ClinGen cancer genes, ACMG secondary findings and extra genes, with an inheritance class |
| panel | `00b_mane_select_genes.py` | The genes that have a MANE Select transcript in the Ensembl 115 GFF3 (`analysis/gene_panel/mane_select_genes.txt`) |
| panel | `00c_mane_cds_nmd_rules.py` | For the MANE transcript of each panel gene, the CDS length, the number of coding exons and the NMD-escape cutoff (`analysis/gene_panel/mane_cds_nmd_rules.tsv`) |
| 1 | `01_extract_sites.sh CHROM...` | One pass per chromosome: cohort sites with allele counts rebuilt from genotypes |
| 2 | `02_liftover_sites.py`, `02_run_liftover.sh` | GRCh37 to GRCh38 by the Ensembl chain file (the UCSC chain only inside the 17q12 gap of the Ensembl chain), reference check and left alignment |
| 3 | `03_annotate_sites.sh` | fastVEP annotation (one consequence per allele and gene, `--pick-allele-gene`) and ACMG classification of the lifted sites |
| 3b | `03b_annotate_reclass2018.sh` | The same annotation for the 1,393 variants of the 2018 table, for `analysis/A2_reclassify_2018.py` (its inputs `sites38.vcf.gz` and `mapping.tsv` come from code that is not in this directory) |
| 4a, 4b | `04_select_candidates.py`, `05_extract_carriers.py` | Candidate selection (one annotation entry per variant, MANE-eligible, see `annot_lib.choose_entry`; the rules are in the docstring), then carrier genotypes of the candidates from the VCF (read counts from the three layouts of AD in the union file: GATK, VarScan with RD, and merged multi-allelic records) |
| 5 | `08_classify_carriers.py` | Read-level and site-level QC, multi-allelic resolution, final tier per carrier |
| tumor | `04a_build_sample_table.py`, `06_prepare_tumor_tables.py` | Per-case covariates, MC3, ABSOLUTE, expression and RPPA tables, with one tumor sample type per case (`tumor_sample.py`) |
| controls | `05_fetch_gnomad_panel.sh`, `07_gnomad_controls.py` | gnomAD v4.1 panel-gene variants, classified with the same engine, aggregated per gene and ancestry |
| 2026 refs | `09_fetch_mavedb.py`, `10_fetch_alphamissense_panel.py`, `11_fetch_alphafold_structures.py`, `12_fetch_cptac_tcga_ms.py` | Fetch the 22 MaveDB score sets of 17 genes (164,277 variants), panel-filtered AlphaMissense hg38 scores, canonical AlphaFold DB and cryo-EM 3D residue burial tables, and matched CPTAC-TCGA mass-spectrometry proteomics |
| gdc companion | `build_gdc_case_catalog_2026.sh`, `export_controlled_case_catalog.py` | Turnkey local builder for authorized dbGaP `phs000178` holders producing `data/controlled_derived/PCA_pathVar_2026_v2.tsv.gz` (mode 600, strictly gitignored) superseding the 2018 GDC per-case table |
| release | `zenodo_release.py` | Build the public data release (source archive of one commit, the tables of `analysis/A22_export_comprehensive_reclassification.py`, README, manifest) and upload it to Zenodo as a draft; publishing is a separate step that needs `--yes`. Every file is scanned for case identifiers first; see the main README |

`09_fetch_mavedb.py` and `11_fetch_alphafold_structures.py` list every score set or gene that they could not fetch and exit with 1.
`10_fetch_alphamissense_panel.py` and `05_fetch_gnomad_panel.sh` print the panel genes that have no span in `ensembl115_protein_coding_genes.tsv` and are therefore not fetched (today only RMRP, a non-coding RNA gene).
Both read the 2018 symbols GBA and TNFRSF6 of the gene list as GBA1 and FAS through `annot_lib.PANEL_RENAMES`, the one copy of that map under `scripts/` (`analysis/common.py` holds the same map).

The fetchers feed the analyses as follows.
`09_fetch_mavedb.py` feeds `analysis/A16_functional_validation.py` and `analysis/A16b_mave_calibrated_track.py`, and A16b writes `analysis/tables/mave_panel_scores.parquet`.
`10_fetch_alphamissense_panel.py` feeds `analysis/A17b_vcep_ai_benchmark.py`, which also reads `mave_panel_scores.parquet` and writes `analysis/tables/tcga_vcep_ai_mave_scores.parquet`.
`11_fetch_alphafold_structures.py` feeds `analysis/A5c_structure_ddg_and_splicing.py`, `analysis/A5d_cptac_proteogenomics.py` and `analysis/A14b_export_enriched_catalog_2026.py`.
`12_fetch_cptac_tcga_ms.py` feeds `analysis/A5d_cptac_proteogenomics.py`.
`analysis/A14b_export_enriched_catalog_2026.py` stops unless it finds three inputs: the AlphaFold table of `11_fetch_alphafold_structures.py` (`data/public/reference/structures/alphafold_residue_features.parquet`), `mave_panel_scores.parquet` of A16b and `tcga_vcep_ai_mave_scores.parquet` of A17b.
The MSK-IMPACT files that `analysis/A13b_external_replication.py` needs are not fetched by any script; `data/README.md` says where they come from.

Libraries: `annot_lib.py` (annotation parsing, the choice of one entry per variant, MANE eligibility, ClinVar significance and the final tier rule), `tumor_sample.py` (the tumor sample type of each case), `stats_lib.py` (Firth regression, stratified exact test, Poisson enrichment, Mantel-Haenszel ratios, FDR, OddsPath calibration), `seg_lib.py` (copy-number state at a locus).
`check_no_case_identifiers.py` refuses a commit that holds a TCGA barcode, a short cohort identifier or a per-case column; see the main README.

The `analysis/` directory holds the analyses themselves (`A0` to `A22`) and `analysis/PLAN.md`, which fixes the definitions before any carrier-level result was inspected.
