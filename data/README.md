# PanCanAtlas Germline AWG data

Data for "Pathogenic Germline Variants in 10,389 Adult Cancers" (Huang et al., Cell 173(2):355-370, 2018, doi:10.1016/j.cell.2018.03.039).
Source page: https://gdc.cancer.gov/about-data/publications/PanCanAtlas-Germline-AWG
The page was snapshotted on 2026-11-25 (GDC Data Release 46.0).

## Layout

```
data/
  controlled_access/          GDC controlled-access files (dbGaP phs000178, TCGA). Token required.
  supplementary_tables/       Cell supplementary Tables S1-S7 (open access)
  paper/                      Published PDF
  gdc_page_snapshot/          HTML of the GDC publication page when this was assembled
  public/                     Open resources for the 2026 re-analysis (see below)
  controlled_derived/         Tables derived from the controlled-access genotypes (mode 700, never shared)
scripts/
  download_gdc_controlled.sh  Token-based, resumable, MD5-verified downloader
```

## Controlled-access files (GDC)

All three files on the GDC page are controlled access.
The manifest is `controlled_access/PanCan-Germline_Controlled_GDC-Manifest.txt` (GDC manifest format: id, filename, md5, size).

| File | GDC file ID | Size | Description |
| --- | --- | --- | --- |
| `PCA.r1.TCGAbarcode.merge.tnSwapCorrected.10389.vcf.gz` | `0fbc9ce6-aed8-4bc6-a24f-9cf8229654a1` | 28.58 GB | Combined, filtered GATK, VarScan2 and Pindel calls on WES for the 10,389 passed-QC samples |
| `PCA.r1.TCGAbarcode.merge.tnSwapCorrected.10389.vcf.gz.tbi` | `672b862d-da2b-4d51-94e3-a2c7a52ac3fb` | 2.37 MB | Tabix index for the VCF |
| `PCA_pathVar_integrated_filtered_adjusted.tsv` | `180e1bc6-22f0-424b-8a21-305c08af22a7` | 2.64 MB | Prioritized cancer-related variants. Use the `Overall_Classification` column to separate Pathogenic, Likely Pathogenic and Prioritized VUS |

The TSV has 1,393 variant rows and 181 columns.
`Overall_Classification` splits them into 435 Pathogenic, 418 Likely Pathogenic (853 together, matching the paper) and 540 Prioritized VUS.

A file is complete only when it has no `.part` or `.pdl` suffix.
The downloader renames a file into place only after its size and MD5 match the manifest.

Status as of 2026-11-25: all three files are downloaded and MD5-verified against the manifest.
The VCF finished at about 14:45 local time, roughly 4 hours after it started, at about 2 MB/s.
Re-running `scripts/download_gdc_controlled.sh` reports each file as already complete, after re-checking its MD5 (several minutes for the VCF).

### How to download

1. Log in at https://portal.gdc.cancer.gov with your eRA Commons account.
   The account must be linked to a dbGaP approval that covers TCGA (phs000178).
2. Click your username (top right) and choose "Download token".
3. Save it outside the project at `~/.gdc/gdc-user-token.txt`, then run `chmod 600` on it.
4. Run `scripts/download_gdc_controlled.sh` from the project root.
   It skips finished files and resumes interrupted ones, so it is safe to re-run after an interruption.

The GDC API caps each connection at roughly 0.25 MB/s, which would make the 28.6 GB VCF take over a day on one stream.
The script therefore splits large files into 64 MB byte ranges and fetches 16 at once, which measured about 2.2 MB/s in total (roughly 3.6 hours for the VCF).
Set `GDC_CONNECTIONS` to change the number of connections, and keep the machine awake while it runs (for example `caffeinate -i scripts/download_gdc_controlled.sh`).
While a large file is in progress you will see `<name>.pdl` (preallocated to full size, so its size does not show progress) and a hidden `.<name>.chunks/` folder with one `done.N` marker per finished chunk.
Neither exists once the file is verified and renamed into place.

The token is valid for 30 days and grants access to everything the account is authorized for, so keep it out of the project folder and out of version control.
You can confirm the account's authorizations while logged in at https://portal.gdc.cancer.gov/auth/user.
The GDC Data Transfer Tool (`gdc-client download -m <manifest> -t <token file>`) works equally well if you prefer it.

Controlled-access data must stay on storage that meets your dbGaP data use certification, and must not be shared or committed to a public repository.
The `controlled_access/` folder is set to owner-only permissions (mode 700).

## Supplementary tables (Cell, open access)

| File | Contents |
| --- | --- |
| `mmc1.xlsx` | Table S1: S1A cancer predisposition genes, S1B coverage, S1C CharGer classification |
| `mmc2.xlsx` | Table S2: S2A pathogenic variants, S2B prioritized VUSs, S2C pleiotropy variants, S2D nominated variants |
| `mmc3.xlsx` | Table S3: S3A cancer carrier frequency, S3B cancer gene association, S3C novel cancer gene |
| `mmc4.xlsx` | Table S4: S4A LOH, S4B biallelic events |
| `mmc5.xlsx` | Table S5: S5A gene expression association, S5B RPPA association |
| `mmc6.xlsx` | Table S6: S6A single variant association, S6B co-localized variants, S6C MDACC validation, S6D PTM, S6E co-clustered variants, S6F RET variants |
| `mmc7.xlsx` | Table S7: onset association |

Cell.com and PMC both put a bot check in front of scripted downloads.
If you need to re-fetch a table, download it in a browser and confirm that `file <name>` reports "Microsoft Excel 2007+".
A "Just a moment..." HTML page saved as `.xlsx` means the bot check was downloaded instead of the table.

## Paper

`paper/Huang2018_Cell_PanCanAtlas_Germline_PIIS0092867418303635.pdf` is the published Cell article (31 pages: main text, STAR Methods and references), and `paper/Huang2018_fulltext_extracted.txt` is its extracted text.

## Public resources for the 2026 re-analysis

Everything here is open access and is fetched by scripts in `scripts/`.
`public/pancanatlas/` and `public/pancanatlas_ancillary/` hold the PanCanAtlas files listed on the GDC pages for the PanCanAtlas publications, the genetic ancestry publication (CCG-AIM-2020), the DNA damage repair publication (PanCan-DDR-2018) and the immune landscape and aneuploidy publications.
The downloader is `scripts/download_open_pancanatlas.py`.
It fetches 29 files in two sets, `main` (9 files into `public/pancanatlas/`) and `ancillary` (20 files into `public/pancanatlas_ancillary/`), and writes one `SHA256SUMS` file into each directory because the GDC publishes no checksum for these files.
The pipeline reads both directories, so a fresh checkout needs both sets (no argument fetches both).
`public/reference/clinvar_current/` is the ClinVar GRCh38 release of 2026-11-22 (MD5 verified against NCBI) with its `variant_summary.txt.gz`.
`public/reference/clinvar_2018/` is the ClinVar GRCh37 release of 2018-01-28 (MD5 verified), used for the out-of-time validation.
`public/reference/clingen/` is the ClinGen gene-disease validity export of 2026-11-26.
`public/reference/gnomad_v4.1_panel/` holds gnomAD v4.1 exome variants for the windows of the panel genes, fetched by region from the public gnomAD bucket, plus their fastVEP annotation.
`public/reference/fastvep_stack/` is the supplementary-annotation database directory read by fastVEP: ClinVar, ClinVar protein index, ClinGen, and links to the gnomAD, REVEL, SpliceAI, PhyloP and gene-constraint databases of the local fastVEP checkout.
`public/reference/liftover/` holds the two GRCh37 to GRCh38 chain files (Ensembl primary and UCSC fallback in 17q12; details below).

Two properties of the controlled-access VCF matter for anyone reusing it.
First, it is a union of per-sample calls: non-carriers are `./.`, never `0/0`, and the INFO allele counts describe one source record, so cohort counts must be rebuilt from the genotypes.
Second, at multi-allelic records the genotype allele indices were not remapped when the per-sample files were merged, so a carrier's allele cannot be trusted there (BRCA1 17:41243800 is one example).

`public/functional_assays/` holds the 22 MaveDB score sets used for the functional validation, fetched by `scripts/09_fetch_mavedb.py`.
They cover 17 genes (MSH2, TP53, PTEN, CHEK2, RAD51C, BRCA1, PALB2, BRCA2, VHL, BAP1, BARD1, RAD51D, XRCC2, MLH1, TSC2, STK11, SMARCB1) and 164,277 variants, and some genes have more than one set.
The index of the sets is `index_v2.json`.
`index.json` in the same directory is left over from an earlier version of the script that fetched 10 sets, and nothing reads it.

`public/external_cohorts/msk_impact_2021/` holds the open data of the MSK-IMPACT germline-somatic cohort (Srinivasan et al., Nat Genet 2021).
The files were copied by hand from the `taylor-lab/somatic-germline` repository (https://github.com/taylor-lab/somatic-germline), because no script downloads them.
`analysis/A13b_external_replication.py` reads two of them.
`figure2_data.tsv` has one row per germline variant-tumor call (497,003 rows, with gene, zygosity, cancer type, age at diagnosis and the pathogenic flag).
`Figure4A_B_C_data.txt` has the 112 mismatch-repair gene carriers (MSH2, MSH6, MLH1 and PMS2) with their MSI type.
`analysis/A21_exomewide_loh_atlas.py` reads neither file, but it needs `results/A13b_msk_baseline_stratified_lr.tsv`, so it depends on them through A13b.
`analysis/run_all.sh` skips A13b with a warning when either file is missing.
The other four files in the directory (`all_somatic_drivers_3D.txt`, `figure3a_data.tsv`, `oncogenic_drivers_3B_C.txt` and `supp_data_github.Rdata`) are read by no script.
SHA-256 of the two copies on this machine, checked on 2026-12-10: `figure2_data.tsv` 8cede077a517e2f8cafe9daeb741edffe109ed0406e84949c1302c5785a2b71c, `Figure4A_B_C_data.txt` be5748b6db8fe8e41ffc73cf0f834e595d007719710d4db7fd970820a521658c.

## Liftover chain files (GRCh37 to GRCh38)

`data/public/reference/liftover/` holds two public chain files, used by `scripts/02_run_liftover.sh`.
`GRCh37_to_GRCh38.chain.gz` is the Ensembl assembly mapping (downloaded 2026-11-25, SHA-256 recorded below) and is the primary chain.
`hg19ToHg38.over.chain.gz` is the UCSC chain, https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz (downloaded 2026-11-26).
The UCSC chain is a fallback only inside the region where the Ensembl chain has no block at all, hg19 chr17:33,998,439-36,998,008 (17q12, about 50 protein-coding genes), and only for chains of score 1e9 or more (`FALLBACK_REGIONS` and `FALLBACK_MIN_SCORE` in `scripts/02_liftover_sites.py`).
Everywhere else the sites that the Ensembl chain does not lift stay unlifted.
SHA-256: GRCh37_to_GRCh38.chain.gz 351de3cd4a01d9fcffd38881981767b697090d2eba876740891b96d5c546b100, hg19ToHg38.over.chain.gz 5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d.
