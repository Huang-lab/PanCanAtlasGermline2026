# PanCanGermline 2026 Web Atlas and Research-Use Tumor-Evidence Calculator

A static web portal for the 2026 reanalysis of the TCGA PanCanAtlas germline cohort (originally Huang et al., Cell 173:355, 2018).
It has no server and no backend: the browser loads one HTML page, one script, one style sheet and two data files.

## What the portal shows

1. **Tumor-Evidence Calculator.**
   It looks up how often a gene loses a copy by chance (loss of heterozygosity, LOH) in tumors of one cancer type.
   It then scores tumor LOH, DNA-repair mutational signatures, missense protein loss and somatic promoter methylation on the ACMG/AMP points scale.
2. **Hereditary Cancer Genes.**
   Observed TCGA carrier frequencies against the gnomAD v4.1 population expectation, tumor second hits, RNA, RPPA, CPTAC mass spectrometry and MSK-IMPACT replication for every panel gene.
3. **Variant and VUS Catalog.**
   The de-identified allele catalog with the primary classification (Data S1) next to the updated research track (Data S2).
4. **All-Gene LOH Baselines.**
   Background LOH rates of every protein-coding gene in every cancer type that has enough tumors, loaded on demand from a compressed file.
5. **Benchmarks and Downloads.**
   The validation tables behind the paper and tab-separated downloads of Data S1, S2, S3 and the panel gene table.

Every number in the page text comes from the data bundle, so a rebuilt bundle changes the text with it (see "Statistics in the page text").

## Files

| File | Role |
| --- | --- |
| `index.html` | Page structure. The statistic text inside it is written by the build. |
| `app.js` | All behaviour. It declares the bundle fields it reads in `BUNDLE_CONTRACT`. |
| `styles.css` | Dark and light themes, layout and focus rings. |
| `favicon.svg` | Icon. |
| `data/atlas_bundle.json` | Gene, variant, benchmark and calculator tables (strict JSON). |
| `data/exome_loh_atlas.json.gz` | All-gene LOH rates in a compact column layout, fetched when the all-gene tab or the all-gene calculator scope is first used. |
| `build_portal_data.py` | Writes both data files and refreshes the statistic text of `index.html`. |

## Rebuild and preview

```bash
.venv/bin/python -I portal/build_portal_data.py
.venv/bin/python -I scripts/check_no_case_identifiers.py
python3 -m http.server -d portal 8765 --bind 127.0.0.1
```

The build reads only aggregate tables: `results/*.tsv`, `results/*.json`, `results/catalog/*` and `analysis/gene_panel/primary_set_v2.tsv`.
It never reads the controlled-access data or the per-case result tables.
It writes both data files and `index.html` through temporary files and replaces them only when every check has passed.
The output is deterministic: the same results give byte-identical files.

## Data contract

`BUNDLE_CONTRACT` in `app.js` lists every bundle field the page reads.
The build trims each block except `genes` and `variants` to those fields, and it stops when a listed field is missing from every record.
When the page starts it checks the bundle against the same list.
A bundle that does not match shows an error that names the missing fields instead of a half-working page.
A blank value in the results tables is stored as an absent field or as null, never as 0 or NaN, and the page shows a dash for it.
The page never turns a missing value into 0.
A blank `carriers_cn` in the A5b tables means that the copy-number-adjusted model was not fitted for that gene, and its estimate is blank as well.
The build stops when one of the two is present without the other.

Rounding rules of the bundle: p-values, FDRs and allele frequencies keep 3 significant digits, every other decimal keeps 4 places, and whole numbers are written as integers.
The build stops instead of writing a non-zero value as 0.

## Statistics in the page text

Elements of `index.html` that quote a statistic carry a template, for example `data-stat-text="{n_cases} TCGA patients"`.
The build fills the text of each element from the results and stores the same strings in `meta.stats` of the bundle.
`app.js` renders the same templates again when it starts, so the text always matches the bundle that is loaded.
The build stops when a template names an unknown statistic, when a statistic is used nowhere, when `app.js` asks for an unknown statistic, or when a templated element holds anything but text.
The point weights, calling thresholds and gene sets of the calculator text are statistics as well, so the text cannot drift from the numbers that score a tumor.

## Calculator

The calculator reproduces the tumor point model of `analysis/A10c_bayesian_tumor_acmg_v4.py` and nothing else.

- A core HR gene (BRCA1, BRCA2, PALB2, RAD51C, RAD51D, BRIP1) scores the pathway points with locus LOH and an HR phenotype (ID6 or SBS3 high, or a high HRD scar score).
- A mismatch repair gene (MLH1, MSH2, MSH6, PMS2) scores the pathway points with microsatellite instability or an MMR signature, with no LOH needed.
- LOH alone scores the points of its background stratum, and the larger of pathway and LOH points counts because they are not additive.
- Reduced tumor protein adds one point for missense substitutions only.
- Somatic promoter methylation of BRCA1, RAD51C or MLH1 cancels the positive pathway and LOH points and never subtracts.
- A core HR gene without locus LOH whose HR phenotype was measured low scores the benign-leaning point, and the HR phenotype starts as "Not assessed", which scores nothing.
- The total of one tumor stays between the lower and upper cap, and so does the total over several tumors of one variant.
- The point weights per background stratum come from `bin_points_segment_loss_of_wt` in `results/A21_summary.json`, which follows from the MSK-IMPACT likelihood ratios (A13b) through `lr_to_acmg_v4` in `scripts/stats_lib.py`.
- The build compares those weights with both A21 catalogs and stops when they disagree.
- Allele-specific loss of the inherited variant copy is shown for information and scores 0 points.
  A10c works on segment-level LOH and cannot tell which allele was lost, so this state is the one place where the calculator knowingly adds information that A10c does not use.

The calculator is for research use and is not a clinical decision tool.

## Privacy

- The bundles hold aggregate and de-identified data only: no case, sample or aliquot identifier and no TCGA barcode.
- The build stops when any string in either bundle has the shape of a TCGA barcode, and when a variant record has a per-case field.
- The TCGA carrier count of a variant is a bin: `1-2`, `3-4` or `5+`.
- Per-variant tumor evidence flags are withheld for variants of the `1-2` bin.
- Gene-level and gene-by-cancer carrier counts are exact aggregates, as in the paper tables.
- The all-gene atlas lists a gene in a cancer type only when enough tumors have a copy-number segment at the gene, as the coverage note on that tab says.
- `scripts/check_no_case_identifiers.py` and `tests/test_portal.py` scan the output again.

## Deploying to Vercel

The root `vercel.json` sets `outputDirectory` to `portal` and has no build step.
It sends a Content-Security-Policy that allows only same-origin scripts, styles, images and fetches, plus inline style attributes.
`index.html` and `app.js` hold no inline script and no event-handler attribute, which `tests/test_portal.py` checks.
Files under `/data/` are served with `Cache-Control: public, max-age=0, must-revalidate`, so the page and its data always come from the same build.

The root `.vercelignore` is an allowlist for command-line deployments: only `vercel.json` and the portal files named in it are uploaded.
Whether Vercel applies `.vercelignore` to a deployment imported from Git has not been verified.
With `outputDirectory` set to `portal`, only the contents of `portal/` are served in either case.
When `.vercelignore` is not applied, `build_portal_data.py` and this README are served too, and neither contains data.

```bash
npx vercel --prod
```

## Browser support

The portal needs a current Chrome, Edge, Firefox or Safari.
The all-gene tab needs `DecompressionStream`, and the page says so when a browser lacks it.
Everything else keeps working when the all-gene file cannot be loaded.
When local storage or the clipboard is blocked, the theme toggle and the copy-link button say so in a message instead of failing.

## Accessibility

- Rows, sortable headers, matrix cells, bars and cards can be reached and activated with the keyboard.
- The detail panel moves focus into itself, makes the page behind it inert while it is open, and returns focus to the element that opened it when it closes.
- Search fields and selects have labels, and toggle buttons expose their state.
- Text colors keep a contrast ratio of at least 4.5 to 1 against their backgrounds in both themes, and the borders of form controls at least 3 to 1.
- Motion is switched off when the system asks for reduced motion.

## Tests

```bash
.venv/bin/python -m pytest tests/test_portal.py tests/test_portal_node.py tests/test_expansion_2026.py -q
```

`tests/test_portal.py` checks the bundle against `results/`, the contract, the statistic templates, privacy, the deployment files and the text rules.
`tests/test_portal_node.py` runs `app.js` unchanged against the real page and bundles in a small fake DOM under Node.
It needs `node` on the path and is skipped without it.
It covers every tab, drawers and focus, permalinks, the failure modes, and the calculator on a grid of inputs against an independent Python version of the A10c rules.
