#!/usr/bin/env python3
"""A0: counts at each step of the pipeline, for the methods and the funnel figure, and the composition of the analysed cohort.

Reads the stage outputs under data/controlled_derived and the sample table. Only aggregate counts are written, to results/A0_pipeline_counts.json.
Needs bcftools. A stage whose directory exists must hold the files of all 24 chromosomes: a missing one stops the run instead of
shrinking a count.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
from common import PANEL_RENAMES, load_samples, write_json  # noqa: E402

D = ROOT / "data/controlled_derived"
out: dict = {}

chroms = [str(i) for i in range(1, 23)] + ["X", "Y"]


def per_chromosome(pattern: str) -> list[Path]:
    """The file of every chromosome under D, for a pattern with {c}; all 24 must exist."""
    paths = [D / pattern.format(c=c) for c in chroms]
    missing = [p.name for p in paths if not p.exists()]
    if missing:
        raise FileNotFoundError(f"{len(missing)} of {len(paths)} files of {pattern} are missing: {missing}")
    return paths


out["stage1_sites"] = sum(sum(1 for _ in open(p)) for p in per_chromosome("stage1/sites/{c}.tsv"))
out["stage2_lifted_alleles"] = int(subprocess.run(["bcftools", "index", "-n", str(D / "stage2/sites_grch38.vcf.gz")],
                                                  capture_output=True, text=True, check=True).stdout.strip()) \
    if (D / "stage2/sites_grch38.vcf.gz.tbi").exists() else None
# A panel gene that has no lifted site in its GRCh38 span would be silently missing from every later stage (the Ensembl chain has no block
# for hg19 chr17:33,998,439-36,998,008, 17q12, which the fallback chain lifts; see scripts/02_liftover_sites.py).
if (D / "stage2/sites_grch38.vcf.gz.tbi").exists():
    genes = pd.read_csv(ROOT / "analysis/gene_panel/ensembl115_protein_coding_genes.tsv", sep="\t", header=None,
                        names=["chrom", "start", "end", "strand", "gene"]).drop_duplicates("gene").set_index("gene")
    raw_panel = (ROOT / "analysis/gene_panel/gene_panel_2026.genes.txt").read_text().split()
    panel = {PANEL_RENAMES.get(g, g) for g in raw_panel}
    no_site, not_in_table = [], []
    for g in sorted(panel):
        if g not in genes.index:
            not_in_table.append(g)
            continue
        r = genes.loc[g]
        n = subprocess.run(["bcftools", "view", "-H", "-r", f"{r.chrom}:{int(r.start)}-{int(r.end)}", str(D / "stage2/sites_grch38.vcf.gz")],
                           capture_output=True, text=True, check=True).stdout.count("\n")
        if n == 0:
            no_site.append(g)
    out["panel_genes_without_lifted_sites"] = no_site
    out["panel_genes_not_in_ensembl_table"] = not_in_table
# alleles lifted by the fallback chain (17q12), before and after the reference check (scripts/02_liftover_sites.py, 02_run_liftover.sh)
if (D / "stage2/sites_grch38.vcf.gz.tbi").exists():
    n_fb = 0
    for lg in per_chromosome("stage2/logs/lift.{c}.log"):
        m = re.search(r"(\d+) by the fallback chain", lg.read_text())
        n_fb += int(m.group(1)) if m else 0
    out["stage2_fallback_lifted"] = n_fb
    out["stage2_fallback_kept"] = subprocess.run(["bcftools", "view", "-H", "-i", "INFO/LIFTFB=1", str(D / "stage2/sites_grch38.vcf.gz")],
                                                 capture_output=True, text=True, check=True).stdout.count("\n")
out["stage2_unlifted_alleles"] = sum(sum(1 for _ in open(p)) for p in per_chromosome("stage2/lifted/{c}.unlifted.tsv"))
sj = D / "stage4/annotated_summary.json"
if sj.exists():
    out["stage4_selection"] = json.loads(sj.read_text())
cand = D / "stage4/candidates.tsv.gz"
if cand.exists():
    c = pd.read_csv(cand, sep="\t", low_memory=False, usecols=["id", "gene", "tier", "in_panel", "reason"])
    out["candidate_alleles"] = int(len(c))
    out["candidate_tiers"] = c["tier"].value_counts().to_dict()
    out["candidate_panel_alleles"] = int((c["in_panel"] == 1).sum())
cl = D / "stage5/carriers_classified.tsv.gz"
if cl.exists():
    d = pd.read_csv(cl, sep="\t", low_memory=False, usecols=["patient", "id", "gene", "tier", "qc_pass", "qc_lenient", "allele_status", "low_vaf", "site_vaf_artifact", "in_panel"])
    out["carrier_rows"] = int(len(d))
    out["carrier_patients"] = int(d["patient"].nunique())
    out["allele_status"] = d["allele_status"].value_counts().to_dict()
    plp = d[d["tier"] == "P/LP"]
    out["plp_carrier_rows"] = int(len(plp))
    out["plp_unique_alleles"] = int(plp["id"].nunique())
    out["plp_rows_qc_pass"] = int(plp["qc_pass"].sum())
    out["plp_rows_qc_lenient"] = int(plp["qc_lenient"].sum())
    out["plp_rows_low_vaf"] = int(plp["low_vaf"].sum())
    out["plp_rows_site_vaf_artifact"] = int(plp["site_vaf_artifact"].sum())
    out["plp_rows_by_allele_status"] = plp["allele_status"].value_counts().to_dict()
# the analysed cohort (the sample table holds the barcodes of the cases; only counts are written)
samples = load_samples()
out["cohort"] = {
    "n_cases": int(len(samples)),
    "tumor_sample_type": {str(int(k)): int(v) for k, v in samples["tumor_sample_type"].value_counts().items()},
    "ancestry": {str(k): int(v) for k, v in samples["ancestry"].value_counts().items()},
    "centre_group": {str(k): int(v) for k, v in samples["center_group"].value_counts().items()},
}
(ROOT / "results").mkdir(exist_ok=True)
write_json(ROOT / "results/A0_pipeline_counts.json", out)
print(json.dumps(out, indent=2, default=str))
