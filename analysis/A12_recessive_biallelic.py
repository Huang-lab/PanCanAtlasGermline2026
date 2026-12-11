#!/usr/bin/env python3
"""A12: germline biallelic carriers of recessive cancer-predisposition genes, and heterozygous carriers of those genes.

A case is germline biallelic when it has a homozygous P/LP allele, or two different P/LP alleles, in a recessive-class gene
(compound heterozygosity assumed, because phase is not available). The expected number per gene is n * h^2, where h is the
P/LP haplotype frequency (carriers / 2n) in the gene, under Hardy-Weinberg proportions, so the comparison is against what chance
would give in this cohort.

Outputs: results/A12_recessive_biallelic_<tag>.tsv (one row per gene), A12_biallelic_cases_<tag>.tsv (one row per case and gene)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RESULTS, RARE_AF, load_carriers, load_panel, load_samples  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--carriers", type=Path)
    ap.add_argument("--tag", default="main")
    args = ap.parse_args()
    samples = load_samples().set_index("patient")
    panel = load_panel().set_index("gene")
    ar_genes = panel.index[panel["moi_class"] == "AR"]
    c = load_carriers(args.carriers)
    c = c[(c["tier"] == "P/LP") & c["qc_pass"].astype(bool) & c["gene"].isin(ar_genes)
          & c["patient"].isin(samples.index)
          & (c["gnomad_max_af"].isna() | (c["gnomad_max_af"] <= RARE_AF))].copy()
    c["ancestry"] = c["patient"].map(samples["ancestry"])
    anc_sizes = samples["ancestry"].value_counts().to_dict()
    n = len(samples)
    rows, cases = [], []
    for gene, g in c.groupby("gene"):
        per = g.groupby("patient").agg(alleles=("id", "nunique"), hom=("zygosity", lambda s: (s == "hom").any()),
                                       min_pos=("pos37", "min"), max_pos=("pos37", "max"))
        het_carriers = int(len(per))
        biallelic = per[(per["alleles"] >= 2) | per["hom"]]
        h = het_carriers / (2 * n)  # pooled haplotype frequency of P/LP alleles in the gene
        exp = n * h * h
        # Ancestry-stratified Hardy-Weinberg expectation (accounts for Wahlund effect across populations)
        per_anc = g.drop_duplicates("patient").groupby("ancestry").size().to_dict()
        exp_wahlund = sum(ng * (per_anc.get(anc, 0) / (2 * ng)) ** 2 for anc, ng in anc_sizes.items() if ng > 0)
        k = len(biallelic)
        rows.append({"gene": gene, "carriers": het_carriers, "biallelic_cases": k, "expected_by_chance": exp,
                     "expected_by_chance_wahlund": exp_wahlund,
                     "p_excess": float(stats.poisson.sf(k - 1, max(exp_wahlund, 1e-9))) if k else 1.0})
        for pat in biallelic.index:
            is_hom = bool(biallelic.at[pat, "hom"])
            dist = int(biallelic.at[pat, "max_pos"] - biallelic.at[pat, "min_pos"]) if not is_hom else 0
            cases.append({"patient": pat, "gene": gene, "cancer": samples.at[pat, "cancer"],
                          "alleles": int(biallelic.at[pat, "alleles"]), "homozygous": is_hom,
                          "distance_bp": dist, "phase_confirmed": is_hom})
    out = pd.DataFrame(rows).sort_values("biallelic_cases", ascending=False)
    out.to_csv(RESULTS / f"A12_recessive_biallelic_{args.tag}.tsv", sep="\t", index=False)
    pd.DataFrame(cases).to_csv(RESULTS / f"A12_biallelic_cases_{args.tag}.tsv", sep="\t", index=False)
    print(out.head(15).round(4).to_string(index=False))
    print("total germline biallelic cases in recessive genes:", int(out["biallelic_cases"].sum()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
