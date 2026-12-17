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
from common import RESULTS, RARE_AF, load_carriers, load_panel, load_samples, off_mechanism  # noqa: E402


def summarize_recessive_biallelic(
    carriers: pd.DataFrame, samples: pd.DataFrame, panel: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Summarize recessive-gene heterozygous/biallelic carriers (excluding ambiguous/off-mechanism calls and same-site multi-allelic rows)."""
    samples_idx = samples.set_index("patient") if "patient" in samples.columns else samples
    panel_idx = panel.set_index("gene") if "gene" in panel.columns else panel
    ar_genes = panel_idx.index[panel_idx["moi_class"] == "AR"]
    mask = (
        (carriers["tier"] == "P/LP")
        & carriers["qc_pass"].astype(bool)
        & carriers["gene"].isin(ar_genes)
        & carriers["patient"].isin(samples_idx.index)
        & (carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF))
    )
    if "allele_status" in carriers.columns:
        mask = mask & (carriers["allele_status"] != "ambiguous")
    if "consequence" in carriers.columns:
        mask = mask & (~off_mechanism(carriers["gene"], carriers["consequence"], carriers.get("hgvsp")))
    c = carriers[mask].copy()
    c["ancestry"] = c["patient"].map(samples_idx["ancestry"])
    c["site_key"] = c["id"].astype(str).str.rsplit(":", n=1).str[0]
    anc_sizes = samples_idx["ancestry"].value_counts().to_dict()
    n = len(samples_idx)
    rows, cases = [], []
    for gene, g in c.groupby("gene"):
        per = g.groupby("patient").agg(
            alleles=("site_key", "nunique"),
            hom=("zygosity", lambda s: (s == "hom").any()),
            min_pos=("pos37", "min"),
            max_pos=("pos37", "max"),
            ancestry=("ancestry", "first"),
        )
        het_carriers = int(len(per))
        biallelic = per[(per["alleles"] >= 2) | per["hom"]]
        k = int(len(biallelic))
        # Single-allele het carriers carry 1 mutant chromosome; biallelic (hom or compound-het) carriers carry 2.
        h = (het_carriers + k) / (2 * n) if n > 0 else 0.0
        exp = n * h * h
        # Ancestry-stratified Hardy-Weinberg expectation (accounts for Wahlund effect across populations)
        per_anc_carriers = per.groupby("ancestry").size().to_dict()
        per_anc_bi = biallelic.groupby("ancestry").size().to_dict()
        exp_wahlund = sum(
            ng * ((per_anc_carriers.get(anc, 0) + per_anc_bi.get(anc, 0)) / (2 * ng)) ** 2
            for anc, ng in anc_sizes.items() if ng > 0
        )
        rows.append({
            "gene": gene,
            "carriers": het_carriers,
            "biallelic_cases": k,
            "expected_by_chance": exp,
            "expected_by_chance_wahlund": exp_wahlund,
            "p_excess": float(stats.poisson.sf(k - 1, max(exp_wahlund, 1e-9))) if k else 1.0,
        })
        for pat in biallelic.index:
            is_hom = bool(biallelic.at[pat, "hom"])
            dist = int(biallelic.at[pat, "max_pos"] - biallelic.at[pat, "min_pos"]) if not is_hom else 0
            cases.append({
                "patient": pat,
                "gene": gene,
                "cancer": samples_idx.at[pat, "cancer"],
                "alleles": int(biallelic.at[pat, "alleles"]),
                "homozygous": is_hom,
                "distance_bp": dist,
                "phase_confirmed": is_hom,
            })
    out_cols = ["gene", "carriers", "biallelic_cases", "expected_by_chance", "expected_by_chance_wahlund", "p_excess"]
    out = pd.DataFrame(rows, columns=out_cols).sort_values("biallelic_cases", ascending=False) if rows else pd.DataFrame(columns=out_cols)
    case_cols = ["patient", "gene", "cancer", "alleles", "homozygous", "distance_bp", "phase_confirmed"]
    cases_df = pd.DataFrame(cases, columns=case_cols) if cases else pd.DataFrame(columns=case_cols)
    return out, cases_df


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--carriers", type=Path)
    ap.add_argument("--tag", default="main")
    args = ap.parse_args()
    samples = load_samples().set_index("patient")
    panel = load_panel().set_index("gene")
    c = load_carriers(args.carriers)
    out, cases_df = summarize_recessive_biallelic(c, samples, panel)
    out.to_csv(RESULTS / f"A12_recessive_biallelic_{args.tag}.tsv", sep="\t", index=False)
    cases_df.to_csv(RESULTS / f"A12_biallelic_cases_{args.tag}.tsv", sep="\t", index=False)
    print(out.head(15).round(4).to_string(index=False))
    print("total germline biallelic cases in recessive genes:", int(out["biallelic_cases"].sum()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
