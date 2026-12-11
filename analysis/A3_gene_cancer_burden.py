#!/usr/bin/env python3
"""A1 and A3: carrier frequency per cancer, and gene-by-cancer burden of P/LP carriers against two control sets.

Test 1 (within TCGA): exact one-sided test that carriers of gene G are enriched among the cases of cancer C compared with
        all other TCGA cases, stratified by sequencing centre and ancestry (EUR, AFR, EAS, other); Mantel-Haenszel odds ratio.
Test 2 (population): observed carriers of G among the cases of C against the number expected from gnomAD v4.1 aggregate
        P/LP allele frequency in the ancestry-matched group (cases of unresolved ancestry use the all-population frequency),
        with the same engine and the same ClinVar rules applied to the controls; exact one-sided Poisson test.
Combined: the larger of the two p-values (intersection-union), so a pair is "supported" only when both control sets agree.

A1 also gives the carrier frequency per gene (observed against expected, with the share of the expectation that the largest single site
holds; its FDR family is every gene of the run).

Usage: python3 -I analysis/A3_gene_cancer_burden.py [--carriers PATH] [--tag NAME] [--min-carriers 2]
Outputs: results/A1_carrier_frequency_<tag>.tsv, results/A1_gene_excess_<tag>.tsv, results/A3_gene_cancer_<tag>.tsv, results/A3_summary_<tag>.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RESULTS, carrier_matrix, gnomad_aaf, gnomad_plp_alleles, load_carriers, load_panel, load_samples, write_json  # noqa: E402
from stats_lib import CONTROL_FLOOR, bh_fdr, poisson_enrichment, stratified_fisher_enrichment  # noqa: E402


def wilson(k: int, n: int) -> tuple[float, float]:
    if n == 0:
        return (np.nan, np.nan)
    z = 1.96
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - h) / d, (c + h) / d)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--carriers", type=Path)
    ap.add_argument("--tag", default="main")
    ap.add_argument("--min-carriers", type=int, default=2)
    ap.add_argument("--qc", default="qc_pass")
    ap.add_argument("--moi", default="AD", help="comma list of inheritance classes in the primary gene set")
    ap.add_argument("--track", default="any", choices=["any", "engine", "clinvar"],
                    help="evidence track defining P/LP, applied to cases and controls alike")
    ap.add_argument("--genes-2018", action="store_true", help="restrict to the 152 genes of the 2018 study")
    ap.add_argument("--all-genes", action="store_true", help="include genes that are not established cancer-predisposition genes")
    args = ap.parse_args()
    RESULTS.mkdir(exist_ok=True)

    samples = load_samples().set_index("patient")
    panel = load_panel()
    sel = panel["moi_class"].isin(args.moi.split(","))
    if args.genes_2018:
        sel &= panel["in_2018_panel"]
    if not args.all_genes:
        sel &= panel["established"]
    genes = sorted(panel[sel]["gene"].unique())
    carriers = load_carriers(args.carriers)
    if args.track == "engine":
        carriers = carriers[carriers["tier_basis"].isin(["engine", "engine_clinvar_1star", "engine_clinvar_0star", "clinvar+engine"]) | (carriers["tier"] != "P/LP")]
    elif args.track == "clinvar":
        carriers = carriers[carriers["tier_basis"].isin(["clinvar", "clinvar+engine"]) | (carriers["tier"] != "P/LP")]
    print("carriers:", carriers.attrs["source"])
    mat = carrier_matrix(carriers, genes, qc=args.qc).reindex(samples.index, fill_value=False)
    any_carrier = mat.any(axis=1)

    # A1: carrier frequency per cancer
    rows = []
    for cancer, g in samples.groupby("cancer"):
        n = len(g)
        k = int(any_carrier.loc[g.index].sum())
        lo, hi = wilson(k, n)
        rows.append({"cancer": cancer, "n_cases": n, "n_carriers": k, "freq": k / n, "ci_lo": lo, "ci_hi": hi})
    n, k = len(samples), int(any_carrier.sum())
    lo, hi = wilson(k, n)
    rows.append({"cancer": "ALL", "n_cases": n, "n_carriers": k, "freq": k / n, "ci_lo": lo, "ci_hi": hi})
    a1 = pd.DataFrame(rows)

    # expected carriers from gnomAD, per case ancestry group (sex-aware for X-linked genes: males are hemizygous with probability q = 1 - sqrt(1 - p))
    gn_alleles = gnomad_plp_alleles(args.track)
    aaf_full = gnomad_aaf(args.track, alleles=gn_alleles)
    aaf = aaf_full.reindex(genes).fillna(0.0)
    xl_genes = [g for g in genes if panel.set_index("gene").loc[g, "moi_class"] == "XL"]
    exp_case_gene = pd.DataFrame(index=samples.index, columns=genes, dtype=float)
    for grp, idx in samples.groupby("gnomad_group").groups.items():
        exp_case_gene.loc[idx, :] = np.tile(aaf[grp].to_numpy(), (len(idx), 1))
    if xl_genes and "gender" in samples.columns:
        males = samples["gender"].astype(str).str.upper() == "MALE"
        if males.any():
            for g in xl_genes:
                p_dip = exp_case_gene.loc[males, g].astype(float)
                exp_case_gene.loc[males, g] = 1.0 - np.sqrt(np.clip(1.0 - p_dip, 0.0, 1.0))
    # probability that a case carries at least one qualifying allele in any selected gene (not the sum of the per-gene probabilities,
    # which counts a person with two carrier genes twice, while the observed side counts people)
    exp_any = 1.0 - (1.0 - exp_case_gene.astype(float)).prod(axis=1)
    a1["expected_gnomad"] = [float(exp_any.loc[samples[samples.cancer == c].index].sum()) if c != "ALL" else float(exp_any.sum())
                             for c in a1["cancer"]]
    a1["excess_per_100"] = 100 * (a1["n_carriers"] - a1["expected_gnomad"]) / a1["n_cases"]
    # Negative-control calibration: heterozygous carriers of recessive-only genes should not be enriched among cancer cases,
    # so the ratio observed / expected there measures technical and classification differences between TCGA and gnomAD.
    ar_genes = sorted(panel[panel["moi_class"] == "AR"]["gene"].unique())
    ar_mat = carrier_matrix(carriers, ar_genes, qc=args.qc).reindex(samples.index, fill_value=False)
    aaf_ar = aaf_full.reindex(ar_genes).fillna(0.0)
    exp_ar = pd.Series(0.0, index=samples.index)
    for grp, idx in samples.groupby("gnomad_group").groups.items():
        exp_ar.loc[idx] = float(1.0 - (1.0 - aaf_ar[grp]).prod())
    calib = float(ar_mat.any(axis=1).sum() / exp_ar.sum())
    a1["calibration_factor_ar"] = calib
    a1["expected_calibrated"] = a1["expected_gnomad"] * calib
    a1["excess_calibrated_per_100"] = 100 * (a1["n_carriers"] - a1["expected_calibrated"]) / a1["n_cases"]
    a1.to_csv(RESULTS / f"A1_carrier_frequency_{args.tag}.tsv", sep="\t", index=False)

    # A1b: per gene over all cancers, observed carriers against the ancestry-matched expectation. This shows which genes carry the
    # excess and which sit at the population frequency. Exact Poisson interval for the fold; the calibrated fold divides by the
    # recessive-gene factor.
    g_rows = []
    for gene in genes:
        k_g, e_g = int(mat[gene].sum()), float(exp_case_gene[gene].sum())
        if k_g == 0 and e_g == 0:
            continue
        lo = stats.chi2.ppf(0.025, 2 * k_g) / 2 if k_g > 0 else 0.0
        hi = stats.chi2.ppf(0.975, 2 * (k_g + 1)) / 2
        e_floor = max(e_g, CONTROL_FLOOR * len(samples))
        p_g = float(stats.poisson.sf(k_g - 1, e_floor)) if k_g > 0 else 1.0
        g_rows.append({"gene": gene, "carriers": k_g, "expected_gnomad": e_g, "fold": k_g / e_g if e_g > 0 else np.nan,
                       "fold_lo": lo / e_g if e_g > 0 else np.nan, "fold_hi": hi / e_g if e_g > 0 else np.nan,
                       "excess_per_10000": 1e4 * (k_g - e_g) / len(samples), "excess_calibrated_per_10000": 1e4 * (k_g - e_g * calib) / len(samples),
                       "p_excess": p_g})
    gene_tab = pd.DataFrame(g_rows)
    if len(gene_tab):
        # share of the carriers of a gene that its expectation does not explain, 1 - expected / observed, with the interval of the fold;
        # the calibrated version multiplies the expectation by the recessive-gene factor (1 - calib / fold). Undefined (NaN) when carriers == 0.
        pos_fold = gene_tab["fold"].where(gene_tab["fold"] > 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            gene_tab["attributable_fraction"] = 1.0 - 1.0 / pos_fold
            gene_tab["attributable_lo"] = 1.0 - 1.0 / gene_tab["fold_lo"].where(gene_tab["fold_lo"] > 0)
            gene_tab["attributable_hi"] = 1.0 - 1.0 / gene_tab["fold_hi"].where(gene_tab["fold_hi"] > 0)
            gene_tab["attributable_fraction_calibrated"] = 1.0 - calib / pos_fold
        # the family is every pre-specified gene, also the ones without carriers and without an expectation that are not tested above
        gene_tab["fdr_excess"] = bh_fdr(gene_tab["p_excess"].to_numpy(), m=len(genes))
        # share of the expectation of a gene that its largest single site contributes (alleles at one position added), weighted by the
        # ancestry groups of the cases: a gene whose expectation rests on one recurrent allele depends on the calls at that site
        in_genes = gn_alleles[gn_alleles["gene"].isin(genes)]
        weight = pd.Series(0.0, index=in_genes.index)
        for grp, cnt in samples["gnomad_group"].value_counts().items():
            ac, an = ("AC", "AN") if grp == "all" else (f"AC_{grp}", f"AN_{grp}")
            weight += cnt * (in_genes[ac] / in_genes[an]).fillna(0.0)
        per_site = weight.groupby([in_genes["gene"], in_genes["id"].str.split(":").str[:2].str.join(":")]).sum()
        gene_tab["top_site_share"] = gene_tab["gene"].map(per_site.groupby(level=0).max() / per_site.groupby(level=0).sum())
        gene_tab = gene_tab.sort_values("excess_per_10000", ascending=False)
    gene_tab.to_csv(RESULTS / f"A1_gene_excess_{args.tag}.tsv", sep="\t", index=False)

    # A3: gene by cancer
    strata = samples["stratum2"]
    strata_levels = sorted(strata.unique())
    results = []
    cancers = sorted(samples["cancer"].unique())
    # Within-TCGA BH family: total gene carrier count is ancillary under the fixed-margin hypergeometric null, so conditioning on
    # mat.sum() >= min_carriers is valid. Under the external gnomAD null, mat.sum() is NOT ancillary, so fdr_gnomad and fdr_max use
    # the full pre-specified gene-by-cancer family (len(genes) * len(cancers)).
    n_family_tcga = int((mat.sum() >= args.min_carriers).sum()) * len(cancers)
    n_family_gnomad = len(genes) * len(cancers)
    n_all = [int((strata == s).sum()) for s in strata_levels]
    for gene in genes:
        has = mat[gene]
        if has.sum() < args.min_carriers:
            continue
        k_all = [int(has[strata == s].sum()) for s in strata_levels]
        for cancer in cancers:
            in_c = samples["cancer"] == cancer
            k_c = int(has[in_c].sum())
            if k_c < args.min_carriers:
                continue
            n_c = [int((in_c & (strata == s)).sum()) for s in strata_levels]
            kc_s = [int((has & in_c & (strata == s)).sum()) for s in strata_levels]
            t1 = stratified_fisher_enrichment(kc_s, n_c, k_all, n_all)
            exp = float(exp_case_gene.loc[in_c, gene].sum())
            t2 = poisson_enrichment(k_c, int(in_c.sum()), exp / int(in_c.sum()))
            results.append({"gene": gene, "cancer": cancer, "n_cases": int(in_c.sum()), "carriers": k_c,
                            "carriers_other_cancers": int(has.sum() - k_c), "tcga_mh_or": t1["mh_or"], "p_tcga": t1["p"],
                            "expected_gnomad": exp, "fold_gnomad": t2["fold"], "p_gnomad": t2["p"]})
    res = pd.DataFrame(results)
    established = panel.set_index("gene")["established"]
    if len(res):
        res["established_cancer_gene"] = res["gene"].map(established).fillna(False)
        res["p_max"] = res[["p_tcga", "p_gnomad"]].max(axis=1)
        res["fdr_tcga"] = bh_fdr(res["p_tcga"].to_numpy(), m=n_family_tcga)
        res["fdr_gnomad"] = bh_fdr(res["p_gnomad"].to_numpy(), m=n_family_gnomad)
        res["fdr_max"] = bh_fdr(res["p_max"].to_numpy(), m=n_family_gnomad)
        res = res.sort_values("p_max")
    res.to_csv(RESULTS / f"A3_gene_cancer_{args.tag}.tsv", sep="\t", index=False)

    summary = {"carriers_file": carriers.attrs["source"], "genes": len(genes), "tested_pairs": int(len(res)),
               "overall_carrier_freq": float(k / n), "overall_expected_gnomad": float(exp_any.sum() / n),
               "bh_family_size": n_family_gnomad, "bh_family_size_tcga": n_family_tcga,
               "recessive_gene_calibration_factor": calib}
    for col in ("fdr_tcga", "fdr_gnomad", "fdr_max"):
        if len(res):
            summary[f"{col}_lt_0.05"] = int((res[col] < 0.05).sum())
            summary[f"{col}_lt_0.15"] = int((res[col] < 0.15).sum())
    write_json(RESULTS / f"A3_summary_{args.tag}.json", summary)
    print(json.dumps(summary, indent=2))
    print(a1.round(4).to_string(index=False))
    if len(res):
        print(res.head(25).round(5).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
