#!/usr/bin/env python3
"""A5: expression of the affected gene in tumors of P/LP carriers (EB++ batch-corrected RNA-seq).

For every P/LP carrier we compute the percentile of the gene's expression among the tumors of the same cancer type
(the 2018 definition, so the two studies are comparable) and a within-cancer z-score.

  Percentile summary   fraction of truncating tumor-suppressor carriers in the bottom quartile (expected 25%), with a
                       binomial test, split by LOH status; the same for missense carriers of oncogene-like genes in the top quartile.
  Gene regression      z ~ carrier + purity within each gene across cancers, for genes with at least 3 carriers.

Usage: python3 -I analysis/A5_expression.py [--carriers PATH] [--tag NAME]
Outputs: results/A5_carrier_expression_<tag>.tsv, A5_gene_regression_<tag>.tsv, A5_summary_<tag>.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import LOF_PATTERN, RARE_AF, RESULTS, TABLES, load_carriers, load_panel, load_samples, write_json  # noqa: E402
from stats_lib import bh_fdr  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--carriers", type=Path)
    ap.add_argument("--tag", default="main")
    ap.add_argument("--second-hits", type=Path, help="A4 per-carrier table, for the LOH split")
    args = ap.parse_args()

    samples = load_samples().set_index("patient")
    panel = load_panel().set_index("gene")
    expr = pd.read_parquet(TABLES / "expr_panel.parquet")
    expr = expr[~expr.index.duplicated()]
    cancer = samples["cancer"].reindex(expr.index)
    ok = cancer.notna()
    expr, cancer = expr[ok], cancer[ok]
    pct = expr.groupby(cancer).rank(pct=True)
    z = expr.groupby(cancer).transform(lambda s: (s - s.mean()) / (s.std(ddof=0) if s.std(ddof=0) > 0 else np.nan))

    carriers = load_carriers(args.carriers)
    ad_est = panel.index[(panel["moi_class"] == "AD") & panel["established"]]
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    plp = carriers[(carriers["tier"] == "P/LP") & carriers["qc_pass"].astype(bool) & carriers["gene"].isin(expr.columns)
                   & carriers["gene"].isin(ad_est) & rare].copy()
    plp["truncating"] = plp["consequence"].fillna("").str.contains(LOF_PATTERN)
    # When a case carries two P/LP alleles in the same gene, prefer the truncating allele so a truncating carrier is not labelled missense
    plp = plp.sort_values("truncating", ascending=False, kind="mergesort").drop_duplicates(["patient", "gene"])
    plp["is_missense"] = plp["consequence"].fillna("").str.contains("missense") & ~plp["truncating"]
    plp["mechanism"] = plp["gene"].map(panel["mechanism"])
    plp["cancer"] = plp["patient"].map(samples["cancer"])
    plp = plp[plp["patient"].isin(expr.index)].copy()
    plp["pct"] = [pct.at[p, g] for p, g in zip(plp["patient"], plp["gene"])]
    plp["z"] = [z.at[p, g] for p, g in zip(plp["patient"], plp["gene"])]
    if args.second_hits and args.second_hits.exists():
        sh = pd.read_csv(args.second_hits, sep="\t")
        if "tier" in sh.columns:
            sh = sh[sh["tier"] == "P/LP"]
        sh = sh[["patient", "gene", "loh"]].drop_duplicates(["patient", "gene"])
        plp = plp.merge(sh, on=["patient", "gene"], how="left")
        plp["loh"] = plp["loh"].astype("boolean")  # missing when the tumor has no copy-number segment; those carriers are in neither LOH group
    plp.to_csv(RESULTS / f"A5_carrier_expression_{args.tag}.tsv", sep="\t", index=False,
               columns=[c for c in ["patient", "cancer", "gene", "mechanism", "consequence", "truncating", "is_missense", "pct", "z", "loh"] if c in plp.columns])

    summary = {}
    for label, sel in {"tsg_truncating": (plp["mechanism"] == "LoF") & plp["truncating"],
                       "tsg_missense": (plp["mechanism"] == "LoF") & plp["is_missense"],
                       "tsg_other_nontrunc": (plp["mechanism"] == "LoF") & ~plp["truncating"] & ~plp["is_missense"],
                       "tsg_nontrunc": (plp["mechanism"] == "LoF") & ~plp["truncating"],
                       "oncogene_like": plp["mechanism"] == "GoF"}.items():
        g = plp[sel].dropna(subset=["pct"])
        if not len(g):
            continue
        n = len(g)
        low, high = int((g["pct"] <= 0.25).sum()), int((g["pct"] >= 0.75).sum())
        summary[label] = {"n": n, "median_percentile": float(g["pct"].median()), "bottom_quartile": low / n, "top_quartile": high / n,
                          "p_bottom_quartile_binom": float(stats.binomtest(low, n, 0.25, alternative="greater").pvalue),
                          "p_top_quartile_binom": float(stats.binomtest(high, n, 0.25, alternative="greater").pvalue)}
        if "loh" in g.columns:
            for k, gg in g.groupby("loh"):
                summary[label][f"median_percentile_loh_{bool(k)}"] = float(gg["pct"].median())
                summary[label][f"n_loh_{bool(k)}"] = int(len(gg))
    tsg = plp[(plp["mechanism"] == "LoF") & plp["truncating"]].dropna(subset=["pct"])
    onc = plp[plp["mechanism"] == "GoF"].dropna(subset=["pct"])
    if len(tsg) > 5 and len(onc) > 5:
        summary["ks_tsg_vs_oncogene_p"] = float(stats.ks_2samp(tsg["pct"], onc["pct"]).pvalue)

    # gene-level regression
    purity = samples["abs_purity"].reindex(expr.index)
    rows = []
    for gene, g in plp.groupby("gene"):
        carriers_p = set(g["patient"])
        if len(carriers_p) < 3:
            continue
        # restrict to cancers with at least one carrier, so the comparison is within-cancer
        cancers = set(g["cancer"])
        idx = expr.index[cancer.isin(cancers)]
        y = z.loc[idx, gene]
        X = pd.DataFrame({"carrier": idx.isin(carriers_p).astype(float), "purity": purity.loc[idx].fillna(purity.mean())}, index=idx)
        m = y.notna()
        if X.loc[m, "carrier"].sum() < 3:
            continue
        fit = sm.OLS(y[m], sm.add_constant(X[m])).fit()
        rows.append({"gene": gene, "carriers": int(X.loc[m, "carrier"].sum()), "n": int(m.sum()), "beta_z": float(fit.params["carrier"]),
                     "se": float(fit.bse["carrier"]), "p": float(fit.pvalues["carrier"]), "mechanism": panel["mechanism"].get(gene)})
    reg = pd.DataFrame(rows)
    if len(reg):
        reg["fdr"] = bh_fdr(reg["p"].to_numpy())
        reg = reg.sort_values("p")
        summary["genes_fdr_lt_0.05"] = int((reg["fdr"] < 0.05).sum())
        summary["genes_fdr_lt_0.15"] = int((reg["fdr"] < 0.15).sum())
    reg.to_csv(RESULTS / f"A5_gene_regression_{args.tag}.tsv", sep="\t", index=False)
    write_json(RESULTS / f"A5_summary_{args.tag}.json", summary)
    print(json.dumps(summary, indent=2))
    print(reg.head(15).round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
