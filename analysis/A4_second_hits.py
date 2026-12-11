#!/usr/bin/env python3
"""A4: second hits in the tumors of germline carriers.

For every carrier allele we read the tumor's ABSOLUTE allele-specific copy number at the variant locus and the MC3 somatic
mutations of the same gene, and compare with the rate in non-carrier tumors of the same cancer type.

  LOH           hscn1 == 0 at the locus (deletion, copy-neutral or amplified LOH)
  somatic hit   a MC3 PASS non-silent mutation in the same gene in the same tumor
  biallelic     a P/LP allele with LOH or with a somatic hit

Enrichment: observed carriers with a second hit against the number expected from the locus-specific rate among non-carrier
tumors of the cancer, summed over carriers (Poisson-binomial, exact p-value). The non-carrier tumors of a gene are the tumors of
the cancer without a P/LP variant in that gene, for the LOH baseline and for the somatic baseline alike. The somatic baseline also
leaves out MC3 calls that are a carrier's own germline allele seen again in the tumor, as the observed side does. A second flavor of
the somatic baseline matches on tumor mutation burden (strata of the cancer type by nonsilent mutations per Mb).

Usage: python3 -I analysis/A4_second_hits.py [--carriers PATH] [--tag NAME]
Outputs: results/A4_second_hits_<tag>.tsv (per carrier), results/A4_second_hit_summary_<tag>.tsv, results/A4_gene_loh_<tag>.tsv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RARE_AF, RESULTS, TABLES, load_carriers, load_panel, load_samples  # noqa: E402
from stats_lib import bh_fdr, poisson_binomial_sf  # noqa: E402
from seg_lib import baseline_loh, load_segments, state_at  # noqa: E402

NONSILENT = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site",
             "Translation_Start_Site", "Nonstop_Mutation", "In_Frame_Del", "In_Frame_Ins"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--carriers", type=Path)
    ap.add_argument("--tag", default="main")
    args = ap.parse_args()

    samples = load_samples()
    panel = load_panel().set_index("gene")
    seg = load_segments()
    carriers = load_carriers(args.carriers)
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    est_genes = panel.index[panel["established"]]
    # Benign and likely benign variants are scored too: they are a null class, and the out-of-time validation (A15) needs the tumors
    # of variants that ClinVar later called benign to have been evaluated like those it later called pathogenic.
    carriers = carriers[carriers["qc_pass"].astype(bool) & carriers["tier"].isin(["P/LP", "VUS_PRI", "VUS", "B/LB"]) &
                        carriers["gene"].isin(est_genes) & rare].copy()
    carriers = carriers.merge(samples[["patient", "cancer"]], on="patient", how="left")
    carriers["chrom"] = carriers["chrom37"].astype(str)
    carriers["pos"] = carriers["pos37"].astype("int64")
    carriers["moi"] = carriers["gene"].map(panel["moi_class"])
    carriers["gene_class"] = carriers["gene"].map(panel["mechanism"]).map({"LoF": "TSG_like", "GoF": "oncogene_like"})
    st = state_at(seg, carriers)
    carriers = pd.concat([carriers, st.add_prefix("abs_")], axis=1)
    carriers["has_seg"] = carriers["abs_total_cn"].notna()
    # LOH is unknown, not absent, when the tumor has no copy-number segment at the locus
    carriers["loh"] = carriers["abs_is_loh"].astype("boolean").where(carriers["has_seg"], pd.NA)

    # locus-specific baseline LOH rate among non-carrier tumors of the same cancer type (exclude carriers of the locus's gene)
    by_cancer = {c: g["patient"].tolist() for c, g in samples.groupby("cancer")}
    plp_by_gene = carriers[carriers["tier"] == "P/LP"].groupby("gene")["patient"].apply(set).to_dict()
    locus_to_gene = carriers.drop_duplicates(["chrom", "pos"]).set_index(["chrom", "pos"])["gene"].to_dict()
    excl_by_locus = {(str(ch), int(pos)): plp_by_gene.get(g, set()) for (ch, pos), g in locus_to_gene.items()}
    loci = carriers[["chrom", "pos"]].drop_duplicates()
    base = baseline_loh(seg, loci, by_cancer, exclude_patients_by_locus=excl_by_locus)
    carriers = carriers.merge(base[["chrom", "pos", "cancer", "loh_rate"]].rename(columns={"loh_rate": "baseline_loh"}),
                              on=["chrom", "pos", "cancer"], how="left")

    # somatic hits in the same gene (MC3)
    mc3 = pd.read_parquet(TABLES / "mc3_somatic.parquet")
    mc3 = mc3[mc3["Variant_Classification"].isin(NONSILENT)]
    seq_samples = samples[samples["mc3_sequenced"].astype(bool)].copy()
    # A MC3 call at the carrier's own germline variant is the germline allele seen again in the tumor (MC3 can miss it in the normal), not
    # a second hit, so it is removed for each carrier before hits are counted.
    own = carriers[["patient", "gene", "chrom", "pos", "id"]].drop_duplicates(["patient", "id"])
    own["span"] = own["id"].str.split(":").map(lambda p: max(len(p[3]), len(p[4])))
    cand = own.merge(mc3[["patient", "Hugo_Symbol", "Chromosome", "Start_Position", "Variant_Classification"]],
                     left_on=["patient", "gene"], right_on=["patient", "Hugo_Symbol"])
    same_site = (cand["Chromosome"].astype(str) == cand["chrom"]) & ((cand["Start_Position"] - cand["pos"]).abs() <= cand["span"] + 1)
    echo = cand[same_site][["patient", "Hugo_Symbol", "Chromosome", "Start_Position"]].drop_duplicates().assign(is_echo=True)
    cand = cand[~same_site]
    hits = cand.groupby(["patient", "id"]).agg(n_somatic=("Hugo_Symbol", "size")).reset_index()
    carriers = carriers.merge(hits, on=["patient", "id"], how="left")
    carriers["mc3_sequenced"] = carriers["patient"].isin(set(seq_samples["patient"]))
    # Somatic hit is unknown (pd.NA), not absent, when the tumor has no MC3 exome callset
    carriers["somatic_hit"] = (carriers["n_somatic"].fillna(0) > 0).astype("boolean").where(carriers["mc3_sequenced"], pd.NA)
    # baseline probability of a somatic hit in gene G among MC3-sequenced tumors of cancer C that do not carry a P/LP variant in G (as for
    # the LOH baseline), counting no MC3 call that is a carrier's own germline allele
    mc3_base = mc3.merge(echo, on=["patient", "Hugo_Symbol", "Chromosome", "Start_Position"], how="left")
    mc3_base = mc3_base[mc3_base["is_echo"].isna()].drop_duplicates(["patient", "Hugo_Symbol"])
    plp_seq = (carriers.loc[carriers["tier"] == "P/LP", ["patient", "gene"]].drop_duplicates()
               .merge(seq_samples[["patient", "cancer"]], on="patient").rename(columns={"gene": "Hugo_Symbol"}))
    mc3_base = mc3_base.merge(plp_seq[["patient", "Hugo_Symbol"]].assign(is_plp=True), on=["patient", "Hugo_Symbol"], how="left")
    mc3_base = mc3_base[mc3_base["is_plp"].isna()]
    n_by_cancer = seq_samples.groupby("cancer").size()
    n_plp = plp_seq.groupby(["cancer", "Hugo_Symbol"]).size().rename("n_plp").reset_index()
    gene_hit_rate = (mc3_base.merge(seq_samples[["patient", "cancer"]], on="patient")
                     .groupby(["cancer", "Hugo_Symbol"]).size().rename("n_hit").reset_index()
                     .merge(n_plp, on=["cancer", "Hugo_Symbol"], how="left"))
    gene_hit_rate["somatic_rate"] = gene_hit_rate["n_hit"] / (gene_hit_rate["cancer"].map(n_by_cancer) - gene_hit_rate["n_plp"].fillna(0))
    carriers = carriers.merge(gene_hit_rate[["cancer", "Hugo_Symbol", "somatic_rate"]], left_on=["cancer", "gene"],
                              right_on=["cancer", "Hugo_Symbol"], how="left", suffixes=("", "_g"))
    carriers["somatic_rate"] = carriers["somatic_rate"].fillna(0.0).where(carriers["mc3_sequenced"], np.nan)
    # The same baseline within strata of tumor mutation burden: fill cases missing from mutation-load_updated.txt from their
    # MC3 nonsilent mutation count using the empirical exome target size so MC3-sequenced tumors are not lumped into an "na" stratum.
    tmb = seq_samples["tmb_nonsilent_per_mb"].copy()
    if "mc3_nonsilent" in seq_samples.columns:
        both = tmb.notna() & (tmb > 0) & seq_samples["mc3_nonsilent"].notna() & (seq_samples["mc3_nonsilent"] > 0)
        eff_mb = float((seq_samples.loc[both, "mc3_nonsilent"] / tmb.loc[both]).median()) if both.any() else 35.0
        tmb = tmb.fillna(seq_samples["mc3_nonsilent"] / eff_mb)
    tbin = pd.Series(np.select([tmb.isna(), tmb < 3, tmb < 10, tmb < 30], ["na", "lt3", "3to10", "10to30"], default="ge30"), index=seq_samples.index)
    strata = seq_samples[["patient", "cancer"]].assign(tbin=tbin.to_numpy())
    n_cb = strata.groupby(["cancer", "tbin"]).size().rename("n_cb").reset_index()
    n_plp_cb = (plp_seq[["patient", "Hugo_Symbol"]].merge(strata, on="patient")
                .groupby(["cancer", "tbin", "Hugo_Symbol"]).size().rename("n_plp_cb").reset_index())
    hit_cb = mc3_base.merge(strata, on="patient").groupby(["cancer", "tbin", "Hugo_Symbol"]).size().rename("n_hit_cb").reset_index()
    carriers = carriers.merge(strata[["patient", "tbin"]], on="patient", how="left")
    carriers = carriers.merge(hit_cb, left_on=["cancer", "tbin", "gene"], right_on=["cancer", "tbin", "Hugo_Symbol"], how="left",
                              suffixes=("", "_cb")).merge(n_cb, on=["cancer", "tbin"], how="left")
    carriers = carriers.merge(n_plp_cb, left_on=["cancer", "tbin", "gene"], right_on=["cancer", "tbin", "Hugo_Symbol"], how="left",
                              suffixes=("", "_plpcb"))
    carriers["somatic_rate_tmb"] = (carriers["n_hit_cb"].fillna(0) / (carriers["n_cb"] - carriers["n_plp_cb"].fillna(0))).fillna(0.0).where(
        carriers["mc3_sequenced"], np.nan)
    # second hit: LOH or a somatic mutation in the gene; three-valued OR preserves missingness when neither assay is present
    carriers["biallelic"] = carriers["loh"] | carriers["somatic_hit"]
    keep = ["patient", "cancer", "gene", "gene_class", "id", "tier", "consequence", "hgvsp", "has_seg", "mc3_sequenced", "abs_total_cn", "abs_hscn1",
            "abs_hscn2", "abs_loh_type", "moi", "loh", "baseline_loh", "somatic_hit", "n_somatic", "somatic_rate", "somatic_rate_tmb", "biallelic"]
    keep = [c for c in keep if c in carriers.columns]
    carriers[keep].to_csv(RESULTS / f"A4_second_hits_{args.tag}.tsv", sep="\t", index=False)

    # summary by tier and gene class: deduplicate to unique (patient, gene) trials within each stratum so two alleles in the same
    # gene of one tumor are not counted as independent Bernoulli trials in poisson_binomial_sf.
    rows = []
    for (moi, cls, tier), g_all in carriers.groupby(["moi", "gene_class", "tier"]):
        g_loh = (g_all[g_all["has_seg"] & g_all["baseline_loh"].notna()]
                 .sort_values(["loh", "biallelic"], ascending=False, na_position="last")
                 .drop_duplicates(["patient", "gene"]))
        g_som = (g_all[g_all["mc3_sequenced"] & g_all["somatic_rate"].notna()]
                 .sort_values("somatic_hit", ascending=False, na_position="last")
                 .drop_duplicates(["patient", "gene"]))
        exp = float(g_loh["baseline_loh"].sum())
        obs = int(g_loh["loh"].sum())
        var = float((g_loh["baseline_loh"] * (1 - g_loh["baseline_loh"])).sum())
        z = (obs - exp) / np.sqrt(var) if var > 0 else np.nan
        p_exact = poisson_binomial_sf(obs, g_loh["baseline_loh"].to_numpy()) if len(g_loh) else np.nan
        exp_s = float(g_som["somatic_rate"].sum())
        exp_s_tmb = float(g_som["somatic_rate_tmb"].sum())
        obs_s = int(g_som["somatic_hit"].sum())
        bi = g_loh["biallelic"].dropna()
        rows.append({"moi": moi, "gene_class": cls, "tier": tier, "carriers": len(g_loh), "carriers_mc3": len(g_som),
                     "loh_obs": obs, "loh_expected": exp,
                     "loh_rate": obs / max(len(g_loh), 1), "loh_expected_rate": exp / max(len(g_loh), 1),
                     "loh_fold": obs / exp if exp else np.nan, "loh_z": z, "loh_p": p_exact,
                     "somatic_obs": obs_s, "somatic_expected": exp_s, "somatic_fold": obs_s / exp_s if exp_s else np.nan,
                     "somatic_p": poisson_binomial_sf(obs_s, g_som["somatic_rate"].clip(0, 1).to_numpy()) if len(g_som) else np.nan,
                     "somatic_expected_tmb": exp_s_tmb, "somatic_fold_tmb": obs_s / exp_s_tmb if exp_s_tmb else np.nan,
                     "somatic_p_tmb": poisson_binomial_sf(obs_s, g_som["somatic_rate_tmb"].clip(0, 1).to_numpy()) if len(g_som) else np.nan,
                     "biallelic_rate": float(bi.mean()) if len(bi) else np.nan})
    summ = pd.DataFrame(rows)
    summ.to_csv(RESULTS / f"A4_second_hit_summary_{args.tag}.tsv", sep="\t", index=False)
    print(summ.round(4).to_string(index=False))

    # per-gene LOH enrichment for P/LP carriers in TSG-like (loss-of-function) dominant genes with at least 5 unique carriers
    g_rows = []
    sub = (carriers[(carriers["tier"] == "P/LP") & carriers["has_seg"] & carriers["baseline_loh"].notna() &
                    (carriers["moi"] == "AD") & (carriers["gene_class"] == "TSG_like")]
           .sort_values(["loh", "biallelic"], ascending=False, na_position="last")
           .drop_duplicates(["patient", "gene"]))
    for gene, g in sub.groupby("gene"):
        if len(g) < 5:
            continue
        exp = g["baseline_loh"].sum()
        obs = int(g["loh"].sum())
        g_rows.append({"gene": gene, "carriers": len(g), "loh_obs": obs, "loh_expected": exp, "loh_fold": obs / exp if exp else np.nan,
                       "loh_p": poisson_binomial_sf(obs, g["baseline_loh"].to_numpy()),
                       "biallelic": int(g["biallelic"].fillna(False).sum()), "somatic_hits": int(g["somatic_hit"].fillna(False).sum())})
    gdf = pd.DataFrame(g_rows).sort_values("loh_p") if g_rows else pd.DataFrame()
    if len(gdf):
        gdf["loh_fdr"] = bh_fdr(gdf["loh_p"].to_numpy())
    gdf.to_csv(RESULTS / f"A4_gene_loh_{args.tag}.tsv", sep="\t", index=False)
    print(gdf.head(15).round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
