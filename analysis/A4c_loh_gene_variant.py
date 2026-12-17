#!/usr/bin/env python3
"""A4c: gene-, gene-by-cancer-, and variant-level tumor LOH and biallelic second-hit discovery.

Extends A4_second_hits.py with methodological enhancements and finer biological resolution:
  1. WGD-stratified exact locus LOH baselines (cancer x whole-genome doubling state, falling back to
     cancer-only when a stratum has fewer than 10 non-carrier tumors) alongside cancer-only baselines.
  2. Exact empirical non-carrier biallelic baselines (proportion of dual-assayed non-carrier tumors in
     the same cancer type with LOH at the exact variant locus OR a non-silent MC3 somatic hit in the
     same gene, without assuming independence between LOH and somatic mutation).
  3. LOH subtype decomposition (deletion, copy-neutral, amplified LOH) against subtype-specific
     non-carrier baselines at the exact locus.
  4. Discovery across four complementary levels:
       - Gene-level pan-cancer (dominant LoF P/LP and recessive-class P/LP, >= 3 evaluable carriers),
         with truncating vs missense breakdown.
       - Gene-by-cancer within-cancer (dominant LoF P/LP, >= 3 evaluable carriers), plus an
         independent in-spectrum vs off-spectrum contrast using A3 burden pairs (FDR < 0.15).
       - Variant-level pan-cancer (recurrent alleles / pooled allele-consistent multi-allelic sites
         with >= 3 evaluable carriers across AD LoF P/LP, AR LoF P/LP, and AD LoF VUS/VUS_PRI).
       - Within-gene heterogeneity checks (e.g. CHEK2 in BRCA vs non-BRCA; NBN c.657_661del vs
         other NBN P/LP alleles).

Privacy: all tracked outputs are aggregate only (no patient identifiers); variant-level rows require
>= 3 evaluable carriers and report a dominant cancer label only when >= 3 carriers share that cancer.

Usage: python3 -I analysis/A4c_loh_gene_variant.py [--tag main] [--min-carriers 3]
Outputs:
  results/A4c_gene_second_hits_<tag>.tsv
  results/A4c_gene_cancer_second_hits_<tag>.tsv
  results/A4c_variant_second_hits_<tag>.tsv
  results/A4c_summary_<tag>.json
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
from common import (  # noqa: E402
    LOF_PATTERN, RESULTS, TABLES, load_carriers, load_samples, one_letter, short_hgvs, write_json,
)
from seg_lib import load_segments  # noqa: E402
from stats_lib import bh_fdr, poisson_binomial_sf  # noqa: E402

NONSILENT = {
    "Missense_Mutation",
    "Nonsense_Mutation",
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "Splice_Site",
    "Translation_Start_Site",
    "Nonstop_Mutation",
    "In_Frame_Del",
    "In_Frame_Ins",
}


def _compute_locus_baselines(
    seg: pd.DataFrame,
    mc3: pd.DataFrame,
    samples: pd.DataFrame,
    loci: pd.DataFrame,
    plp_by_gene: dict[str, set[str]],
    min_wgd_stratum: int = 10,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute exact non-carrier WGD-stratified LOH, LOH-subtype, and empirical biallelic baselines per (gene, chrom, pos, cancer).

    Returns:
      cancer_df: columns [gene, chrom, pos, cancer, base_loh, base_del, base_cnloh, base_amp, base_biallelic]
      wgd_df:    columns [gene, chrom, pos, cancer, wgd_bin, base_loh_wgd, base_amp_wgd]
    """
    samples_idx = samples.set_index("patient")
    wgd_map = pd.Series(
        np.where(samples_idx["abs_wgd"].isna(), "na", np.where(samples_idx["abs_wgd"] >= 1, "WGD", "noWGD")),
        index=samples_idx.index,
    )
    cancer_map = samples_idx["cancer"]
    mc3_seq_pts = set(samples_idx.index[samples_idx["mc3_sequenced"].astype(bool)])
    mc3_by_gene = mc3.groupby("Hugo_Symbol")["patient"].apply(set).to_dict()
    by_chrom = {str(ch): g for ch, g in seg.groupby("chrom")}

    cancers = sorted(samples["cancer"].dropna().unique())
    cancer_rows = []
    wgd_rows = []

    unique_loci = loci[["gene", "chrom", "pos"]].drop_duplicates()
    for gene, chrom, pos in unique_loci.itertuples(index=False):
        ch_s = str(chrom)
        pos_i = int(pos)
        g = by_chrom.get(ch_s)
        if g is None:
            continue
        hit = g[(g["start"] <= pos_i) & (g["end"] >= pos_i)]
        if hit.empty:
            continue
        if hit["patient"].duplicated().any():
            hit = hit.assign(_span=hit["end"] - hit["start"]).sort_values(["_span", "start"], ascending=[False, True]).drop_duplicates("patient")
        excl = plp_by_gene.get(gene, set())
        if excl:
            hit = hit[~hit["patient"].isin(excl)]
        if hit.empty:
            continue

        pts = hit["patient"]
        df = pd.DataFrame(
            {
                "patient": pts.to_numpy(),
                "cancer": cancer_map.reindex(pts).to_numpy(),
                "wgd_bin": wgd_map.reindex(pts).to_numpy(),
                "is_loh": hit["is_loh"].astype("float64").to_numpy(),
                "loh_type": hit["loh_type"].astype(object).to_numpy(),
            }
        )
        df = df[df["cancer"].notna()].copy()
        if df.empty:
            continue
        som_pts = mc3_by_gene.get(gene, set())
        df["in_mc3"] = df["patient"].isin(mc3_seq_pts)
        df["is_bi"] = (df["is_loh"] == 1.0) | df["patient"].isin(som_pts)
        df["is_del"] = (df["loh_type"] == "deletion").astype(float)
        df["is_cnloh"] = (df["loh_type"] == "copy_neutral").astype(float)
        df["is_amp"] = (df["loh_type"] == "amplified").astype(float)

        # Per-cancer baselines
        c_grp = df.groupby("cancer", sort=False)
        c_loh = c_grp["is_loh"].mean()
        c_del = c_grp["is_del"].mean()
        c_cnl = c_grp["is_cnloh"].mean()
        c_amp = c_grp["is_amp"].mean()
        c_bi = df[df["in_mc3"]].groupby("cancer", sort=False)["is_bi"].mean()

        for ca in cancers:
            if ca not in c_loh.index:
                continue
            cancer_rows.append(
                (
                    gene,
                    ch_s,
                    pos_i,
                    ca,
                    float(c_loh[ca]),
                    float(c_del[ca]),
                    float(c_cnl[ca]),
                    float(c_amp[ca]),
                    float(c_bi[ca]) if ca in c_bi.index else np.nan,
                )
            )

        # Per-(cancer, wgd_bin) baselines, falling back to cancer-only when stratum n < min_wgd_stratum or wgd_bin == 'na'
        cw = df.groupby(["cancer", "wgd_bin"], sort=False).agg(
            n=("is_loh", "size"),
            loh_rate=("is_loh", "mean"),
            amp_rate=("is_amp", "mean"),
        )
        for ca in c_loh.index:
            for wb in ("noWGD", "WGD", "na"):
                if wb != "na" and (ca, wb) in cw.index and cw.loc[(ca, wb), "n"] >= min_wgd_stratum:
                    lr = float(cw.loc[(ca, wb), "loh_rate"])
                    ar = float(cw.loc[(ca, wb), "amp_rate"])
                else:
                    lr = float(c_loh[ca])
                    ar = float(c_amp[ca])
                wgd_rows.append((gene, ch_s, pos_i, ca, wb, lr, ar))

    cancer_df = pd.DataFrame(
        cancer_rows,
        columns=["gene", "chrom", "pos", "cancer", "base_loh_exact", "base_del", "base_cnloh", "base_amp", "base_biallelic"],
    )
    wgd_df = pd.DataFrame(
        wgd_rows,
        columns=["gene", "chrom", "pos", "cancer", "wgd_bin", "base_loh_wgd", "base_amp_wgd"],
    )
    return cancer_df, wgd_df


def _summarize_group(df: pd.DataFrame, min_dual: int = 1) -> dict:
    """Compute LOH (cancer-only and WGD-stratified), LOH subtype, and exact empirical biallelic stats for a deduplicated group."""
    n = len(df)
    p_loh_arr = df["baseline_loh"].clip(0.0, 1.0).to_numpy(dtype=float)
    p_wgd_arr = df["base_loh_wgd"].fillna(df["baseline_loh"]).clip(0.0, 1.0).to_numpy(dtype=float)
    obs = int(df["loh"].sum())
    exp = float(p_loh_arr.sum())
    exp_wgd = float(p_wgd_arr.sum())
    loh_p = poisson_binomial_sf(obs, p_loh_arr) if n else np.nan
    loh_wgd_p = poisson_binomial_sf(obs, p_wgd_arr) if n else np.nan

    # Subtypes
    del_obs = int((df["abs_loh_type"] == "deletion").sum())
    cnl_obs = int((df["abs_loh_type"] == "copy_neutral").sum())
    amp_obs = int((df["abs_loh_type"] == "amplified").sum())
    del_exp = float(df["base_del"].fillna(0.0).sum())
    cnl_exp = float(df["base_cnloh"].fillna(0.0).sum())
    amp_exp = float(df["base_amp"].fillna(0.0).sum())
    amp_wgd_arr = df["base_amp_wgd"].fillna(df["base_amp"]).fillna(0.0).clip(0.0, 1.0).to_numpy(dtype=float)
    del_p = poisson_binomial_sf(del_obs, df["base_del"].fillna(0.0).clip(0.0, 1.0).to_numpy(dtype=float)) if n else np.nan
    cnl_p = poisson_binomial_sf(cnl_obs, df["base_cnloh"].fillna(0.0).clip(0.0, 1.0).to_numpy(dtype=float)) if n else np.nan
    amp_p = poisson_binomial_sf(amp_obs, df["base_amp"].fillna(0.0).clip(0.0, 1.0).to_numpy(dtype=float)) if n else np.nan
    amp_wgd_p = poisson_binomial_sf(amp_obs, amp_wgd_arr) if n else np.nan

    # Exact empirical biallelic (on tumors with BOTH ABSOLUTE segment and MC3 exome callset)
    bi_df = df[df["mc3_sequenced"].astype(bool) & df["base_biallelic"].notna()]
    n_bi = len(bi_df)
    bi_obs = int(bi_df["biallelic"].fillna(False).sum())
    som_obs = int(bi_df["somatic_hit"].fillna(False).sum())
    bi_arr = bi_df["base_biallelic"].clip(0.0, 1.0).to_numpy(dtype=float)
    bi_exp = float(bi_arr.sum())
    bi_p = poisson_binomial_sf(bi_obs, bi_arr) if n_bi >= min_dual else np.nan
    # Privacy: a group with fewer than min_dual dual-assayed carriers (1 or 2 in the public tables) shows none of the counts, rates or
    # expectations that are taken over them, only the segment-level columns, so that no exact count below 3 leaves the machine
    dual = {
        "carriers_dual": n_bi,
        "somatic_obs": som_obs,
        "biallelic_obs": bi_obs,
        "biallelic_expected": bi_exp,
        "biallelic_rate": bi_obs / n_bi if n_bi else np.nan,
        "biallelic_fold": bi_obs / bi_exp if bi_exp > 0 else np.nan,
        "biallelic_p": bi_p,
    }
    if n_bi < min_dual:
        dual = dict.fromkeys(dual, np.nan)

    return {
        "carriers_seg": n,
        "loh_obs": obs,
        "loh_expected": exp,
        "loh_rate": obs / n if n else np.nan,
        "loh_baseline": exp / n if n else np.nan,
        "loh_fold": obs / exp if exp > 0 else np.nan,
        "loh_p": loh_p,
        "loh_wgd_expected": exp_wgd,
        "loh_wgd_fold": obs / exp_wgd if exp_wgd > 0 else np.nan,
        "loh_wgd_p": loh_wgd_p,
        **dual,
        "del_loh": del_obs,
        "del_expected": del_exp,
        "del_p": del_p,
        "cn_loh": cnl_obs,
        "cn_expected": cnl_exp,
        "cn_p": cnl_p,
        "amp_loh": amp_obs,
        "amp_expected": amp_exp,
        "amp_wgd_expected": float(amp_wgd_arr.sum()),
        "amp_p": amp_p,
        "amp_wgd_p": amp_wgd_p,
    }


_VARIANT_FLOAT_EXPECT_COLS = (
    "loh_expected",
    "loh_baseline",
    "loh_fold",
    "loh_wgd_expected",
    "loh_wgd_fold",
    "biallelic_expected",
    "biallelic_fold",
    "del_expected",
    "cn_expected",
    "amp_expected",
    "amp_wgd_expected",
)


def coarsen_suppressed_variant_expectations(st: dict, n_cancers: int, top_ca: str, digits: int = 2) -> dict:
    """Round variant-level expected counts and folds when sub-3 cancer strata exist so full-precision floats cannot invert cancer types."""
    out = dict(st)
    if n_cancers > 1 or not top_ca:
        for k in _VARIANT_FLOAT_EXPECT_COLS:
            val = out.get(k)
            if val is not None and pd.notna(val) and np.isfinite(float(val)):
                out[k] = round(float(val), digits)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="main")
    ap.add_argument("--min-carriers", type=int, default=3)
    args = ap.parse_args()

    samples = load_samples()
    samples_idx = samples.set_index("patient")
    seg = load_segments()
    mc3 = pd.read_parquet(TABLES / "mc3_somatic.parquet")
    mc3 = mc3[mc3["Variant_Classification"].isin(NONSILENT)]

    a4 = pd.read_csv(RESULTS / f"A4_second_hits_{args.tag}.tsv", sep="\t", low_memory=False)
    carriers = load_carriers()
    id_meta = carriers.drop_duplicates("id").set_index("id")[
        ["hgvsc", "hgvsp", "allele_status", "site_key", "tier_basis", "revel", "spliceai_max", "gnomad_max_af"]
    ]
    a4 = a4.merge(id_meta, left_on="id", right_index=True, how="left", suffixes=("", "_m"))
    parts = a4["id"].str.split(":", expand=True)
    a4["chrom"] = parts[1].astype(str)
    a4["pos"] = parts[2].astype("int64")
    a4["hgvsc_short"] = a4["hgvsc"].map(short_hgvs)
    a4["hgvsp_one_letter"] = a4["hgvsp"].map(one_letter)
    a4["is_trunc"] = a4["consequence"].fillna("").str.contains(LOF_PATTERN)
    a4["is_mis"] = a4["consequence"].fillna("").str.contains("missense") & ~a4["is_trunc"]
    a4["unit_key"] = np.where(a4["allele_status"] == "multiallelic_consistent", "SITE|" + a4["site_key"].astype(str), a4["id"])
    wgd_map = pd.Series(
        np.where(samples_idx["abs_wgd"].isna(), "na", np.where(samples_idx["abs_wgd"] >= 1, "WGD", "noWGD")),
        index=samples_idx.index,
    )
    a4["wgd_bin"] = a4["patient"].map(wgd_map).fillna("na")

    # Restrict to evaluable TSG-like carriers for baseline computation:
    # all P/LP (AD and AR) + recurrent AD VUS/VUS_PRI (>= min_carriers evaluable carriers)
    eval_mask = a4["has_seg"].astype(bool) & a4["baseline_loh"].notna() & (a4["gene_class"] == "TSG_like") & a4["moi"].isin(["AD", "AR"])
    ev = a4[eval_mask].copy()
    plp_loci = ev[ev["tier"] == "P/LP"][["gene", "chrom", "pos"]].drop_duplicates()
    vus_ev = ev[(ev["moi"] == "AD") & ev["tier"].isin(["VUS", "VUS_PRI"])].drop_duplicates(["patient", "unit_key"])
    rec_vus_keys = set(vus_ev.groupby("unit_key").size().loc[lambda s: s >= args.min_carriers].index)
    vus_loci = ev[ev["unit_key"].isin(rec_vus_keys)][["gene", "chrom", "pos"]].drop_duplicates()
    target_loci = pd.concat([plp_loci, vus_loci], ignore_index=True).drop_duplicates()

    plp_by_gene = a4[a4["tier"] == "P/LP"].groupby("gene")["patient"].apply(set).to_dict()
    cancer_base, wgd_base = _compute_locus_baselines(seg, mc3, samples, target_loci, plp_by_gene)

    ev = ev.merge(cancer_base, on=["gene", "chrom", "pos", "cancer"], how="left")
    ev = ev.merge(wgd_base, on=["gene", "chrom", "pos", "cancer", "wgd_bin"], how="left")

    # 1. Gene-level pan-cancer (AD LoF P/LP and AR LoF P/LP separately)
    gene_tables = []
    for moi in ("AD", "AR"):
        sub = (
            ev[(ev["moi"] == moi) & (ev["tier"] == "P/LP")]
            .sort_values(["loh", "biallelic"], ascending=False, na_position="last")
            .drop_duplicates(["patient", "gene"])
        )
        rows = []
        for gene, g in sub.groupby("gene"):
            if len(g) < args.min_carriers:
                continue
            st = _summarize_group(g, min_dual=args.min_carriers)
            tr, mi = g[g["is_trunc"]], g[g["is_mis"]]
            rows.append(
                {
                    "moi": moi,
                    "gene": gene,
                    **st,
                    "trunc_carriers": len(tr),
                    "trunc_loh": int(tr["loh"].sum()),
                    "trunc_loh_expected": float(tr["baseline_loh"].sum()),
                    "mis_carriers": len(mi),
                    "mis_loh": int(mi["loh"].sum()),
                    "mis_loh_expected": float(mi["baseline_loh"].sum()),
                }
            )
        gdf = pd.DataFrame(rows).sort_values("biallelic_p") if rows else pd.DataFrame()
        if len(gdf):
            gdf["loh_fdr"] = bh_fdr(gdf["loh_p"].to_numpy())
            gdf["loh_wgd_fdr"] = bh_fdr(gdf["loh_wgd_p"].to_numpy())
            gdf["biallelic_fdr"] = bh_fdr(gdf["biallelic_p"].to_numpy())
            gene_tables.append(gdf)
    gene_out = pd.concat(gene_tables, ignore_index=True) if gene_tables else pd.DataFrame()
    gene_out.to_csv(RESULTS / f"A4c_gene_second_hits_{args.tag}.tsv", sep="\t", index=False)

    # 2. Gene-by-cancer within-cancer (AD LoF P/LP >= min_carriers)
    ad_plp = (
        ev[(ev["moi"] == "AD") & (ev["tier"] == "P/LP")]
        .sort_values(["loh", "biallelic"], ascending=False, na_position="last")
        .drop_duplicates(["patient", "gene"])
    )
    a3_path = RESULTS / f"A3_gene_cancer_{args.tag}.tsv"
    if not a3_path.exists():
        raise FileNotFoundError(f"{a3_path.name} is missing: run analysis/A3_gene_cancer_burden.py --tag {args.tag} before A4c")
    a3 = pd.read_csv(a3_path, sep="\t")
    a3_idx = a3.set_index(["gene", "cancer"])
    sig_spectrum = set(zip(a3[a3["fdr_gnomad"] < 0.15]["gene"], a3[a3["fdr_gnomad"] < 0.15]["cancer"]))

    gc_rows = []
    for (gene, cancer), g in ad_plp.groupby(["gene", "cancer"]):
        if len(g) < args.min_carriers:
            continue
        st = _summarize_group(g, min_dual=args.min_carriers)
        in_a3_05 = bool((gene, cancer) in a3_idx.index and a3_idx.loc[(gene, cancer), "fdr_gnomad"] < 0.05)
        in_a3_15 = (gene, cancer) in sig_spectrum
        gc_rows.append({"gene": gene, "cancer": cancer, "in_a3_fdr05": in_a3_05, "in_a3_fdr15": in_a3_15, **st})
    gc_out = pd.DataFrame(gc_rows).sort_values("biallelic_p") if gc_rows else pd.DataFrame()
    if len(gc_out):
        gc_out["loh_fdr"] = bh_fdr(gc_out["loh_p"].to_numpy())
        gc_out["loh_wgd_fdr"] = bh_fdr(gc_out["loh_wgd_p"].to_numpy())
        gc_out["biallelic_fdr"] = bh_fdr(gc_out["biallelic_p"].to_numpy())
    gc_out.to_csv(RESULTS / f"A4c_gene_cancer_second_hits_{args.tag}.tsv", sep="\t", index=False)

    # 3. Variant-level pan-cancer (recurrent alleles / pooled multi-allelic sites >= min_carriers)
    var_tables = []
    for scope, mask in (
        ("AD_PLP", (ev["moi"] == "AD") & (ev["tier"] == "P/LP")),
        ("AR_PLP", (ev["moi"] == "AR") & (ev["tier"] == "P/LP")),
        ("AD_VUS", (ev["moi"] == "AD") & ev["tier"].isin(["VUS", "VUS_PRI"]) & ev["unit_key"].isin(rec_vus_keys)),
    ):
        sub_v = (
            ev[mask]
            .sort_values(["loh", "biallelic"], ascending=False, na_position="last")
            .drop_duplicates(["patient", "unit_key"])
        )
        v_rows = []
        for ukey, g in sub_v.groupby("unit_key"):
            if len(g) < args.min_carriers:
                continue
            r = g.iloc[0]
            is_multi = str(ukey).startswith("SITE|")
            st = _summarize_group(g, min_dual=args.min_carriers)
            ca_counts = g["cancer"].value_counts()
            # Privacy: only show dominant cancer name when >= 3 carriers share that cancer type
            top_ca = f"{ca_counts.index[0]} ({int(ca_counts.iloc[0])})" if int(ca_counts.iloc[0]) >= 3 else ""
            hgvsc_disp = str(r["hgvsc_short"]) + (" [multi-allelic]" if is_multi else "")
            hgvsp_disp = str(r["hgvsp_one_letter"])
            v_rows.append(
                {
                    "scope": scope,
                    "moi": r["moi"],
                    "tier": r["tier"],
                    "gene": r["gene"],
                    "unit_key": ukey,
                    "allele_status": "multiallelic_site_pooled" if is_multi else "biallelic",
                    "hgvsc": hgvsc_disp,
                    "hgvsp_one_letter": hgvsp_disp,
                    "consequence": str(r["consequence"]).split("&")[0],
                    "revel": r["revel"],
                    "spliceai_max": r["spliceai_max"],
                    "n_cancers": int(ca_counts.size),
                    "top_cancer_ge3": top_ca,
                    **coarsen_suppressed_variant_expectations(st, int(ca_counts.size), top_ca),
                }
            )
        vdf = pd.DataFrame(v_rows).sort_values("loh_p") if v_rows else pd.DataFrame()
        if len(vdf):
            vdf["loh_fdr"] = bh_fdr(vdf["loh_p"].to_numpy())
            vdf["loh_wgd_fdr"] = bh_fdr(vdf["loh_wgd_p"].to_numpy())
            vdf["biallelic_fdr"] = bh_fdr(vdf["biallelic_p"].to_numpy())
            var_tables.append(vdf)
    var_out = pd.concat(var_tables, ignore_index=True) if var_tables else pd.DataFrame()
    var_out.to_csv(RESULTS / f"A4c_variant_second_hits_{args.tag}.tsv", sep="\t", index=False)

    # 4. Pooled summaries, WGD robustness, LOH subtypes, in-spectrum vs off-spectrum, and within-gene heterogeneity
    pooled_ad = _summarize_group(ad_plp)
    in_spec_mask = pd.Series([(g, ca) in sig_spectrum for g, ca in zip(ad_plp["gene"], ad_plp["cancer"])], index=ad_plp.index)
    pooled_in = _summarize_group(ad_plp[in_spec_mask])
    pooled_off = _summarize_group(ad_plp[~in_spec_mask])
    pooled_trunc = _summarize_group(ad_plp[ad_plp["is_trunc"]])
    pooled_mis = _summarize_group(ad_plp[ad_plp["is_mis"]])

    # Within-gene heterogeneity checks
    # CHEK2 in BRCA vs non-BRCA
    ck = ad_plp[ad_plp["gene"] == "CHEK2"]
    ck_brca = ck[ck["cancer"] == "BRCA"]
    ck_other = ck[ck["cancer"] != "BRCA"]
    _, p_ck_het = stats.fisher_exact(
        [[int(ck_brca["loh"].sum()), int((~ck_brca["loh"].astype(bool)).sum())],
         [int(ck_other["loh"].sum()), int((~ck_other["loh"].astype(bool)).sum())]]
    )

    # NBN c.657_661del vs other NBN P/LP
    ar_plp = (
        ev[(ev["moi"] == "AR") & (ev["tier"] == "P/LP")]
        .sort_values(["loh", "biallelic"], ascending=False, na_position="last")
        .drop_duplicates(["patient", "gene"])
    )
    nbn = ar_plp[ar_plp["gene"] == "NBN"]
    nbn_657 = nbn[nbn["hgvsc_short"] == "c.657_661del"]
    nbn_oth = nbn[nbn["hgvsc_short"] != "c.657_661del"]
    nbn_amp_cn = pd.to_numeric(nbn_657.loc[nbn_657["abs_loh_type"] == "amplified", "abs_total_cn"], errors="coerce").dropna()
    nbn_tss_n = int(nbn_657["patient"].astype(str).str.split("-").str[1].nunique())
    _, p_nbn_het = stats.fisher_exact(
        [[int(nbn_657["loh"].sum()), int((~nbn_657["loh"].astype(bool)).sum())],
         [int(nbn_oth["loh"].sum()), int((~nbn_oth["loh"].astype(bool)).sum())]]
    )

    ad_genes = gene_out[gene_out["moi"] == "AD"] if len(gene_out) else pd.DataFrame()
    ar_genes = gene_out[gene_out["moi"] == "AR"] if len(gene_out) else pd.DataFrame()
    ad_vars = var_out[var_out["scope"] == "AD_PLP"] if len(var_out) else pd.DataFrame()
    ar_vars = var_out[var_out["scope"] == "AR_PLP"] if len(var_out) else pd.DataFrame()
    vus_vars = var_out[var_out["scope"] == "AD_VUS"] if len(var_out) else pd.DataFrame()

    summary = {
        "min_carriers": args.min_carriers,
        "pooled_ad_tsg_plp": pooled_ad,
        "pooled_in_a3_spectrum": pooled_in,
        "pooled_outside_a3_spectrum": pooled_off,
        "pooled_ad_truncating": pooled_trunc,
        "pooled_ad_missense": pooled_mis,
        "counts": {
            "ad_genes_tested": int(len(ad_genes)),
            "ad_genes_loh_fdr05": int((ad_genes["loh_fdr"] < 0.05).sum()) if len(ad_genes) else 0,
            "ad_genes_loh_wgd_fdr05": int((ad_genes["loh_wgd_fdr"] < 0.05).sum()) if len(ad_genes) else 0,
            "ad_genes_biallelic_fdr05": int((ad_genes["biallelic_fdr"] < 0.05).sum()) if len(ad_genes) else 0,
            "ar_genes_tested": int(len(ar_genes)),
            "ar_genes_loh_fdr05": int((ar_genes["loh_fdr"] < 0.05).sum()) if len(ar_genes) else 0,
            "gene_cancer_tested": int(len(gc_out)),
            "gene_cancer_loh_fdr05": int((gc_out["loh_fdr"] < 0.05).sum()) if len(gc_out) else 0,
            "gene_cancer_loh_wgd_fdr05": int((gc_out["loh_wgd_fdr"] < 0.05).sum()) if len(gc_out) else 0,
            "gene_cancer_biallelic_fdr05": int((gc_out["biallelic_fdr"] < 0.05).sum()) if len(gc_out) else 0,
            "gene_cancer_biallelic_fdr05_outside_a3_fdr05": int(((gc_out["biallelic_fdr"] < 0.05) & ~gc_out["in_a3_fdr05"]).sum()) if len(gc_out) else 0,
            "ad_variants_tested": int(len(ad_vars)),
            "ad_variants_loh_p05": int((ad_vars["loh_p"] < 0.05).sum()) if len(ad_vars) else 0,
            "ar_variants_tested": int(len(ar_vars)),
            "ar_variants_loh_fdr05": int((ar_vars["loh_fdr"] < 0.05).sum()) if len(ar_vars) else 0,
            "vus_variants_tested": int(len(vus_vars)),
            "vus_variants_loh_p05": int((vus_vars["loh_p"] < 0.05).sum()) if len(vus_vars) else 0,
        },
        "heterogeneity": {
            "chek2_brca_vs_other": {
                "brca": _summarize_group(ck_brca),
                "other": _summarize_group(ck_other),
                "fisher_p": float(p_ck_het),
            },
            "nbn_c657_661del_vs_other": {
                "c657_661del": _summarize_group(nbn_657),
                "other_nbn_plp": _summarize_group(nbn_oth),
                "fisher_p": float(p_nbn_het),
                "n_distinct_tss": nbn_tss_n,
                "amp_total_cn_min": int(nbn_amp_cn.min()) if len(nbn_amp_cn) else None,
                "amp_total_cn_max": int(nbn_amp_cn.max()) if len(nbn_amp_cn) else None,
            },
        },
    }
    write_json(RESULTS / f"A4c_summary_{args.tag}.json", summary)

    print("=== A4c Gene-level AD (top 12) ===")
    print(ad_genes.head(12)[["gene", "carriers_seg", "loh_obs", "loh_expected", "loh_fold", "loh_fdr", "loh_wgd_fold", "biallelic_obs", "biallelic_expected", "biallelic_fold", "biallelic_fdr"]].round(4).to_string(index=False))
    print("\n=== A4c Gene-level AR (top 5) ===")
    print(ar_genes.head(5)[["gene", "carriers_seg", "loh_obs", "loh_expected", "loh_fold", "loh_p", "loh_fdr", "loh_wgd_p", "amp_loh", "amp_wgd_p"]].round(4).to_string(index=False))
    print("\n=== A4c Gene-by-cancer (top 18) ===")
    print(gc_out.head(18)[["gene", "cancer", "in_a3_fdr05", "carriers_seg", "loh_obs", "loh_expected", "loh_fdr", "biallelic_obs", "biallelic_expected", "biallelic_fold", "biallelic_fdr"]].round(4).to_string(index=False))
    print("\n=== A4c Variant-level AD P/LP (top 10) & AR P/LP (top 5) ===")
    print(ad_vars.head(10)[["gene", "hgvsc", "hgvsp_one_letter", "carriers_seg", "loh_obs", "loh_expected", "loh_fold", "loh_p", "biallelic_obs", "biallelic_p"]].round(4).to_string(index=False))
    print(ar_vars.head(5)[["gene", "hgvsc", "hgvsp_one_letter", "carriers_seg", "loh_obs", "loh_expected", "loh_fold", "loh_p", "loh_fdr", "amp_loh", "amp_wgd_p"]].round(4).to_string(index=False))
    print("\n=== A4c Summary Counts ===")
    print(json.dumps(summary["counts"], indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
