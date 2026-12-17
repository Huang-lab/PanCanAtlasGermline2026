#!/usr/bin/env python3
"""A5b: gene-, gene-by-cancer-, and variant-level RNA and RPPA protein expression discovery.

Extends A5_expression.py with outlier-resistant, copy-number-aware, NMD-aware, and protein-level methods:
  1. Rank-based inverse-normal transformation (rank-INT) within each cancer type (>= 10 tumors),
     preventing single extreme outliers from dominating small-carrier OLS tests.
  2. Exact tumor locus copy-number (log2 total_cn standardized within cancer) and purity adjustment
     from ABSOLUTE segments across all ~10,000 tumors, plus LOH-stratified carrier modeling
     (carrier without LOH vs carrier with LOH, controlling for non-carrier LOH, CN, and purity) to
     distinguish passive heterozygous NMD from biallelic/LOH-amplified depletion and activating overexpression.
  3. Transcript-structure NMD-escape validation using Ensembl 115 MANE CDS exon boundaries
     (canonical_NMD vs start_proximal <= 150 bp, terminal 50-nt rule, and single-exon escape) across
     both dominant and recessive genes and within individual genes (BRCA1, NTHL1, DNAJC21).
  4. Gene-by-cancer within-cancer expression tests (recovering tissue-specific signals such as
     RET in PCPG, CHEK2 in BRCA, ATM in BRCA and LUAD, FH in KIRP, MSH6 in UCEC, PALB2 in STAD).
  5. Variant-level RNA expression (>= 3 RNA carriers; pooled allele-consistent multi-allelic sites)
     across AD P/LP, AR P/LP, and AD VUS/VUS_PRI, plus SpliceAI VUS dose-response.
  6. RPPA protein expression across 20 panel genes (cis total/phospho antibodies by truncating vs
     missense consequence, asymmetric MutS-alpha trans-heterodimer MSH2 -> MSH6 depletion, and
     variant-level RPPA discovery in P/LP and VUS/VUS_PRI including CHEK2 p.R474H and ATM p.R2912G).

Privacy: all tracked outputs are aggregate only (no patient identifiers); variant-level rows require
>= 3 assayed carriers and report a dominant cancer label only when >= 3 carriers share that cancer.

Usage: python3 -I analysis/A5b_expr_gene_variant.py [--tag main] [--min-carriers 3]
Outputs:
  results/A5b_gene_expression_<tag>.tsv
  results/A5b_gene_cancer_expression_<tag>.tsv
  results/A5b_variant_expression_<tag>.tsv
  results/A5b_nmd_validation_<tag>.tsv
  results/A5b_rppa_gene_<tag>.tsv
  results/A5b_rppa_variant_<tag>.tsv
  results/A5b_summary_<tag>.json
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
from common import (  # noqa: E402
    LOF_PATTERN, RARE_AF, RESULTS, TABLES, classify_nmd_ptc, load_carriers, load_nmd_rules, load_panel, load_samples, one_letter,
    short_hgvs, write_json,
)
from seg_lib import load_segments, locus_states_for_patients  # noqa: E402
from stats_lib import bh_fdr, rank_int  # noqa: E402

GENE_TO_RPPA: dict[str, list[str]] = {
    "ATM": ["ATM"],
    "BAP1": ["BAP1C4"],
    "BRCA2": ["BRCA2"],
    "CDH1": ["ECADHERIN"],
    "CHEK2": ["CHK2", "CHK2_pT68"],
    "CTNNA1": ["ALPHACATENIN"],
    "EGFR": ["EGFR", "EGFR_pY1068", "EGFR_pY1173"],
    "KIT": ["CKIT"],
    "MET": ["CMET_pY1235"],
    "MSH2": ["MSH2"],
    "MSH6": ["MSH6"],
    "NF2": ["NF2"],
    "PTEN": ["PTEN"],
    "RB1": ["RB_pS807S811"],
    "SMAD4": ["SMAD4"],
    "STK11": ["LKB1"],
    "TP53": ["P53"],
    "TSC1": ["TSC1"],
    "TSC2": ["TUBERIN", "TUBERIN_pT1462"],
    "VHL": ["VHL"],
}
PRIMARY_RPPA_AB: dict[str, str] = {g: abs_list[0] for g, abs_list in GENE_TO_RPPA.items()}


def _within_cancer_transforms(mat: pd.DataFrame, cancer: pd.Series, min_n: int = 10) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Return (pct, z, int_df) standardized within each cancer type having >= min_n non-null samples."""
    pct = mat.groupby(cancer).rank(pct=True)
    counts = mat.groupby(cancer).transform("count")
    pct = pct.where(counts >= min_n)

    def _z(s: pd.Series) -> pd.Series:
        if s.notna().sum() < min_n:
            return pd.Series(np.nan, index=s.index)
        sd = s.std(ddof=0)
        return (s - s.mean()) / sd if sd and sd > 0 else pd.Series(np.nan, index=s.index)

    def _int(s: pd.Series) -> pd.Series:
        return pd.Series(rank_int(s.to_numpy(dtype=float), min_n=min_n), index=s.index)

    z = mat.groupby(cancer).transform(_z)
    int_df = mat.groupby(cancer).transform(_int)
    return pct, z, int_df


def _build_gene_cn_cache(
    seg: pd.DataFrame,
    gene_loci: dict[str, tuple[str, int]],
    patients: pd.Index,
    cancer: pd.Series,
) -> tuple[dict[str, pd.Series], dict[str, pd.Series]]:
    """For each gene in gene_loci, return within-cancer standardized log2(total_cn) and binary LOH series over patients."""
    cn_z_cache: dict[str, pd.Series] = {}
    loh_cache: dict[str, pd.Series] = {}
    for gene, (chrom, pos) in gene_loci.items():
        st = locus_states_for_patients(seg, chrom, pos, patients)
        cn = pd.to_numeric(st["total_cn"], errors="coerce")
        log2_cn = np.log2(cn.clip(lower=0.25, upper=16.0))
        cn_z = log2_cn.groupby(cancer).transform(
            lambda s: (s - s.mean()) / s.std(ddof=0) if (s.notna().sum() >= 10 and s.std(ddof=0) > 0) else np.nan
        )
        cn_z_cache[gene] = cn_z
        loh_cache[gene] = st["is_loh"].astype("float64")
    return cn_z_cache, loh_cache


def _fit_carrier_models(
    y_int: pd.Series,
    y_z: pd.Series,
    carrier_patients: set[str],
    purity: pd.Series,
    cancer: pd.Series | None = None,
    cn_z: pd.Series | None = None,
    loh: pd.Series | None = None,
    min_carriers: int = 3,
    fit_loh_split: bool = False,
) -> dict | None:
    """Fit cancer- and purity-adjusted rank-INT, raw-z, and CN+purity-adjusted rank-INT models (plus optional LOH split)."""
    idx = y_int.index
    car = pd.Series(idx.isin(carrier_patients).astype(float), index=idx)
    pur = purity.reindex(idx)
    ca = cancer.reindex(idx) if cancer is not None else None
    overall_pur = float(pur.mean()) if pur.notna().any() else 0.5
    if ca is not None:
        pur_fill = pur.groupby(ca).transform(lambda s: s.fillna(s.mean())).fillna(overall_pur)
    else:
        pur_fill = pur.fillna(overall_pur)

    def _design(cols_dict: dict[str, pd.Series], mask: pd.Series) -> pd.DataFrame:
        parts = [pd.DataFrame({k: v[mask] for k, v in cols_dict.items()})]
        if ca is not None and ca[mask].nunique() > 1:
            parts.append(pd.get_dummies(ca[mask], prefix="ca", drop_first=True, dtype=float))
        return sm.add_constant(pd.concat(parts, axis=1), has_constant="add")

    m1 = y_int.notna() & y_z.notna()
    if ca is not None:
        m1 = m1 & ca.notna()
    n_car = int(car[m1].sum())
    if n_car < min_carriers:
        return None
    X1 = _design({"carrier": car, "purity": pur_fill}, m1)
    fit_int = sm.OLS(y_int[m1], X1).fit()
    fit_z = sm.OLS(y_z[m1], X1).fit()

    # Nonparametric check on cancer- and purity-residualized rank-INT
    X_pur = _design({"purity": pur_fill}, m1)
    resid1 = sm.OLS(y_int[m1], X_pur).fit().resid
    _, p_mwu = stats.mannwhitneyu(resid1[car[m1] == 1.0], resid1[car[m1] == 0.0], alternative="two-sided")

    res = {
        "carriers": n_car,
        "n": int(m1.sum()),
        "beta_int": float(fit_int.params["carrier"]),
        "se_int": float(fit_int.bse["carrier"]),
        "p_int": float(fit_int.pvalues["carrier"]),
        "p_mwu": float(p_mwu),
        "beta_z_raw": float(fit_z.params["carrier"]),
        "se_z_raw": float(fit_z.bse["carrier"]),
        "p_z_raw": float(fit_z.pvalues["carrier"]),
        "carriers_cn": np.nan,
        "beta_cn_int": np.nan,
        "se_cn_int": np.nan,
        "p_cn_int": np.nan,
        "cn_slope": np.nan,
    }

    if cn_z is not None:
        cz = cn_z.reindex(idx)
        m2 = y_int.notna() & cz.notna()
        if ca is not None:
            m2 = m2 & ca.notna()
        n_car2 = int(car[m2].sum())
        if n_car2 >= min_carriers:
            # shown only for the carriers of a fitted model: a count of 1 or 2 carriers of a variant is never printed (common.MIN_PUBLIC_COUNT)
            res["carriers_cn"] = n_car2
            X2 = _design({"carrier": car, "purity": pur_fill, "log2_cn_z": cz}, m2)
            fit_cn = sm.OLS(y_int[m2], X2).fit()
            res["beta_cn_int"] = float(fit_cn.params["carrier"])
            res["se_cn_int"] = float(fit_cn.bse["carrier"])
            res["p_cn_int"] = float(fit_cn.pvalues["carrier"])
            res["cn_slope"] = float(fit_cn.params["log2_cn_z"])

        if fit_loh_split and loh is not None:
            lh = loh.reindex(idx)
            m3 = y_int.notna() & cz.notna() & lh.notna()
            if ca is not None:
                m3 = m3 & ca.notna()
            c_noloh = car * (1.0 - lh)
            c_loh = car * lh
            n_nl, n_l = int(c_noloh[m3].sum()), int(c_loh[m3].sum())
            res["carriers_noloh"] = n_nl
            res["carriers_loh"] = n_l
            cols3: dict[str, pd.Series] = {"purity": pur_fill, "log2_cn_z": cz, "loh": lh}
            if n_nl >= 1:
                cols3["car_noloh"] = c_noloh
            if n_l >= 1:
                cols3["car_loh"] = c_loh
            if n_nl + n_l >= min_carriers and len(cols3) > 3:
                X3 = _design(cols3, m3)
                fit3 = sm.OLS(y_int[m3], X3).fit()
                res["beta_noloh"] = float(fit3.params["car_noloh"]) if "car_noloh" in fit3.params else np.nan
                res["se_noloh"] = float(fit3.bse["car_noloh"]) if "car_noloh" in fit3.bse else np.nan
                res["p_noloh"] = float(fit3.pvalues["car_noloh"]) if "car_noloh" in fit3.pvalues else np.nan
                res["beta_loh"] = float(fit3.params["car_loh"]) if "car_loh" in fit3.params else np.nan
                res["se_loh"] = float(fit3.bse["car_loh"]) if "car_loh" in fit3.bse else np.nan
                res["p_loh"] = float(fit3.pvalues["car_loh"]) if "car_loh" in fit3.pvalues else np.nan
            else:
                for k in ("beta_noloh", "se_noloh", "p_noloh", "beta_loh", "se_loh", "p_loh"):
                    res[k] = np.nan
    return res


def redact_variant_fit_n(fit: dict, n_cancers: int, top_ca: str) -> dict:
    """Withhold the carrier-cancer background sum `n` when any carrier cancer type has fewer than 3 carriers."""
    out = dict(fit)
    if n_cancers > 1 or not top_ca:
        out["n"] = np.nan
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="main")
    ap.add_argument("--min-carriers", type=int, default=3)
    args = ap.parse_args()

    samples = load_samples().set_index("patient")
    panel = load_panel().set_index("gene")
    nmd_rules = load_nmd_rules()
    seg = load_segments()

    # Load RNA-seq and compute within-cancer pct, z, rank-INT
    expr = pd.read_parquet(TABLES / "expr_panel.parquet")
    expr = expr[~expr.index.duplicated()]
    e_cancer = samples["cancer"].reindex(expr.index)
    expr, e_cancer = expr[e_cancer.notna()], e_cancer[e_cancer.notna()]
    e_pct, e_z, e_int = _within_cancer_transforms(expr, e_cancer, min_n=10)
    e_purity = samples["abs_purity"].reindex(expr.index)

    # Load RPPA and compute within-cancer pct, z, rank-INT
    rppa = pd.read_parquet(TABLES / "rppa_panel.parquet")
    rppa = rppa[~rppa.index.duplicated()]
    r_cancer = samples["cancer"].reindex(rppa.index)
    rppa, r_cancer = rppa[r_cancer.notna()], r_cancer[r_cancer.notna()]
    r_pct, r_z, r_int = _within_cancer_transforms(rppa, r_cancer, min_n=10)
    r_purity = samples["abs_purity"].reindex(rppa.index)

    # Load carriers + merge A4 second-hit status
    carriers = load_carriers()
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    est_genes = set(panel.index[panel["established"]])
    c = carriers[carriers["qc_pass"].astype(bool) & carriers["gene"].isin(est_genes) & rare].copy()
    c["moi"] = c["gene"].map(panel["moi_class"])
    c["mechanism"] = c["gene"].map(panel["mechanism"])
    c["cancer"] = c["patient"].map(samples["cancer"])
    c = c[c["cancer"].notna()].copy()
    c["is_trunc"] = c["consequence"].fillna("").str.contains(LOF_PATTERN)
    c["is_mis"] = c["consequence"].fillna("").str.contains("missense") & ~c["is_trunc"]
    c["hgvsc_short"] = c["hgvsc"].map(short_hgvs)
    c["hgvsp_one_letter"] = c["hgvsp"].map(one_letter)
    c["unit_key"] = np.where(c["allele_status"] == "multiallelic_consistent", "SITE|" + c["site_key"].astype(str), c["id"])
    c["nmd_class"] = [
        classify_nmd_ptc(tx, cons, hp, hc, nmd_rules)
        for tx, cons, hp, hc in zip(c["transcript"], c["consequence"], c["hgvsp"], c["hgvsc"])
    ]

    a4 = pd.read_csv(RESULTS / f"A4_second_hits_{args.tag}.tsv", sep="\t", low_memory=False)
    a4_dedup = a4[["patient", "id", "loh", "abs_total_cn", "abs_loh_type", "somatic_hit"]].drop_duplicates(["patient", "id"])
    c = c.merge(a4_dedup, on=["patient", "id"], how="left")

    # Attach RNA values
    c["rna_pct"] = [e_pct.at[p, g] if (p in e_pct.index and g in e_pct.columns) else np.nan for p, g in zip(c["patient"], c["gene"])]
    c["rna_z"] = [e_z.at[p, g] if (p in e_z.index and g in e_z.columns) else np.nan for p, g in zip(c["patient"], c["gene"])]
    c["rna_int"] = [e_int.at[p, g] if (p in e_int.index and g in e_int.columns) else np.nan for p, g in zip(c["patient"], c["gene"])]

    # Representative locus per gene for tumor CN/LOH matrix
    gene_loci_df = c.groupby("gene").agg(chrom=("chrom37", "first"), pos=("pos37", "median")).reset_index()
    gene_loci = {r.gene: (str(r.chrom), int(r.pos)) for r in gene_loci_df.itertuples(index=False)}

    # Build CN & LOH caches for genes present in P/LP or RPPA or recurrent VUS
    c_rna = c[c["rna_int"].notna()].copy()
    active_genes = set(c_rna[c_rna["tier"] == "P/LP"]["gene"]) | set(GENE_TO_RPPA) | set(c_rna[c_rna["moi"] == "AD"]["gene"])
    active_loci = {g: gene_loci[g] for g in active_genes if g in gene_loci}
    e_cn_z, e_loh = _build_gene_cn_cache(seg, active_loci, expr.index, e_cancer)
    r_cn_z, r_loh = _build_gene_cn_cache(seg, {g: active_loci[g] for g in GENE_TO_RPPA if g in active_loci}, rppa.index, r_cancer)

    # 1. Gene-level pan-cancer RNA expression (AD primary: all/trunc/canonical_NMD/missense/other_nontrunc; AR: all/trunc)
    gene_rows = []
    for moi, cls_specs in (
        (
            "AD",
            [
                ("all", lambda d: pd.Series(True, index=d.index)),
                ("truncating", lambda d: d["is_trunc"]),
                ("canonical_NMD", lambda d: d["nmd_class"].isin(["canonical_NMD", "canonical_splice_or_start"])),
                ("missense", lambda d: d["is_mis"]),
                ("other_nontrunc", lambda d: ~d["is_trunc"] & ~d["is_mis"]),
            ],
        ),
        (
            "AR",
            [
                ("all", lambda d: pd.Series(True, index=d.index)),
                ("truncating", lambda d: d["is_trunc"]),
            ],
        ),
    ):
        sub_m = c_rna[(c_rna["moi"] == moi) & (c_rna["tier"] == "P/LP")].copy()
        for cls_name, fn in cls_specs:
            sub_c = (
                sub_m[fn(sub_m)]
                .sort_values("is_trunc", ascending=False, kind="mergesort")
                .drop_duplicates(["patient", "gene"])
            )
            cls_rows = []
            for gene, g in sub_c.groupby("gene"):
                if len(g) < args.min_carriers or gene not in e_int.columns:
                    continue
                cancers = set(g["cancer"])
                idx = expr.index[e_cancer.isin(cancers)]
                # Prefer exact germline variant-locus LOH from A4 for carriers when available (avoiding intragenic breakpoint discrepancies)
                loh_series = e_loh.get(gene)
                if loh_series is not None:
                    loh_series = loh_series.copy()
                    for pt, lv in zip(g["patient"], g["loh"]):
                        if pd.notna(lv) and pt in loh_series.index:
                            loh_series.at[pt] = float(bool(lv))
                fit = _fit_carrier_models(
                    e_int.loc[idx, gene],
                    e_z.loc[idx, gene],
                    set(g["patient"]),
                    e_purity,
                    cancer=e_cancer,
                    cn_z=e_cn_z.get(gene),
                    loh=loh_series,
                    min_carriers=args.min_carriers,
                    fit_loh_split=True,
                )
                if fit is None:
                    continue
                cls_rows.append(
                    {
                        "moi": moi,
                        "consequence_class": cls_name,
                        "gene": gene,
                        "mechanism": panel.at[gene, "mechanism"],
                        "median_pct": float(g["rna_pct"].median()),
                        "mean_z": float(g["rna_z"].mean()),
                        **fit,
                    }
                )
            if cls_rows:
                df_c = pd.DataFrame(cls_rows).sort_values("p_cn_int", na_position="last")
                df_c["fdr_int"] = bh_fdr(df_c["p_int"].to_numpy())
                df_c["fdr_cn_int"] = bh_fdr(df_c["p_cn_int"].to_numpy())
                df_c["fdr_z_raw"] = bh_fdr(df_c["p_z_raw"].to_numpy())
                gene_rows.append(df_c)
    gene_out = pd.concat(gene_rows, ignore_index=True) if gene_rows else pd.DataFrame()
    gene_out.to_csv(RESULTS / f"A5b_gene_expression_{args.tag}.tsv", sep="\t", index=False)

    # 2. Gene-by-cancer within-cancer RNA expression (AD primary P/LP >= min_carriers)
    ad_rna = (
        c_rna[(c_rna["moi"] == "AD") & (c_rna["tier"] == "P/LP")]
        .sort_values("is_trunc", ascending=False, kind="mergesort")
        .drop_duplicates(["patient", "gene"])
    )
    gc_rows = []
    for (gene, ca), g in ad_rna.groupby(["gene", "cancer"]):
        if len(g) < args.min_carriers or gene not in e_int.columns:
            continue
        idx = expr.index[e_cancer == ca]
        fit = _fit_carrier_models(
            e_int.loc[idx, gene],
            e_z.loc[idx, gene],
            set(g["patient"]),
            e_purity,
            cn_z=e_cn_z.get(gene),
            loh=e_loh.get(gene),
            min_carriers=args.min_carriers,
            fit_loh_split=False,
        )
        if fit is None:
            continue
        gc_rows.append(
            {
                "gene": gene,
                "cancer": ca,
                "mechanism": panel.at[gene, "mechanism"],
                "n_trunc": int(g["is_trunc"].sum()),
                "n_mis": int(g["is_mis"].sum()),
                "n_loh": int(g["loh"].fillna(False).sum()),
                "median_pct": float(g["rna_pct"].median()),
                "mean_z": float(g["rna_z"].mean()),
                **fit,
            }
        )
    gc_out = pd.DataFrame(gc_rows).sort_values("p_int") if gc_rows else pd.DataFrame()
    if len(gc_out):
        gc_out["fdr_int"] = bh_fdr(gc_out["p_int"].to_numpy())
        gc_out["fdr_cn_int"] = bh_fdr(gc_out["p_cn_int"].to_numpy())
        gc_out["fdr_z_raw"] = bh_fdr(gc_out["p_z_raw"].to_numpy())
    gc_out.to_csv(RESULTS / f"A5b_gene_cancer_expression_{args.tag}.tsv", sep="\t", index=False)

    # 3. Pan-panel NMD-rule validation (stop_gained & frameshift P/LP in AD and AR)
    # Fit purity + log2_cn_z + cancer-FE background strictly on non-carrier tumors per gene, then predict residuals for every tumor
    ptc_df = c_rna[(c_rna["tier"] == "P/LP") & c_rna["moi"].isin(["AD", "AR"]) & c_rna["nmd_class"].isin(
        ["canonical_NMD", "start_proximal_escape", "terminal_50nt_escape", "single_exon_escape"]
    )].copy()
    ptc_df = ptc_df.sort_values(["nmd_class", "id"], kind="mergesort").drop_duplicates(["patient", "gene"])
    plp_pts_by_gene = c[c["tier"] == "P/LP"].groupby("gene")["patient"].apply(set).to_dict()
    e_pur_ca = e_purity.groupby(e_cancer).transform(lambda s: s.fillna(s.mean())).fillna(float(e_purity.mean()))
    resid_vals = []
    gene_resid_cache: dict[str, pd.Series] = {}
    for g in ptc_df["gene"].unique():
        if g not in e_int.columns or g not in e_cn_z:
            continue
        df_g = pd.DataFrame({"y": e_int[g], "pur": e_pur_ca, "cn": e_cn_z[g], "ca": e_cancer})
        m = df_g["y"].notna() & df_g["cn"].notna() & df_g["ca"].notna()
        noncar = m & ~df_g.index.isin(plp_pts_by_gene.get(g, set()))
        if noncar.sum() >= 30:
            X_all = pd.concat(
                [df_g.loc[m, ["pur", "cn"]], pd.get_dummies(df_g.loc[m, "ca"], prefix="ca", drop_first=True, dtype=float)],
                axis=1,
            )
            X_all = sm.add_constant(X_all, has_constant="add")
            nc_idx = df_g.index[noncar]
            fit_bg = sm.OLS(df_g.loc[nc_idx, "y"], X_all.loc[nc_idx]).fit()
            gene_resid_cache[g] = df_g.loc[m, "y"] - fit_bg.predict(X_all)
    for p, g in zip(ptc_df["patient"], ptc_df["gene"]):
        s = gene_resid_cache.get(g)
        resid_vals.append(float(s.at[p]) if (s is not None and p in s.index) else np.nan)
    ptc_df["cn_resid_int"] = resid_vals

    nmd_rows = []
    nmd_tests = {}
    for moi in ("AD", "AR"):
        sub = ptc_df[ptc_df["moi"] == moi]
        for cls in ("canonical_NMD", "start_proximal_escape", "terminal_50nt_escape", "single_exon_escape"):
            g = sub[sub["nmd_class"] == cls]
            if not len(g):
                continue
            bq = int((g["rna_pct"] <= 0.25).sum())
            nmd_rows.append(
                {
                    "moi": moi,
                    "nmd_class": cls,
                    "n": len(g),
                    "mean_z": float(g["rna_z"].mean()),
                    "median_z": float(g["rna_z"].median()),
                    "mean_int": float(g["rna_int"].mean()),
                    "mean_cn_resid_int": float(g["cn_resid_int"].mean()) if g["cn_resid_int"].notna().any() else np.nan,
                    "median_pct": float(g["rna_pct"].median()),
                    "bottom_quartile": bq / len(g),
                    "p_bottom_quartile_binom": float(stats.binomtest(bq, len(g), 0.25, alternative="greater").pvalue),
                    "loh_rate": float(g["loh"].dropna().mean()) if g["loh"].notna().any() else np.nan,
                }
            )
        esc = sub[sub["nmd_class"] != "canonical_NMD"]
        can = sub[sub["nmd_class"] == "canonical_NMD"]
        _, p_z = stats.ttest_ind(esc["rna_z"], can["rna_z"], equal_var=False)
        _, p_mwu = stats.mannwhitneyu(esc["rna_z"], can["rna_z"], alternative="two-sided")
        _, p_cn = stats.ttest_ind(esc["cn_resid_int"].dropna(), can["cn_resid_int"].dropna(), equal_var=False)
        nmd_tests[moi] = {
            "n_escape": int(len(esc)),
            "n_canonical": int(len(can)),
            "escape_mean_z": float(esc["rna_z"].mean()),
            "canonical_mean_z": float(can["rna_z"].mean()),
            "diff_z": float(esc["rna_z"].mean() - can["rna_z"].mean()),
            "welch_p_z": float(p_z),
            "mwu_p_z": float(p_mwu),
            "escape_mean_cn_resid_int": float(esc["cn_resid_int"].mean()),
            "canonical_mean_cn_resid_int": float(can["cn_resid_int"].mean()),
            "diff_cn_resid_int": float(esc["cn_resid_int"].mean() - can["cn_resid_int"].mean()),
            "welch_p_cn_resid_int": float(p_cn),
        }
    nmd_out = pd.DataFrame(nmd_rows)
    nmd_out.to_csv(RESULTS / f"A5b_nmd_validation_{args.tag}.tsv", sep="\t", index=False)

    # Within-gene BRCA1 NMD escape test
    b1_ptc = ptc_df[(ptc_df["gene"] == "BRCA1")]
    b1_esc = b1_ptc[b1_ptc["nmd_class"] != "canonical_NMD"]
    b1_can = b1_ptc[b1_ptc["nmd_class"] == "canonical_NMD"]
    _, p_b1_nmd = stats.ttest_ind(b1_esc["rna_z"], b1_can["rna_z"], equal_var=False)
    _, p_b1_mwu = stats.mannwhitneyu(b1_esc["rna_z"], b1_can["rna_z"], alternative="two-sided")
    nmd_tests["BRCA1_within_gene"] = {
        "n_escape": int(len(b1_esc)),
        "n_canonical": int(len(b1_can)),
        "escape_mean_z": float(b1_esc["rna_z"].mean()),
        "canonical_mean_z": float(b1_can["rna_z"].mean()),
        "escape_loh_rate": float(b1_esc["loh"].dropna().mean()),
        "canonical_loh_rate": float(b1_can["loh"].dropna().mean()),
        "welch_p_z": float(p_b1_nmd),
        "mwu_p_z": float(p_b1_mwu),
    }

    # 4. Variant-level RNA expression (>= min_carriers RNA carriers; pooled multi-allelic sites)
    var_tables = []
    for scope, mask in (
        ("AD_PLP", (c_rna["moi"] == "AD") & (c_rna["tier"] == "P/LP")),
        ("AR_PLP", (c_rna["moi"] == "AR") & (c_rna["tier"] == "P/LP")),
        ("AD_VUS", (c_rna["moi"] == "AD") & c_rna["tier"].isin(["VUS", "VUS_PRI"])),
    ):
        sub_v = c_rna[mask].drop_duplicates(["patient", "unit_key"])
        v_rows = []
        for ukey, g in sub_v.groupby("unit_key"):
            if len(g) < args.min_carriers:
                continue
            r = g.iloc[0]
            gene = r["gene"]
            if gene not in e_int.columns:
                continue
            cancers = set(g["cancer"])
            idx = expr.index[e_cancer.isin(cancers)]
            fit = _fit_carrier_models(
                e_int.loc[idx, gene],
                e_z.loc[idx, gene],
                set(g["patient"]),
                e_purity,
                cancer=e_cancer,
                cn_z=e_cn_z.get(gene),
                loh=e_loh.get(gene),
                min_carriers=args.min_carriers,
                fit_loh_split=False,
            )
            if fit is None:
                continue
            is_multi = str(ukey).startswith("SITE|")
            ca_counts = g["cancer"].value_counts()
            top_ca = f"{ca_counts.index[0]} ({int(ca_counts.iloc[0])})" if int(ca_counts.iloc[0]) >= 3 else ""
            hgvsc_disp = str(r["hgvsc_short"]) + (" [multi-allelic]" if is_multi else "")
            hgvsp_disp = str(r["hgvsp_one_letter"])
            v_rows.append(
                {
                    "scope": scope,
                    "moi": r["moi"],
                    "tier": r["tier"],
                    "gene": gene,
                    "mechanism": r["mechanism"],
                    "unit_key": ukey,
                    "allele_status": "multiallelic_site_pooled" if is_multi else "biallelic",
                    "hgvsc": hgvsc_disp,
                    "hgvsp_one_letter": hgvsp_disp,
                    "consequence": str(r["consequence"]).split("&")[0],
                    "nmd_class": r["nmd_class"],
                    "revel": r["revel"],
                    "spliceai_max": r["spliceai_max"],
                    "n_cancers": int(ca_counts.size),
                    "top_cancer_ge3": top_ca,
                    "n_loh": int(g["loh"].fillna(False).sum()),
                    "median_pct": float(g["rna_pct"].median()),
                    "mean_z": float(g["rna_z"].mean()),
                    **redact_variant_fit_n(fit, int(ca_counts.size), top_ca),
                }
            )
        if v_rows:
            vdf = pd.DataFrame(v_rows).sort_values("p_int")
            vdf["fdr_int"] = bh_fdr(vdf["p_int"].to_numpy())
            vdf["fdr_cn_int"] = bh_fdr(vdf["p_cn_int"].to_numpy())
            vdf["fdr_z_raw"] = bh_fdr(vdf["p_z_raw"].to_numpy())
            var_tables.append(vdf)
    var_out = pd.concat(var_tables, ignore_index=True) if var_tables else pd.DataFrame()
    var_out.to_csv(RESULTS / f"A5b_variant_expression_{args.tag}.tsv", sep="\t", index=False)

    # SpliceAI VUS dose-response across all AD primary genes
    vus_ad = c_rna[(c_rna["moi"] == "AD") & c_rna["tier"].isin(["VUS", "VUS_PRI"])].drop_duplicates(["patient", "id"])
    spliceai_dr = {}
    for label, lo, hi in (("lt0.1", -1.0, 0.1), ("ge0.2", 0.2, 2.0), ("ge0.5", 0.5, 2.0), ("ge0.8", 0.8, 2.0)):
        s = vus_ad[vus_ad["spliceai_max"].notna() & (vus_ad["spliceai_max"] >= lo) & (vus_ad["spliceai_max"] < hi)]
        bq = int((s["rna_pct"] <= 0.25).sum())
        spliceai_dr[label] = {
            "n": int(len(s)),
            "mean_z": float(s["rna_z"].mean()) if len(s) else np.nan,
            "median_pct": float(s["rna_pct"].median()) if len(s) else np.nan,
            "bottom_quartile": bq / len(s) if len(s) else np.nan,
            "p_bottom_quartile_binom": float(stats.binomtest(bq, len(s), 0.25, alternative="greater").pvalue) if len(s) else np.nan,
        }

    # NBN c.657_661del CN-adjusted expression in amplified-LOH vs no-LOH tumors
    nbn_657_rna = c_rna[(c_rna["gene"] == "NBN") & (c_rna["tier"] == "P/LP") & (c_rna["hgvsc_short"] == "c.657_661del")]
    nbn_amp = nbn_657_rna[nbn_657_rna["abs_loh_type"] == "amplified"]
    nbn_loh = nbn_657_rna[nbn_657_rna["loh"] == True]  # noqa: E712
    nbn_noloh = nbn_657_rna[nbn_657_rna["loh"] == False]  # noqa: E712
    # Non-carrier NBN RNA z at the exact NBN c.657_661del GRCh37 locus for amplified LOH
    nbn_chrom = str(nbn_657_rna["chrom37"].iloc[0])
    nbn_pos = int(nbn_657_rna["pos37"].iloc[0])
    nbn_st_all = locus_states_for_patients(seg, nbn_chrom, nbn_pos, expr.index)
    nbn_plp_pts = set(c[(c["gene"] == "NBN") & (c["tier"] == "P/LP")]["patient"])
    nc_amp_mask = (~expr.index.isin(nbn_plp_pts)) & (nbn_st_all["loh_type"] == "amplified")
    nbn_expr_proof = {
        "n_rna": int(len(nbn_657_rna)),
        "n_loh_rna": int(len(nbn_loh)),
        "n_amp_loh_rna": int(len(nbn_amp)),
        "mean_z_all": float(nbn_657_rna["rna_z"].mean()),
        "mean_z_loh": float(nbn_loh["rna_z"].mean()),
        "mean_z_amp_loh": float(nbn_amp["rna_z"].mean()),
        "max_z_amp_loh": float(nbn_amp["rna_z"].max()),
        "min_z_amp_loh": float(nbn_amp["rna_z"].min()),
        "mean_z_noloh": float(nbn_noloh["rna_z"].mean()),
        "noncarrier_amp_loh_n": int(nc_amp_mask.sum()),
        "noncarrier_amp_loh_mean_z": float(e_z.loc[nc_amp_mask, "NBN"].mean()),
    }

    # 5. RPPA protein expression: gene level (cis + MutS-alpha trans) and variant level (>= min_carriers)
    c_rppa = c[c["patient"].isin(rppa.index)].copy()
    rppa_gene_rows = []
    plp_r = c_rppa[(c_rppa["tier"] == "P/LP") & (c_rppa["moi"] == "AD")].copy()
    for gene, ab_list in GENE_TO_RPPA.items():
        if gene not in panel.index or not panel.at[gene, "primary"]:
            continue
        for ab in ab_list:
            if ab not in r_int.columns:
                continue
            for cls_name, mask in (
                ("all", plp_r["gene"] == gene),
                ("truncating", (plp_r["gene"] == gene) & plp_r["is_trunc"]),
                ("missense", (plp_r["gene"] == gene) & plp_r["is_mis"]),
            ):
                g = plp_r[mask].sort_values("is_trunc", ascending=False).drop_duplicates("patient")
                if len(g) < 2:
                    continue
                idx = rppa.index[r_cancer.isin(set(g["cancer"]))]
                fit = _fit_carrier_models(
                    r_int.loc[idx, ab],
                    r_z.loc[idx, ab],
                    set(g["patient"]),
                    r_purity,
                    cancer=r_cancer,
                    cn_z=r_cn_z.get(gene),
                    loh=r_loh.get(gene),
                    min_carriers=2,
                    fit_loh_split=False,
                )
                if fit is None:
                    continue
                pts = [p for p in g["patient"] if pd.notna(r_pct.at[p, ab])]
                rppa_gene_rows.append(
                    {
                        "relation": "cis",
                        "gene": gene,
                        "antibody": ab,
                        "is_primary_ab": ab == PRIMARY_RPPA_AB[gene],
                        "consequence_class": cls_name,
                        "mechanism": panel.at[gene, "mechanism"],
                        "median_pct": float(np.median([r_pct.at[p, ab] for p in pts])) if pts else np.nan,
                        **fit,
                    }
                )
    # Trans-heterodimer MutS-alpha checks (MSH2 -> MSH6 protein and MSH6 -> MSH2 protein)
    for gene, ab in (("MSH2", "MSH6"), ("MSH6", "MSH2")):
        g = plp_r[plp_r["gene"] == gene].drop_duplicates("patient")
        idx = rppa.index[r_cancer.isin(set(g["cancer"]))]
        fit = _fit_carrier_models(
            r_int.loc[idx, ab], r_z.loc[idx, ab], set(g["patient"]), r_purity, cancer=r_cancer, cn_z=r_cn_z.get(ab), min_carriers=2
        )
        if fit is not None:
            pts = [p for p in g["patient"] if pd.notna(r_pct.at[p, ab])]
            rppa_gene_rows.append(
                {
                    "relation": "trans_heterodimer",
                    "gene": gene,
                    "antibody": ab,
                    "is_primary_ab": False,
                    "consequence_class": "all",
                    "mechanism": panel.at[gene, "mechanism"],
                    "median_pct": float(np.median([r_pct.at[p, ab] for p in pts])) if pts else np.nan,
                    **fit,
                }
            )
    rppa_gene_df = pd.DataFrame(rppa_gene_rows)
    if len(rppa_gene_df):
        rppa_gene_df["fdr_int"] = np.nan
        rppa_gene_df["fdr_cn_int"] = np.nan
        for (rel, _cls_name), idx_grp in rppa_gene_df.groupby(["relation", "consequence_class"]).groups.items():
            if rel != "cis":
                continue
            sub_idx = [i for i in idx_grp if rppa_gene_df.at[i, "is_primary_ab"] and rppa_gene_df.at[i, "carriers"] >= args.min_carriers]
            if sub_idx:
                rppa_gene_df.loc[sub_idx, "fdr_int"] = bh_fdr(rppa_gene_df.loc[sub_idx, "p_int"].to_numpy())
                rppa_gene_df.loc[sub_idx, "fdr_cn_int"] = bh_fdr(rppa_gene_df.loc[sub_idx, "p_cn_int"].to_numpy())
        rppa_gene_df = rppa_gene_df.sort_values("p_int")
    rppa_gene_df.to_csv(RESULTS / f"A5b_rppa_gene_{args.tag}.tsv", sep="\t", index=False)

    # Variant-level RPPA (>= min_carriers assayed carriers, primary antibody per gene)
    mave_path = TABLES / "A16_matched_variants.tsv"
    if not mave_path.exists():
        raise FileNotFoundError(f"{mave_path.name} is missing: run analysis/A16_functional_validation.py before A5b")
    mv = pd.read_csv(mave_path, sep="\t").drop_duplicates("id").set_index("id")
    mave_map = mv[["damage_z", "damaging"]].to_dict(orient="index")

    rppa_var_tables = []
    for scope, tier_list in (("AD_PLP", ["P/LP"]), ("AD_VUS_PRI", ["VUS_PRI"]), ("AD_VUS_ALL", ["VUS", "VUS_PRI"])):
        sub_rv = c_rppa[(c_rppa["moi"] == "AD") & c_rppa["tier"].isin(tier_list) & c_rppa["gene"].isin(PRIMARY_RPPA_AB)].drop_duplicates(
            ["patient", "unit_key"]
        )
        rv_rows = []
        for ukey, g in sub_rv.groupby("unit_key"):
            r = g.iloc[0]
            gene = r["gene"]
            ab = PRIMARY_RPPA_AB[gene]
            if ab not in r_int.columns:
                continue
            g_ok = g[r_int.loc[g["patient"], ab].notna().to_numpy()]
            if len(g_ok) < args.min_carriers:
                continue
            idx = rppa.index[r_cancer.isin(set(g_ok["cancer"]))]
            fit = _fit_carrier_models(
                r_int.loc[idx, ab],
                r_z.loc[idx, ab],
                set(g_ok["patient"]),
                r_purity,
                cancer=r_cancer,
                cn_z=r_cn_z.get(gene),
                min_carriers=args.min_carriers,
            )
            if fit is None:
                continue
            is_multi = str(ukey).startswith("SITE|")
            ca_counts = g_ok["cancer"].value_counts()
            top_ca = f"{ca_counts.index[0]} ({int(ca_counts.iloc[0])})" if int(ca_counts.iloc[0]) >= 3 else ""
            mv_info = mave_map.get(r["id"], {})
            rv_rows.append(
                {
                    "scope": scope,
                    "tier": r["tier"],
                    "gene": gene,
                    "antibody": ab,
                    "unit_key": ukey,
                    "hgvsc": str(r["hgvsc_short"]) + (" [multi-allelic]" if is_multi else ""),
                    "hgvsp_one_letter": str(r["hgvsp_one_letter"]),
                    "consequence": str(r["consequence"]).split("&")[0],
                    "revel": r["revel"],
                    "n_cancers": int(ca_counts.size),
                    "top_cancer_ge3": top_ca,
                    "n_loh": int(g_ok["loh"].fillna(False).sum()),
                    "median_pct": float(np.median([r_pct.at[p, ab] for p in g_ok["patient"]])),
                    "mavedb_damage_z": mv_info.get("damage_z", np.nan),
                    **redact_variant_fit_n(fit, int(ca_counts.size), top_ca),
                }
            )
        if rv_rows:
            rvdf = pd.DataFrame(rv_rows).sort_values("p_int")
            rvdf["fdr_int"] = bh_fdr(rvdf["p_int"].to_numpy())
            rvdf["fdr_cn_int"] = bh_fdr(rvdf["p_cn_int"].to_numpy())
            rppa_var_tables.append(rvdf)
    rppa_var_out = pd.concat(rppa_var_tables, ignore_index=True) if rppa_var_tables else pd.DataFrame()
    rppa_var_out.to_csv(RESULTS / f"A5b_rppa_variant_{args.tag}.tsv", sep="\t", index=False)

    # Summary JSON
    ad_all = gene_out[(gene_out["moi"] == "AD") & (gene_out["consequence_class"] == "all")]
    ad_tr = gene_out[(gene_out["moi"] == "AD") & (gene_out["consequence_class"] == "truncating")]
    ad_mis = gene_out[(gene_out["moi"] == "AD") & (gene_out["consequence_class"] == "missense")]
    ar_all = gene_out[(gene_out["moi"] == "AR") & (gene_out["consequence_class"] == "all")]
    ad_vp = var_out[var_out["scope"] == "AD_PLP"]
    ar_vp = var_out[var_out["scope"] == "AR_PLP"]
    ad_vv = var_out[var_out["scope"] == "AD_VUS"]
    rppa_cis_all = rppa_gene_df[(rppa_gene_df["relation"] == "cis") & rppa_gene_df["is_primary_ab"] & (rppa_gene_df["consequence_class"] == "all") & (rppa_gene_df["carriers"] >= args.min_carriers)]
    rppa_trans = rppa_gene_df[rppa_gene_df["relation"] == "trans_heterodimer"].set_index("gene")

    summary = {
        "min_carriers": args.min_carriers,
        "counts": {
            "ad_genes_all_tested": int(len(ad_all)),
            "ad_genes_all_fdr_int_05": int((ad_all["fdr_int"] < 0.05).sum()),
            "ad_genes_all_fdr_cn_05": int((ad_all["fdr_cn_int"] < 0.05).sum()),
            "ad_genes_trunc_tested": int(len(ad_tr)),
            "ad_genes_trunc_fdr_cn_05": int((ad_tr["fdr_cn_int"] < 0.05).sum()),
            "ad_genes_mis_tested": int(len(ad_mis)),
            "ad_genes_mis_fdr_cn_05": int((ad_mis["fdr_cn_int"] < 0.05).sum()),
            "ar_genes_all_tested": int(len(ar_all)),
            "ar_genes_all_fdr_cn_05": int((ar_all["fdr_cn_int"] < 0.05).sum()),
            "gene_cancer_tested": int(len(gc_out)),
            "gene_cancer_fdr_int_05": int((gc_out["fdr_int"] < 0.05).sum()),
            "gene_cancer_fdr_cn_05": int((gc_out["fdr_cn_int"] < 0.05).sum()),
            "ad_plp_variants_tested": int(len(ad_vp)),
            "ad_plp_variants_fdr_int_05": int((ad_vp["fdr_int"] < 0.05).sum()),
            "ad_plp_variants_fdr_cn_05": int((ad_vp["fdr_cn_int"] < 0.05).sum()),
            "ar_plp_variants_tested": int(len(ar_vp)),
            "ar_plp_variants_fdr_int_05": int((ar_vp["fdr_int"] < 0.05).sum()),
            "ad_vus_variants_tested": int(len(ad_vv)),
            "ad_vus_variants_fdr_int_05": int((ad_vv["fdr_int"] < 0.05).sum()),
            "rppa_panel_genes_covered": int(len(GENE_TO_RPPA)),
            "nmd_transcripts_loaded": int(len(nmd_rules)),
            "rppa_genes_tested_ge3": int(len(rppa_cis_all)),
            "rppa_genes_fdr_int_05": int((rppa_cis_all["fdr_int"] < 0.05).sum()),
            "rppa_vus_pri_tested": int(len(rppa_var_out[rppa_var_out["scope"] == "AD_VUS_PRI"])) if len(rppa_var_out) else 0,
            "rppa_vus_pri_fdr_int_05": int((rppa_var_out.loc[rppa_var_out["scope"] == "AD_VUS_PRI", "fdr_int"] < 0.05).sum()) if len(rppa_var_out) else 0,
            "rppa_vus_all_tested": int(len(rppa_var_out[rppa_var_out["scope"] == "AD_VUS_ALL"])) if len(rppa_var_out) else 0,
        },
        "nmd_validation": nmd_tests,
        "spliceai_vus_dose_response": spliceai_dr,
        "nbn_c657_661del_expression": nbn_expr_proof,
        "rppa_trans_muts_alpha": {
            g: {
                "antibody": rppa_trans.at[g, "antibody"],
                "carriers": int(rppa_trans.at[g, "carriers"]),
                "beta_int": float(rppa_trans.at[g, "beta_int"]),
                "beta_z_raw": float(rppa_trans.at[g, "beta_z_raw"]),
                "p_int": float(rppa_trans.at[g, "p_int"]),
                "p_z_raw": float(rppa_trans.at[g, "p_z_raw"]),
            }
            for g in rppa_trans.index
        },
    }
    write_json(RESULTS / f"A5b_summary_{args.tag}.json", summary)

    print("=== A5b Summary Counts ===")
    print(json.dumps(summary["counts"], indent=2))
    print("\n=== A5b Gene-by-cancer top 20 (rank-INT + CN-adjusted) ===")
    print(gc_out.head(20)[["gene", "cancer", "mechanism", "carriers", "n_loh", "median_pct", "beta_int", "fdr_int", "beta_cn_int", "fdr_cn_int"]].round(4).to_string(index=False))
    print("\n=== A5b AD P/LP variants top 15 ===")
    print(ad_vp.head(15)[["gene", "hgvsc", "hgvsp_one_letter", "nmd_class", "carriers", "n_loh", "median_pct", "beta_int", "fdr_int", "beta_cn_int", "fdr_cn_int"]].round(4).to_string(index=False))
    print("\n=== A5b NMD validation ===")
    print(nmd_out.round(4).to_string(index=False))
    print("\n=== A5b RPPA gene-level (top 14) ===")
    print(rppa_gene_df.head(14)[["relation", "gene", "antibody", "consequence_class", "carriers", "median_pct", "beta_int", "p_int", "fdr_int", "beta_cn_int"]].round(4).to_string(index=False))
    print("\n=== A5b RPPA variant-level (AD_PLP & AD_VUS_PRI) ===")
    print(rppa_var_out[rppa_var_out["scope"].isin(["AD_PLP", "AD_VUS_PRI"])].head(15)[["scope", "gene", "hgvsc", "hgvsp_one_letter", "revel", "carriers", "n_loh", "beta_int", "p_int", "fdr_int", "mavedb_damage_z"]].round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
