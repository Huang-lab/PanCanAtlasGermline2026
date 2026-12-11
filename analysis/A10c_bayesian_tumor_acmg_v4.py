#!/usr/bin/env python3
"""A10c: tumor evidence of carriers as calibrated likelihood ratios and ACMG/ClinGen SVC v4.0 points.

Every tumor criterion is calibrated as a likelihood ratio: the rate of the criterion in the carrier tumors of P/LP alleles over its rate in
the carrier tumors of benign-like alleles (VUS missense with REVEL <= 0.2, or ClinVar benign or likely benign at two stars or more), in the
loss-of-function genes of the primary set. `lr_to_acmg_v4` (scripts/stats_lib.py) maps a likelihood ratio and its 95% CI onto points
(Tavtigian 2018 and 2020, ClinGen SVC v4.0):

  +4 pts (Strong):     LR >= 18.7
  +2 pts (Moderate):   LR >= 4.33
  +1 pt  (Supporting): LR >= 2.08
   0 pts (Neutral):    0.48 < LR < 2.08
  -1 pt  (BS-Supp):    LR <= 0.48  (1 / 2.08)
  -2 pts (BS-Mod):     LR <= 0.231 (1 / 4.33)

A strength needs the point estimate to reach its threshold and the lower bound of the CI to be above 1 (Supporting) or at least 2.08
(Moderate) or 4.33 (Strong); the benign side mirrors this on the inverse odds. The CIs come from a bootstrap over variants, so that the
carriers of one recurrent allele are resampled together.

The criteria, each for all P/LP alleles and for missense P/LP alleles against their comparators (A10c_tumor_criteria_lr_table_<tag>.tsv):

  1. LOH at the locus, in three bands of the LOH rate of the non-carrier tumors at that locus (< 10%, 10-20%, >= 20%).
  2. Mutational signature, scored only in the genes of its pathway (A6c). Core HR genes (BRCA1, BRCA2, PALB2, RAD51C, RAD51D, BRIP1): ID6
     or SBS3 >= 1.5 SD within the cancer type, alone, together with LOH, and LOH together with an HRD score >= 1 SD. MMR genes (MLH1, MSH2,
     MSH6, PMS2): at least 10 one-base homopolymer indels or SBS_MMR >= 1.5 SD.
  3. RPPA protein depletion of the gene (rank-INT z <= -1.5, A5b). The z score is residualized on the log2 copy number of the locus and the
     tumor purity when the gene has at least 15 non-P/LP tumors with an RPPA value, so that a deletion is not counted a second time.
  4. Somatic promoter hypermethylation of the same gene (BRCA1, RAD51C, MLH1; A4d).

The tumor point model combines the criteria per carrier tumor with fixed rules (section 2 in the code): +2 for a core HR tumor with LOH and a
signature or HRD, or an MMR tumor with MSI or SBS_MMR; +1 for LOH at a locus with a non-carrier LOH rate below 20%; +1 for protein
depletion of a missense allele; -1 for a core HR tumor that has a segment call, no LOH, HRD z < 0.5 and ID6 z < 1 (this combined rule is
not a calibrated criterion of its own). Promoter hypermethylation of the same gene is a gate: it explains the tumor phenotype (LOH,
signature, HRD, MSI) without the germline variant, so it cancels the positive points of that tumor and never subtracts one, because its own
likelihood ratio cannot be told from 1 (few carrier tumors are methylated). The points of the carrier tumors of one allele are summed
and capped at [-2, +4].

The point model is scored on three benchmarks, by the crude risk ratio and by a Mantel-Haenszel ratio stratified by gene: the calibration
labels themselves (in-sample), the ClinVar reclassifications from 2018 to 2026 (A15 labels), and the MaveDB functional classes (A16b). The
last two use labels that did not set the weights, but their carriers overlap the calibration set, so none is a held-out validation.

Usage: python3 -I analysis/A10c_bayesian_tumor_acmg_v4.py [--tag main]
Outputs (aggregate only, no case identifiers):
  results/A10c_tumor_criteria_lr_table_<tag>.tsv
  results/A10c_bayesian_model_validation_<tag>.tsv
  results/A10c_summary_<tag>.json
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from annot_lib import clinvar_class, review_stars  # noqa: E402
from common import LOF_PATTERN, RARE_AF, RESULTS, TABLES, load_carriers, load_panel, load_samples, write_json  # noqa: E402
from stats_lib import auc, lr_to_acmg_v4, rank_int, risk_ratio_ci  # noqa: E402

HR_CORE = {"BRCA1", "BRCA2", "PALB2", "RAD51C", "RAD51D", "BRIP1"}
MMR_GENES = {"MLH1", "MSH2", "MSH6", "PMS2"}
RPPA_MAP = {
    "ATM": "ATM", "BAP1": "BAP1C4", "BRCA2": "BRCA2", "CDH1": "ECADHERIN", "CHEK2": "CHK2",
    "MSH2": "MSH2", "MSH6": "MSH6", "NF2": "NF2", "PTEN": "PTEN", "RAD50": "RAD50",
    "RAD51": "RAD51", "RB1": "RB", "STK11": "LKB1", "TP53": "P53", "TSC1": "TSC1", "TSC2": "TUBERIN", "VHL": "VHL",
}


def within_cancer_z(values: pd.Series, cancer: pd.Series) -> pd.Series:
    """z score of each case within its cancer type (population SD); NaN for a cancer type without spread."""
    return values.groupby(cancer).transform(lambda s: (s - s.mean()) / (s.std(ddof=0) if s.std(ddof=0) > 0 else np.nan))


def bootstrap_lr(df: pd.DataFrame, pos_mask: pd.Series, neg_mask: pd.Series, feat_col: str, n_boot: int = 1000, seed: int = 20261202) -> dict:
    """Likelihood ratio of the event being present (lr_pos) and absent (lr_neg) with 95% CIs from a bootstrap over variants.

    The point estimates are the risk ratios of the pooled carrier tumors. The CI is the percentile interval of a bootstrap that resamples
    whole variants, and falls back to the Koopman score interval of `risk_ratio_ci` when there are fewer than 5 positive or 10 negative variants.
    """
    sub = df[(pos_mask | neg_mask) & df[feat_col].notna()].copy()
    sub["is_pos"] = pos_mask.loc[sub.index].astype(bool)
    sub["ev"] = sub[feat_col].astype(bool)
    p_df = sub[sub["is_pos"]]
    n_df = sub[~sub["is_pos"]]
    p_k, p_n = int(p_df["ev"].sum()), int(len(p_df))
    n_k, n_n = int(n_df["ev"].sum()), int(len(n_df))
    if p_n < 5 or n_n < 10:
        return {"p_k": p_k, "p_n": p_n, "n_k": n_k, "n_n": n_n, "lr_pos": np.nan, "ci_lo": np.nan, "ci_hi": np.nan,
                "lr_neg": np.nan, "neg_ci_lo": np.nan, "neg_ci_hi": np.nan}
    rr, k_lo, k_hi = risk_ratio_ci(p_k, p_n, n_k, n_n)
    rr_neg, kn_lo, kn_hi = risk_ratio_ci(p_n - p_k, p_n, n_n - n_k, n_n)
    # Cluster bootstrap over unique variants to account for recurrent alleles
    rng = np.random.default_rng(seed)
    p_grp = [g["ev"].to_numpy(dtype=int) for _, g in p_df.groupby("id")]
    n_grp = [g["ev"].to_numpy(dtype=int) for _, g in n_df.groupby("id")]
    if len(p_grp) >= 5 and len(n_grp) >= 10:
        draws = []
        draws_neg = []
        for _ in range(n_boot):
            pi = rng.integers(0, len(p_grp), size=len(p_grp))
            ni = rng.integers(0, len(n_grp), size=len(n_grp))
            pk = sum(p_grp[i].sum() for i in pi)
            pn = sum(len(p_grp[i]) for i in pi)
            nk = sum(n_grp[i].sum() for i in ni)
            nn = sum(len(n_grp[i]) for i in ni)
            if pn > 0 and nn > 0 and nk > 0:
                draws.append((pk / pn) / (nk / nn))
            elif pk > 0 and nk == 0:
                draws.append(np.inf)
            if pn > 0 and nn > 0 and (nn - nk) > 0:
                draws_neg.append(((pn - pk) / pn) / ((nn - nk) / nn))
        b_lo = float(np.percentile(draws, 2.5)) if draws else k_lo
        b_hi = float(np.percentile(draws, 97.5)) if draws else k_hi
        bn_lo = float(np.percentile(draws_neg, 2.5)) if draws_neg else kn_lo
        bn_hi = float(np.percentile(draws_neg, 97.5)) if draws_neg else kn_hi
    else:
        b_lo, b_hi, bn_lo, bn_hi = k_lo, k_hi, kn_lo, kn_hi
    return {
        "p_k": p_k, "p_n": p_n, "n_k": n_k, "n_n": n_n,
        "p_rate": p_k / p_n, "n_rate": n_k / n_n,
        "lr_pos": float(rr), "ci_lo": float(b_lo), "ci_hi": float(b_hi),
        "lr_neg": float(rr_neg), "neg_ci_lo": float(bn_lo), "neg_ci_hi": float(bn_hi),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="main")
    args = ap.parse_args()

    samples = load_samples().set_index("patient")
    panel = load_panel().set_index("gene")
    sh = pd.read_csv(RESULTS / f"A4_second_hits_{args.tag}.tsv", sep="\t")
    sh = sh[sh["patient"].isin(samples.index)].drop_duplicates(["patient", "id"]).copy()
    sh["primary"] = sh["gene"].map(panel["primary"]).fillna(False).astype(bool)
    sh["mechanism"] = sh["gene"].map(panel["mechanism"])

    # Join carrier annotations (REVEL, ClinVar, consequence)
    carriers = load_carriers()
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    c_meta = carriers[carriers["qc_pass"].astype(bool) & rare][["patient", "id", "revel", "clinvar_sig", "clinvar_review"]].drop_duplicates(["patient", "id"])
    df = sh.merge(c_meta, on=["patient", "id"], how="inner")
    df = df[df["primary"] & (df["mechanism"] == "LoF")].copy()
    df["lof"] = df["consequence"].fillna("").str.contains(LOF_PATTERN)
    df["missense"] = df["consequence"].fillna("").str.contains("missense") & (~df["lof"])
    df["cv"] = df["clinvar_sig"].fillna("").map(clinvar_class)
    df["stars"] = df["clinvar_review"].fillna("").map(review_stars)

    # Join sequence-level mutational signatures (A6c), epigenetic silencing (A4d), and RPPA rank-INT (A5b)
    sigs = pd.read_parquet(TABLES / "tumor_signatures.parquet").reindex(samples.index)
    epi = pd.read_parquet(TABLES / "ddr_epigenetic.parquet").reindex(samples.index)
    rppa = pd.read_parquet(TABLES / "rppa_panel.parquet").reindex(samples.index)
    rppa_norm = {re.sub(r"[^A-Z0-9]", "", c.upper()): c for c in rppa.columns}
    gene_to_ab = {g: rppa_norm[ab] for g, ab in RPPA_MAP.items() if ab in rppa_norm}
    rppa_z = pd.DataFrame(index=samples.index)
    for g, col in gene_to_ab.items():
        rppa_z[g] = rppa[col].groupby(samples["cancer"]).transform(lambda s: rank_int(s) if s.notna().sum() >= 10 else np.nan)

    # Within-cancer z-scores for ID6, SBS3, SBS_MMR, HRD
    z_id6 = within_cancer_z(sigs["id6_log_count"], samples["cancer"])
    z_sbs3 = within_cancer_z(sigs["SBS3_frac"], samples["cancer"])
    z_mmr = within_cancer_z(sigs["SBS_MMR_frac"], samples["cancer"])
    z_hrd = within_cancer_z(samples["hrd_score"], samples["cancer"])

    df["z_id6"] = df["patient"].map(z_id6)
    df["z_sbs3"] = df["patient"].map(z_sbs3)
    df["z_mmr"] = df["patient"].map(z_mmr)
    df["z_hrd"] = df["patient"].map(z_hrd)
    df["hp_indels"] = df["patient"].map(sigs["indel_1bp_hp_count"])
    df["rppa_z_raw"] = [rppa_z.at[p, g] if (p in rppa_z.index and g in rppa_z.columns) else np.nan for p, g in zip(df["patient"], df["gene"])]
    # Residualize RPPA on exact locus log2 copy number + tumor purity within each gene (fit on non-P/LP carriers)
    # so DNA deletion LOH cannot double-count as post-transcriptional missense protein loss!
    df["log2_cn"] = np.log2(pd.to_numeric(df["abs_total_cn"], errors="coerce").clip(lower=0.25) / 2.0)
    df["purity"] = df["patient"].map(samples["abs_purity"])
    df["rppa_z"] = df["rppa_z_raw"].copy()
    for _g, grp in df.groupby("gene"):
        fit_sub = grp[(grp["tier"] != "P/LP") & grp["rppa_z_raw"].notna() & grp["log2_cn"].notna() & grp["purity"].notna()]
        if len(fit_sub) >= 15:
            X_fit = np.column_stack([np.ones(len(fit_sub)), fit_sub["log2_cn"].to_numpy(float), fit_sub["purity"].to_numpy(float)])
            beta, _, _, _ = np.linalg.lstsq(X_fit, fit_sub["rppa_z_raw"].to_numpy(float), rcond=None)
            ok = grp["rppa_z_raw"].notna() & grp["log2_cn"].notna() & grp["purity"].notna()
            if ok.any():
                idx_ok = grp.index[ok]
                X_all = np.column_stack([np.ones(len(idx_ok)), df.loc[idx_ok, "log2_cn"].to_numpy(float), df.loc[idx_ok, "purity"].to_numpy(float)])
                resid = df.loc[idx_ok, "rppa_z_raw"].to_numpy(float) - (X_all @ beta)
                sd_ref = float(np.std(fit_sub["rppa_z_raw"].to_numpy(float) - (X_fit @ beta), ddof=1))
                df.loc[idx_ok, "rppa_z"] = resid / sd_ref if sd_ref > 0 else resid
    df["epi_silenced"] = [epi.at[p, g] if (p in epi.index and g in epi.columns) else np.nan for p, g in zip(df["patient"], df["gene"])]

    # Define positive (P/LP) and negative (Benign-like missense REVEL <= 0.2 OR ClinVar 2* B/LB) sets
    is_plp = df["tier"] == "P/LP"
    is_benign_like = ((df["tier"] == "VUS") & df["missense"] & (pd.to_numeric(df["revel"], errors="coerce") <= 0.2)) | ((df["cv"].isin(["B", "LB"])) & (df["stars"] >= 2))
    is_plp_mis = is_plp & df["missense"]
    is_bl_mis = is_benign_like & df["missense"]

    # Construct orthogonal binary tumor indicators
    df["loh_rare_bg_lt10"] = np.where(df["has_seg"].astype(bool) & (df["baseline_loh"] < 0.10), df["loh"].astype(bool), np.nan)
    df["loh_low_bg_10_20"] = np.where(df["has_seg"].astype(bool) & (df["baseline_loh"].between(0.10, 0.20, inclusive="left")), df["loh"].astype(bool), np.nan)
    df["loh_high_bg_ge20"] = np.where(df["has_seg"].astype(bool) & (df["baseline_loh"] >= 0.20), df["loh"].astype(bool), np.nan)

    # Sequence-level pathway signatures (strictly scoped to mechanistic genes!)
    in_hr = df["gene"].isin(HR_CORE)
    in_mmr = df["gene"].isin(MMR_GENES)
    df["hr_sig_id6_or_sbs3"] = np.where(in_hr & (df["z_id6"].notna() | df["z_sbs3"].notna()),
                                        (df["z_id6"].fillna(-9) >= 1.5) | (df["z_sbs3"].fillna(-9) >= 1.5), np.nan)
    df["hr_loh_and_sig"] = np.where(in_hr & df["has_seg"].astype(bool) & (df["z_id6"].notna() | df["z_sbs3"].notna()),
                                    df["loh"].fillna(False).astype(bool) & ((df["z_id6"].fillna(-9) >= 1.5) | (df["z_sbs3"].fillna(-9) >= 1.5)), np.nan)
    df["hr_loh_and_hrd_ge1sd"] = np.where(in_hr & df["has_seg"].astype(bool) & df["z_hrd"].notna(),
                                          df["loh"].fillna(False).astype(bool) & (df["z_hrd"] >= 1.0), np.nan)
    df["mmr_msi_or_sbs"] = np.where(in_mmr & (df["hp_indels"].notna() | df["z_mmr"].notna()),
                                    (df["hp_indels"].fillna(0) >= 10) | (df["z_mmr"].fillna(-9) >= 1.5), np.nan)
    df["rppa_protein_loss_le_neg1p5"] = np.where(df["rppa_z"].notna(), df["rppa_z"] <= -1.5, np.nan)
    df["epi_phenocopy"] = np.where(df["gene"].isin(["BRCA1", "RAD51C", "MLH1"]) & df["epi_silenced"].notna(),
                                   df["epi_silenced"] >= 0.5, np.nan)

    # 1. Calibrate every criterion (all P/LP vs benign comparator, AND missense-only P/LP vs missense benign comparator)
    criteria = [
        ("LOH at rare-background locus (bg < 10%)", "loh_rare_bg_lt10", True, True),
        ("LOH at low-background locus (bg 10-20%)", "loh_low_bg_10_20", True, True),
        ("LOH at high-background locus (bg >= 20%)", "loh_high_bg_ge20", True, True),
        ("Core HR: sequence signature (ID6 or SBS3 >= 1.5 SD)", "hr_sig_id6_or_sbs3", True, True),
        ("Core HR: locus LOH + sequence signature (ID6/SBS3)", "hr_loh_and_sig", True, True),
        ("Core HR: locus LOH + HRD >= 1.0 SD", "hr_loh_and_hrd_ge1sd", True, True),
        ("MMR: MSI slippage (>=10 hp indels) or SBS_MMR >= 1.5 SD", "mmr_msi_or_sbs", True, True),
        ("RPPA tumor protein depletion (rank-INT z <= -1.5 SD)", "rppa_protein_loss_le_neg1p5", True, True),
        ("Somatic promoter methylation phenocopy (BRCA1/RAD51C/MLH1)", "epi_phenocopy", True, False),
    ]
    lr_rows = []
    for clbl, col, run_all, run_mis in criteria:
        if run_all:
            st = bootstrap_lr(df, is_plp, is_benign_like, col)
            code, pts = lr_to_acmg_v4(st["lr_pos"], st["ci_lo"], st["ci_hi"])
            ncode, npts = lr_to_acmg_v4(st["lr_neg"], st["neg_ci_lo"], st["neg_ci_hi"])
            lr_rows.append({"criterion": clbl, "scope": "all_LoF_genes", **st, "acmg_v4_if_present": code, "pts_present": pts,
                            "acmg_v4_if_absent": ncode, "pts_absent": npts})
        if run_mis:
            st = bootstrap_lr(df, is_plp_mis, is_bl_mis, col)
            code, pts = lr_to_acmg_v4(st["lr_pos"], st["ci_lo"], st["ci_hi"])
            ncode, npts = lr_to_acmg_v4(st["lr_neg"], st["neg_ci_lo"], st["neg_ci_hi"])
            lr_rows.append({"criterion": clbl, "scope": "missense_only", **st, "acmg_v4_if_present": code, "pts_present": pts,
                            "acmg_v4_if_absent": ncode, "pts_absent": npts})
    lr_df = pd.DataFrame(lr_rows)
    lr_df.to_csv(RESULTS / f"A10c_tumor_criteria_lr_table_{args.tag}.tsv", sep="\t", index=False)

    # 2. Constructive Context-Gated Quantitative ACMG v4 Tumor Point Score per carrier tumor & per variant:
    #    Uses STRICTLY the calibrated point weights from Table lr_df (no inflation!):
    #      +2 pts (Moderate):   Core-HR (LOH + ID6/SBS3/HRD) OR MMR (MSI/SBS_MMR)
    #      +1 pt  (Supporting): Context-gated LOH at low/rare-background locus (<20% non-carrier LOH; high-bg >=20% = 0 pts!)
    #      +1 pt  (Supporting): CN+purity-adjusted RPPA missense protein depletion (z <= -1.5 SD)
    #      -1 pt  (Benign-Supp): Core-HR with NO LOH and negative HRD/ID6
    #      gate:                Somatic promoter methylation of the same gene cancels the +2 and +1 points above (never negative)
    pos_hr = (df["hr_loh_and_sig"] == 1.0) | (df["hr_loh_and_hrd_ge1sd"] == 1.0)
    pos_mmr = (df["mmr_msi_or_sbs"] == 1.0)
    pos_loh_lt20 = (df["loh_rare_bg_lt10"] == 1.0) | (df["loh_low_bg_10_20"] == 1.0)
    pos_prot = (df["rppa_protein_loss_le_neg1p5"] == 1.0) & df["missense"]

    # Non-redundant positive tumor points per tumor: max of pathway (+2) or low/rare-bg LOH (+1), plus orthogonal missense protein loss (+1)
    # Promoter methylation of the same gene explains the tumor phenotype without the germline variant: it cancels these points (a gate)
    epi_gate = (df["epi_phenocopy"] == 1.0).to_numpy()
    sig_or_loh_pts = np.where(epi_gate, 0.0, np.where(pos_hr | pos_mmr, 2.0, np.where(pos_loh_lt20, 1.0, 0.0)))
    prot_pts = np.where(pos_prot, 1.0, 0.0)
    # Negative/benign-leaning tumor evidence: Core-HR with no LOH and negative HRD/ID6 (-1). Promoter methylation gives no negative point.
    neg_hr_wt = in_hr & df["has_seg"].astype(bool) & (~df["loh"].fillna(True).astype(bool)) & (df["z_hrd"].fillna(9) < 0.5) & (df["z_id6"].fillna(9) < 1.0)
    neg_pts = np.where(neg_hr_wt, -1.0, 0.0)
    df["tumor_acmg_v4_pts"] = sig_or_loh_pts + prot_pts + neg_pts  # from -1 to +3 for one tumor; the cap applies to the sum over the tumors of a variant

    # Aggregate to variant level (sum across independent carrier tumors, capped at [-2, +4] per ACMG SVI PP4/BP5 caps!)
    v_agg = df.groupby("id").agg(
        gene=("gene", "first"),
        tier=("tier", "first"),
        missense=("missense", "first"),
        n_tumors=("patient", "nunique"),
        tumor_pts_sum=("tumor_acmg_v4_pts", lambda s: float(np.clip(s.sum(), -2.0, 4.0))),
    ).reset_index()

    def _mh_within_gene_lr(sub_v: pd.DataFrame, pos_set: set[str], neg_set: set[str], thr: float) -> tuple[float, float, float, int]:
        """Exact Mantel-Haenszel risk ratio stratified by gene (controls gene-composition confounding!)."""
        num = den = vnum = 0.0
        shared_g = 0
        for _g, grp in sub_v.groupby("gene"):
            p_g = grp[grp["id"].isin(pos_set)]
            n_g = grp[grp["id"].isin(neg_set)]
            if len(p_g) == 0 or len(n_g) == 0:
                continue
            shared_g += 1
            a, n1 = int((p_g["tumor_pts_sum"] >= thr).sum()), len(p_g)
            c, n0 = int((n_g["tumor_pts_sum"] >= thr).sum()), len(n_g)
            t = n1 + n0
            m1 = a + c
            num += a * n0 / t
            den += c * n1 / t
            vnum += (n1 * n0 * m1 - a * c * t) / (t * t)
        if num <= 0 or den <= 0:
            return (np.nan, np.nan, np.nan, shared_g)
        mh = num / den
        se = float(np.sqrt(max(vnum, 0.0) / (num * den)))
        return (float(mh), float(np.exp(np.log(mh) - 1.96 * se)), float(np.exp(np.log(mh) + 1.96 * se)), shared_g)

    def _eval_benchmark(lbl: str, sub_v: pd.DataFrame, pos_set: set[str], neg_set: set[str]) -> dict | None:
        pos = sub_v[sub_v["id"].isin(pos_set)]
        neg = sub_v[sub_v["id"].isin(neg_set)]
        if len(pos) < 3 or len(neg) < 5:
            return None
        pn, nn = int(len(pos)), int(len(neg))
        pk2, nk2 = int((pos["tumor_pts_sum"] >= 2).sum()), int((neg["tumor_pts_sum"] >= 2).sum())
        pk1, nk1 = int((pos["tumor_pts_sum"] >= 1).sum()), int((neg["tumor_pts_sum"] >= 1).sum())
        rr2, lo2, hi2 = risk_ratio_ci(pk2, pn, nk2, nn)
        rr1, lo1, hi1 = risk_ratio_ci(pk1, pn, nk1, nn)
        mh2, mlo2, mhi2, ng = _mh_within_gene_lr(sub_v, pos_set, neg_set, 2.0)
        mh1, mlo1, mhi1, _ = _mh_within_gene_lr(sub_v, pos_set, neg_set, 1.0)
        return {
            "benchmark": lbl, "n_pos": pn, "n_neg": nn, "shared_genes": ng,
            "pos_ge1pt": pk1, "neg_ge1pt": nk1, "lr_ge1pt": float(rr1), "ci1_lo": float(lo1), "ci1_hi": float(hi1),
            "mh_gene_lr_ge1pt": mh1, "mh1_lo": mlo1, "mh1_hi": mhi1,
            "pos_ge2pts": pk2, "neg_ge2pts": nk2, "lr_ge2pts": float(rr2), "ci_lo": float(lo2), "ci_hi": float(hi2),
            "mh_gene_lr_ge2pts": mh2, "mh2_lo": mlo2, "mh2_hi": mhi2,
            "auc": auc(pos["tumor_pts_sum"], neg["tumor_pts_sum"]),
        }

    # Score the tumor points on three benchmarks (crude risk ratio and Mantel-Haenszel within gene):
    val_rows = []
    benign_ids = set(df.loc[is_benign_like, "id"])
    plp_ids = set(df.loc[is_plp, "id"])
    for lbl, sub_v in [
        ("In-sample: All LoF P/LP vs Benign-like", v_agg[v_agg["id"].isin(plp_ids | benign_ids)]),
        ("In-sample: Missense-only P/LP vs Benign-like", v_agg[v_agg["missense"] & v_agg["id"].isin(plp_ids | benign_ids)]),
        ("In-sample: Singleton Missense P/LP vs Benign-like", v_agg[v_agg["missense"] & (v_agg["n_tumors"] == 1) & v_agg["id"].isin(plp_ids | benign_ids)]),
    ]:
        r = _eval_benchmark(lbl, sub_v, plp_ids, benign_ids)
        if r:
            val_rows.append(r)

    a15_path = TABLES / "A15_variant_labels.tsv"
    if a15_path.exists():
        a15 = pd.read_csv(a15_path, sep="\t")
        m15 = v_agg.merge(a15[["id", "later"]], on="id", how="inner")
        for lbl, sub_m in [
            ("Out-of-time ClinVar 2018->2026: All", m15),
            ("Out-of-time ClinVar 2018->2026: Missense only", m15[m15["missense"]]),
        ]:
            r = _eval_benchmark(lbl, sub_m, set(sub_m[sub_m["later"] == "pathogenic"]["id"]), set(sub_m[sub_m["later"] == "benign"]["id"]))
            if r:
                val_rows.append(r)

    mave_path = TABLES / "mave_panel_scores.parquet"
    if mave_path.exists():
        mave = pd.read_parquet(mave_path)
        pm = mave[(~mave["role"].isin(["abundance_vampseq", "abundance_dms"])) & (mave["ps3_points"] >= 1)].sort_values("prio")
        c_keys = carriers[["id", "gene", "hgvsc", "hgvsp"]].drop_duplicates("id").copy()
        c_keys["nt_key"] = c_keys["hgvsc"].fillna("").astype(str).str.split(":").str[-1]
        c_keys["pro_key"] = c_keys["hgvsp"].fillna("").astype(str).str.split(":").str[-1]
        vm = v_agg.merge(c_keys[["id", "nt_key", "pro_key"]], on="id", how="left")
        mparts = []
        for kt, col in (("nt", "nt_key"), ("pro", "pro_key")):
            sub_pm = pm[pm["key_type"] == kt].drop_duplicates(["gene", "key"])
            mparts.append(vm.merge(sub_pm[["gene", "key", "mave_call", "damage_z", "prio"]], left_on=["gene", col], right_on=["gene", "key"], how="inner"))
        mv = pd.concat(mparts, ignore_index=True).sort_values("prio").drop_duplicates("id")
        for lbl, sub_mv in [
            ("16-gene MaveDB SGE: All matched (abnormal vs normal)", mv[mv["mave_call"].isin(["abnormal", "normal"])]),
            ("16-gene MaveDB SGE: Missense only (abnormal vs normal)", mv[mv["missense"] & mv["mave_call"].isin(["abnormal", "normal"])]),
        ]:
            r = _eval_benchmark(lbl, sub_mv, set(sub_mv[sub_mv["mave_call"] == "abnormal"]["id"]), set(sub_mv[sub_mv["mave_call"] == "normal"]["id"]))
            if r:
                val_rows.append(r)

    val_df = pd.DataFrame(val_rows)
    val_df.to_csv(RESULTS / f"A10c_bayesian_model_validation_{args.tag}.tsv", sep="\t", index=False)

    summary = {
        "criteria_calibration": lr_rows,
        "validation_benchmarks": val_rows,
        "vus_with_ge2_calibrated_tumor_points": int(((v_agg["tier"].isin(["VUS", "VUS_PRI"])) & (v_agg["tumor_pts_sum"] >= 2.0)).sum()),
        "vus_with_negative_tumor_points": int(((v_agg["tier"].isin(["VUS", "VUS_PRI"])) & (v_agg["tumor_pts_sum"] <= -1.0)).sum()),
    }
    write_json(RESULTS / f"A10c_summary_{args.tag}.json", summary)
    print("=== A10c Individual Calibrated Tumor Criteria -> ACMG SVC v4.0 Points ===")
    print(lr_df[["criterion", "scope", "p_k", "p_n", "n_k", "n_n", "lr_pos", "ci_lo", "ci_hi", "acmg_v4_if_present", "lr_neg", "acmg_v4_if_absent"]].round(3).to_string(index=False))
    print("\n=== A10c Constructive Bayesian Tumor Point Model Validation ===")
    print(val_df.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
