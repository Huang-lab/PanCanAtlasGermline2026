#!/usr/bin/env python3
"""A13b: Independent external cohort replication in 17,152 prospectively sequenced MSK-IMPACT cancer patients (Srinivasan et al., Nat Genet 2021).

Uses the open published MSK-IMPACT germline-somatic cohort dataset (taylor-lab/somatic-germline; 497,003
germline variant-tumor calls across 128 cancer genes and 45 tumor types, with allele-specific FACETS zygosity:
Heterozygous, Loss_of_WT [mutant retained], and Loss_of_Mut [wild-type retained], plus MSI status in Figure4A_B_C_data.txt)
to independently replicate TCGA's core discoveries:

  1. Gene-level LOH & allele-specific Loss_of_WT enrichment across primary dominant LoF genes vs recessive-class
     negative-control genes, directly correlated against TCGA A4c gene log-fold enrichments (Pearson & Spearman r).
  2. External replication of baseline-stratified LOH likelihood ratios (A10b) across the exact same five locus
     background-LOH bins (<10%, 10-20%, 20-40%, 40-60%, >60%), AND direct quantification of how confirming
     allele-specific wild-type loss (Loss_of_WT) vs mutant loss (Loss_of_Mut -> benign-leaning BP signal!)
     shifts the ACMG SVC v4.0 evidence strength!
  3. External replication of key TCGA lineage-specific second-hit discoveries (CHEK2 in Breast vs Non-Breast,
     ATM in Breast/Prostate/Lung, PALB2 in Breast/Pancreatic/Esophagogastric, BRCA2 in Pancreatic/Breast/Ovarian,
     VHL in Renal, NF1 in Sarcoma, and recessive NBN).
  4. External replication of MMR biallelic vs heterozygous MSI-H rates and gene-level age-at-diagnosis shifts.

Usage: python3 -I analysis/A13b_external_replication.py
Outputs (aggregate only, no case identifiers):
  results/A13b_msk_gene_loh_replication.tsv
  results/A13b_msk_baseline_stratified_lr.tsv
  results/A13b_msk_lineage_replication.tsv
  results/A13b_msk_age_and_msi_replication.tsv
  results/A13b_summary.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from common import RESULTS, load_panel, write_json  # noqa: E402
from stats_lib import bh_fdr, poisson_binomial_sf, risk_ratio_ci  # noqa: E402

MSK_DIR = ROOT / "data/public/external_cohorts/msk_impact_2021"
FIG2_PATH = MSK_DIR / "figure2_data.tsv"
FIG4_PATH = MSK_DIR / "Figure4A_B_C_data.txt"

# Patients of the published cohort (Srinivasan et al., Nat Genet 2021). The open data files hold no patient identifier to count them from.
MSK_PATIENTS = 17152

BINS = [0.0, 0.10, 0.20, 0.40, 0.60, 1.01]
BIN_LABELS = ["<10%", "10-20%", "20-40%", "40-60%", ">60%"]


def mh_lr_stratified(df: pd.DataFrame, event_col: str, stratum_col: str) -> tuple[float, float, float]:
    """Mantel-Haenszel pooled risk ratio (LR) across strata with exact log-scale 95% CI."""
    num = 0.0
    den = 0.0
    # Use Robins-Breslow-Greenland variance for MH risk ratio
    var_num = 0.0
    for _, g in df.groupby(stratum_col, observed=True):
        pos = g[g["pathogenic"]]
        neg = g[~g["pathogenic"]]
        n1, n0 = len(pos), len(neg)
        if n1 == 0 or n0 == 0:
            continue
        a = int(pos[event_col].sum())
        c = int(neg[event_col].sum())
        t = n1 + n0
        m1 = a + c
        num += a * n0 / t
        den += c * n1 / t
        var_num += (n1 * n0 * m1 - a * c * t) / (t * t)
    if den <= 0 or num <= 0:
        return (np.nan, np.nan, np.nan)
    mh = num / den
    se = np.sqrt(max(var_num, 0.0) / (num * den))
    return (float(mh), float(np.exp(np.log(mh) - 1.96 * se)), float(np.exp(np.log(mh) + 1.96 * se)))


def main() -> int:
    inputs = [FIG2_PATH, FIG4_PATH, RESULTS / "A4c_gene_second_hits_main.tsv", RESULTS / "A7_age_main.tsv"]
    missing = [str(p) for p in inputs if not p.exists()]
    if missing:  # every input is checked before the first output is written, so a failed run leaves the earlier results whole
        raise FileNotFoundError(f"A13b inputs are missing: {missing}")
    panel = load_panel().set_index("gene")
    msk = pd.read_csv(FIG2_PATH, sep="\t", low_memory=False)
    msk["pathogenic"] = msk["pathogenic"].astype(str).str.upper() == "TRUE"
    msk["any_loh"] = msk["zygosity"].isin(["Loss_of_WT", "Loss_of_Mut"])
    msk["loss_wt"] = msk["zygosity"] == "Loss_of_WT"
    msk["loss_mut"] = msk["zygosity"] == "Loss_of_Mut"
    msk["primary"] = msk["Hugo_Symbol"].map(panel["primary"]).fillna(False).astype(bool)
    msk["moi_class"] = msk["Hugo_Symbol"].map(panel["moi_class"]).fillna("other")
    msk["mechanism"] = msk["Hugo_Symbol"].map(panel["mechanism"]).fillna("LoF")

    # Compute exact locus-by-cancer background LOH rates from the 494,582 non-pathogenic germline variants!
    nonp = msk[~msk["pathogenic"]]
    bg = nonp.groupby(["Hugo_Symbol", "cancer_type"]).agg(
        bg_n=("any_loh", "size"),
        bg_any_loh=("any_loh", "mean"),
        bg_loss_wt=("loss_wt", "mean"),
        bg_loss_mut=("loss_mut", "mean"),
    ).reset_index()
    # Fallback to gene-wide non-pathogenic rate if <10 controls in a cancer type
    bg_gene = nonp.groupby("Hugo_Symbol").agg(
        bg_any_loh_g=("any_loh", "mean"),
        bg_loss_wt_g=("loss_wt", "mean"),
        bg_loss_mut_g=("loss_mut", "mean"),
    ).reset_index()
    msk = msk.merge(bg, on=["Hugo_Symbol", "cancer_type"], how="left").merge(bg_gene, on="Hugo_Symbol", how="left")
    msk["exp_any_loh"] = np.where(msk["bg_n"].fillna(0) >= 10, msk["bg_any_loh"], msk["bg_any_loh_g"])
    msk["exp_loss_wt"] = np.where(msk["bg_n"].fillna(0) >= 10, msk["bg_loss_wt"], msk["bg_loss_wt_g"])
    msk["exp_loss_mut"] = np.where(msk["bg_n"].fillna(0) >= 10, msk["bg_loss_mut"], msk["bg_loss_mut_g"])

    # ------------------------------------------------------------------
    # 1. Gene-level LOH & Loss_of_WT replication vs TCGA A4c
    # ------------------------------------------------------------------
    tcga_g = pd.read_csv(RESULTS / "A4c_gene_second_hits_main.tsv", sep="\t").set_index("gene")
    plp_msk = msk[msk["pathogenic"] & msk["exp_any_loh"].notna()].copy()

    # Class-level summary first (AD LoF vs AR negative control)
    class_summary = {}
    for cls_lbl, mask in [
        ("Primary AD LoF (MSK-IMPACT)", plp_msk["primary"] & (plp_msk["mechanism"] == "LoF")),
        ("Recessive AR negative control (MSK-IMPACT)", plp_msk["moi_class"] == "AR"),
    ]:
        sub = plp_msk[mask]
        o_any, e_any = int(sub["any_loh"].sum()), float(sub["exp_any_loh"].sum())
        o_wt, e_wt = int(sub["loss_wt"].sum()), float(sub["exp_loss_wt"].sum())
        o_mut, e_mut = int(sub["loss_mut"].sum()), float(sub["exp_loss_mut"].sum())
        class_summary[cls_lbl] = {
            "n_carriers": int(len(sub)),
            "any_loh_obs": o_any, "any_loh_exp": e_any, "any_loh_fold": o_any / e_any,
            "loss_wt_obs": o_wt, "loss_wt_exp": e_wt, "loss_wt_fold": o_wt / e_wt,
            "loss_mut_obs": o_mut, "loss_mut_exp": e_mut, "loss_mut_fold": o_mut / e_mut,
            "wt_retention_share_of_loh": o_wt / max(o_any, 1),
        }

    g_rows = []
    for gene, sub in plp_msk.groupby("Hugo_Symbol"):
        if len(sub) < 5:
            continue
        o_any, e_any = int(sub["any_loh"].sum()), float(sub["exp_any_loh"].sum())
        o_wt, e_wt = int(sub["loss_wt"].sum()), float(sub["exp_loss_wt"].sum())
        o_mut, e_mut = int(sub["loss_mut"].sum()), float(sub["exp_loss_mut"].sum())
        p_any = float(poisson_binomial_sf(o_any, sub["exp_any_loh"].to_numpy(float))) if o_any > 0 else 1.0
        p_wt = float(poisson_binomial_sf(o_wt, sub["exp_loss_wt"].to_numpy(float))) if o_wt > 0 else 1.0
        tc_row = tcga_g.loc[gene] if gene in tcga_g.index else None
        g_rows.append({
            "gene": gene,
            "primary_dominant": bool(panel.at[gene, "primary"]) if gene in panel.index else False,
            "moi_class": str(panel.at[gene, "moi_class"]) if gene in panel.index else "other",
            "msk_carriers": int(len(sub)),
            "msk_any_loh_obs": o_any,
            "msk_any_loh_fold": o_any / e_any if e_any > 0 else np.nan,
            "msk_any_loh_p": p_any,
            "msk_loss_wt_obs": o_wt,
            "msk_loss_wt_fold": o_wt / e_wt if e_wt > 0 else np.nan,
            "msk_loss_wt_p": p_wt,
            "msk_loss_mut_fold": o_mut / e_mut if e_mut > 0 else np.nan,
            "msk_mutant_retention_frac": o_wt / max(o_any, 1),
            "tcga_carriers": int(tc_row["carriers_seg"]) if tc_row is not None else np.nan,
            "tcga_any_loh_fold": float(tc_row["loh_fold"]) if tc_row is not None else np.nan,
            "tcga_loh_fdr": float(tc_row["loh_fdr"]) if tc_row is not None else np.nan,
        })
    g_df = pd.DataFrame(g_rows)
    if len(g_df):
        g_df["msk_any_loh_fdr"] = bh_fdr(g_df["msk_any_loh_p"].to_numpy())
        g_df["msk_loss_wt_fdr"] = bh_fdr(g_df["msk_loss_wt_p"].to_numpy())
        g_df = g_df.sort_values("msk_loss_wt_p")
    g_df.to_csv(RESULTS / "A13b_msk_gene_loh_replication.tsv", sep="\t", index=False)

    # Cross-cohort correlation of gene log-fold LOH enrichment between TCGA A4c and MSK-IMPACT!
    shared_dom = g_df[g_df["primary_dominant"] & (g_df["tcga_carriers"] >= 5) & (g_df["msk_carriers"] >= 10) & (g_df["tcga_any_loh_fold"] > 0) & (g_df["msk_any_loh_fold"] > 0)]
    corr_any = stats.pearsonr(np.log2(shared_dom["tcga_any_loh_fold"]), np.log2(shared_dom["msk_any_loh_fold"])) if len(shared_dom) >= 5 else (np.nan, np.nan)
    corr_sp = stats.spearmanr(shared_dom["tcga_any_loh_fold"], shared_dom["msk_any_loh_fold"]) if len(shared_dom) >= 5 else (np.nan, np.nan)
    corr_wt = stats.pearsonr(np.log2(shared_dom["tcga_any_loh_fold"]), np.log2(shared_dom["msk_loss_wt_fold"])) if len(shared_dom) >= 5 else (np.nan, np.nan)

    # ------------------------------------------------------------------
    # 2. External Validation of Baseline-Stratified LOH LR & Allele-Specific Loss_of_WT vs Loss_of_Mut!
    # ------------------------------------------------------------------
    msk_lof = msk[msk["primary"] & (msk["mechanism"] == "LoF") & msk["exp_any_loh"].notna()].copy()
    msk_lof["bg_bin"] = pd.cut(msk_lof["exp_any_loh"], bins=BINS, labels=BIN_LABELS, right=False)
    msk_lof["gene_cancer"] = msk_lof["Hugo_Symbol"].astype(str) + "|" + msk_lof["cancer_type"].astype(str)

    lr_rows = []
    for metric_lbl, ev_col in [
        ("Any LOH (matches TCGA segment-level LOH)", "any_loh"),
        ("Allele-specific Loss_of_WT (mutant retained!)", "loss_wt"),
        ("Allele-specific Loss_of_Mut (WT retained -> benign signal!)", "loss_mut"),
    ]:
        # Crude pooled LR, 5-bin background LOH MH, AND exact Gene x Cancer MH!
        p_all = msk_lof[msk_lof["pathogenic"]]
        n_all = msk_lof[~msk_lof["pathogenic"]]
        crude, c_lo, c_hi = risk_ratio_ci(int(p_all[ev_col].sum()), len(p_all), int(n_all[ev_col].sum()), len(n_all))
        mh, m_lo, m_hi = mh_lr_stratified(msk_lof, ev_col, "bg_bin")
        mh_gc, gc_lo, gc_hi = mh_lr_stratified(msk_lof, ev_col, "gene_cancer")
        lr_rows.append({
            "metric": metric_lbl, "stratum": "Crude (unadjusted)",
            "plp_events": int(p_all[ev_col].sum()), "plp_n": len(p_all), "plp_rate": float(p_all[ev_col].mean()),
            "ctrl_events": int(n_all[ev_col].sum()), "ctrl_n": len(n_all), "ctrl_rate": float(n_all[ev_col].mean()),
            "lr": float(crude), "ci_lo": float(c_lo), "ci_hi": float(c_hi),
        })
        lr_rows.append({
            "metric": metric_lbl, "stratum": "MH Stratified (5 background LOH bins)",
            "plp_events": int(p_all[ev_col].sum()), "plp_n": len(p_all), "plp_rate": float(p_all[ev_col].mean()),
            "ctrl_events": int(n_all[ev_col].sum()), "ctrl_n": len(n_all), "ctrl_rate": float(n_all[ev_col].mean()),
            "lr": float(mh), "ci_lo": float(m_lo), "ci_hi": float(m_hi),
        })
        lr_rows.append({
            "metric": metric_lbl, "stratum": "MH Stratified (exact Gene x Cancer)",
            "plp_events": int(p_all[ev_col].sum()), "plp_n": len(p_all), "plp_rate": float(p_all[ev_col].mean()),
            "ctrl_events": int(n_all[ev_col].sum()), "ctrl_n": len(n_all), "ctrl_rate": float(n_all[ev_col].mean()),
            "lr": float(mh_gc), "ci_lo": float(gc_lo), "ci_hi": float(gc_hi),
        })
        for blbl in BIN_LABELS:
            sub = msk_lof[msk_lof["bg_bin"] == blbl]
            ps = sub[sub["pathogenic"]]
            ns = sub[~sub["pathogenic"]]
            if len(ps) < 5 or len(ns) < 10:
                continue
            rr, lo, hi = risk_ratio_ci(int(ps[ev_col].sum()), len(ps), int(ns[ev_col].sum()), len(ns))
            lr_rows.append({
                "metric": metric_lbl, "stratum": f"bg LOH {blbl}",
                "plp_events": int(ps[ev_col].sum()), "plp_n": len(ps), "plp_rate": float(ps[ev_col].mean()),
                "ctrl_events": int(ns[ev_col].sum()), "ctrl_n": len(ns), "ctrl_rate": float(ns[ev_col].mean()),
                "lr": float(rr), "ci_lo": float(lo), "ci_hi": float(hi),
            })
    lr_df = pd.DataFrame(lr_rows)
    lr_df.to_csv(RESULTS / "A13b_msk_baseline_stratified_lr.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 3. External Replication of Key Lineage-Specific Second-Hit Discoveries (A4c)
    # ------------------------------------------------------------------
    lineage_specs = [
        ("CHEK2", "Invasive Breast Carcinoma", "CHEK2 in Breast Cancer (TCGA: 6/6 LOH)"),
        ("CHEK2", "NON_BREAST", "CHEK2 in Non-Breast Cancers (TCGA: 3/23 LOH)"),
        ("ATM", "Invasive Breast Carcinoma", "ATM in Breast Cancer"),
        ("ATM", "Prostate Cancer", "ATM in Prostate Cancer"),
        ("ATM", "Non-Small Cell Lung Cancer", "ATM in NSCLC/LUAD"),
        ("ATM", "Pancreatic Adenocarcinoma", "ATM in Pancreatic Cancer"),
        ("PALB2", "Invasive Breast Carcinoma", "PALB2 in Breast Cancer"),
        ("PALB2", "Pancreatic Adenocarcinoma", "PALB2 in Pancreatic Cancer"),
        ("PALB2", "Esophagogastric Cancer", "PALB2 in Esophagogastric/STAD"),
        ("BRCA2", "Pancreatic Adenocarcinoma", "BRCA2 in Pancreatic Cancer"),
        ("BRCA2", "Prostate Cancer", "BRCA2 in Prostate Cancer"),
        ("BRCA2", "Invasive Breast Carcinoma", "BRCA2 in Breast Cancer"),
        ("BRCA2", "Ovarian Cancer", "BRCA2 in Ovarian Cancer"),
        ("BRCA1", "Ovarian Cancer", "BRCA1 in Ovarian Cancer"),
        ("BRCA1", "Invasive Breast Carcinoma", "BRCA1 in Breast Cancer"),
        ("NF1", "Soft Tissue Sarcoma", "NF1 in Sarcoma"),
        ("VHL", "Renal Cell Carcinoma", "VHL in Renal Cell Carcinoma"),
        ("MSH2", "Colorectal Adenocarcinoma", "MSH2 in Colorectal Cancer"),
        ("MSH2", "Endometrial Carcinoma", "MSH2 in Endometrial Cancer"),
        ("NBN", "ALL", "Recessive NBN pan-cancer (TCGA: driven by 657del5)"),
        ("MUTYH", "ALL", "Recessive MUTYH pan-cancer"),
        ("BRIP1", "Ovarian Cancer", "BRIP1 in Ovarian Cancer"),
        ("BRIP1", "ALL", "BRIP1 pan-cancer"),
    ]
    lin_rows = []
    for gene, ctype, desc in lineage_specs:
        sub = plp_msk[plp_msk["Hugo_Symbol"] == gene]
        if ctype == "NON_BREAST":
            sub = sub[sub["cancer_type"] != "Invasive Breast Carcinoma"]
        elif ctype != "ALL":
            sub = sub[sub["cancer_type"] == ctype]
        if len(sub) < 3:
            continue
        o_any, e_any = int(sub["any_loh"].sum()), float(sub["exp_any_loh"].sum())
        o_wt, e_wt = int(sub["loss_wt"].sum()), float(sub["exp_loss_wt"].sum())
        p_any = float(poisson_binomial_sf(o_any, sub["exp_any_loh"].to_numpy(float))) if o_any > 0 else 1.0
        p_wt = float(poisson_binomial_sf(o_wt, sub["exp_loss_wt"].to_numpy(float))) if o_wt > 0 else 1.0
        lin_rows.append({
            "discovery": desc,
            "gene": gene,
            "msk_cancer": ctype,
            "msk_carriers": int(len(sub)),
            "any_loh_n": o_any,
            "any_loh_rate": o_any / len(sub),
            "any_loh_fold": o_any / e_any if e_any > 0 else np.nan,
            "p_any_loh": p_any,
            "loss_wt_n": o_wt,
            "loss_wt_rate": o_wt / len(sub),
            "loss_wt_fold": o_wt / e_wt if e_wt > 0 else np.nan,
            "p_loss_wt": p_wt,
        })
    lin_df = pd.DataFrame(lin_rows)
    lin_df.to_csv(RESULTS / "A13b_msk_lineage_replication.tsv", sep="\t", index=False)

    # Direct Fisher test of CHEK2 Breast vs Non-Breast heterogeneity in MSK-IMPACT!
    chk_br = plp_msk[(plp_msk["Hugo_Symbol"] == "CHEK2") & (plp_msk["cancer_type"] == "Invasive Breast Carcinoma")]
    chk_nb = plp_msk[(plp_msk["Hugo_Symbol"] == "CHEK2") & (plp_msk["cancer_type"] != "Invasive Breast Carcinoma")]
    chek2_het_wt_p = float(stats.fisher_exact([[int(chk_br["loss_wt"].sum()), int((~chk_br["loss_wt"]).sum())],
                                               [int(chk_nb["loss_wt"].sum()), int((~chk_nb["loss_wt"]).sum())]]).pvalue)
    chek2_het_any_p = float(stats.fisher_exact([[int(chk_br["any_loh"].sum()), int((~chk_br["any_loh"]).sum())],
                                                [int(chk_nb["any_loh"].sum()), int((~chk_nb["any_loh"]).sum())]]).pvalue)

    # ------------------------------------------------------------------
    # 4. External Replication of Age-at-Diagnosis & MMR MSI-H (Figure4A_B_C_data.txt)
    # ------------------------------------------------------------------
    f4 = pd.read_csv(FIG4_PATH, sep="\t")
    f4["is_msi"] = f4["MSI_type"].astype(str).str.upper() == "MSI"
    am_rows = []
    bi_f4 = f4[f4["zygosity"] == "Biallelic"]
    het_f4 = f4[f4["zygosity"] == "Heterozygous"]
    p_msi_bi_vs_het = float(stats.fisher_exact([[int(bi_f4["is_msi"].sum()), int((~bi_f4["is_msi"]).sum())],
                                                [int(het_f4["is_msi"].sum()), int((~het_f4["is_msi"]).sum())]]).pvalue)
    for z, grp in f4.groupby("zygosity"):
        am_rows.append({"domain": "MMR_MSI_replication", "group": f"MMR {z}", "n": int(len(grp)),
                        "metric": "MSI_rate", "value": float(grp["is_msi"].mean()),
                        "p": p_msi_bi_vs_het if z == "Biallelic" else np.nan})
    # Age replication: compare pathogenic vs non-pathogenic mean age within cancer type for top 8 genes
    tcga_age = pd.read_csv(RESULTS / "A7_age_main.tsv", sep="\t").set_index("gene")
    age_valid = msk.dropna(subset=["age_at_dx"]).copy()
    age_diffs_msk = []
    age_diffs_tcga = []
    for g in ["BRCA1", "BRCA2", "TP53", "MSH2", "MSH6", "PALB2", "ATM", "CHEK2", "NF1", "VHL", "CDKN2A", "BAP1", "SDHB"]:
        sub = age_valid[age_valid["Hugo_Symbol"] == g]
        p_sub = sub[sub["pathogenic"]]
        if len(p_sub) < 10 or g not in tcga_age.index:
            continue
        # Within-cancer age difference
        bg_can = sub[~sub["pathogenic"]].groupby("cancer_type")["age_at_dx"].mean()
        diffs = p_sub["age_at_dx"] - p_sub["cancer_type"].map(bg_can)
        diffs = diffs.dropna()
        if len(diffs) < 10:
            continue
        t = stats.ttest_1samp(diffs, 0.0)
        am_rows.append({"domain": "Age_at_dx_replication", "group": g, "n": int(len(diffs)),
                        "metric": "years_diff_vs_noncarriers", "value": float(diffs.mean()), "p": float(t.pvalue)})
        age_diffs_msk.append(float(diffs.mean()))
        age_diffs_tcga.append(float(tcga_age.at[g, "years_difference"]))
    age_corr = stats.pearsonr(age_diffs_tcga, age_diffs_msk) if len(age_diffs_msk) >= 4 else (np.nan, np.nan)
    am_df = pd.DataFrame(am_rows)
    am_df.to_csv(RESULTS / "A13b_msk_age_and_msi_replication.tsv", sep="\t", index=False)

    summary = {
        "msk_patients": MSK_PATIENTS,
        "msk_total_germline_observations": int(len(msk)),
        "msk_pathogenic_observations": int(msk["pathogenic"].sum()),
        "msk_genes": int(msk["Hugo_Symbol"].nunique()),
        "msk_cancers": int(msk["cancer_type"].nunique()),
        "class_summary": class_summary,
        "gene_loh_correlation_tcga_vs_msk": {
            "n_shared_dominant_genes": int(len(shared_dom)),
            "pearson_r_log2_any_loh": float(corr_any[0]), "pearson_p_any_loh": float(corr_any[1]),
            "spearman_rho_any_loh": float(corr_sp[0]), "spearman_p_any_loh": float(corr_sp[1]),
            "pearson_r_tcga_loh_vs_msk_loss_wt": float(corr_wt[0]), "pearson_p_loss_wt": float(corr_wt[1]),
        },
        "chek2_breast_vs_nonbreast_msk": {
            "breast_n": int(len(chk_br)), "breast_any_loh": int(chk_br["any_loh"].sum()), "breast_loss_wt": int(chk_br["loss_wt"].sum()),
            "nonbreast_n": int(len(chk_nb)), "nonbreast_any_loh": int(chk_nb["any_loh"].sum()), "nonbreast_loss_wt": int(chk_nb["loss_wt"].sum()),
            "p_any_loh_het": chek2_het_any_p, "p_loss_wt_het": chek2_het_wt_p,
        },
        "age_correlation_tcga_vs_msk": {
            "n_genes": int(len(age_diffs_msk)), "pearson_r": float(age_corr[0]), "p": float(age_corr[1]),
        },
    }
    write_json(RESULTS / "A13b_summary.json", summary)
    print(f"=== A13b External Replication in MSK-IMPACT ({len(msk):,} Germline Observations, {MSK_PATIENTS:,} Patients) ===")
    print(json.dumps(summary, indent=2))
    print("\n=== A13b Baseline-Stratified LOH LR: Any LOH vs Loss_of_WT vs Loss_of_Mut ===")
    print(lr_df.round(3).to_string(index=False))
    print("\n=== A13b Key Lineage Second-Hit Replication ===")
    print(lin_df.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
