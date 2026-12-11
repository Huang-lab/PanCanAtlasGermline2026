#!/usr/bin/env python3
"""A6 and A7: tumor phenotype, age at onset and survival of P/LP carriers.

A6  Tumor genome phenotype. For gene sets with a mechanistic prediction, within-cancer standardized scores of
      HR deficiency (HRD score, with LST, TAI and LOH components), mutation burden, aneuploidy and WGD
    are regressed on carrier status, with cancer-type fixed effects and tumor purity:
      HR genes       BRCA1, BRCA2, PALB2, RAD51C, RAD51D, BRIP1  (strong HR genes) and ATM, CHEK2, NBN, FANCA, FANCM  (others)
      MMR genes      MLH1, MSH2, MSH6, PMS2, EPCAM
      Polymerase     POLE, POLD1
      TP53           TP53
    Carriers with a second hit (LOH or somatic hit in the gene) are reported separately.
A7  Age at diagnosis (linear model within cancer, adjusted for sex and ancestry principal components) and overall and
    progression-free survival (Cox proportional hazards, stratified by cancer type, adjusted for age and sex).

Usage: python3 -I analysis/A6_A7_phenotypes.py [--carriers PATH] [--tag NAME] [--second-hits PATH]
Outputs: results/A6_phenotype_<tag>.tsv, A7_age_<tag>.tsv, A7_survival_<tag>.tsv
"""
from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from lifelines import CoxPHFitter

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RESULTS, carrier_matrix, load_carriers, load_panel, load_samples  # noqa: E402
from stats_lib import bh_fdr  # noqa: E402

warnings.filterwarnings("ignore")

GENE_SETS = {
    "HR_strong": ["BRCA1", "BRCA2", "PALB2", "RAD51C", "RAD51D", "BRIP1"],
    "HR_other": ["ATM", "CHEK2", "NBN", "FANCA", "FANCM"],
    "MMR": ["MLH1", "MSH2", "MSH6", "PMS2", "EPCAM"],
    "POLE_POLD1": ["POLE", "POLD1"],
    "TP53": ["TP53"],
}
OUTCOMES = {"hrd_score": "HRD score", "hrd_lst": "LST", "hrd_tai": "TAI", "hrd_loh": "HRD-LOH",
            "tmb_nonsilent_per_mb": "log non-silent mutations per Mb", "aneuploidy_score": "aneuploidy score",
            "abs_wgd": "genome doublings"}


def zscore_within(df: pd.DataFrame, col: str, log: bool = False) -> pd.Series:
    v = np.log10(df[col] + 0.01) if log else df[col]
    return v.groupby(df["cancer"]).transform(lambda s: (s - s.mean()) / (s.std(ddof=0) if s.std(ddof=0) > 0 else np.nan))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--carriers", type=Path)
    ap.add_argument("--tag", default="main")
    ap.add_argument("--second-hits", type=Path)
    args = ap.parse_args()

    samples = load_samples().set_index("patient")
    panel = load_panel()
    primary_genes = sorted(panel[(panel["moi_class"] == "AD") & panel["established"]]["gene"])
    genes_all = sorted(set(sum(GENE_SETS.values(), [])) | set(primary_genes))
    carriers = load_carriers(args.carriers)
    mat = carrier_matrix(carriers, genes_all).reindex(samples.index, fill_value=False)

    if args.second_hits and args.second_hits.exists():
        sh = pd.read_csv(args.second_hits, sep="\t")
        sh = sh[sh["tier"] == "P/LP"]
        known = sh["biallelic"].astype("boolean")  # missing: no copy-number segment and no somatic hit, so the second-hit state is unknown
        sh_pat = sh[known.fillna(False).astype(bool)].groupby("patient")["gene"].apply(set)
        sh_unk = sh[known.isna()].groupby("patient")["gene"].apply(set)
    else:
        sh_pat = sh_unk = pd.Series(dtype=object)

    # A6 ---------------------------------------------------------------
    df = samples.copy()
    for col in OUTCOMES:
        df["z_" + col] = zscore_within(df.reset_index(), col, log=(col == "tmb_nonsilent_per_mb")).to_numpy()
    rows = []
    for set_name, genes in GENE_SETS.items():
        present = [g for g in genes if g in mat.columns]
        carrier = mat[present].any(axis=1)
        for col, label in OUTCOMES.items():
            y = df["z_" + col]
            m = y.notna() & df["abs_purity"].notna()
            if carrier[m].sum() < 5:
                continue
            X = pd.DataFrame({"carrier": carrier[m].astype(float), "purity": df.loc[m, "abs_purity"]})
            X = pd.concat([X, pd.get_dummies(df.loc[m, "cancer"], drop_first=True).astype(float)], axis=1)
            fit = sm.OLS(y[m], sm.add_constant(X)).fit()
            rows.append({"gene_set": set_name, "outcome": label, "carriers": int(carrier[m].sum()), "beta_z": fit.params["carrier"],
                         "se": fit.bse["carrier"], "p": fit.pvalues["carrier"]})
            if len(sh_pat):
                bi = pd.Series([bool(set(present) & sh_pat.get(p, set())) for p in samples.index[m]], index=samples.index[m])
                # carriers whose second-hit state is unknown (no segment, no somatic hit) are left out of this model, not counted as "without"
                unk = pd.Series([bool(set(present) & sh_unk.get(p, set())) for p in samples.index[m]], index=samples.index[m]) & carrier[m] & ~bi
                both = carrier[m] & bi
                if both.sum() >= 3:
                    X2 = X.copy()
                    X2["carrier"] = (carrier[m] & ~bi).astype(float)
                    X2["carrier_second_hit"] = both.astype(float)
                    X2, y2 = X2[~unk], y[m][~unk]
                    bi = bi[~unk]
                    f2 = sm.OLS(y2, sm.add_constant(X2)).fit()
                    rows.append({"gene_set": set_name + " (with second hit)", "outcome": label, "carriers": int(both.sum()),
                                 "beta_z": f2.params["carrier_second_hit"], "se": f2.bse["carrier_second_hit"],
                                 "p": f2.pvalues["carrier_second_hit"]})
                    # the same model gives the shift of carriers whose tumor has no second hit in the gene
                    rows.append({"gene_set": set_name + " (without second hit)", "outcome": label, "carriers": int((carrier[m][~unk] & ~bi).sum()),
                                 "beta_z": f2.params["carrier"], "se": f2.bse["carrier"], "p": f2.pvalues["carrier"]})
    a6 = pd.DataFrame(rows)
    if len(a6):
        a6["fdr"] = bh_fdr(a6["p"].to_numpy())
    a6.to_csv(RESULTS / f"A6_phenotype_{args.tag}.tsv", sep="\t", index=False)
    print(a6.round(4).to_string(index=False))

    # A7 age (primary dominant set only; recessive-class genes in GENE_SETS are not mixed into the dominant gene age scan)
    pcs = [f"PC{i}" for i in range(1, 6)]
    rows = []
    age_df = df.dropna(subset=["age_at_initial_pathologic_diagnosis"]).copy()
    age_df["male"] = (age_df["gender"] == "MALE").astype(float)
    for gene in primary_genes:
        carrier = mat.loc[age_df.index, gene]
        if carrier.sum() < 5:
            continue
        cancers_with = age_df.loc[carrier[carrier].index, "cancer"].unique()
        sub = age_df[age_df["cancer"].isin(cancers_with)]
        X = pd.DataFrame({"carrier": carrier.loc[sub.index].astype(float), "male": sub["male"]})
        X = pd.concat([X, sub[pcs].fillna(0.0), pd.get_dummies(sub["cancer"], drop_first=True).astype(float)], axis=1)
        fit = sm.OLS(sub["age_at_initial_pathologic_diagnosis"], sm.add_constant(X)).fit()
        rows.append({"gene": gene, "carriers": int(carrier.sum()), "years_difference": fit.params["carrier"], "se": fit.bse["carrier"],
                     "p": fit.pvalues["carrier"]})
    a7 = pd.DataFrame(rows)
    if len(a7):
        a7["fdr"] = bh_fdr(a7["p"].to_numpy())
        a7 = a7.sort_values("p")
    a7.to_csv(RESULTS / f"A7_age_{args.tag}.tsv", sep="\t", index=False)
    print(a7.head(12).round(4).to_string(index=False))

    # A7 survival ---------------------------------------------------------------
    rows = []
    for endpoint, tcol in (("OS", "OS.time"), ("PFI", "PFI.time")):
        sv = df.dropna(subset=[endpoint, tcol, "age_at_initial_pathologic_diagnosis"]).copy()
        # Keep positive follow-up times and day-0 events (nudged to 0.5 days); drop 0-time censored rows that add no risk-set information
        sv = sv[(sv[tcol] > 0) | ((sv[tcol] == 0) & (sv[endpoint] == 1))].copy()
        sv[tcol] = sv[tcol].clip(lower=0.5)
        sv["male"] = (sv["gender"] == "MALE").astype(float)
        sv["age"] = sv["age_at_initial_pathologic_diagnosis"] / 10.0
        # the "any" set is the primary dominant set only; the mechanistic gene sets above also hold recessive-class genes (FANCA, FANCM, NBN)
        for label, genes in {**GENE_SETS, "any_AD_P/LP": primary_genes}.items():
            present = [g for g in genes if g in mat.columns]
            carrier = mat.loc[sv.index, present].any(axis=1)
            if carrier.sum() < 10:
                continue
            d = pd.DataFrame({"T": sv[tcol], "E": sv[endpoint], "carrier": carrier.astype(float), "age": sv["age"], "male": sv["male"],
                              "cancer": sv["cancer"]})
            # keep cancers that have carriers, and strata with events
            d = d[d["cancer"].isin(d.loc[d["carrier"] == 1, "cancer"].unique())]
            try:
                cph = CoxPHFitter(penalizer=0.0).fit(d, duration_col="T", event_col="E", strata=["cancer"])
                s = cph.summary.loc["carrier"]
                rows.append({"endpoint": endpoint, "gene_set": label, "carriers": int(carrier.sum()), "n": len(d), "hr": float(np.exp(s["coef"])),
                             "hr_lo": float(s["exp(coef) lower 95%"]), "hr_hi": float(s["exp(coef) upper 95%"]), "p": float(s["p"])})
            except Exception as exc:  # noqa: BLE001
                rows.append({"endpoint": endpoint, "gene_set": label, "carriers": int(carrier.sum()), "error": str(exc)[:80]})
    surv = pd.DataFrame(rows)
    if len(surv) and "p" in surv.columns:
        surv["fdr"] = bh_fdr(surv["p"].to_numpy())
    surv.to_csv(RESULTS / f"A7_survival_{args.tag}.tsv", sep="\t", index=False)
    print(surv.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
