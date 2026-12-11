#!/usr/bin/env python3
"""A16: validation of the tumor evidence against experimental functional assays from MaveDB.

Variants in nine dominant cancer genes (TP53, PTEN, MSH2, CHEK2, RAD51C, BRCA1, PALB2, BRCA2, VHL) that have at least one QC-pass carrier
are matched to published saturation-mutagenesis or saturation-genome-editing scores from MaveDB (scripts/09_fetch_mavedb.py):
protein change for MSH2, TP53 and PTEN, and coding change on the MANE transcript for CHEK2 (using the continuous experimental score
RCS_this_SNV rather than the binary classifier column), RAD51C, BRCA1, PALB2, BRCA2 and VHL.
Note: TP53 (urn:mavedb:00001236-0-1) is a Gaussian Naive Bayes posterior trained on ClinVar variants and is therefore flagged as
ClinVar-calibrated; both all-nine-gene and eight-gene (excluding TP53) results and ClinVar AUCs are reported.

Tests, on missense variants (all 9 genes and excluding ClinVar-calibrated TP53), all matched SNVs (lof-adjusted), and all matched variants:
  1. damage z against the number of tumor evidence lines (A10), with gene fixed effects and HC3 heteroscedasticity-robust SEs;
  2. the share of damaging variants among those with two or more lines against fewer, stratified by gene (Cochran-Mantel-Haenszel)
     and pooled (Fisher);
  3. a check that the assay agrees with ClinVar of 2026 (overall and excluding ClinVar-calibrated TP53).

Outputs: results/A16_functional_validation.tsv, results/A16_summary.json, results/A16_matched_variants.tsv (sanitized counts/flags)
Usage: python3 -I analysis/A16_functional_validation.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.contingency_tables import StratifiedTable

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from annot_lib import clinvar_class, review_stars  # noqa: E402
from common import LOF_PATTERN, RESULTS, TABLES, load_variant_evidence, strip_prefix, write_json  # noqa: E402
from stats_lib import auc  # noqa: E402

ASSAYS = ROOT / "data/public/functional_assays"
CAND = ROOT / "data/controlled_derived/stage4/candidates.tsv.gz"
# urn: (gene, key type, score column, higher score = more damaging, binary damaging rule or None, clinvar_calibrated)
SETS = {
    "urn:mavedb:00000050-a-1": ("MSH2", "pro", "score", True, lambda d: d["score"] > 0, False),
    "urn:mavedb:00001236-0-1": ("TP53", "pro", "score", True, lambda d: d["score"] > 0.5, True),
    "urn:mavedb:00000054-a-1": ("PTEN", "pro", "score", False, None, False),
    # CHEK2 `score` column is binary {0, 2}; use the continuous experimental yeast-complementation score RCS_this_SNV (lower = more damaging)
    "urn:mavedb:00001203-a-1": ("CHEK2", "nt", "RCS_this_SNV", False, lambda d: d["score"] >= 2, False),
    "urn:mavedb:00000673-0-1": ("RAD51C", "nt", "score", False, lambda d: d["functional_classification"].isin(["fast depleted", "slow depleted"]), False),
    "urn:mavedb:00000097-0-2": ("BRCA1", "nt", "score", False, None, False),
    "urn:mavedb:00001259-a-2": ("PALB2", "nt", "score", False, None, False),
    "urn:mavedb:00001263-a-2": ("BRCA2", "nt", "score", False, None, False),
    "urn:mavedb:00000675-a-1": ("VHL", "nt", "score", False, None, False),
}


def load_assay(urn: str, gene: str, key: str, score_col: str, higher: bool, rule) -> pd.DataFrame:
    d = pd.read_csv(ASSAYS / f"{urn.replace(':', '_')}.csv", low_memory=False)
    col = "hgvs_pro" if key == "pro" else "hgvs_nt"
    d = d.dropna(subset=[col, score_col]).copy()
    d["key"] = strip_prefix(d[col])
    d = d[d["key"].str.startswith("p." if key == "pro" else "c.")].drop_duplicates("key")
    vals = pd.to_numeric(d[score_col], errors="coerce")
    d = d[vals.notna()].copy()
    dam = vals[vals.notna()] if higher else -vals[vals.notna()]
    d["damage_z"] = (dam - dam.mean()) / dam.std()
    d["damaging"] = rule(d).astype(float) if rule is not None else np.nan
    d["gene"] = gene
    d["key_type"] = key
    return d[["gene", "key", "key_type", "damage_z", "damaging"]]


def variants() -> pd.DataFrame:
    ev = load_variant_evidence()
    genes = {v[0] for v in SETS.values()}
    ev = ev[ev["gene"].isin(genes)].drop(columns=["hgvsp"], errors="ignore")
    parts = []
    for chunk in pd.read_csv(CAND, sep="\t", usecols=["id", "hgvsc", "hgvsp", "clinvar_sig", "clinvar_review"], chunksize=100_000, low_memory=False):
        parts.append(chunk[chunk["id"].isin(set(ev["id"]))])
    c = pd.concat(parts).drop_duplicates("id")
    v = ev.merge(c, on="id", how="left")
    id_parts = v["id"].str.split(":", expand=True)
    v["is_snv"] = (id_parts[3].str.len() == 1) & (id_parts[4].str.len() == 1)
    v["pro_key"] = strip_prefix(v["hgvsp"].fillna(""))
    v["nt_key"] = strip_prefix(v["hgvsc"].fillna(""))
    v["clinvar_class"] = v["clinvar_sig"].fillna("").map(clinvar_class)
    v["clinvar_stars"] = v["clinvar_review"].fillna("").map(review_stars)
    v["lof"] = v["consequence"].astype(str).str.contains(LOF_PATTERN)
    v["missense"] = v["consequence"].astype(str).str.contains("missense") & ~v["lof"]
    return v


def main() -> int:
    v = variants()
    rows = []
    for urn, (gene, key, score_col, higher, rule, cv_cal) in SETS.items():
        a = load_assay(urn, gene, key, score_col, higher, rule)
        sub = v[v["gene"] == gene]
        kcol = "pro_key" if key == "pro" else "nt_key"
        m = sub.merge(a, left_on=kcol, right_on="key", how="inner", suffixes=("", "_assay"))
        m["assay"] = urn
        m["assay_clinvar_calibrated"] = cv_cal
        rows.append(m)
    d = pd.concat(rows, ignore_index=True)

    # Full internal matched table -> gitignored analysis/tables/; tracked results/ bins carrier counts and suppresses flags for <3 carriers
    full_cols = ["assay", "gene", "id", "consequence", "carriers", "n_evidence", "E_freq", "E_loh", "E_expr", "E_som",
                 "damage_z", "damaging", "clinvar_class", "tier", "assay_clinvar_calibrated"]
    d[full_cols].to_csv(TABLES / "A16_matched_variants.tsv", sep="\t", index=False)
    d_san = d[full_cols].copy()
    low = d_san["carriers"] < 3
    d_san["carriers_bin"] = pd.cut(d_san["carriers"], [0, 2, 4, 10**6], labels=["1-2", "3-4", "5+"]).astype(str)
    for col in ("n_evidence", "E_freq", "E_loh", "E_expr", "E_som"):
        d_san[col] = d_san[col].astype(object)
        d_san.loc[low, col] = np.nan
    d_san = d_san[["assay", "gene", "id", "consequence", "carriers_bin", "n_evidence", "E_freq", "E_loh", "E_expr", "E_som",
                   "damage_z", "damaging", "clinvar_class", "tier", "assay_clinvar_calibrated"]]
    d_san.to_csv(RESULTS / "A16_matched_variants.tsv", sep="\t", index=False)

    out = []
    summary = {
        "assays": {u: {"gene": s[0], "score_column": s[2], "clinvar_calibrated": s[5]} for u, s in SETS.items()},
        "matched_variants": int(len(d)),
        "matched_snvs": int(d["is_snv"].sum()),
    }
    subsets = [
        ("missense", d[d["missense"]], False),
        ("missense (excluding ClinVar-trained TP53)", d[d["missense"] & ~d["assay_clinvar_calibrated"]], False),
        ("all matched SNVs", d[d["is_snv"]], False),
        ("all matched variants (lof-adjusted)", d, True),
    ]
    for name, sub, adjust_lof in subsets:
        if len(sub) < 20:
            continue
        per_gene = sub.groupby("gene").size().to_dict()
        X = pd.get_dummies(sub["gene"], drop_first=True).astype(float)
        if adjust_lof:
            X["lof"] = sub["lof"].astype(float)
        X["n_evidence"] = sub["n_evidence"].astype(float)
        # HC3 heteroscedasticity-robust SEs account for unequal score variance across assays
        fit = sm.OLS(sub["damage_z"].astype(float), sm.add_constant(X)).fit(cov_type="HC3")
        t_crit = float(stats.t.ppf(0.975, fit.df_resid))
        b_comp, se_comp = float(fit.params["n_evidence"]), float(fit.bse["n_evidence"])
        rho = stats.spearmanr(sub["n_evidence"], sub["damage_z"])
        row = {"set": name, "variants": len(sub), "genes": len(per_gene),
               "spearman_rho": float(rho.statistic), "spearman_p": float(rho.pvalue),
               "beta_damage_z_per_line": b_comp, "beta_se": se_comp,
               "beta_ci_lo": b_comp - t_crit * se_comp, "beta_ci_hi": b_comp + t_crit * se_comp,
               "beta_p": float(fit.pvalues["n_evidence"])}
        for line in ("E_loh", "E_expr", "E_som", "E_freq"):
            f = sub[sub[line]]
            row[f"mean_damage_z_{line}"] = float(f["damage_z"].mean()) if len(f) else np.nan
            row[f"mean_damage_z_without_{line}"] = float(sub[~sub[line]]["damage_z"].mean())
            row[f"n_{line}"] = int(len(f))
            Xl = pd.get_dummies(sub["gene"], drop_first=True).astype(float)
            if adjust_lof:
                Xl["lof"] = sub["lof"].astype(float)
            Xl["line"] = sub[line].astype(float)
            fl = sm.OLS(sub["damage_z"].astype(float), sm.add_constant(Xl)).fit(cov_type="HC3")
            bl, sel = float(fl.params["line"]), float(fl.bse["line"])
            tc = float(stats.t.ppf(0.975, fl.df_resid))
            row[f"beta_{line}"] = bl
            row[f"beta_{line}_se"] = sel
            row[f"beta_{line}_ci_lo"] = bl - tc * sel
            row[f"beta_{line}_ci_hi"] = bl + tc * sel
            row[f"beta_{line}_p"] = float(fl.pvalues["line"])
            # Four lines are tested in each set; a single line is reported as supported only when Bonferroni p < 0.05
            row[f"beta_{line}_p_bonferroni"] = float(min(1.0, 4 * fl.pvalues["line"]))
        two = sub["n_evidence"] >= 2
        row["variants_ge2_lines"] = int(two.sum())
        row["mean_damage_z_ge2"], row["mean_damage_z_lt2"] = float(sub[two]["damage_z"].mean()), float(sub[~two]["damage_z"].mean())
        bsub = sub.dropna(subset=["damaging"])
        if len(bsub) >= 20 and bsub["damaging"].nunique() == 2:
            t = pd.crosstab(bsub["n_evidence"] >= 2, bsub["damaging"] > 0).reindex(index=[False, True], columns=[False, True], fill_value=0)
            odds, p = stats.fisher_exact(t.to_numpy())
            # Gene-stratified Cochran-Mantel-Haenszel test avoids Simpson's paradox across assays
            tables = []
            for _, gdf in bsub.groupby("gene"):
                gt = pd.crosstab(gdf["n_evidence"] >= 2, gdf["damaging"] > 0).reindex(index=[False, True], columns=[False, True], fill_value=0).to_numpy()
                if gt.sum(axis=0).min() > 0 and gt.sum(axis=1).min() > 0:
                    tables.append(gt)
            cmh_or, cmh_p = np.nan, np.nan
            if tables:
                st = StratifiedTable(tables)
                cmh_or = float(st.oddsratio_pooled)
                cmh_p = float(st.test_null_odds().pvalue)
            row.update({"binary_variants": int(len(bsub)), "damaging_share_ge2": float((bsub[bsub["n_evidence"] >= 2]["damaging"] > 0).mean()),
                        "damaging_share_lt2": float((bsub[bsub["n_evidence"] < 2]["damaging"] > 0).mean()),
                        "cmh_or": cmh_or, "cmh_p": cmh_p, "fisher_or": float(odds), "fisher_p": float(p)})
        cv_p = sub[sub["clinvar_class"].isin(["P", "LP"]) & (sub["clinvar_stars"] >= 1)]
        cv_b = sub[sub["clinvar_class"].isin(["B", "LB"]) & (sub["clinvar_stars"] >= 1)]
        if len(cv_p) >= 5 and len(cv_b) >= 5:
            row.update({"clinvar_pathogenic": len(cv_p), "clinvar_benign": len(cv_b),
                        "auc_damage_z_vs_clinvar": auc(cv_p["damage_z"].to_numpy(), cv_b["damage_z"].to_numpy())})
        out.append(row)
        summary[name] = {"per_gene": per_gene}
    res = pd.DataFrame(out)
    res.to_csv(RESULTS / "A16_functional_validation.tsv", sep="\t", index=False)
    write_json(RESULTS / "A16_summary.json", summary)
    pd.set_option("display.width", 250)
    print(json.dumps(summary, indent=1))
    print(res.T.round(4).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
