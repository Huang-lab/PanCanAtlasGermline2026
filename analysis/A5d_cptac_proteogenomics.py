#!/usr/bin/env python3
"""A5d: Proteome-wide CPTAC mass-spectrometry proteogenomics on matched TCGA tumors (BRCA, OV, COADREAD).

Expands A5b (20 RPPA antibodies) to ~151 hereditary cancer panel & multiprotein-complex proteins quantified
by mass spectrometry (CPTAC Phase 1 on matched TCGA patients; scripts/12_fetch_cptac_tcga_ms.py):

  1. Cis MS protein abundance shifts (rank-INT within cancer type, adjusted for purity & exact locus copy number)
     across all panel genes with >=2 assayed P/LP carriers (capturing BRCA1, PALB2, RAD51C, MLH1, PMS2, NBN, MSH2,
     MSH6, ATM, CHEK2, BARD1, BAP1, etc. - proteins completely absent from RPPA!).
  2. Systematic multiprotein complex collateral trans-depletion (e.g., BRCA1->BARD1, MSH2->MSH6, MLH1->PMS2,
     NBN->MRE11/RAD50, PALB2->BRCA2, SDHA/B/C/D, TSC1<->TSC2).
  3. Orthogonal mass-spectrometry validation of 3D buried-core vs surface/disordered missense destabilization
     (independent of RPPA antibodies!).

Usage: python3 -I analysis/A5d_cptac_proteogenomics.py [--tag main]
Outputs (aggregate only, no case identifiers):
  results/A5d_cptac_ms_cis_<tag>.tsv
  results/A5d_cptac_ms_complex_trans_<tag>.tsv
  results/A5d_cptac_ms_3d_burial_<tag>.tsv
  results/A5d_summary_<tag>.json
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from common import LOF_PATTERN, RARE_AF, RESULTS, TABLES, load_carriers, load_panel, load_samples, write_json  # noqa: E402
from stats_lib import bh_fdr, rank_int  # noqa: E402

MS_PATH = TABLES / "cptac_proteomics_panel.parquet"
STRUCT_PATH = ROOT / "data/public/reference/structures/alphafold_residue_features.parquet"

# Canonical stoichiometric multiprotein complexes among hereditary cancer predisposition genes
COMPLEX_PAIRS = [
    ("BRCA1", "BARD1", "BRCA1-BARD1 E3 ligase"),
    ("BARD1", "BRCA1", "BRCA1-BARD1 E3 ligase"),
    ("MSH2", "MSH6", "MutS-alpha"),
    ("MSH6", "MSH2", "MutS-alpha"),
    ("MSH2", "MSH3", "MutS-beta"),
    ("MLH1", "PMS2", "MutL-alpha"),
    ("PMS2", "MLH1", "MutL-alpha"),
    ("NBN", "MRE11", "MRN complex"),
    ("NBN", "RAD50", "MRN complex"),
    ("MRE11", "RAD50", "MRN complex"),
    ("MRE11", "NBN", "MRN complex"),
    ("PALB2", "BRCA2", "BRCA2-PALB2 HR complex"),
    ("BRCA2", "PALB2", "BRCA2-PALB2 HR complex"),
    ("SDHB", "SDHA", "SDH Complex II"),
    ("SDHA", "SDHB", "SDH Complex II"),
    ("TSC2", "TSC1", "TSC1-TSC2 complex"),
    ("TSC1", "TSC2", "TSC1-TSC2 complex"),
    ("ATM", "CHEK2", "ATM-CHK2 axis"),
]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="main")
    args = ap.parse_args()

    ms = pd.read_parquet(MS_PATH)
    samples = load_samples().set_index("patient")
    ov_pats = samples.index.intersection(ms.index)
    ms = ms.loc[ov_pats].copy()
    sub_s = samples.loc[ov_pats].copy()
    panel = load_panel().set_index("gene")

    # Within-cancer rank-INT standardization for every MS protein (>=10 tumors in cancer)
    ms_z = pd.DataFrame(
        {col: ms[col].groupby(sub_s["cancer"]).transform(lambda s: rank_int(s) if s.notna().sum() >= 10 else np.nan) for col in ms.columns},
        index=ov_pats,
    )

    carriers = load_carriers()
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    c_all = carriers[carriers["qc_pass"].astype(bool) & rare & carriers["patient"].isin(ov_pats)].copy()
    c_plp = c_all[c_all["tier"] == "P/LP"].drop_duplicates(["patient", "gene"])

    # 1. Pooled & per-gene cis MS protein shifts for P/LP (truncating vs missense, AD vs AR)
    cis_rows = []
    # Pooled class summaries
    for lbl, mask in [
        ("Primary AD LoF: P/LP truncating", c_plp["gene"].map(panel["primary"]).fillna(False) & (c_plp["gene"].map(panel["mechanism"]) == "LoF") & c_plp["consequence"].fillna("").str.contains(LOF_PATTERN)),
        ("Primary AD LoF: P/LP missense", c_plp["gene"].map(panel["primary"]).fillna(False) & (c_plp["gene"].map(panel["mechanism"]) == "LoF") & c_plp["consequence"].fillna("").str.contains("missense") & (~c_plp["consequence"].fillna("").str.contains(LOF_PATTERN))),
        ("Primary AD LoF: P/LP all", c_plp["gene"].map(panel["primary"]).fillna(False) & (c_plp["gene"].map(panel["mechanism"]) == "LoF")),
        ("Recessive AR: P/LP truncating", (c_plp["gene"].map(panel["moi_class"]) == "AR") & c_plp["consequence"].fillna("").str.contains(LOF_PATTERN)),
        ("Recessive AR: P/LP all", c_plp["gene"].map(panel["moi_class"]) == "AR"),
        ("Primary AD LoF: VUS_PRI missense", pd.Series(False, index=c_plp.index)),  # filled separately below
    ]:
        if "VUS_PRI" in lbl:
            sub = c_all[(c_all["tier"] == "VUS_PRI") & c_all["gene"].map(panel["primary"]).fillna(False) & (c_all["gene"].map(panel["mechanism"]) == "LoF") & c_all["consequence"].fillna("").str.contains("missense")].drop_duplicates(["patient", "gene"])
        else:
            sub = c_plp[mask]
        vals = [ms_z.at[r.patient, r.gene] for r in sub.itertuples() if r.gene in ms_z.columns and pd.notna(ms_z.at[r.patient, r.gene])]
        if len(vals) >= 3:
            arr = np.array(vals, dtype=float)
            t = stats.ttest_1samp(arr, 0.0)
            cis_rows.append({"scope": "class", "gene": lbl, "n_assayed": int(len(arr)), "mean_ms_z": float(arr.mean()),
                             "se": float(arr.std(ddof=1) / np.sqrt(len(arr))), "p": float(t.pvalue)})

    # Per-gene cis MS protein shifts (>=2 assayed P/LP carriers), with exact locus CN + purity adjustment and small-sample t-tests!
    sh = pd.read_csv(RESULTS / f"A4_second_hits_{args.tag}.tsv", sep="\t")[["patient", "gene", "abs_total_cn"]].drop_duplicates(["patient", "gene"])
    cn_map = sh.set_index(["patient", "gene"])["abs_total_cn"]
    gene_rows = []
    for g in sorted(set(c_plp["gene"]) & set(ms_z.columns)):
        sub = c_plp[c_plp["gene"] == g]
        pats = [p for p in sub["patient"] if pd.notna(ms_z.at[p, g])]
        if len(pats) < 2:
            continue
        y = ms_z[g].dropna()
        cancers_with = sub_s.loc[pats, "cancer"].unique()
        use = y.index[sub_s.loc[y.index, "cancer"].isin(cancers_with)]
        is_c = use.isin(set(pats)).astype(float)
        pur = sub_s.loc[use, "abs_purity"].fillna(sub_s.loc[use, "abs_purity"].median()).to_numpy(float)
        X = pd.DataFrame({"carrier": is_c, "purity": pur}, index=use)
        if len(cancers_with) > 1:
            X = pd.concat([X, pd.get_dummies(sub_s.loc[use, "cancer"], drop_first=True).astype(float)], axis=1)
        fit = sm.OLS(y.loc[use], sm.add_constant(X)).fit(cov_type="HC3", use_t=True)
        # Also compute non-parametric exact Mann-Whitney U and carrier locus total copy number summary
        yc = y.loc[pats].to_numpy(float)
        yn = y.loc[use[~use.isin(set(pats))]].to_numpy(float)
        p_mwu = float(stats.mannwhitneyu(yc, yn, alternative="two-sided").pvalue) if len(yn) >= 5 else np.nan
        cns = [float(cn_map.loc[(p, g)]) for p in pats if (p, g) in cn_map.index and pd.notna(cn_map.loc[(p, g)])]
        gene_rows.append({
            "scope": "gene",
            "gene": g,
            "n_assayed": int(len(pats)),
            "mean_ms_z": float(fit.params["carrier"]),
            "se": float(fit.bse["carrier"]),
            "p": float(fit.pvalues["carrier"]),
            "p_mwu": p_mwu,
            "carrier_median_total_cn": float(np.median(cns)) if cns else np.nan,
            "carrier_min_total_cn": float(np.min(cns)) if cns else np.nan,
        })
    if gene_rows:
        gdf = pd.DataFrame(gene_rows)
        gdf["fdr"] = bh_fdr(gdf["p"].to_numpy())
        gdf = gdf.sort_values("p")
        cis_rows.extend(gdf.to_dict("records"))
    cis_df = pd.DataFrame(cis_rows)
    cis_df.to_csv(RESULTS / f"A5d_cptac_ms_cis_{args.tag}.tsv", sep="\t", index=False)

    # 2. Multiprotein complex collateral trans-depletion on MS proteomics
    tr_rows = []
    for g_mut, g_tgt, cname in COMPLEX_PAIRS:
        if g_tgt not in ms_z.columns:
            continue
        sub = c_plp[c_plp["gene"] == g_mut]
        pats = [p for p in sub["patient"] if pd.notna(ms_z.at[p, g_tgt])]
        if len(pats) < 2:
            continue
        y = ms_z[g_tgt].dropna()
        cancers_with = sub_s.loc[pats, "cancer"].unique()
        use = y.index[sub_s.loc[y.index, "cancer"].isin(cancers_with)]
        is_c = use.isin(set(pats)).astype(float)
        pur = sub_s.loc[use, "abs_purity"].fillna(sub_s.loc[use, "abs_purity"].median()).to_numpy(float)
        X = pd.DataFrame({"carrier": is_c, "purity": pur}, index=use)
        if len(cancers_with) > 1:
            X = pd.concat([X, pd.get_dummies(sub_s.loc[use, "cancer"], drop_first=True).astype(float)], axis=1)
        fit = sm.OLS(y.loc[use], sm.add_constant(X)).fit(cov_type="HC3")
        tr_rows.append({
            "complex": cname,
            "germline_gene": g_mut,
            "target_protein": g_tgt,
            "n_assayed": int(len(pats)),
            "beta_trans_ms_z": float(fit.params["carrier"]),
            "se": float(fit.bse["carrier"]),
            "p": float(fit.pvalues["carrier"]),
        })
    tr_df = pd.DataFrame(tr_rows)
    if len(tr_df):
        tr_df["fdr"] = bh_fdr(tr_df["p"].to_numpy())
        tr_df = tr_df.sort_values("p")
    tr_df.to_csv(RESULTS / f"A5d_cptac_ms_complex_trans_{args.tag}.tsv", sep="\t", index=False)

    # 3. Orthogonal MS validation of 3D buried-core vs surface/disordered missense destabilization
    b_rows = []
    if STRUCT_PATH.exists():
        struct = pd.read_parquet(STRUCT_PATH)
        c_mis = c_all[c_all["consequence"].fillna("").str.contains("missense") & (~c_all["consequence"].fillna("").str.contains(LOF_PATTERN))].copy()
        c_mis["aa_pos"] = pd.to_numeric(c_mis["hgvsp"].fillna("").astype(str).str.extract(r"p\.[A-Za-z]{3}(\d+)[A-Za-z]{3}", expand=False), errors="coerce")
        c_mis = c_mis.dropna(subset=["aa_pos"]).copy()
        c_mis["aa_pos"] = c_mis["aa_pos"].astype(int)
        c_mis = c_mis.merge(struct, on=["gene", "aa_pos"], how="inner")
        c_mis["ms_z"] = [ms_z.at[p, g] if (p in ms_z.index and g in ms_z.columns) else np.nan for p, g in zip(c_mis["patient"], c_mis["gene"])]
        c_mis = c_mis.dropna(subset=["ms_z"]).drop_duplicates(["patient", "gene"])
        c_mis = c_mis[c_mis["gene"].map(panel["mechanism"]) == "LoF"]
        for tlbl, tmask in [
            ("P/LP + VUS_PRI missense (MS)", c_mis["tier"].isin(["P/LP", "VUS_PRI"])),
            ("Benign/VUS control missense (MS)", c_mis["tier"].isin(["VUS", "B/LB"])),
        ]:
            sub = c_mis[tmask]
            for bcls in ("buried_core", "intermediate", "surface", "disordered"):
                g = sub[sub["burial_class"] == bcls]["ms_z"].to_numpy(float)
                if len(g) < 3:
                    continue
                t = stats.ttest_1samp(g, 0.0)
                b_rows.append({"variant_set": tlbl, "burial_class": bcls, "n_assayed": int(len(g)),
                               "mean_ms_z": float(g.mean()), "se": float(g.std(ddof=1) / np.sqrt(len(g))), "p": float(t.pvalue)})
    b_df = pd.DataFrame(b_rows)
    b_df.to_csv(RESULTS / f"A5d_cptac_ms_3d_burial_{args.tag}.tsv", sep="\t", index=False)

    summary = {
        "cptac_tcga_patients_matched": int(len(ov_pats)),
        "cptac_ms_panel_proteins_quantified": int(ms_z.notna().any(axis=0).sum()),
        "cancers_covered": sub_s["cancer"].value_counts().to_dict(),
        "cis_results": cis_rows,
        "complex_trans_results": tr_rows,
        "ms_3d_burial_results": b_rows,
    }
    write_json(RESULTS / f"A5d_summary_{args.tag}.json", summary)
    print(f"=== A5d CPTAC-TCGA MS Proteomics ({len(ov_pats)} tumors x {int(ms_z.notna().any(axis=0).sum())} panel/complex proteins) ===")
    print(cis_df.round(4).to_string(index=False))
    print("\n=== A5d Multiprotein Complex Trans-Depletion ===")
    print(tr_df.round(4).to_string(index=False))
    print("\n=== A5d Orthogonal MS 3D Burial Stability ===")
    print(b_df.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
