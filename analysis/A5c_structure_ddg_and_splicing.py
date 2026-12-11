#!/usr/bin/env python3
"""A5c: 3D structural biophysical stability (AlphaFold DB model v6 burial & pLDDT) explaining tumor protein destabilization vs catalytic preservation.

Integrates per-residue 3D AlphaFold structural features (scripts/11_fetch_alphafold_structures.py: pLDDT, 8A/10A
C-beta contact density, buried core vs surface vs disordered) with:
  1. In vivo TCGA tumor RPPA protein abundance shifts (rank-INT adjusted for cancer & purity) for missense variants
     across RPPA-assayed hereditary cancer genes (ATM, CHEK2, MSH2, MSH6, BRCA2, TP53, PTEN, VHL, NF1, BAP1, etc.).
  2. In vitro MaveDB protein-abundance DMS assays (PTEN VAMP-seq & MLH1 cellular abundance) vs enzymatic/interaction
     function assays (PTEN lipid phosphatase & MLH1 PMS2 interaction) - testing whether buried-core substitutions
     preferentially cause proteasomal clearance while surface/catalytic mutations impair activity without protein loss!
  3. ClinVar >=2* pathogenic vs benign missense structural distributions across the 30 structurally modeled cancer genes
     (quantifying ordered buried-core vs disordered IDR enrichment).

Usage: python3 -I analysis/A5c_structure_ddg_and_splicing.py
Outputs (aggregate only, no case identifiers):
  results/A5c_structural_protein_stability.tsv
  results/A5c_mave_abundance_vs_function_structure.tsv
  results/A5c_clinvar_3d_enrichment.tsv
  results/A5c_summary.json
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from annot_lib import clinvar_class, review_stars  # noqa: E402
from common import LOF_PATTERN, RARE_AF, RESULTS, TABLES, load_carriers, load_panel, load_samples, write_json  # noqa: E402
from stats_lib import rank_int  # noqa: E402

STRUCT_PATH = ROOT / "data/public/reference/structures/alphafold_residue_features.parquet"
GNOMAD_VAR = TABLES / "gnomad_panel_variants.tsv.gz"
MAVE_CACHE = TABLES / "mave_panel_scores.parquet"

# Primary total-protein RPPA antibody mapping (matching A5b_expr_gene_variant.py)
RPPA_MAP = {
    "ATM": "ATM",
    "BAP1": "BAP1C4",
    "BRCA2": "BRCA2",
    "CDH1": "ECADHERIN",
    "CHEK2": "CHK2",
    "EGFR": "EGFR",
    "KIT": "CKIT",
    "MET": "CMET",
    "MSH2": "MSH2",
    "MSH6": "MSH6",
    "NF2": "NF2",
    "PTEN": "PTEN",
    "RAD50": "RAD50",
    "RAD51": "RAD51",
    "RB1": "RB",
    "STK11": "LKB1",
    "TP53": "P53",
    "TSC1": "TSC1",
    "TSC2": "TUBERIN",
    "VHL": "VHL",
}


def extract_aa_pos(hgvsp: pd.Series) -> pd.Series:
    return pd.to_numeric(hgvsp.fillna("").astype(str).str.extract(r"p\.[A-Za-z]{3}(\d+)[A-Za-z]{3}", expand=False), errors="coerce")


def main() -> int:
    struct = pd.read_parquet(STRUCT_PATH)
    samples = load_samples().set_index("patient")
    panel = load_panel().set_index("gene")
    rppa = pd.read_parquet(TABLES / "rppa_panel.parquet").reindex(samples.index)
    # Match RPPA column names case-insensitively / punctuation-stripped
    rppa_norm = {re.sub(r"[^A-Z0-9]", "", c.upper()): c for c in rppa.columns}
    gene_to_ab = {g: rppa_norm[ab] for g, ab in RPPA_MAP.items() if ab in rppa_norm}

    # Precompute within-cancer rank-INT RPPA z-scores
    rppa_z = pd.DataFrame(index=samples.index)
    for g, col in gene_to_ab.items():
        rppa_z[g] = rppa[col].groupby(samples["cancer"]).transform(lambda s: rank_int(s) if s.notna().sum() >= 10 else np.nan)

    # 1. In vivo TCGA tumor RPPA protein shift for missense carriers stratified by 3D burial class
    carriers = load_carriers()
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    is_mis = carriers["consequence"].fillna("").str.contains("missense") & (~carriers["consequence"].fillna("").str.contains(LOF_PATTERN))
    c_mis = carriers[carriers["qc_pass"].astype(bool) & rare & is_mis & carriers["patient"].isin(samples.index) & carriers["gene"].isin(gene_to_ab)].copy()
    c_mis["aa_pos"] = extract_aa_pos(c_mis["hgvsp"])
    c_mis = c_mis.dropna(subset=["aa_pos"]).copy()
    c_mis["aa_pos"] = c_mis["aa_pos"].astype(int)
    c_mis = c_mis.merge(struct, on=["gene", "aa_pos"], how="inner")
    c_mis["rppa_z"] = [rppa_z.at[p, g] if (p in rppa_z.index and g in rppa_z.columns) else np.nan for p, g in zip(c_mis["patient"], c_mis["gene"])]
    c_mis = c_mis.dropna(subset=["rppa_z"]).copy()
    c_mis["is_lof_gene"] = c_mis["gene"].map(panel["mechanism"]) == "LoF"
    c_mis = c_mis[c_mis["is_lof_gene"]].copy()

    # Join AlphaMissense / VCEP and exact locus DNA copy number + purity
    ai_path = TABLES / "tcga_vcep_ai_mave_scores.parquet"
    if ai_path.exists():
        ai = pd.read_parquet(ai_path)[["patient", "id", "am_score"]].drop_duplicates(["patient", "id"])
        c_mis = c_mis.merge(ai, on=["patient", "id"], how="left")
    else:
        c_mis["am_score"] = np.nan
    sh = pd.read_csv(RESULTS / "A4_second_hits_main.tsv", sep="\t")[["patient", "id", "abs_total_cn"]].drop_duplicates(["patient", "id"])
    c_mis = c_mis.merge(sh, on=["patient", "id"], how="left")
    c_mis["log2_cn"] = np.log2(pd.to_numeric(c_mis["abs_total_cn"], errors="coerce").clip(lower=0.25) / 2.0)
    c_mis["purity"] = c_mis["patient"].map(samples["abs_purity"])

    prot_rows = []
    for tier_lbl, tmask in [
        ("P/LP + VUS_PRI missense (LoF genes)", c_mis["tier"].isin(["P/LP", "VUS_PRI"])),
        ("P/LP missense only (LoF genes)", c_mis["tier"] == "P/LP"),
        ("VUS_PRI missense only (LoF genes)", c_mis["tier"] == "VUS_PRI"),
        ("High-AlphaMissense (>=0.792) missense", c_mis["am_score"] >= 0.792),
        ("Benign/Low-AM (<0.290) missense control", (c_mis["tier"] == "B/LB") | (c_mis["am_score"] <= 0.290)),
    ]:
        sub = c_mis[tmask].drop_duplicates(["patient", "gene"])
        for bcls in ("buried_core", "intermediate", "surface", "disordered"):
            g = sub[sub["burial_class"] == bcls]
            if len(g) < 3:
                continue
            vals = g["rppa_z"].to_numpy(float)
            # Variant-level mean (1 obs/unique variant) guards against recurrent-allele pseudo-replication
            vm = g.groupby("id")["rppa_z"].mean().to_numpy(float)
            t = stats.ttest_1samp(vals, 0.0)
            t_v = stats.ttest_1samp(vm, 0.0) if len(vm) >= 3 else None
            prot_rows.append({
                "variant_set": tier_lbl,
                "burial_class": bcls,
                "n_carrier_tumors": int(len(g)),
                "n_unique_variants": int(len(vm)),
                "mean_rppa_z": float(vals.mean()),
                "se": float(vals.std(ddof=1) / np.sqrt(len(vals))),
                "p_vs_zero": float(t.pvalue),
                "var_mean_rppa_z": float(vm.mean()),
                "var_se": float(vm.std(ddof=1) / np.sqrt(len(vm))) if len(vm) >= 2 else np.nan,
                "p_variant_level": float(t_v.pvalue) if t_v is not None else np.nan,
                "mean_contacts_10A": float(g["cb_contacts_10A"].mean()),
                "mean_plddt": float(g["plddt"].mean()),
            })
        # Primary adjusted contrast: buried_core vs surface+disordered with locus log2_cn + purity + gene FE + variant-clustered SEs!
        c_sub = sub[sub["burial_class"].isin(["buried_core", "surface", "disordered"])].dropna(subset=["log2_cn", "purity"]).copy()
        core_v = sub[sub["burial_class"] == "buried_core"].groupby("id")["rppa_z"].mean().to_numpy(float)
        surf_v = sub[sub["burial_class"].isin(["surface", "disordered"])].groupby("id")["rppa_z"].mean().to_numpy(float)
        if len(core_v) >= 4 and len(surf_v) >= 4 and len(c_sub) >= 12:
            c_sub["is_core"] = (c_sub["burial_class"] == "buried_core").astype(float)
            X_c = pd.concat([c_sub[["is_core", "log2_cn", "purity"]], pd.get_dummies(c_sub["gene"], drop_first=True).astype(float)], axis=1)
            fit_c = sm.OLS(c_sub["rppa_z"].astype(float), sm.add_constant(X_c)).fit(cov_type="cluster", cov_kwds={"groups": c_sub["id"]})
            wt_v = stats.ttest_ind(core_v, surf_v, equal_var=False)
            prot_rows.append({
                "variant_set": tier_lbl,
                "burial_class": "CONTRAST_core_minus_surface_idr_CN_geneFE_clustered",
                "n_carrier_tumors": int(len(c_sub)),
                "n_unique_variants": int(c_sub["id"].nunique()),
                "mean_rppa_z": float(fit_c.params["is_core"]),
                "se": float(fit_c.bse["is_core"]),
                "p_vs_zero": float(fit_c.pvalues["is_core"]),
                "var_mean_rppa_z": float(core_v.mean() - surf_v.mean()),
                "var_se": float(np.sqrt(core_v.var(ddof=1) / len(core_v) + surf_v.var(ddof=1) / len(surf_v))),
                "p_variant_level": float(wt_v.pvalue),
                "mean_contacts_10A": float(c_sub[c_sub["is_core"] == 1]["cb_contacts_10A"].mean()),
                "mean_plddt": float(c_sub[c_sub["is_core"] == 1]["plddt"].mean()),
            })
    prot_df = pd.DataFrame(prot_rows)
    prot_df.to_csv(RESULTS / "A5c_structural_protein_stability.tsv", sep="\t", index=False)

    # 2. In vitro MaveDB protein abundance (PTEN VAMP-seq, MLH1 abundance) vs activity/interaction across 3D burial!
    mave_struct_rows = []
    if MAVE_CACHE.exists():
        mave = pd.read_parquet(MAVE_CACHE)
        for urn, gene, assay_lbl in [
            ("urn:mavedb:00000102-0-1", "PTEN", "PTEN VAMP-seq (protein abundance)"),
            ("urn:mavedb:00000054-a-1", "PTEN", "PTEN lipid phosphatase (catalytic activity)"),
            ("urn:mavedb:00001218-a-1", "MLH1", "MLH1 cellular abundance"),
            ("urn:mavedb:00001218-a-2", "MLH1", "MLH1 PMS2-interaction"),
            ("urn:mavedb:00000050-a-1", "MSH2", "MSH2 HAP1 LOF"),
            ("urn:mavedb:00000068-a-1", "TP53", "TP53 Giacomelli Nutlin-3"),
            ("urn:mavedb:00001246-a-1", "STK11", "STK11 comprehensive missense"),
        ]:
            sm_df = mave[(mave["urn"] == urn) & (mave["key_type"] == "pro")].copy()
            sm_df["aa_pos"] = pd.to_numeric(sm_df["key"].str.extract(r"p\.[A-Za-z]{3}(\d+)[A-Za-z]{3}", expand=False), errors="coerce")
            sm_df = sm_df.dropna(subset=["aa_pos"]).copy()
            sm_df["aa_pos"] = sm_df["aa_pos"].astype(int)
            mm = sm_df.merge(struct[struct["gene"] == gene], on=["gene", "aa_pos"], how="inner")
            if len(mm) < 50:
                continue
            rho_c = stats.spearmanr(mm["cb_contacts_10A"], mm["damage_z"])
            rho_p = stats.spearmanr(mm["plddt"], mm["damage_z"])
            core = mm[mm["burial_class"] == "buried_core"]["damage_z"]
            surf = mm[mm["burial_class"] == "surface"]["damage_z"]
            idr = mm[mm["burial_class"] == "disordered"]["damage_z"]
            mave_struct_rows.append({
                "gene": gene,
                "assay": assay_lbl,
                "n_missense_mapped": int(len(mm)),
                "spearman_contacts10A_vs_damage": float(rho_c.statistic),
                "p_contacts": float(rho_c.pvalue),
                "spearman_plddt_vs_damage": float(rho_p.statistic),
                "mean_damage_buried_core": float(core.mean()) if len(core) else np.nan,
                "mean_damage_surface": float(surf.mean()) if len(surf) else np.nan,
                "mean_damage_disordered": float(idr.mean()) if len(idr) else np.nan,
                "core_minus_surface_z": float(core.mean() - surf.mean()) if (len(core) and len(surf)) else np.nan,
            })
    ms_df = pd.DataFrame(mave_struct_rows)
    ms_df.to_csv(RESULTS / "A5c_mave_abundance_vs_function_structure.tsv", sep="\t", index=False)

    # 3. ClinVar >=2* Pathogenic vs Benign missense 3D structural enrichment across the 30 modeled genes
    gn = pd.read_csv(GNOMAD_VAR, sep="\t", low_memory=False, usecols=["gene", "consequence", "hgvsp", "clinvar_sig", "clinvar_review"])
    gn = gn[gn["gene"].isin(set(struct["gene"])) & gn["consequence"].fillna("").str.contains("missense") & (~gn["consequence"].fillna("").str.contains(LOF_PATTERN))].copy()
    gn["cv"] = gn["clinvar_sig"].fillna("").map(clinvar_class)
    gn["stars"] = gn["clinvar_review"].fillna("").map(review_stars)
    gn = gn[(gn["stars"] >= 2) & gn["cv"].isin(["P", "LP", "B", "LB"])].copy()
    gn["aa_pos"] = extract_aa_pos(gn["hgvsp"])
    gn = gn.dropna(subset=["aa_pos"]).copy()
    gn["aa_pos"] = gn["aa_pos"].astype(int)
    gn = gn.merge(struct, on=["gene", "aa_pos"], how="inner")
    gn["is_plp"] = gn["cv"].isin(["P", "LP"])

    cv3d_rows = []
    for bcls in ("buried_core", "intermediate", "surface", "disordered"):
        in_b = gn["burial_class"] == bcls
        a = int((gn["is_plp"] & in_b).sum())
        b = int((gn["is_plp"] & ~in_b).sum())
        c_n = int((~gn["is_plp"] & in_b).sum())
        d_n = int((~gn["is_plp"] & ~in_b).sum())
        or_v, p_v = stats.fisher_exact([[a, b], [c_n, d_n]])
        cv3d_rows.append({
            "burial_class": bcls,
            "clinvar_plp_n": a,
            "clinvar_plp_frac": a / max(a + b, 1),
            "clinvar_blb_n": c_n,
            "clinvar_blb_frac": c_n / max(c_n + d_n, 1),
            "odds_ratio": float(or_v),
            "p": float(p_v),
        })
    cv3d_df = pd.DataFrame(cv3d_rows)
    cv3d_df.to_csv(RESULTS / "A5c_clinvar_3d_enrichment.tsv", sep="\t", index=False)

    summary = {
        "proteins_modeled_3d": int(struct["gene"].nunique()),
        "total_residues_modeled": int(len(struct)),
        "tcga_rppa_missense_mapped": int(len(c_mis)),
        "structural_rppa_results": prot_rows,
        "mave_abundance_vs_function": mave_struct_rows,
        "clinvar_3d_enrichment": cv3d_rows,
    }
    write_json(RESULTS / "A5c_summary.json", summary)
    print("=== A5c In Vivo Tumor RPPA Protein Destabilization by 3D Burial ===")
    print(prot_df.round(4).to_string(index=False))
    print("\n=== A5c In Vitro MaveDB Abundance vs Activity by 3D Burial ===")
    print(ms_df.round(4).to_string(index=False))
    print("\n=== A5c ClinVar >=2* Pathogenic vs Benign 3D Structural Enrichment ===")
    print(cv3d_df.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
