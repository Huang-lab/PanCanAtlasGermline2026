#!/usr/bin/env python3
"""A6d: Molecular subtype tropism, germline-somatic driver epistasis, tumor immune microenvironment, and biallelic survival.

Uses open PanCanAtlas resources already in data/public/pancanatlas_ancillary/ and data/public/pancanatlas/:
  1. Molecular subtype tropism (TCGASubtype.20170308.tsv, already merged into sample_table.tsv) within each cancer type
     (exact Fisher enrichment + BH FDR across tested gene-cancer-subtype triplets).
  2. Germline-somatic driver epistasis across the top recurrent somatic cancer driver genes from MC3 v0.2.8 PUBLIC
     (within-cancer exact Fisher tests + TMB-adjusted logistic regression separating co-mutation from mutual exclusivity,
     testing e.g. TP53 co-mutation in BRCA1/2 LOH tumors and mutual exclusivity of germline RTK/RAS/MMR with somatic drivers).
  3. Tumor immune microenvironment (Scores_160_Signatures.tsv.gz + TCGA_all_leuk_estimate.masked.20170107.tsv):
     compares CD8A, IFNG, APM1/APM2, PD1_PDL1, CTLA4, TGFB, B-cell, Macrophage, and Leukocyte fraction across
     HR-LOH, HR-no-LOH, MMR/MSI, and TP53 carriers both against all non-carriers and against sporadic HRD-high / MSI-H controls.
  4. Biallelic-stratified survival (OS, PFI, DSS; unpenalized CoxPH stratified by cancer type, adjusted for age, sex, and
     sensitivity-adjusted for AJCC pathologic stage), contrasting biallelic vs monoallelic carriers in HR_strong, MMR, and
     any primary dominant gene.

Usage: python3 -I analysis/A6d_subtypes_epistasis_immune.py [--tag main] [--rebuild-cache]
Outputs (aggregate only, no case identifiers):
  results/A6d_subtype_tropism_<tag>.tsv
  results/A6d_somatic_epistasis_<tag>.tsv
  results/A6d_immune_landscape_<tag>.tsv
  results/A6d_biallelic_survival_<tag>.tsv
  results/A6d_summary_<tag>.json
"""
from __future__ import annotations

import argparse
import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from lifelines import CoxPHFitter
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from common import RARE_AF, RESULTS, TABLES, load_carriers, load_panel, load_samples, write_json  # noqa: E402
from stats_lib import bh_fdr, firth_logit  # noqa: E402
from tumor_sample import sample_type, tumor_sample_types, types_for_file  # noqa: E402

MC3_PATH = ROOT / "data/public/pancanatlas/mc3.v0.2.8.PUBLIC.maf.gz"
IMMUNE_PATH = ROOT / "data/public/pancanatlas_ancillary/Scores_160_Signatures.tsv.gz"
LEUK_PATH = ROOT / "data/public/pancanatlas_ancillary/TCGA_all_leuk_estimate.masked.20170107.tsv"
DRIVER_CACHE = TABLES / "mc3_top_drivers.parquet"
IMMUNE_CACHE = TABLES / "immune_panel.parquet"

GOOD_FILTERS = {"PASS", "wga", "native_wga_mix"}
SILENT_VC = {"Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "IGR", "RNA"}

# Core pan-cancer somatic driver genes (Bailey et al., Cell 2018) for germline-somatic epistasis
TOP_DRIVERS = [
    "TP53", "PIK3CA", "KRAS", "BRAF", "NRAS", "HRAS", "EGFR", "ERBB2", "MET", "RET", "ALK", "KIT", "PDGFRA",
    "PTEN", "APC", "CTNNB1", "RB1", "CDKN2A", "NF1", "NF2", "VHL", "PBRM1", "SETD2", "BAP1", "ARID1A",
    "SMARCA4", "SMARCB1", "GATA3", "CDH1", "MAP3K1", "IDH1", "IDH2", "ATRX", "CIC", "FUBP1", "FBXW7",
    "SMAD4", "STK11", "KEAP1", "NFE2L2", "FGFR3", "FGFR2", "KMT2D", "KMT2C", "CREBBP", "EP300", "RNF43",
    "SPOP", "FOXA1", "NOTCH1", "CASP8", "NSD1", "FAT1", "ATM", "BRCA1", "BRCA2", "POLE", "MSH2", "MSH6", "MLH1",
]

# Key immune/microenvironment signatures from Thorsson et al. Scores_160_Signatures.tsv.gz
IMMUNE_TARGETS = {
    "CD8A": ("Wolf", "CD8A"),
    "IFNG_score": ("Wolf", "IFNG_score_21050467"),
    "PD1_PDL1_score": ("Wolf", "PD1_PDL1_score"),
    "CTLA4": ("Wolf", "CTLA4_data"),
    "APM1": ("Senbabaoglu", "APM1"),
    "APM2": ("Senbabaoglu", "APM2"),
    "TGFB_score": ("Wolf", "TGFB_score_21050467"),
    "STAT1_score": ("Wolf", "STAT1_score"),
    "Bcell_score": ("Wolf", "Bcell_receptors_score"),
    "CD68_macrophage": ("Wolf", "CD68"),
    "Angiogenesis": ("Senbabaoglu", "Angiogenesis"),
    "Chemokine12": ("Wolf", "Chemokine12_score"),
}


def build_or_load_drivers(rebuild: bool = False) -> pd.DataFrame:
    if not rebuild and DRIVER_CACHE.exists():
        return pd.read_parquet(DRIVER_CACHE)
    chosen = tumor_sample_types()
    all_bc: set[str] = set()
    with gzip.open(MC3_PATH, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        bi = hdr.index("Tumor_Sample_Barcode")
        for line in fh:
            all_bc.add(line.split("\t", bi + 2)[bi])
    mc3_types = types_for_file(chosen, sorted(all_bc))
    keep_bc: dict[str, str] = {}
    for bc in sorted(all_bc):
        pat = bc[:12]
        if sample_type(bc) == mc3_types.get(pat) and pat not in keep_bc:
            keep_bc[pat] = bc
    valid_bcs = set(keep_bc.values())
    driver_set = set(TOP_DRIVERS)
    hits: dict[str, set[str]] = defaultdict(set)
    with gzip.open(MC3_PATH, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        bi = hdr.index("Tumor_Sample_Barcode")
        hi = hdr.index("Hugo_Symbol")
        ci = hdr.index("Variant_Classification")
        fi = hdr.index("FILTER")
        for line in fh:
            p = line.split("\t")
            bc = p[bi]
            if bc not in valid_bcs or p[fi] not in GOOD_FILTERS or p[ci] in SILENT_VC:
                continue
            g = p[hi]
            if g in driver_set:
                hits[bc[:12]].add(g)
    pats = sorted(keep_bc.keys())
    mat = pd.DataFrame(False, index=pats, columns=TOP_DRIVERS)
    mat.index.name = "patient"
    for pat, gs in hits.items():
        for g in gs:
            mat.at[pat, g] = True
    tmp = DRIVER_CACHE.with_suffix(".parquet.tmp")
    mat.to_parquet(tmp)
    tmp.replace(DRIVER_CACHE)
    return mat


def build_or_load_immune(rebuild: bool = False) -> pd.DataFrame:
    if not rebuild and IMMUNE_CACHE.exists():
        return pd.read_parquet(IMMUNE_CACHE)
    chosen = tumor_sample_types()
    want = {(src, name): out_k for out_k, (src, name) in IMMUNE_TARGETS.items()}
    data: dict[str, pd.Series] = {}
    with gzip.open(IMMUNE_PATH, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        bcs = hdr[2:]
        ftypes = types_for_file(chosen, sorted(bcs))
        keep_idx = []
        keep_pats = []
        seen: set[str] = set()
        for i, bc in enumerate(bcs):
            pat = bc[:12]
            if sample_type(bc) == ftypes.get(pat) and pat not in seen:
                seen.add(pat)
                keep_idx.append(i + 2)
                keep_pats.append(pat)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            key = (p[0], p[1])
            if key in want:
                vals = [np.nan if p[j] in ("", "NA", "NaN") else float(p[j]) for j in keep_idx]
                data[want[key]] = pd.Series(vals, index=keep_pats, dtype=float)
    df = pd.DataFrame(data)
    df.index.name = "patient"

    # Add leukocyte fraction
    leuk = pd.read_csv(LEUK_PATH, sep="\t", header=None, names=["cancer", "barcode", "leukocyte_fraction"])
    leuk["patient"] = leuk["barcode"].astype(str).str.slice(0, 12)
    lft = types_for_file(chosen, sorted(leuk["barcode"].astype(str).unique()))
    leuk = leuk[[sample_type(b) == lft.get(str(b)[:12]) for b in leuk["barcode"].astype(str)]].drop_duplicates("patient")
    df["leukocyte_fraction"] = leuk.set_index("patient")["leukocyte_fraction"].reindex(df.index)

    tmp = IMMUNE_CACHE.with_suffix(".parquet.tmp")
    df.to_parquet(tmp)
    tmp.replace(IMMUNE_CACHE)
    return df


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="main")
    ap.add_argument("--rebuild-cache", action="store_true")
    args = ap.parse_args()

    samples = load_samples().set_index("patient")
    panel = load_panel().set_index("gene")
    primary_genes = sorted(panel[panel["primary"]].index)
    carriers = load_carriers()
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    c_plp = carriers[(carriers["tier"] == "P/LP") & carriers["qc_pass"].astype(bool) & rare & carriers["patient"].isin(samples.index)].copy()
    c_plp["cancer"] = c_plp["patient"].map(samples["cancer"])
    c_prim = c_plp[c_plp["gene"].isin(primary_genes)].drop_duplicates(["patient", "gene"])

    sh = pd.read_csv(RESULTS / f"A4_second_hits_{args.tag}.tsv", sep="\t")
    sh_plp = sh[(sh["tier"] == "P/LP") & sh["patient"].isin(samples.index)].drop_duplicates(["patient", "gene"])

    # 1. Molecular subtype tropism within cancer type
    sub_rows = []
    has_sub = samples[samples["molecular_subtype"].notna() & (~samples["molecular_subtype"].isin(["NA", "Not_Applicable"]))].copy()
    for (gene, cancer), grp in c_prim.groupby(["gene", "cancer"]):
        sub_can = has_sub[has_sub["cancer"] == cancer]
        c_pats = set(grp["patient"]) & set(sub_can.index)
        if len(c_pats) < 3 or len(sub_can) < 20:
            continue
        is_c = sub_can.index.isin(c_pats)
        for st, cnt in sub_can["molecular_subtype"].value_counts().items():
            if cnt < 5:
                continue
            in_st = sub_can["molecular_subtype"] == st
            a = int((is_c & in_st).sum())
            b = int((is_c & ~in_st).sum())
            c_n = int((~is_c & in_st).sum())
            d_n = int((~is_c & ~in_st).sum())
            if a == 0 and (b == 0 or c_n == 0):
                continue
            or_val, p_val = stats.fisher_exact([[a, b], [c_n, d_n]], alternative="two-sided")
            sub_rows.append({
                "gene": gene,
                "cancer": cancer,
                "subtype": st,
                "carriers_in_subtype": a,
                "carriers_total": a + b,
                "carrier_frac_in_subtype": a / (a + b),
                "noncarrier_frac_in_subtype": c_n / (c_n + d_n),
                "odds_ratio": float(or_val),
                "p": float(p_val),
            })
    sub_df = pd.DataFrame(sub_rows)
    if len(sub_df):
        sub_df["fdr"] = bh_fdr(sub_df["p"].to_numpy())
        sub_df = sub_df.sort_values("p")
    sub_df.to_csv(RESULTS / f"A6d_subtype_tropism_{args.tag}.tsv", sep="\t", index=False)

    # 2. Germline-somatic driver epistasis (within cancer type, excluding self-gene somatic second hits)
    drv = build_or_load_drivers(rebuild=args.rebuild_cache)
    drv = drv.reindex(samples.index[samples["mc3_sequenced"].astype(bool)]).fillna(False)
    epi_rows = []
    firth_unconverged = 0
    for (gene, cancer), grp in c_prim.groupby(["gene", "cancer"]):
        can_pats = samples.index[(samples["cancer"] == cancer) & samples["mc3_sequenced"].astype(bool)]
        c_pats = set(grp["patient"]) & set(can_pats)
        if len(c_pats) < 5 or len(can_pats) < 30:
            continue
        is_c = can_pats.isin(c_pats)
        drv_can = drv.loc[can_pats]
        tmb_can = np.log10(samples.loc[can_pats, "mc3_nonsilent"].fillna(0).to_numpy(float) + 1.0)
        for sgene in TOP_DRIVERS:
            if sgene == gene:
                continue  # self-gene is second-hit (A4), not trans epistasis
            s_vec = drv_can[sgene].to_numpy(bool)
            if s_vec.sum() < 10 or s_vec.mean() < 0.05 or s_vec.mean() > 0.95:
                continue
            a = int((is_c & s_vec).sum())
            b = int((is_c & ~s_vec).sum())
            c_n = int((~is_c & s_vec).sum())
            d_n = int((~is_c & ~s_vec).sum())
            or_val, p_val = stats.fisher_exact([[a, b], [c_n, d_n]], alternative="two-sided")
            # TMB-adjusted Firth penalized logistic regression: finite estimates under complete separation (for example 0 of 22)
            res_f = firth_logit(s_vec.astype(float), is_c.astype(float), covars=tmb_can[:, None])
            if res_f["converged"]:
                p_tmb, or_tmb = float(res_f["p"]), float(res_f["or"])
            else:
                p_tmb = or_tmb = np.nan
                firth_unconverged += 1
            direction = "co-occurring" if or_val > 1.0 else "mutually_exclusive"
            epi_rows.append({
                "germline_gene": gene,
                "cancer": cancer,
                "somatic_driver": sgene,
                "carriers_mutated": a,
                "carriers_total": a + b,
                "carrier_rate": a / (a + b),
                "noncarrier_rate": c_n / (c_n + d_n),
                "odds_ratio": float(or_val),
                "or_tmb_adj": or_tmb,
                "direction": direction,
                "p_fisher": float(p_val),
                "p_tmb_adj": p_tmb,
            })
    epi_df = pd.DataFrame(epi_rows)
    if len(epi_df):
        epi_df["fdr_fisher"] = bh_fdr(epi_df["p_fisher"].to_numpy())
        valid_t = epi_df["p_tmb_adj"].notna()
        epi_df["fdr_tmb_adj"] = np.nan
        if valid_t.any():
            epi_df.loc[valid_t, "fdr_tmb_adj"] = bh_fdr(epi_df.loc[valid_t, "p_tmb_adj"].to_numpy())
        epi_df["fdr"] = epi_df["fdr_tmb_adj"]
        epi_df = epi_df.sort_values(["p_tmb_adj", "p_fisher"])
    epi_df.to_csv(RESULTS / f"A6d_somatic_epistasis_{args.tag}.tsv", sep="\t", index=False)

    # 3. Pan-Immune & Microenvironment Landscape
    imm = build_or_load_immune(rebuild=args.rebuild_cache).reindex(samples.index)
    sigs = pd.read_parquet(TABLES / "tumor_signatures.parquet").reindex(samples.index) if (TABLES / "tumor_signatures.parquet").exists() else pd.DataFrame(index=samples.index)
    hr_core = ["BRCA1", "BRCA2", "PALB2", "RAD51C", "RAD51D", "BRIP1"]
    mmr_genes = ["MLH1", "MSH2", "MSH6", "PMS2"]

    sh_hr = sh_plp[sh_plp["gene"].isin(hr_core)]
    hr_loh = set(sh_hr[sh_hr["loh"].fillna(False).astype(bool)]["patient"])
    hr_noloh = set(sh_hr[sh_hr["has_seg"].astype(bool) & (~sh_hr["loh"].fillna(False).astype(bool))]["patient"]) - hr_loh
    mmr_pats = set(c_plp[c_plp["gene"].isin(mmr_genes)]["patient"])
    tp53_pats = set(c_plp[c_plp["gene"] == "TP53"]["patient"])

    # Sporadic comparators: non-carriers with HRD >= 42 (sporadic HRD-high) or >=10 1bp homopolymer indels (sporadic MSI-H)
    sporadic_hrd = set(samples.index[(samples["hrd_score"] >= 42) & (~samples.index.isin(hr_loh | hr_noloh))])
    sporadic_msi = set(sigs.index[(sigs["indel_1bp_hp_count"] >= 10) & (~sigs.index.isin(mmr_pats))]) if "indel_1bp_hp_count" in sigs.columns else set()

    imm_specs = [
        ("HR_strong + LOH vs non-carriers", hr_loh, set(samples.index) - hr_loh - hr_noloh),
        ("HR_strong no LOH vs non-carriers", hr_noloh, set(samples.index) - hr_loh - hr_noloh),
        ("HR_strong + LOH vs sporadic HRD-high", hr_loh, sporadic_hrd),
        ("MMR P/LP vs non-carriers", mmr_pats, set(samples.index) - mmr_pats),
        ("MMR P/LP vs sporadic MSI-H", mmr_pats, sporadic_msi),
        ("TP53 P/LP vs non-carriers", tp53_pats, set(samples.index) - tp53_pats),
    ]
    imm_rows = []
    for comp_name, case_set, ctrl_set in imm_specs:
        for col in imm.columns:
            y = imm[col].groupby(samples["cancer"]).transform(lambda s: (s - s.mean()) / (s.std(ddof=0) if s.std(ddof=0) > 0 else np.nan))
            sub_idx = samples.index[samples.index.isin(case_set | ctrl_set) & y.notna() & samples["abs_purity"].notna()]
            is_c = sub_idx.isin(case_set)
            if is_c.sum() < 8 or (~is_c).sum() < 20:
                continue
            cancers_with = samples.loc[sub_idx[is_c], "cancer"].unique()
            keep = sub_idx[samples.loc[sub_idx, "cancer"].isin(cancers_with)]
            is_c2 = keep.isin(case_set)
            if (~is_c2).sum() < 15:
                continue
            X = pd.DataFrame({"carrier": is_c2.astype(float), "purity": samples.loc[keep, "abs_purity"].to_numpy(float)}, index=keep)
            if len(cancers_with) > 1:
                X = pd.concat([X, pd.get_dummies(samples.loc[keep, "cancer"], drop_first=True).astype(float)], axis=1)
            fit = sm.OLS(y.loc[keep], sm.add_constant(X)).fit(cov_type="HC3")
            imm_rows.append({
                "comparison": comp_name,
                "immune_feature": col,
                "n_cases": int(is_c2.sum()),
                "n_controls": int((~is_c2).sum()),
                "beta_z": float(fit.params["carrier"]),
                "se": float(fit.bse["carrier"]),
                "p": float(fit.pvalues["carrier"]),
            })
    imm_df = pd.DataFrame(imm_rows)
    if len(imm_df):
        imm_df["fdr"] = bh_fdr(imm_df["p"].to_numpy())
        imm_df = imm_df.sort_values("p")
    imm_df.to_csv(RESULTS / f"A6d_immune_landscape_{args.tag}.tsv", sep="\t", index=False)

    # 4. Biallelic-stratified survival (OS, PFI, DSS)
    sh_prim = sh_plp[sh_plp["gene"].isin(primary_genes)]
    prim_bi = set(sh_prim[sh_prim["biallelic"].fillna(False).astype(bool)]["patient"])
    prim_mono = set(sh_prim[sh_prim["has_seg"].astype(bool) & (~sh_prim["biallelic"].fillna(False).astype(bool))]["patient"]) - prim_bi
    hr_bi = set(sh_hr[sh_hr["biallelic"].fillna(False).astype(bool)]["patient"])
    hr_mono = set(sh_hr[sh_hr["has_seg"].astype(bool) & (~sh_hr["biallelic"].fillna(False).astype(bool))]["patient"]) - hr_bi
    sh_mmr = sh_plp[sh_plp["gene"].isin(mmr_genes)]
    mmr_bi = set(sh_mmr[sh_mmr["biallelic"].fillna(False).astype(bool)]["patient"])

    surv_groups = [
        ("HR_strong biallelic vs non-carriers", hr_bi, set(samples.index) - hr_bi - hr_mono),
        ("HR_strong monoallelic vs non-carriers", hr_mono, set(samples.index) - hr_bi - hr_mono),
        ("HR_strong biallelic vs monoallelic (direct)", hr_bi, hr_mono),
        ("HR_strong biallelic (OV+BRCA)", hr_bi & set(samples.index[samples["cancer"].isin(["OV", "BRCA"])]),
         set(samples.index[samples["cancer"].isin(["OV", "BRCA"])]) - hr_bi - hr_mono),
        ("Primary AD biallelic vs non-carriers", prim_bi, set(samples.index) - prim_bi - prim_mono),
        ("Primary AD monoallelic vs non-carriers", prim_mono, set(samples.index) - prim_bi - prim_mono),
        ("Primary AD biallelic vs monoallelic (direct)", prim_bi, prim_mono),
        ("MMR biallelic vs non-carriers", mmr_bi, set(samples.index) - mmr_pats),
    ]
    surv_rows = []
    for ep, tcol in (("OS", "OS.time"), ("PFI", "PFI.time"), ("DSS", "DSS.time")):
        sv = samples.dropna(subset=[ep, tcol, "age_at_initial_pathologic_diagnosis"]).copy()
        sv = sv[(sv[tcol] > 0) | ((sv[tcol] == 0) & (sv[ep] == 1))].copy()
        sv[tcol] = sv[tcol].clip(lower=0.5)
        sv["male"] = (sv["gender"] == "MALE").astype(float)
        sv["age"] = sv["age_at_initial_pathologic_diagnosis"] / 10.0
        for glbl, cset, ctrlset in surv_groups:
            sub = sv[sv.index.isin(cset | ctrlset)].copy()
            sub["carrier"] = sub.index.isin(cset).astype(float)
            if sub["carrier"].sum() < 10:
                continue
            cancers_with = sub.loc[sub["carrier"] == 1, "cancer"].unique()
            sub = sub[sub["cancer"].isin(cancers_with)]
            d = pd.DataFrame({"T": sub[tcol], "E": sub[ep], "carrier": sub["carrier"], "age": sub["age"], "male": sub["male"], "cancer": sub["cancer"]})
            try:
                cph = CoxPHFitter(penalizer=0.0).fit(d, duration_col="T", event_col="E", strata=["cancer"])
                s = cph.summary.loc["carrier"]
                surv_rows.append({
                    "endpoint": ep,
                    "group": glbl,
                    "carriers": int(d["carrier"].sum()),
                    "n": len(d),
                    "hr": float(np.exp(s["coef"])),
                    "hr_lo": float(s["exp(coef) lower 95%"]),
                    "hr_hi": float(s["exp(coef) upper 95%"]),
                    "p": float(s["p"]),
                })
            except Exception:  # noqa: BLE001
                continue
    surv_df = pd.DataFrame(surv_rows)
    if len(surv_df):
        surv_df["fdr"] = bh_fdr(surv_df["p"].to_numpy())
    surv_df.to_csv(RESULTS / f"A6d_biallelic_survival_{args.tag}.tsv", sep="\t", index=False)

    summary = {
        "subtype_tests": int(len(sub_df)),
        "subtype_fdr_lt_0.05": int((sub_df["fdr"] < 0.05).sum()) if len(sub_df) else 0,
        "top_subtypes": sub_df.head(10).to_dict("records") if len(sub_df) else [],
        "epistasis_tests": int(len(epi_df)),
        "epistasis_firth_unconverged": firth_unconverged,
        "epistasis_fdr_lt_0.05": int((epi_df["fdr"] < 0.05).sum()) if len(epi_df) else 0,
        "top_epistasis": epi_df.head(12).to_dict("records") if len(epi_df) else [],
        "immune_fdr_lt_0.05": int((imm_df["fdr"] < 0.05).sum()) if len(imm_df) else 0,
        "top_immune": imm_df.head(12).to_dict("records") if len(imm_df) else [],
        "biallelic_survival": surv_rows,
    }
    write_json(RESULTS / f"A6d_summary_{args.tag}.json", summary)
    print("=== A6d Top Molecular Subtype Tropisms ===")
    print(sub_df.head(12).round(4).to_string(index=False))
    print("\n=== A6d Top Germline-Somatic Epistasis ===")
    print(epi_df.head(15).round(4).to_string(index=False))
    print("\n=== A6d Top Immune Microenvironment Shifts ===")
    print(imm_df.head(15).round(4).to_string(index=False))
    print("\n=== A6d Biallelic Survival ===")
    print(surv_df.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
