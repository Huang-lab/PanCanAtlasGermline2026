#!/usr/bin/env python3
"""A16b: MaveDB SGE/DMS atlas (17 genes, 21 assays, more than 150,000 variants), ClinGen SVI OddsPath (PS3/BS3), and symmetric engine+MAVE track.

Expands A16 (9 genes) to 17 hereditary cancer predisposition genes using the 2024-2026 MaveDB SGE/DMS release
(scripts/09_fetch_mavedb.py), including BAP1 SGE (18k), expanded BRCA2 exons 15-26 SGE (7k), BARD1 SGE (11k),
RAD51D SGE (5.4k), XRCC2 SGE (3.7k), MLH1 cellular abundance & PMS2 interaction (5k each), PTEN VAMP-seq protein
abundance (5.5k), TSC2 combined (9.5k), STK11 missense (9k), ClinVar-free TP53 Giacomelli (8.3k), PALB2 SGE + mES,
RAD51C SGE, VHL SGE, BRCA1 SGE, MSH2 HAP1, CHEK2 yeast complementation, and SMARCB1 domainome.

Evaluates:
  1. Per-assay ClinVar 2* AUC, orientation verification, and ClinGen SVI Brnich et al. OddsPath (PS3 / BS3 evidence strengths)
     computed on gnomAD v4.1 panel variants (strictly out-of-sample from TCGA). The OddsPath thresholds come from the same
     ClinVar B/LB variants whose false calls are then counted, so the counts of this table are in-sample; the out-of-fold
     version used for benchmarking is in A17b.
  2. Tumor-evidence validation of the matched variants (A10 composite & individual lines vs experimental MAVE damage_z with
     gene fixed effects and HC3 robust SEs, excluding ClinVar-trained TP53 by default).
  3. Direct in vitro vs in vivo protein-abundance validation (PTEN VAMP-seq & MLH1 abundance vs TCGA tumor RPPA/RNA).
  4. Symmetric `engine+MAVE` classification track on BOTH TCGA cases and gnomAD v4.1 controls:
     how many missense ClinVar P/LP and TCGA VUS are resolved by calibrated MAVE PS3/BS3 without ClinVar lookup,
     and whether MAVE-damaging VUS in TCGA show excess burden over gnomAD and tumor LOH enrichment!

Usage: python3 -I analysis/A16b_mave_calibrated_track.py
Outputs (aggregate & sanitized only, no case identifiers):
  results/A16b_mave_assay_oddspath.tsv
  results/A16b_expanded_functional_validation.tsv
  results/A16b_mave_vus_reclassification.tsv
  results/A16b_summary.json
"""
from __future__ import annotations

import json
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
from common import LOF_PATTERN, RARE_AF, RESULTS, TABLES, is_genic, load_carriers, load_panel, load_samples, load_variant_evidence, off_mechanism, strip_prefix, write_json  # noqa: E402
from stats_lib import oddspath_calibration, oddspath_strength, poisson_binomial_sf  # noqa: E402

ASSAYS = ROOT / "data/public/functional_assays"
CAND = ROOT / "data/controlled_derived/stage4/candidates.tsv.gz"
GNOMAD_VAR = TABLES / "gnomad_panel_variants.tsv.gz"
MAVE_CACHE = TABLES / "mave_panel_scores.parquet"

# Assay registry: (urn, gene, key_type, score_col, assay_role, expected_higher_is_damaging)
# Orientation (higher = more damaging vs lower = more damaging) is verified empirically against ClinVar 2* P/LP vs B/LB
# and synonymous vs stop-gain codons; expected_higher_is_damaging is audited on every run.
ASSAY_SPECS = [
    ("urn:mavedb:00000097-0-2", "BRCA1", "nt", "score", "primary_sge", False),
    ("urn:mavedb:00001279-a-1", "BRCA2", "nt", "score", "primary_sge", False),
    ("urn:mavedb:00001263-a-2", "BRCA2", "nt", "score", "supplement_sge", False),
    ("urn:mavedb:00001259-a-2", "PALB2", "nt", "score", "primary_sge", False),
    ("urn:mavedb:00001278-a-1", "PALB2", "pro", "score", "supplement_dms", False),
    ("urn:mavedb:00000673-0-1", "RAD51C", "nt", "score", "primary_sge", False),
    ("urn:mavedb:00001260-a-2", "RAD51D", "nt", "score", "primary_sge", False),
    ("urn:mavedb:00001250-a-3", "BARD1", "nt", "score", "primary_sge", False),
    ("urn:mavedb:00001264-a-2", "XRCC2", "nt", "score", "primary_sge", False),
    ("urn:mavedb:00000662-0-1", "BAP1", "nt", "score", "primary_sge", False),
    ("urn:mavedb:00000675-a-1", "VHL", "nt", "score", "primary_sge", False),
    ("urn:mavedb:00000050-a-1", "MSH2", "pro", "score", "primary_dms", True),
    ("urn:mavedb:00001218-a-1", "MLH1", "pro", "score", "abundance_dms", False),
    ("urn:mavedb:00001218-a-2", "MLH1", "pro", "score", "primary_interaction_dms", False),
    ("urn:mavedb:00000054-a-1", "PTEN", "pro", "score", "primary_dms", False),
    ("urn:mavedb:00000102-0-1", "PTEN", "pro", "score", "abundance_vampseq", False),
    ("urn:mavedb:00001203-a-1", "CHEK2", "nt", "RCS_this_SNV", "primary_dms", False),
    ("urn:mavedb:00000068-a-1", "TP53", "pro", "score", "primary_dms_clinvar_free", False),
    ("urn:mavedb:00001267-0-3", "TSC2", "pro", "score", "primary_dms", False),
    ("urn:mavedb:00001246-a-1", "STK11", "pro", "score", "primary_dms", False),
    ("urn:mavedb:00001056-a-1", "SMARCB1", "pro", "score", "primary_dms", False),
]


def load_one_assay(urn: str, gene: str, key: str, score_col: str, higher_is_damaging: bool) -> pd.DataFrame | None:
    p = ASSAYS / f"{urn.replace(':', '_')}.csv"
    if not p.exists():
        return None
    d = pd.read_csv(p, low_memory=False)
    col = "hgvs_pro" if key == "pro" else "hgvs_nt"
    if col not in d.columns or score_col not in d.columns:
        return None
    d = d.dropna(subset=[col, score_col]).copy()
    d["key"] = strip_prefix(d[col])
    pref = "p." if key == "pro" else "c."
    d = d[d["key"].str.startswith(pref)].drop_duplicates("key")
    vals = pd.to_numeric(d[score_col], errors="coerce")
    d = d[vals.notna()].copy()
    raw = vals[vals.notna()].to_numpy(float)
    dam = raw if higher_is_damaging else -raw
    sd = float(np.std(dam, ddof=1))
    if sd == 0 or not np.isfinite(sd):
        return None
    d["raw_score"] = raw
    d["damage_z"] = (dam - float(np.mean(dam))) / sd
    d["gene"] = gene
    d["key_type"] = key
    d["urn"] = urn
    return d[["urn", "gene", "key", "key_type", "raw_score", "damage_z"]]


def gate_missense_assay_points(
    ps3_pts: int, bs3_pts: int, auc_mis: float, n_mis_pos: int, n_mis_neg: int, min_auc: float = 0.60,
) -> tuple[int, int]:
    """Zero PS3/BS3 points for missense variants when an assay has >=2 pos and >=2 neg missense controls and chance-level missense AUC."""
    if n_mis_pos >= 2 and n_mis_neg >= 2 and (not np.isfinite(auc_mis) or auc_mis < min_auc):
        return 0, 0
    return int(ps3_pts), int(bs3_pts)


def filter_qualifying_vus_carriers(carriers: pd.DataFrame, panel: pd.DataFrame, sample_ids) -> pd.DataFrame:
    """Filter TCGA rare QC-pass primary-gene VUS carriers symmetrically with gnomAD VUS (excluding ambiguous and off-mechanism calls)."""
    panel_idx = panel.set_index("gene") if "gene" in panel.columns else panel
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    mask = (
        carriers["qc_pass"].astype(bool)
        & rare
        & carriers["tier"].isin(["VUS", "VUS_PRI"])
        & carriers["patient"].isin(sample_ids)
    )
    if "allele_status" in carriers.columns:
        mask = mask & (carriers["allele_status"] != "ambiguous")
    if "consequence" in carriers.columns:
        mask = mask & (~off_mechanism(carriers["gene"], carriers["consequence"], carriers.get("hgvsp")))
    out = carriers[mask].copy()
    out["primary"] = out["gene"].map(panel_idx["primary"]).fillna(False).astype(bool)
    return out[out["primary"]].copy()


def expected_multigene_vus_carriers(sub_g: pd.DataFrame, gcounts: dict[str, int]) -> float:
    """Ancestry-matched expected carriers across independent genes: sum_grp N_grp * [1 - prod_gene (1 - min(q_{gene,grp}, 0.5))^2]."""
    if sub_g.empty:
        return 0.0
    exp_c = 0.0
    for grp, n_g in gcounts.items():
        af_col = f"af_{grp}" if f"af_{grp}" in sub_g.columns else "af_all"
        q_by_gene = np.array(
            [min(float(s.fillna(0.0).sum()), 0.5) for _, s in sub_g.groupby("gene", sort=False)[af_col]],
            dtype=float,
        )
        p_any = 1.0 - float(np.prod((1.0 - q_by_gene) ** 2))
        exp_c += float(n_g) * p_any
    return exp_c


def main() -> int:
    panel = load_panel().set_index("gene")
    # Load gnomAD v4.1 panel variants to calibrate every MAVE assay empirically against ClinVar >=2* truth
    gn = pd.read_csv(
        GNOMAD_VAR,
        sep="\t",
        low_memory=False,
        usecols=["id", "gene", "consequence", "hgvsc", "hgvsp", "acmg", "acmg_criteria", "clinvar_sig", "clinvar_review", "tier",
                 "AC", "AN", "AC_afr", "AN_afr", "AC_amr", "AN_amr", "AC_asj", "AN_asj", "AC_eas", "AN_eas",
                 "AC_fin", "AN_fin", "AC_mid", "AN_mid", "AC_nfe", "AN_nfe", "AC_sas", "AN_sas"],
    )
    gn = gn[gn["gene"].isin(panel.index) & is_genic(gn["consequence"])].copy()
    gn["af_all"] = gn["AC"] / gn["AN"].replace(0, np.nan)
    pop_af_cols = []
    for pop in ("afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas"):
        col = f"af_{pop}"
        gn[col] = gn[f"AC_{pop}"] / gn[f"AN_{pop}"].replace(0, np.nan)
        pop_af_cols.append(col)
    gn["gnomad_max_af"] = gn[pop_af_cols].max(axis=1)
    gn["pro_key"] = strip_prefix(gn["hgvsp"].fillna(""))
    gn["nt_key"] = strip_prefix(gn["hgvsc"].fillna(""))
    gn["cv"] = gn["clinvar_sig"].fillna("").map(clinvar_class)
    gn["stars"] = gn["clinvar_review"].fillna("").map(review_stars)
    gn["lof"] = gn["consequence"].fillna("").str.contains(LOF_PATTERN)
    gn["missense"] = gn["consequence"].fillna("").str.contains("missense") & ~gn["lof"]
    gn["off_mech"] = off_mechanism(gn["gene"], gn["consequence"], gn["hgvsp"])

    assay_rows = []
    calibrated_tables = []
    for urn, gene, key, scol, role, exp_higher in ASSAY_SPECS:
        adf = load_one_assay(urn, gene, key, scol, exp_higher)
        if adf is None or len(adf) < 50:
            continue
        kcol = "pro_key" if key == "pro" else "nt_key"
        sub_gn = gn[gn["gene"] == gene]
        m = sub_gn.merge(adf, left_on=kcol, right_on="key", how="inner")
        ref = m[(m["stars"] >= 2) & m["cv"].isin(["P", "LP", "B", "LB"])].copy()
        pos = ref[ref["cv"].isin(["P", "LP"])]
        neg = ref[ref["cv"].isin(["B", "LB"])]
        # Verify orientation automatically if ClinVar 2* P/LP and B/LB both exist
        flipped = False
        if len(pos) >= 3 and len(neg) >= 5:
            if pos["damage_z"].median() < neg["damage_z"].median():
                adf["damage_z"] = -adf["damage_z"]
                m["damage_z"] = -m["damage_z"]
                ref["damage_z"] = -ref["damage_z"]
                pos = ref[ref["cv"].isin(["P", "LP"])]
                neg = ref[ref["cv"].isin(["B", "LB"])]
                flipped = True
        auc_all = float(stats.mannwhitneyu(pos["damage_z"], neg["damage_z"]).statistic / (len(pos) * len(neg))) if (len(pos) >= 2 and len(neg) >= 2) else np.nan
        pos_m, neg_m = pos[pos["missense"]], neg[neg["missense"]]
        auc_mis = float(stats.mannwhitneyu(pos_m["damage_z"], neg_m["damage_z"]).statistic / (len(pos_m) * len(neg_m))) if (len(pos_m) >= 2 and len(neg_m) >= 2) else np.nan

        cal = oddspath_calibration(pos["damage_z"], neg["damage_z"])
        thr_abn, thr_nrm, op_abn, op_nrm, tp, fp = cal["thr_abn"], cal["thr_nrm"], cal["op_abn"], cal["op_nrm"], cal["tp"], cal["fp"]
        ps3_code, ps3_pts = oddspath_strength(op_abn)
        bs3_code, bs3_pts = oddspath_strength(op_nrm)
        ps3_mis, bs3_mis = gate_missense_assay_points(ps3_pts, bs3_pts, auc_mis, len(pos_m), len(neg_m))
        assay_rows.append({
            "urn": urn,
            "gene": gene,
            "role": role,
            "key_type": key,
            "n_assay_variants": int(len(adf)),
            "gnomad_matched": int(len(m)),
            "clinvar2_plp": int(len(pos)),
            "clinvar2_blb": int(len(neg)),
            "auc_all": auc_all,
            "auc_missense": auc_mis,
            "flipped_orientation": flipped,
            "abn_z_threshold": thr_abn,
            "tp_abn": tp,
            "fp_abn": fp,
            "oddspath_pathogenic": op_abn,
            "ps3_code": ps3_code,
            "ps3_points": ps3_pts,
            "ps3_points_missense": ps3_mis,
            "oddspath_benign": op_nrm,
            "bs3_code": bs3_code,
            "bs3_points": bs3_pts,
            "bs3_points_missense": bs3_mis,
        })
        adf["role"] = role
        adf["abn_z_threshold"] = thr_abn
        adf["nrm_z_threshold"] = thr_nrm
        adf["ps3_points"] = ps3_pts
        adf["bs3_points"] = bs3_pts
        adf["ps3_points_missense"] = ps3_mis
        adf["bs3_points_missense"] = bs3_mis
        adf["mave_call"] = np.where(adf["damage_z"] >= thr_abn, "abnormal", np.where(adf["damage_z"] <= thr_nrm, "normal", "indeterminate"))
        calibrated_tables.append(adf)

    assay_df = pd.DataFrame(assay_rows)
    assay_df.to_csv(RESULTS / "A16b_mave_assay_oddspath.tsv", sep="\t", index=False)

    # Save unified primary-assay MAVE lookup cache for downstream A17b & portal (1 score per gene+key, prioritizing primary_sge/primary_dms)
    role_prio = {"primary_sge": 0, "primary_dms": 1, "primary_interaction_dms": 2, "primary_dms_clinvar_free": 3,
                 "supplement_sge": 4, "supplement_dms": 5, "abundance_vampseq": 6, "abundance_dms": 7}
    all_mave = pd.concat(calibrated_tables, ignore_index=True)
    all_mave["prio"] = all_mave["role"].map(role_prio).fillna(9)
    all_mave.to_parquet(MAVE_CACHE, index=False)

    # ------------------------------------------------------------------
    # 2. Tumor evidence validation of the MaveDB-matched variants (A10 vs MAVE damage_z)
    # ------------------------------------------------------------------
    ev = load_variant_evidence().drop(columns=["hgvsp"], errors="ignore")
    cand_parts = []
    ev_ids = set(ev["id"])
    for chunk in pd.read_csv(CAND, sep="\t", usecols=["id", "hgvsc", "hgvsp", "clinvar_sig", "clinvar_review"], chunksize=100_000, low_memory=False):
        cand_parts.append(chunk[chunk["id"].isin(ev_ids)])
    cmeta = pd.concat(cand_parts).drop_duplicates("id")
    v = ev.merge(cmeta, on="id", how="left")
    v["pro_key"] = strip_prefix(v["hgvsp"].fillna(""))
    v["nt_key"] = strip_prefix(v["hgvsc"].fillna(""))
    v["lof"] = v["consequence"].astype(str).str.contains(LOF_PATTERN)
    v["missense"] = v["consequence"].astype(str).str.contains("missense") & ~v["lof"]
    id_p = v["id"].str.split(":", expand=True)
    v["is_snv"] = (id_p[3].str.len() == 1) & (id_p[4].str.len() == 1)

    # Match each TCGA variant to the highest-priority primary assay (excluding abundance-only assays from main functional pool)
    prim_mave = all_mave[~all_mave["role"].isin(["abundance_vampseq", "abundance_dms"])].sort_values("prio")
    matched_list = []
    for key_type, vcol in (("nt", "nt_key"), ("pro", "pro_key")):
        sub_m = prim_mave[prim_mave["key_type"] == key_type].drop_duplicates(["gene", "key"])
        mm = v.merge(sub_m, left_on=["gene", vcol], right_on=["gene", "key"], how="inner")
        matched_list.append(mm)
    matched = pd.concat(matched_list, ignore_index=True).sort_values("prio").drop_duplicates("id")

    val_rows = []
    for name, sub, adj_lof in [
        ("MaveDB-matched missense (ClinVar-free)", matched[matched["missense"]], False),
        ("MaveDB-matched SNVs", matched[matched["is_snv"]], False),
        ("MaveDB-matched variants (LoF-adjusted)", matched, True),
    ]:
        if len(sub) < 20:
            continue
        X = pd.get_dummies(sub["gene"], drop_first=True).astype(float)
        if adj_lof:
            X["lof"] = sub["lof"].astype(float)
        X["n_evidence"] = sub["n_evidence"].astype(float)
        fit = sm.OLS(sub["damage_z"].astype(float), sm.add_constant(X)).fit(cov_type="HC3")
        row = {
            "set": name,
            "variants": int(len(sub)),
            "genes": int(sub["gene"].nunique()),
            "beta_composite_per_line": float(fit.params["n_evidence"]),
            "se_composite": float(fit.bse["n_evidence"]),
            "p_composite": float(fit.pvalues["n_evidence"]),
        }
        for line in ("E_loh", "E_expr", "E_som", "E_freq"):
            Xl = pd.get_dummies(sub["gene"], drop_first=True).astype(float)
            if adj_lof:
                Xl["lof"] = sub["lof"].astype(float)
            Xl["line"] = sub[line].astype(float)
            fl = sm.OLS(sub["damage_z"].astype(float), sm.add_constant(Xl)).fit(cov_type="HC3")
            row[f"beta_{line}"] = float(fl.params["line"])
            row[f"p_{line}"] = float(fl.pvalues["line"])
            row[f"p_{line}_bonf"] = float(min(1.0, 4.0 * fl.pvalues["line"]))
        val_rows.append(row)
    val_df = pd.DataFrame(val_rows)
    val_df.to_csv(RESULTS / "A16b_expanded_functional_validation.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 3. Symmetric MAVE-Damaging VUS Burden & Tumor LOH in TCGA vs gnomAD
    # ------------------------------------------------------------------
    samples = load_samples().set_index("patient")
    carriers = load_carriers()
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    c_vus = filter_qualifying_vus_carriers(carriers, panel, samples.index)
    c_vus["pro_key"] = strip_prefix(c_vus["hgvsp"].fillna(""))
    c_vus["nt_key"] = strip_prefix(c_vus["hgvsc"].fillna(""))
    c_vus["lof"] = c_vus["consequence"].fillna("").str.contains(LOF_PATTERN)
    c_vus["missense"] = c_vus["consequence"].fillna("").str.contains("missense") & ~c_vus["lof"]

    # Match TCGA VUS carriers and gnomAD VUS variants identically to primary MAVE assays with PS3 >= Supporting (ps3_points >= 1)
    good_mave = prim_mave[prim_mave["ps3_points"] >= 1].copy()
    m_tcga_parts = []
    m_gn_parts = []
    gn_vus = gn[gn["gene"].map(panel["primary"]).fillna(False) & (~gn["off_mech"]) & gn["tier"].isin(["VUS", "VUS_PRI"]) & (gn["gnomad_max_af"].isna() | (gn["gnomad_max_af"] <= RARE_AF))].copy()
    for kt, col in (("nt", "nt_key"), ("pro", "pro_key")):
        sub_m = good_mave[good_mave["key_type"] == kt].drop_duplicates(["gene", "key"])
        m_tcga_parts.append(c_vus.merge(sub_m, left_on=["gene", col], right_on=["gene", "key"], how="inner"))
        m_gn_parts.append(gn_vus.merge(sub_m, left_on=["gene", col], right_on=["gene", "key"], how="inner"))
    tcga_mave_vus = pd.concat(m_tcga_parts, ignore_index=True).sort_values("prio").drop_duplicates(["patient", "id"])
    gn_mave_vus = pd.concat(m_gn_parts, ignore_index=True).sort_values("prio").drop_duplicates("id")
    tcga_mave_vus = tcga_mave_vus[~(tcga_mave_vus["missense"] & (tcga_mave_vus["ps3_points_missense"] < 1))].copy()
    gn_mave_vus = gn_mave_vus[~(gn_mave_vus["missense"] & (gn_mave_vus["ps3_points_missense"] < 1))].copy()

    # Join TCGA VUS LOH from A4_second_hits_main.tsv
    sh = pd.read_csv(RESULTS / "A4_second_hits_main.tsv", sep="\t")[["patient", "id", "has_seg", "loh", "baseline_loh", "somatic_hit"]].drop_duplicates(["patient", "id"])
    tcga_mave_vus = tcga_mave_vus.merge(sh, on=["patient", "id"], how="left")

    gcounts = samples["gnomad_group"].value_counts().to_dict()
    reclass_rows = []
    for call_cls in ("abnormal", "indeterminate", "normal"):
        sub_t = tcga_mave_vus[tcga_mave_vus["mave_call"] == call_cls].drop_duplicates(["patient", "gene"])
        sub_g = gn_mave_vus[gn_mave_vus["mave_call"] == call_cls]
        # Compute ancestry-matched expected carriers of VUS in this MAVE class across independent genes
        exp_c = expected_multigene_vus_carriers(sub_g, gcounts)
        obs_c = int(sub_t["patient"].nunique())
        p_burd = float(stats.poisson.sf(obs_c - 1, exp_c)) if (obs_c > 0 and exp_c > 0) else 1.0
        ev_loh = sub_t[sub_t["has_seg"].fillna(False).astype(bool) & sub_t["baseline_loh"].notna()]
        obs_l = int(ev_loh["loh"].fillna(False).astype(bool).sum())
        exp_l = float(ev_loh["baseline_loh"].sum())
        p_l = float(poisson_binomial_sf(obs_l, ev_loh["baseline_loh"].to_numpy(float))) if obs_l > 0 else 1.0
        reclass_rows.append({
            "mave_vus_class": call_cls,
            "unique_tcga_vus_alleles": int(sub_t["id"].nunique()),
            "tcga_carriers_obs": obs_c,
            "gnomad_carriers_exp": exp_c,
            "burden_obs_over_exp": obs_c / exp_c if exp_c > 0 else np.nan,
            "p_burden": p_burd,
            "loh_evaluable": int(len(ev_loh)),
            "loh_obs": obs_l,
            "loh_exp": exp_l,
            "loh_fold": obs_l / exp_l if exp_l > 0 else np.nan,
            "p_loh": p_l,
            "somatic_hits": int(sub_t["somatic_hit"].fillna(False).astype(bool).sum()),
        })
    reclass_df = pd.DataFrame(reclass_rows)
    reclass_df.to_csv(RESULTS / "A16b_mave_vus_reclassification.tsv", sep="\t", index=False)

    # 4. In vitro abundance (PTEN VAMP-seq, MLH1 abundance) vs TCGA tumor RNA & RPPA
    rppa = pd.read_parquet(TABLES / "rppa_panel.parquet").reindex(samples.index)
    expr = pd.read_parquet(TABLES / "expr_panel.parquet").reindex(samples.index)
    ab_checks = {}
    for g, urn, ab_col in [("PTEN", "urn:mavedb:00000102-0-1", "PTEN"), ("MLH1", "urn:mavedb:00001218-a-1", None)]:
        sub_m = all_mave[all_mave["urn"] == urn].drop_duplicates("key")
        sub_c = carriers[(carriers["gene"] == g) & carriers["qc_pass"].astype(bool) & rare & carriers["patient"].isin(samples.index)].copy()
        sub_c["pro_key"] = strip_prefix(sub_c["hgvsp"].fillna(""))
        mm = sub_c.merge(sub_m, left_on="pro_key", right_on="key", how="inner")
        if ab_col and ab_col in rppa.columns:
            z_r = rppa[ab_col].groupby(samples["cancer"]).transform(lambda s: (s - s.mean()) / (s.std(ddof=0) if s.std(ddof=0) > 0 else np.nan))
            mm["tumor_rppa_z"] = mm["patient"].map(z_r)
            ok = mm.dropna(subset=["damage_z", "tumor_rppa_z"])
            if len(ok) >= 5:
                r_sp = stats.spearmanr(ok["damage_z"], ok["tumor_rppa_z"])
                ab_checks[f"{g}_vampseq_vs_rppa"] = {"n": int(len(ok)), "spearman_rho": float(r_sp.statistic), "p": float(r_sp.pvalue)}
        if g in expr.columns:
            z_e = expr[g].groupby(samples["cancer"]).transform(lambda s: (s - s.mean()) / (s.std(ddof=0) if s.std(ddof=0) > 0 else np.nan))
            mm["tumor_rna_z"] = mm["patient"].map(z_e)
            ok_e = mm.dropna(subset=["damage_z", "tumor_rna_z"])
            if len(ok_e) >= 5:
                r_sp = stats.spearmanr(ok_e["damage_z"], ok_e["tumor_rna_z"])
                ab_checks[f"{g}_abundance_vs_rna"] = {"n": int(len(ok_e)), "spearman_rho": float(r_sp.statistic), "p": float(r_sp.pvalue)}

    summary = {
        "n_assays_loaded": int(len(assay_df)),
        "n_unique_genes": int(assay_df["gene"].nunique()),
        "total_assayed_variants": int(assay_df["n_assay_variants"].sum()),
        "assays_reaching_ps3_supporting_or_higher": int((assay_df["ps3_points"] >= 1).sum()),
        "assays_reaching_ps3_strong_or_verystrong": int((assay_df["ps3_points"] >= 4).sum()),
        "expanded_validation": val_rows,
        "mave_vus_reclassification": reclass_rows,
        "in_vitro_vs_in_vivo_abundance": ab_checks,
    }
    write_json(RESULTS / "A16b_summary.json", summary)
    print("=== A16b Per-Assay ClinGen SVI OddsPath ===")
    print(assay_df[["gene", "role", "n_assay_variants", "clinvar2_plp", "clinvar2_blb", "auc_all", "auc_missense", "ps3_code", "bs3_code"]].round(3).to_string(index=False))
    print("\n=== A16b Expanded Functional Validation ===")
    print(val_df.round(4).to_string(index=False))
    print("\n=== A16b Symmetric MAVE-Damaging VUS Burden & LOH ===")
    print(reclass_df.round(4).to_string(index=False))
    print("\n=== In Vitro Abundance vs In Vivo Tumor ===")
    print(json.dumps(ab_checks, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
