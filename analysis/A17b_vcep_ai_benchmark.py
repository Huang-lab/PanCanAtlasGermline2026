#!/usr/bin/env python3
"""A17b: 2026 Clinical & AI Variant Classification Benchmark (AlphaMissense + ClinGen Cancer VCEP CSpecs + ACMG SVC v4.0 + MAVE PS3/BS3).

Directly addresses the core engine limitation documented in A17 (only 12% missense sensitivity, 1.4% without ClinVar
PS1/PM5, using generic 2015 ACMG rules + 2016 REVEL + 2019 SpliceAI).

Applies five progressive classification frameworks (the fourth with a zero-ClinVar sensitivity version, T4b) SYMMETRICALLY to
BOTH all genic gnomAD v4.1 panel variants AND all TCGA panel carriers (without consulting a variant's own ClinVar label in tracks 1-4).
Every rule reads the same fields on both sides: a rule that one side cannot evaluate is applied to neither (the gnomAD panel table
holds no SpliceAI score, so the missense/splice split of Track 2 uses the consequence term alone), and the gnomAD allele count of a
carrier's allele plays the role of the gnomAD allele count of a gnomAD allele (PM2_Supporting for singletons):

  Track 1: fastVEP generic baseline (v2; REVEL 2016 + SpliceAI 2019 + generic ACMG)
  Track 2: fastVEP + AlphaMissense (Bergquist, Pejaver et al., Genet Med 2025 ClinGen SVI calibrated thresholds:
           AM >= 0.990 PP3_Strong [+4], >= 0.972 PP3_Moderate [+2], >= 0.792 PP3_Supporting [+1];
           AM <= 0.169 BP4_Moderate [-2], <= 0.290 BP4_Supporting [-1])
  Track 3: ClinGen Cancer VCEP gene-specific CSpecs + ACMG/ClinGen SVC v4.0 continuous Bayesian point scale
           (gene-specific BA1/BS1/PM2_Supporting AF cutoffs for 16 VCEP-curated cancer genes: BRCA1/2 ENIGMA,
            PALB2, ATM, CHEK2, TP53, PTEN, CDH1, APC, MLH1/MSH2/MSH6/PMS2 InSiGHT, DICER1, RUNX1, VHL;
            plus 3'-UTR-aware MANE PVS1 NMD-escape attenuation from mane_cds_nmd_rules.tsv)
  Track 4: Full ClinVar-Independent 2026 Stack (VCEP CSpecs + SVC v4.0 + Calibrated AlphaMissense + Calibrated MAVE PS3/BS3)
  Track 5: Full Integrated 2026 Clinical Stack (Track 4 + ClinVar >=2* assertions & benign overrides)

The MAVE points of the ClinVar benchmark (T4, T4b) are calibrated out of fold: within each gene, five-fold cross-fitting of the
Brnich OddsPath thresholds over the ClinVar >=2* reference variants, so that no reference variant is scored by thresholds that
saw its own label. The reference variants of a gene with fewer than 15 of them cannot be cross-fitted and are scored without MAVE points.

Outputs:
  results/A17b_engine_comparison_clinvar.tsv   (sensitivity, FPR, precision vs ClinVar >=2* and >=3* expert panels)
  results/A17b_symmetric_tcga_excess.tsv       (observed carriers, gnomAD expected, calibrated excess, LOH fold per track)
  results/A17b_vus_subtiers_svc_v4.tsv         (ACMG SVC v4.0 point sub-tiers: Hot/Warm/Tepid/Cool/Cold VUS & tumor LOH)
  results/A17b_summary.json
  analysis/tables/tcga_vcep_ai_mave_scores.parquet   (per-case scores of the TCGA carriers; controlled access, gitignored)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from annot_lib import clinvar_class, review_stars  # noqa: E402
from common import (  # noqa: E402
    LOF_PATTERN, RARE_AF, RESULTS, TABLES, classify_nmd_ptc, is_genic, load_carriers, load_nmd_rules, load_panel, load_samples,
    off_mechanism, strip_prefix, write_json,
)
from stats_lib import oddspath_calibration, oddspath_strength, poisson_binomial_sf  # noqa: E402

AM_PATH = ROOT / "data/public/reference/alphamissense/alphamissense_panel_hg38.tsv.gz"
GNOMAD_VAR = TABLES / "gnomad_panel_variants.tsv.gz"
CAND = ROOT / "data/controlled_derived/stage4/candidates.tsv.gz"
MAVE_CACHE = TABLES / "mave_panel_scores.parquet"

# Released ClinGen Cancer VCEP gene-specific allele frequency thresholds (BA1, BS1, PM2_Supporting)
# Sources: ClinGen CSpec Registry (ENIGMA BRCA1/2, HBOP PALB2/ATM/CHEK2, TP53, PTEN, CDH1, APC, InSiGHT MMR, DICER1, RUNX1, VHL)
VCEP_AF_RULES: dict[str, tuple[float, float, float]] = {
    # gene: (BA1, BS1, PM2_Supporting)
    "BRCA1": (0.001, 0.0001, 0.00001),
    "BRCA2": (0.001, 0.0001, 0.00001),
    "PALB2": (0.001, 0.0001, 0.000003),
    "ATM": (0.005, 0.0005, 0.00001),
    "CHEK2": (0.005, 0.0005, 0.00002),
    "TP53": (0.001, 0.0003, 0.00004),
    "PTEN": (0.0005, 0.000043, 0.00001),
    "CDH1": (0.002, 0.001, 0.00001),
    "APC": (0.001, 0.0001, 0.00001),
    "MLH1": (0.001, 0.0001, 0.00002),
    "MSH2": (0.001, 0.0001, 0.00002),
    "MSH6": (0.0022, 0.00022, 0.00002),
    "PMS2": (0.0028, 0.00028, 0.00002),
    "DICER1": (0.003, 0.0003, 0.000005),
    "RUNX1": (0.0015, 0.00015, 0.00001),
    "VHL": (0.00015, 0.000015, 0.000002),
}
DEFAULT_AF_RULE = (0.05, 0.01, 0.0001)

# ACMG SVC v4.0 / Tavtigian (2020) point values for standard ACMG criteria strings
CODE_BASE_PTS = {
    "PVS1": 8, "PS1": 4, "PS2": 4, "PS3": 4, "PS4": 4,
    "PM1": 2, "PM2": 2, "PM3": 2, "PM4": 2, "PM5": 2, "PM6": 2,
    "PP1": 1, "PP2": 1, "PP3": 1, "PP4": 1, "PP5": 0,
    "BA1": -8, "BS1": -4, "BS2": -4, "BS3": -4, "BS4": -4,
    "BP1": -1, "BP2": -1, "BP3": -1, "BP4": -1, "BP5": -1, "BP6": 0, "BP7": -1,
}
SUFFIX_PTS = {
    "VeryStrong": 8, "Very_Strong": 8, "Strong": 4, "Moderate": 2, "Supporting": 1, "StandAlone": 8,
}


def parse_acmg_points(criteria_str: str, drop_codes: set[str] | None = None) -> int:
    if not isinstance(criteria_str, str) or not criteria_str:
        return 0
    total = 0
    for item in criteria_str.split("&"):
        if not item:
            continue
        base, _, suf = item.partition("_")
        if drop_codes and base in drop_codes:
            continue
        sign = -1 if base.startswith("B") else 1
        if suf and suf in SUFFIX_PTS:
            pts = sign * SUFFIX_PTS[suf]
        else:
            pts = CODE_BASE_PTS.get(base, 0)
        total += pts
    return total


def alphamissense_pp3_bp4_pts(am_score: float) -> int:
    """Bergquist, Pejaver et al. (Genet Med 2025) ClinGen SVI calibrated AlphaMissense PP3/BP4 point weights."""
    if not np.isfinite(am_score):
        return 0
    if am_score >= 0.990:
        return 4   # PP3_Strong
    if am_score >= 0.972:
        return 2   # PP3_Moderate
    if am_score >= 0.792:
        return 1   # PP3_Supporting
    if am_score <= 0.169:
        return -2  # BP4_Moderate
    if am_score <= 0.290:
        return -1  # BP4_Supporting
    return 0


def load_alphamissense_lookup() -> pd.Series:
    """Load AlphaMissense hg38 panel scores keyed by chr:pos:ref:alt (max pathogenicity across isoforms when duplicated)."""
    df = pd.read_csv(AM_PATH, sep="\t", usecols=["CHROM", "POS", "REF", "ALT", "am_pathogenicity"])
    df["id38"] = df["CHROM"].astype(str) + ":" + df["POS"].astype(str) + ":" + df["REF"].astype(str) + ":" + df["ALT"].astype(str)
    return df.groupby("id38")["am_pathogenicity"].max()


def score_dataframe(df: pd.DataFrame, am_map: pd.Series, mave_nt: pd.DataFrame, mave_pro: pd.DataFrame, nmd_rules: pd.DataFrame) -> pd.DataFrame:
    """Attach AlphaMissense, calibrated MAVE PS3/BS3, ClinGen VCEP AF/NMD adjustments, and SVC v4.0 points symmetrically.

    `df` must hold `AC`, the gnomAD allele count of the allele (zero or missing when gnomAD does not hold it).
    """
    out = df.copy()
    out["am_score"] = out["id38"].map(am_map)
    out["am_pts"] = out["am_score"].map(alphamissense_pp3_bp4_pts).astype(int)

    # Attach MAVE points (prefer nt match, then pro match, strictly for calibrated assays with ps3>=1 or bs3<=-1)
    out["nt_key"] = strip_prefix(out["hgvsc"].fillna(""))
    out["pro_key"] = strip_prefix(out["hgvsp"].fillna(""))
    is_mis = out["consequence"].fillna("").str.contains("missense") & (~out["consequence"].fillna("").str.contains(LOF_PATTERN))
    opt_cols = [c for c in ("ps3_points_missense", "bs3_points_missense", "urn", "key_type") if c in mave_nt.columns and c in mave_pro.columns]
    lu_cols = ["mave_call", "ps3_points", "bs3_points", "damage_z", *opt_cols]
    nt_lu = mave_nt.set_index(["gene", "key"])[lu_cols]
    pro_lu = mave_pro.set_index(["gene", "key"])[lu_cols]
    idx_nt = pd.MultiIndex.from_arrays([out["gene"], out["nt_key"]])
    idx_pro = pd.MultiIndex.from_arrays([out["gene"], out["pro_key"]])
    m_nt = nt_lu.reindex(idx_nt).reset_index(drop=True)
    m_pro = pro_lu.reindex(idx_pro).reset_index(drop=True)
    has_nt = m_nt["mave_call"].notna()
    mave_call = m_nt["mave_call"].where(has_nt, m_pro["mave_call"])
    ps3_all = m_nt["ps3_points"].where(has_nt, m_pro["ps3_points"]).fillna(0).astype(int)
    bs3_all = m_nt["bs3_points"].where(has_nt, m_pro["bs3_points"]).fillna(0).astype(int)
    if "ps3_points_missense" in opt_cols and "bs3_points_missense" in opt_cols:
        ps3_mis = m_nt["ps3_points_missense"].where(has_nt, m_pro["ps3_points_missense"]).fillna(0).astype(int)
        bs3_mis = m_nt["bs3_points_missense"].where(has_nt, m_pro["bs3_points_missense"]).fillna(0).astype(int)
        ps3_p = np.where(is_mis, ps3_mis, ps3_all)
        bs3_p = np.where(is_mis, bs3_mis, bs3_all)
    else:
        ps3_p, bs3_p = ps3_all, bs3_all
    out["mave_pts"] = np.where(mave_call == "abnormal", ps3_p, np.where(mave_call == "normal", bs3_p, 0)).astype(int)
    out["mave_call"] = mave_call.fillna("")
    out["mave_damage_z"] = m_nt["damage_z"].where(has_nt, m_pro["damage_z"]).to_numpy(float)
    if "urn" in opt_cols:
        out["mave_urn"] = m_nt["urn"].where(has_nt, m_pro["urn"]).fillna("")
    if "key_type" in opt_cols:
        out["mave_key_type"] = m_nt["key_type"].where(has_nt, m_pro["key_type"]).fillna("")

    # Compute baseline ACMG SVC v4.0 points from fastVEP criteria (full vs without PP3/BP4 vs without AF)
    crit = out["acmg_criteria"].fillna("")
    out["pts_base"] = [parse_acmg_points(s) for s in crit]
    out["pts_no_comp"] = [parse_acmg_points(s, {"PP3", "BP4"}) for s in crit]
    out["pts_no_comp_af"] = [parse_acmg_points(s, {"PP3", "BP4", "BA1", "BS1", "PM2"}) for s in crit]
    out["pts_no_ps1_pm5"] = [parse_acmg_points(s, {"PS1", "PM5"}) for s in crit]

    # Best computational PP3/BP4: for missense use AlphaMissense calibrated PP3/BP4 on non-splice missense variants
    spl_hi = out["consequence"].fillna("").str.contains("splice")  # the gnomAD panel table holds no SpliceAI score, so neither side uses one
    base_comp_pts = out["pts_base"] - out["pts_no_comp"]
    # Track 2: replace REVEL PP3/BP4 with AlphaMissense PP3/BP4 on non-splice missense variants where AM is available
    eff_am_comp = np.where(is_mis & (~spl_hi) & out["am_score"].notna(), out["am_pts"], base_comp_pts)
    out["pts_track2_am"] = out["pts_no_comp"] + eff_am_comp

    # Track 3: ClinGen Cancer VCEP gene-specific AF rules + MANE 3'-UTR NMD-escape PVS1 attenuation
    # For PM2_Supporting, treat rare singletons (AC <= 1 across gnomAD) symmetrically with TCGA novel variants (AF = 0)
    # so small bottleneck/ancestry groups (1/AN > 1e-5) do not create case-control PM2 asymmetry.
    af = pd.to_numeric(out["gnomad_max_af"], errors="coerce").fillna(0.0).to_numpy(float)
    ac_tot = pd.to_numeric(out["AC"], errors="coerce").fillna(0.0).to_numpy(float)
    genes_arr = out["gene"].to_numpy()
    af_pts = np.zeros(len(out), dtype=int)
    for i, (g, a, ac) in enumerate(zip(genes_arr, af, ac_tot)):
        ba1, bs1, pm2 = VCEP_AF_RULES.get(g, DEFAULT_AF_RULE)
        if a >= ba1:
            af_pts[i] = -8
        elif a >= bs1:
            af_pts[i] = -4
        elif a <= pm2 or ac <= 1:
            af_pts[i] = 1  # ClinGen SVI PM2_Supporting = +1 pt
    # NMD-escape PVS1 adjustment: terminal_50nt_escape / start_proximal_escape attenuates PVS1 (+8) -> PVS1_Strong (+4) unless already attenuated
    tx_col = out["hgvsc"].fillna("").astype(str).str.split(":").str[0]  # the transcript of the HGVS term, on both sides
    nmd_cls = [
        classify_nmd_ptc(tx, co, hp, hc, nmd_rules)
        for tx, co, hp, hc in zip(tx_col, out["consequence"], out["hgvsp"], out["hgvsc"])
    ]
    out["nmd_class"] = nmd_cls
    has_pvs1_vs = crit.str.contains(r"(?:^|&)PVS1(?:$|&|_Very)", regex=True)
    nmd_adj = np.where(has_pvs1_vs & pd.Series(nmd_cls).isin(["terminal_50nt_escape", "start_proximal_escape"]).to_numpy(), -4, 0)

    out["pts_track3_vcep"] = out["pts_no_comp_af"] + base_comp_pts + af_pts + nmd_adj
    # Track 4: ClinVar-independent full 2026 stack = VCEP CSpecs + Calibrated AlphaMissense + Calibrated MAVE PS3/BS3
    out["pts_track4_vcep_am_mave"] = out["pts_no_comp_af"] + eff_am_comp + af_pts + nmd_adj + out["mave_pts"]
    # Sensitivity Track 4 without ClinVar protein-neighbor PS1/PM5 (100% zero-ClinVar!)
    ps1_pm5_pts = out["pts_base"] - out["pts_no_ps1_pm5"]
    out["pts_track4_zero_clinvar"] = out["pts_track4_vcep_am_mave"] - ps1_pm5_pts

    # SVC v4.0 categorical calls: P >= 10, LP 6..9, VUS 0..5, LB -3..-1, B <= -4
    out["call_t1_generic"] = out["acmg"].isin(["P", "LP"])
    out["call_t2_am"] = out["pts_track2_am"] >= 6
    out["call_t3_vcep"] = out["pts_track3_vcep"] >= 6
    out["call_t4_vcep_am_mave"] = out["pts_track4_vcep_am_mave"] >= 6
    out["call_t4_zero_clinvar"] = out["pts_track4_zero_clinvar"] >= 6

    cv = out["clinvar_sig"].fillna("").map(clinvar_class)
    stars = out["clinvar_review"].fillna("").map(review_stars)
    cv_plp = cv.isin(["P", "LP"]) & (stars >= 2)
    cv_blb = cv.isin(["B", "LB"]) & (stars >= 2)
    out["call_t5_integrated"] = (out["call_t4_vcep_am_mave"] | cv_plp) & (~cv_blb)
    return out


def assign_stratified_group_folds(
    groups: np.ndarray, labels: np.ndarray, n_splits: int, rng: np.random.Generator,
) -> np.ndarray:
    """Assign stratified K-fold indices while keeping all rows sharing a group key (e.g. amino-acid substitution) in one fold."""
    uniq_g, inv = np.unique(groups.astype(str), return_inverse=True)
    grp_pos = np.bincount(inv, weights=labels.astype(int), minlength=len(uniq_g)) > 0
    pos_g = rng.permutation(np.where(grp_pos)[0])
    neg_g = rng.permutation(np.where(~grp_pos)[0])
    grp_fold = np.zeros(len(uniq_g), dtype=int)
    for f in range(n_splits):
        grp_fold[pos_g[f::n_splits]] = f
        grp_fold[neg_g[f::n_splits]] = f
    return grp_fold[inv]


def compute_oof_mave_points(
    gn_prim: pd.DataFrame, n_splits: int = 5, seed: int = 20261202, min_mis_auc: float = 0.60,
) -> np.ndarray:
    """Compute 5-fold out-of-fold Brnich OddsPath PS3/BS3 points strictly per assay URN and grouped by protein substitution for DMS."""
    rng = np.random.default_rng(seed)
    oof_mave_pts = gn_prim["mave_pts"].to_numpy(int).copy()
    is_cv2_ref = (
        (gn_prim["stars"] >= 2)
        & gn_prim["cv"].isin(["P", "LP", "B", "LB"])
        & gn_prim["mave_damage_z"].notna()
    ).to_numpy()
    urn_arr = (
        gn_prim["mave_urn"].fillna("").astype(str).to_numpy()
        if "mave_urn" in gn_prim.columns
        else gn_prim["gene"].fillna("").astype(str).to_numpy()
    )
    oof_mave_pts[is_cv2_ref & (urn_arr == "")] = 0
    has_mis_col = "missense" in gn_prim.columns
    for urn in sorted(set(urn_arr[is_cv2_ref]) - {""}):
        idx_u = np.where((urn_arr == urn) & is_cv2_ref)[0]
        y_u = gn_prim["cv"].iloc[idx_u].isin(["P", "LP"]).to_numpy()
        is_pro = "mave_key_type" in gn_prim.columns and (gn_prim["mave_key_type"].iloc[idx_u] == "pro").any()
        key_col = "pro_key" if is_pro else "nt_key"
        raw_keys = gn_prim[key_col].iloc[idx_u].fillna("").astype(str).to_numpy() if key_col in gn_prim.columns else np.array([""] * len(idx_u))
        groups = np.array([k if k else f"__row_{i}" for i, k in enumerate(raw_keys)], dtype=object)
        uniq_g, inv_g = np.unique(groups.astype(str), return_inverse=True)
        grp_pos = np.bincount(inv_g, weights=y_u.astype(int), minlength=len(uniq_g)) > 0
        # Require >=5 positive and >=13 negative distinct groups so every 4/5 training fold has >=4 P and >=10 B controls
        if int(grp_pos.sum()) < 5 or int((~grp_pos).sum()) < 13:
            oof_mave_pts[idx_u] = 0
            continue
        folds = assign_stratified_group_folds(groups, y_u, n_splits=n_splits, rng=rng)
        z_u = gn_prim["mave_damage_z"].iloc[idx_u].to_numpy(float)
        mis_u = gn_prim["missense"].iloc[idx_u].astype(bool).to_numpy() if has_mis_col else np.zeros(len(idx_u), dtype=bool)
        for fold in range(n_splits):
            val_mask = folds == fold
            if not val_mask.any():
                continue
            tr_mask = ~val_mask
            cal = oddspath_calibration(z_u[tr_mask & y_u], z_u[tr_mask & (~y_u)])
            ps3, bs3 = oddspath_strength(cal["op_abn"])[1], oddspath_strength(cal["op_nrm"])[1]
            val_z = z_u[val_mask]
            pts_fold = np.where(val_z >= cal["thr_abn"], ps3, np.where(val_z <= cal["thr_nrm"], bs3, 0)).astype(int)
            if has_mis_col:
                pos_tr_mis = z_u[tr_mask & y_u & mis_u]
                neg_tr_mis = z_u[tr_mask & (~y_u) & mis_u]
                if len(pos_tr_mis) >= 2 and len(neg_tr_mis) >= 2:
                    auc_tr_mis = float(stats.mannwhitneyu(pos_tr_mis, neg_tr_mis).statistic / (len(pos_tr_mis) * len(neg_tr_mis)))
                    if not np.isfinite(auc_tr_mis) or auc_tr_mis < min_mis_auc:
                        pts_fold = np.where(mis_u[val_mask], 0, pts_fold)
            oof_mave_pts[idx_u[val_mask]] = pts_fold
    return oof_mave_pts


def main() -> int:
    panel = load_panel().set_index("gene")
    nmd_rules = load_nmd_rules()
    am_map = load_alphamissense_lookup()
    mave = pd.read_parquet(MAVE_CACHE)
    prim_mave = mave[~mave["role"].isin(["abundance_vampseq", "abundance_dms"])].sort_values("prio")
    mave_nt = prim_mave[prim_mave["key_type"] == "nt"].drop_duplicates(["gene", "key"])
    mave_pro = prim_mave[prim_mave["key_type"] == "pro"].drop_duplicates(["gene", "key"])

    # 1. Score all 908k gnomAD v4.1 panel variants
    gn = pd.read_csv(
        GNOMAD_VAR,
        sep="\t",
        low_memory=False,
        usecols=["id", "gene", "consequence", "hgvsc", "hgvsp", "acmg", "acmg_criteria",
                 "clinvar_sig", "clinvar_review", "tier",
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
    gn["id38"] = gn["id"].astype(str)
    gn["primary"] = gn["gene"].map(panel["primary"]).fillna(False).astype(bool)
    gn["moi_class"] = gn["gene"].map(panel["moi_class"])
    gn["off_mech"] = off_mechanism(gn["gene"], gn["consequence"], gn["hgvsp"])
    gn = score_dataframe(gn, am_map, mave_nt, mave_pro, nmd_rules)

    # Benchmark tracks 1-4 against ClinVar >=2* and >=3* expert-panel ground truth on primary dominant set.
    # CRITICAL ANTI-LEAKAGE: For T4/T4b benchmarking against ClinVar >=2* / >=3*, recompute per-assay MAVE abnormal/normal
    # thresholds and Brnich OddsPath (PS3/BS3, capped at +/-4) strictly OUT-OF-FOLD via 5-fold stratified group CV per assay
    # so no variant's own ClinVar label (or multi-codon duplicate) is ever used to select the threshold or OddsPath that scores it!
    gn["cv"] = gn["clinvar_sig"].fillna("").map(clinvar_class)
    gn["stars"] = gn["clinvar_review"].fillna("").map(review_stars)
    gn["lof"] = gn["consequence"].fillna("").str.contains(LOF_PATTERN)
    gn["missense"] = gn["consequence"].fillna("").str.contains("missense") & ~gn["lof"]
    gn_prim = gn[gn["primary"] & (~gn["off_mech"])].copy()
    oof_mave_pts = compute_oof_mave_points(gn_prim)
    # Recompute T4 and T4b benchmark calls strictly from out-of-fold MAVE points!
    gn_prim["pts_t4_oof"] = gn_prim["pts_track4_vcep_am_mave"] - gn_prim["mave_pts"] + oof_mave_pts
    gn_prim["pts_t4b_oof"] = gn_prim["pts_track4_zero_clinvar"] - gn_prim["mave_pts"] + oof_mave_pts
    gn_prim["call_t4_oof"] = gn_prim["pts_t4_oof"] >= 6
    gn_prim["call_t4b_oof"] = gn_prim["pts_t4b_oof"] >= 6

    mave_genes = set(prim_mave["gene"]) & set(gn_prim["gene"])
    assert len(mave_genes) == 16, f"the benchmark class missense_in_16_mave_genes holds {len(mave_genes)} genes: {sorted(mave_genes)}"
    tracks = [
        ("T1_fastVEP_generic_v2", "call_t1_generic"),
        ("T2_fastVEP_AlphaMissense_2025", "call_t2_am"),
        ("T3_ClinGen_VCEP_SVC_v4", "call_t3_vcep"),
        ("T4_VCEP_AlphaMissense_MAVE", "call_t4_oof"),
        ("T4b_ZeroClinVar_VCEP_AM_MAVE", "call_t4b_oof"),
    ]
    bench_rows = []
    for ref_lbl, min_st in (("ClinVar >=2*", 2), ("ClinVar Expert Panel >=3*", 3)):
        for cls_lbl, cls_mask in (
            ("all", pd.Series(True, index=gn_prim.index)),
            ("missense", gn_prim["missense"]),
            ("missense_in_16_mave_genes", gn_prim["missense"] & gn_prim["gene"].isin(mave_genes)),
            ("loss_of_function", gn_prim["lof"]),
        ):
            sub = gn_prim[cls_mask]
            ref = sub[(sub["stars"] >= min_st) & sub["cv"].isin(["P", "LP", "B", "LB"])]
            p_set = ref[ref["cv"].isin(["P", "LP"])]
            b_set = ref[ref["cv"].isin(["B", "LB"])]
            vus_set = sub[(sub["stars"] >= min_st) & (sub["cv"] == "VUS")]
            if len(p_set) == 0:
                continue
            for tname, tcol in tracks:
                tp = int(p_set[tcol].sum())
                fp = int(b_set[tcol].sum())
                cvus = int(vus_set[tcol].sum())
                bench_rows.append({
                    "reference": ref_lbl,
                    "consequence": cls_lbl,
                    "track": tname,
                    "clinvar_plp": len(p_set),
                    "tp": tp,
                    "sensitivity": tp / len(p_set),
                    "clinvar_blb": len(b_set),
                    "fp_blb": fp,
                    "fpr_blb": fp / len(b_set) if len(b_set) else np.nan,
                    "precision_vs_blb": tp / (tp + fp) if (tp + fp) else np.nan,
                    "clinvar_vus": len(vus_set),
                    "called_plp_of_vus": cvus,
                })
    bench_df = pd.DataFrame(bench_rows)
    bench_df.to_csv(RESULTS / "A17b_engine_comparison_clinvar.tsv", sep="\t", index=False)

    # 2. Score all TCGA panel QC-pass carriers identically!
    samples = load_samples().set_index("patient")
    carriers = load_carriers()
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    c = carriers[carriers["qc_pass"].astype(bool) & rare & carriers["patient"].isin(samples.index) & carriers["gene"].isin(panel.index)].copy()
    cand = pd.read_csv(CAND, sep="\t", usecols=["id", "chrom", "pos", "ref", "alt"], dtype={"chrom": str}).drop_duplicates("id")
    cand["id38"] = "chr" + cand["chrom"] + ":" + cand["pos"].astype(str) + ":" + cand["ref"] + ":" + cand["alt"]
    c = c.merge(cand[["id", "id38"]], on="id", how="left")
    c["primary"] = c["gene"].map(panel["primary"]).fillna(False).astype(bool)
    c["moi_class"] = c["gene"].map(panel["moi_class"])
    c["off_mech"] = off_mechanism(c["gene"], c["consequence"], c["hgvsp"])
    c["AC"] = c["gnomad_ac"]  # the gnomAD allele count of the carrier's allele, as AC is on the gnomAD side
    c = score_dataframe(c, am_map, mave_nt, mave_pro, nmd_rules)

    # Join tumor LOH from A4_second_hits_main.tsv
    sh = pd.read_csv(RESULTS / "A4_second_hits_main.tsv", sep="\t")[["patient", "id", "has_seg", "loh", "baseline_loh"]].drop_duplicates(["patient", "id"])
    c = c.merge(sh, on=["patient", "id"], how="left")

    # Save enriched TCGA variant scores to gitignored analysis/tables/ for Phase 3 Bayesian LLR & Phase 4 portal
    c[["id", "id38", "patient", "gene", "tier", "am_score", "am_pts", "mave_call", "mave_pts", "nmd_class",
       "pts_base", "pts_track2_am", "pts_track3_vcep", "pts_track4_vcep_am_mave", "call_t5_integrated"]].to_parquet(
        TABLES / "tcga_vcep_ai_mave_scores.parquet", index=False
    )

    # Symmetric case-control excess & LOH fold for each track!
    gcounts = samples["gnomad_group"].value_counts().to_dict()
    gn_rare = gn[gn["gnomad_max_af"].isna() | (gn["gnomad_max_af"] <= RARE_AF)].copy()
    sym_tracks = [
        ("T1_fastVEP_generic_v2", "call_t1_generic"),
        ("T2_fastVEP_AlphaMissense_2025", "call_t2_am"),
        ("T3_ClinGen_VCEP_SVC_v4", "call_t3_vcep"),
        ("T4_VCEP_AlphaMissense_MAVE", "call_t4_vcep_am_mave"),
        ("T4b_ZeroClinVar_VCEP_AM_MAVE", "call_t4_zero_clinvar"),
        ("T5_Integrated_2026_VCEP_AM_MAVE_ClinVar", "call_t5_integrated"),
    ]
    sym_rows = []
    n_cases = len(samples)
    for tname, tcol in sym_tracks:
        # Primary dominant (on-mechanism) observed & expected
        tc_p = c[c["primary"] & (~c["off_mech"]) & c[tcol]]
        gn_p = gn_rare[gn_rare["primary"] & (~gn_rare["off_mech"]) & gn_rare[tcol]]
        obs_p = int(tc_p["patient"].nunique())
        exp_p = 0.0
        for grp, cnt in gcounts.items():
            af_c = f"af_{grp}" if f"af_{grp}" in gn_p.columns else "af_all"
            per_g = gn_p.groupby("gene")[af_c].sum().clip(upper=0.5)
            p_any = 1.0 - float(np.prod(1.0 - (1.0 - (1.0 - per_g) ** 2)))
            exp_p += cnt * p_any
        # Recessive negative control observed & expected
        tc_ar = c[(c["moi_class"] == "AR") & c[tcol]]
        gn_ar = gn_rare[(gn_rare["moi_class"] == "AR") & gn_rare[tcol]]
        obs_ar = int(tc_ar["patient"].nunique())
        exp_ar = 0.0
        for grp, cnt in gcounts.items():
            af_c = f"af_{grp}" if f"af_{grp}" in gn_ar.columns else "af_all"
            per_g = gn_ar.groupby("gene")[af_c].sum().clip(upper=0.5)
            p_any = 1.0 - float(np.prod(1.0 - (1.0 - (1.0 - per_g) ** 2)))
            exp_ar += cnt * p_any
        rfac = obs_ar / exp_ar if exp_ar > 0 else np.nan
        # Tumor LOH among LoF dominant carriers
        lof_dom = tc_p[tc_p["gene"].map(panel["mechanism"]) == "LoF"].drop_duplicates(["patient", "gene"])
        ev_l = lof_dom[lof_dom["has_seg"].fillna(False).astype(bool) & lof_dom["baseline_loh"].notna()]
        o_l = int(ev_l["loh"].fillna(False).astype(bool).sum())
        e_l = float(ev_l["baseline_loh"].sum())
        sym_rows.append({
            "track": tname,
            "primary_carriers_obs": obs_p,
            "primary_carriers_exp": exp_p,
            "raw_excess_per_100": 100 * (obs_p - exp_p) / n_cases,
            "recessive_obs": obs_ar,
            "recessive_exp": exp_ar,
            "recessive_factor": rfac,
            "calibrated_excess_per_100": 100 * (obs_p - exp_p * rfac) / n_cases if np.isfinite(rfac) else np.nan,
            "missense_carriers_obs": int(tc_p[tc_p["consequence"].fillna("").str.contains("missense") & (~tc_p["consequence"].fillna("").str.contains(LOF_PATTERN))]["patient"].nunique()),
            "loh_evaluable": int(len(ev_l)),
            "loh_obs": o_l,
            "loh_fold": o_l / e_l if e_l > 0 else np.nan,
        })
    sym_df = pd.DataFrame(sym_rows)
    sym_df.to_csv(RESULTS / "A17b_symmetric_tcga_excess.tsv", sep="\t", index=False)

    # 3. ACMG SVC v4.0 Continuous VUS Point Sub-Tier Stratification (Hot / Warm / Tepid / Cool / Cold VUS) + Tumor LOH!
    c_prim_vus = c[c["primary"] & (~c["off_mech"]) & c["tier"].isin(["VUS", "VUS_PRI"])].copy()
    pts = c_prim_vus["pts_track4_vcep_am_mave"]
    c_prim_vus["svc_v4_subtier"] = np.select(
        [pts >= 6, pts >= 4, pts >= 2, pts >= 0, pts >= -3],
        ["Upgraded_LP_ge6pts", "VUS_Hot_4_to_5pts", "VUS_Warm_2_to_3pts", "VUS_Tepid_0_to_1pts", "Downgraded_LB_neg3_to_neg1"],
        default="Downgraded_B_le_neg4",
    )
    subtier_order = ["Upgraded_LP_ge6pts", "VUS_Hot_4_to_5pts", "VUS_Warm_2_to_3pts", "VUS_Tepid_0_to_1pts",
                     "Downgraded_LB_neg3_to_neg1", "Downgraded_B_le_neg4"]
    st_rows = []
    for st in subtier_order:
        sub = c_prim_vus[c_prim_vus["svc_v4_subtier"] == st].drop_duplicates(["patient", "gene"])
        ev_l = sub[sub["has_seg"].fillna(False).astype(bool) & sub["baseline_loh"].notna() & (sub["gene"].map(panel["mechanism"]) == "LoF")]
        o_l = int(ev_l["loh"].fillna(False).astype(bool).sum())
        e_l = float(ev_l["baseline_loh"].sum())
        p_l = float(poisson_binomial_sf(o_l, ev_l["baseline_loh"].to_numpy(float))) if o_l > 0 else 1.0
        st_rows.append({
            "svc_v4_subtier": st,
            "unique_variants": int(sub["id"].nunique()),
            "carrier_tumors": int(len(sub)),
            "median_am_score": float(sub["am_score"].median()) if sub["am_score"].notna().any() else np.nan,
            "loh_evaluable_lof": int(len(ev_l)),
            "loh_obs": o_l,
            "loh_exp": e_l,
            "loh_fold": o_l / e_l if e_l > 0 else np.nan,
            "p_loh": p_l,
        })
    st_df = pd.DataFrame(st_rows)
    st_df.to_csv(RESULTS / "A17b_vus_subtiers_svc_v4.tsv", sep="\t", index=False)

    summary = {
        "alphamissense_panel_variants_loaded": int(len(am_map)),
        "gnomad_panel_variants_scored": int(len(gn)),
        "vcep_genes_encoded": sorted(VCEP_AF_RULES.keys()),
        "clinvar2_missense_comparison": bench_df[(bench_df["reference"] == "ClinVar >=2*") & (bench_df["consequence"].isin(["missense", "missense_in_16_mave_genes"]))].to_dict("records"),
        "symmetric_tcga_excess": sym_rows,
        "vus_subtiers_svc_v4": st_rows,
    }
    write_json(RESULTS / "A17b_summary.json", summary)
    print("=== A17b ClinVar >=2* Missense Benchmark ===")
    print(bench_df[(bench_df["reference"] == "ClinVar >=2*") & (bench_df["consequence"].isin(["all", "missense", "missense_in_16_mave_genes"]))].round(4).to_string(index=False))
    print("\n=== A17b Symmetric TCGA vs gnomAD Excess by Track ===")
    print(sym_df.round(3).to_string(index=False))
    print("\n=== A17b ACMG SVC v4.0 VUS Sub-Tiers & Tumor LOH ===")
    print(st_df.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
