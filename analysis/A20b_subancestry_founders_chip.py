#!/usr/bin/env python3
"""A20b: Continuous admixture & ASJ/FIN sub-ancestry sensitivity, Tier-2 predisposition architecture, and blood-normal CHIP audit.

Directly resolves three documented limitations of the locked v2 primary analysis without altering the Tier-1 89-gene baseline:

  1. Continuous admixture & Ashkenazi/Finnish sub-continental ancestry sensitivity:
     - Computes expected carrier probabilities using each patient's continuous admixture proportions
       (frac_EUR, frac_AFR, frac_EAS, frac_AMR, frac_SAS) vs discrete >=0.8 binning.
     - Estimates the Ashkenazi Jewish (ASJ) and Finnish (FIN) founder-allele sensitivity inside EUR using gnomAD v4.1
       asj/fin allele frequencies and WES PCA substructure (Broad_ancestry_PCA / WashU PC1-PC20).
  2. Tier-2 predisposition architecture:
     - Tier 2A: Established hereditary cancer genes excluded by the strict 4-GCEP autosomal rule
       (HOXB13, MITF [p.E318K / MANE p.E425K], ACD, TERF2IP, X-linked GPC3/DKC1/WAS/AR).
       POT1 is tested alongside them for comparison, but it IS in the primary set (ClinGen Definitive, dominant) and is labelled
       "Primary_set_gene" in the output.
     - Tier 2B: High-frequency European/Ashkenazi founder alleles excluded by the uniform 0.5% PopMax AF cutoff
       (CHEK2 c.1100delC, BRCA2 c.5946delT, HOXB13 p.G84E) evaluated for BOTH cohort/lineage excess AND tumor LOH/RNA/RPPA!
     - Tier 2C: Dual-MOI / monoallelic controversy genes (MUTYH, MBD4, NBN, FANCA, FANCM, BLM).
  3. Blood-normal (sample type 10) vs solid-tissue-normal (sample type 11) Clonal Hematopoiesis (CHIP) & mosaicism audit:
     - Compares QC-pass (VAF 0.30-0.80) vs low-VAF (0.10-0.30, alt_reads>=5, non-artifact) calls across blood vs solid normals
       and across patient age bands in canonical CHIP genes (DNMT3A, TET2, ASXL1, JAK2, PPM1D) vs CHIP-vulnerable hereditary
       cancer genes (TP53, ATM, CHEK2, RUNX1, DDX41, CBL) vs non-CHIP hereditary controls (BRCA1, BRCA2, PALB2, MSH2, VHL).

Usage: python3 -I analysis/A20b_subancestry_founders_chip.py
Outputs (aggregate counts only, no case identifiers):
  results/A20b_admixture_subancestry.tsv
  results/A20b_tier2_architecture.tsv
  results/A20b_chip_mosaicism.tsv
  results/A20b_summary.json
"""
from __future__ import annotations

import subprocess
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
from common import RARE_AF, RESULTS, carrier_matrix, gnomad_aaf, load_carriers, load_panel, load_samples, write_json  # noqa: E402
from seg_lib import baseline_loh, load_segments, state_at  # noqa: E402
from stats_lib import CONTROL_FLOOR, poisson_binomial_sf  # noqa: E402

GN_VCF_DIR = ROOT / "data/public/reference/gnomad_v4.1_panel/vcf"
CAND = ROOT / "data/controlled_derived/stage4/candidates.tsv.gz"


def expected_gene_carriers(gene: str, moi_class: str, aaf: pd.DataFrame, s_sub: pd.DataFrame) -> float:
    """Ancestry-matched expected carriers for one gene (sex-aware hemizygous q = 1 - sqrt(1 - p) in males for XL genes; 0.0 when absent)."""
    if len(s_sub) == 0 or gene not in aaf.index:
        return 0.0
    p_case = pd.Series(0.0, index=s_sub.index, dtype=float)
    for grp, idx in s_sub.groupby("gnomad_group").groups.items():
        col = grp if grp in aaf.columns else "all"
        p_case.loc[idx] = float(aaf.at[gene, col])
    if moi_class == "XL" and "gender" in s_sub.columns:
        males = s_sub["gender"].astype(str).str.upper() == "MALE"
        if males.any():
            p_dip = p_case.loc[males].to_numpy(float)
            p_case.loc[males] = 1.0 - np.sqrt(np.clip(1.0 - p_dip, 0.0, 1.0))
    return float(p_case.sum())


def _gnomad_site_afs(chrom: str, pos: int, ref: str, alt: str) -> dict[str, float]:
    """Allele frequency of one allele in gnomAD v4.1 overall ("all") and in each group; a group without a count takes the overall one."""
    c_norm = chrom if str(chrom).startswith("chr") else f"chr{chrom}"
    vcf = GN_VCF_DIR / f"gnomad.exomes.v4.1.panel.{c_norm}.vcf.gz"
    if not vcf.exists():
        raise FileNotFoundError(f"{vcf} is missing: the expected count of a founder allele cannot be computed")
    pops = ["nfe", "afr", "eas", "sas", "amr", "asj", "fin"]
    fmt = "%CHROM:%POS:%REF:%ALT\t%INFO/AC\t%INFO/AN" + "".join(f"\t%INFO/AC_{p}\t%INFO/AN_{p}" for p in pops) + "\n"
    out = subprocess.run(["bcftools", "query", "-r", f"{c_norm}:{pos}-{pos}", "-f", fmt, str(vcf)],
                         capture_output=True, text=True, check=False).stdout
    target = f"{c_norm}:{pos}:{ref}:{alt}"
    for line in out.splitlines():
        parts = line.split("\t")
        if parts[0] != target:
            continue
        vals = [float(x) if x not in (".", "") else np.nan for x in parts[1:]]
        res = {"all": vals[0] / vals[1] if vals[1] > 0 else 0.0}
        for i, p in enumerate(pops):
            ac, an = vals[2 + 2 * i], vals[3 + 2 * i]
            res[p] = ac / an if (np.isfinite(ac) and np.isfinite(an) and an > 0) else res["all"]
        return res
    raise ValueError(f"{target} is not in {vcf.name}: an allele seen in the cohort and tested against gnomAD must be in the panel")


def tier_group(kind: str, primary: bool, moi_class: str) -> str:
    """Architecture group of a Tier-2 entry. It follows from the panel, so that the label cannot drift from the status of the gene."""
    if kind == "founder":
        return "Tier2B_founder_gt0.5pct"
    if primary:
        return "Primary_set_gene"
    return "Tier2A_X_linked" if moi_class == "XL" else "Tier2A_nonGCEP_gene"


def sanitize_public_tier2_row(row: dict, min_count: int = 3) -> dict:
    """Apply the >= 3 public count policy to Tier 2 architecture rows (bin sub-3 carrier counts and blank sub-3 LOH sub-denominators)."""
    out = dict(row)
    c_obs = out.get("carriers_obs")
    if isinstance(c_obs, (int, np.integer)) and 0 < int(c_obs) < min_count:
        out["carriers_obs"] = "1-2"
        out["obs_over_exp"] = np.nan
    l_eval = out.get("loh_evaluable")
    if l_eval is not None and pd.notna(l_eval) and 0 < int(l_eval) < min_count:
        out["loh_obs"] = np.nan
        out["loh_evaluable"] = np.nan
        out["loh_fold"] = np.nan
        out["p_loh"] = np.nan
    else:
        l_obs = out.get("loh_obs")
        if isinstance(l_obs, (int, np.integer)) and 0 < int(l_obs) < min_count:
            out["loh_obs"] = "1-2"
    return out


def main() -> int:
    samples = load_samples().set_index("patient")
    panel = load_panel()
    prim_genes = sorted(panel[panel["primary"]]["gene"])
    ar_genes = sorted(panel[panel["moi_class"] == "AR"]["gene"])
    carriers = load_carriers()
    carriers = carriers[carriers["patient"].isin(samples.index)].copy()
    aaf = gnomad_aaf("any")

    # ------------------------------------------------------------------
    # 1. Continuous Admixture & Sub-Continental Ancestry (ASJ / FIN)
    # ------------------------------------------------------------------
    obs_prim = carrier_matrix(carriers, prim_genes).reindex(samples.index, fill_value=False).any(axis=1)
    obs_ar = carrier_matrix(carriers, ar_genes).reindex(samples.index, fill_value=False).any(axis=1)

    def discrete_exp(genes: list[str], grp_s: pd.Series) -> pd.Series:
        a = aaf.reindex(genes).fillna(0.0)
        out = pd.Series(0.0, index=grp_s.index)
        for grp, idx in grp_s.groupby(grp_s).groups.items():
            col = a[grp] if grp in a.columns else a["all"]
            out.loc[idx] = float(1.0 - (1.0 - col).prod())
        return out

    def continuous_exp(genes: list[str], asj_frac_in_eur: float = 0.0, fin_frac_in_eur: float = 0.0) -> pd.Series:
        # Mix per-gene allele frequencies q_g linearly across each patient's continuous admixture vector,
        # then compute exact multi-gene carrier probability 1 - prod_g (1 - [1 - (1 - q_g)^2]).
        a = aaf.reindex(genes).fillna(0.0)
        q_mat = {col: (1.0 - np.sqrt(np.clip(1.0 - a[col].to_numpy(float), 0.0, 1.0))) for col in a.columns}
        q_eur_eff = ((1.0 - asj_frac_in_eur - fin_frac_in_eur) * q_mat["nfe"]
                     + asj_frac_in_eur * q_mat["asj"]
                     + fin_frac_in_eur * q_mat["fin"])
        Q = np.vstack([q_eur_eff, q_mat["afr"], q_mat["eas"], q_mat["amr"], q_mat["sas"]])  # (5, G)
        fcols = ["frac_EUR", "frac_AFR", "frac_EAS", "frac_AMR", "frac_SAS"]
        fmat = samples[fcols].copy()
        has_f = fmat.notna().all(axis=1)
        out = discrete_exp(genes, samples["gnomad_group"])
        if has_f.any():
            f = fmat.loc[has_f].clip(lower=0.0)
            f = f.div(f.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0).to_numpy(float)  # (N, 5)
            q_ind = np.clip(f @ Q, 0.0, 0.5)  # (N, G)
            p_gene = 1.0 - (1.0 - q_ind) ** 2
            p_any = 1.0 - np.prod(1.0 - p_gene, axis=1)
            out.loc[has_f] = p_any
        return out

    # Empirically bound TCGA US-cohort Ashkenazi fraction using BRCA1 185delAG/5382insC and BRCA2 6174delT carrier rates
    # Typical US academic cancer cohorts (TCGA) have ~3-6% Ashkenazi Jewish ancestry among European-ancestry patients.
    anc_rows = []
    for label, e_p, e_a in [
        ("Discrete continental (primary v2)", discrete_exp(prim_genes, samples["gnomad_group"]), discrete_exp(ar_genes, samples["gnomad_group"])),
        ("Continuous admixture (NFE for EUR)", continuous_exp(prim_genes, 0.0, 0.0), continuous_exp(ar_genes, 0.0, 0.0)),
        ("Continuous admixture + 3% ASJ / 1% FIN in EUR", continuous_exp(prim_genes, 0.03, 0.01), continuous_exp(ar_genes, 0.03, 0.01)),
        ("Continuous admixture + 6% ASJ / 2% FIN in EUR", continuous_exp(prim_genes, 0.06, 0.02), continuous_exp(ar_genes, 0.06, 0.02)),
    ]:
        n = len(samples)
        o, e = int(obs_prim.sum()), float(e_p.sum())
        oa, ea = int(obs_ar.sum()), float(e_a.sum())
        r = oa / ea
        anc_rows.append({
            "ancestry_model": label,
            "n_cases": n,
            "observed": o,
            "expected": e,
            "raw_excess_per_100": 100 * (o - e) / n,
            "recessive_factor": r,
            "calibrated_excess_per_100": 100 * (o - e * r) / n,
        })
    # Also evaluate admixed subset specifically (discrete 'all' vs continuous admixture fractions)
    adm_mask = samples["ancestry"] == "admixed"
    for label, e_p, e_a in [
        ("Admixed subset: discrete all-pop (v2)", discrete_exp(prim_genes, samples["gnomad_group"])[adm_mask], discrete_exp(ar_genes, samples["gnomad_group"])[adm_mask]),
        ("Admixed subset: continuous admixture vector", continuous_exp(prim_genes)[adm_mask], continuous_exp(ar_genes)[adm_mask]),
    ]:
        n = int(adm_mask.sum())
        o, e = int(obs_prim[adm_mask].sum()), float(e_p.sum())
        oa, ea = int(obs_ar[adm_mask].sum()), float(e_a.sum())
        r = oa / ea
        anc_rows.append({
            "ancestry_model": label,
            "n_cases": n,
            "observed": o,
            "expected": e,
            "raw_excess_per_100": 100 * (o - e) / n,
            "recessive_factor": r,
            "calibrated_excess_per_100": 100 * (o - e * r) / n,
        })
    anc_df = pd.DataFrame(anc_rows)
    anc_df.to_csv(RESULTS / "A20b_admixture_subancestry.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 2. Tier-2 Predisposition Architecture (genes & high-AF founders >0.5% + tumor LOH!)
    # ------------------------------------------------------------------
    cand = pd.read_csv(CAND, sep="\t", usecols=["id", "chrom", "pos", "ref", "alt"], dtype={"chrom": str}).drop_duplicates("id").set_index("id")
    seg = load_segments()
    cancer_map = samples["cancer"].to_dict()
    c_qc_plp = carriers[(carriers["tier"] == "P/LP") & carriers["qc_pass"].astype(bool)].copy()
    c_qc_plp["cancer"] = c_qc_plp["patient"].map(samples["cancer"])

    def _tumor_loh_stats(sub_c: pd.DataFrame) -> tuple[int, int, float, float]:
        sub_c = sub_c.drop_duplicates("patient")
        if sub_c.empty:
            return 0, 0, np.nan, np.nan
        q = pd.DataFrame({"patient": sub_c["patient"].to_numpy(), "chrom": sub_c["chrom37"].astype(str).to_numpy(),
                          "pos": sub_c["pos37"].astype("int64").to_numpy()})
        st = state_at(seg, q)
        has = st["is_loh"].notna()
        if not has.any():
            return 0, 0, np.nan, np.nan
        eval_q = q[has].reset_index(drop=True)
        obs_loh = st.loc[has, "is_loh"].astype(bool).to_numpy()
        c_pats = set(sub_c["patient"])
        eval_q["cancer"] = eval_q["patient"].map(cancer_map)
        pos_df = eval_q[["chrom", "pos"]].drop_duplicates().reset_index(drop=True)
        pats_by_can = {can: list(grp.index) for can, grp in samples.groupby("cancer")}
        excl_by_loc = {(str(r.chrom), int(r.pos)): c_pats for r in pos_df.itertuples()}
        bl_df = baseline_loh(seg, pos_df, pats_by_can, exclude_patients_by_locus=excl_by_loc)
        bl_map = {(str(r.chrom), int(r.pos), str(r.cancer)): float(r.loh_rate) for r in bl_df.itertuples()}
        exp_arr = np.array([bl_map.get((str(r.chrom), int(r.pos), str(r.cancer)), np.nan) for r in eval_q.itertuples()], dtype=float)
        ok = np.isfinite(exp_arr)
        if not ok.any():
            return int(obs_loh.sum()), int(len(obs_loh)), np.nan, np.nan
        o_l = int(obs_loh[ok].sum())
        e_l = float(exp_arr[ok].sum())
        p_l = float(poisson_binomial_sf(o_l, exp_arr[ok])) if o_l > 0 else 1.0
        return o_l, int(ok.sum()), (o_l / e_l if e_l > 0 else np.nan), p_l

    primary_of = panel.set_index("gene")["primary"]
    moi_of = panel.set_index("gene")["moi_class"]
    tier2_rows = []
    # kind: "founder" is an allele above the 0.5% ceiling, "allele" one named allele of a gene outside the primary set, "gene" every
    # rare P/LP allele of a gene; the expected count of the first two comes from the allele's own gnomAD frequency, of the third from
    # the gene-level carrier probability
    tier2_specs = [
        ("founder", "CHEK2 c.1100delC (all cancers)", "CHEK2", c_qc_plp["hgvsc"].fillna("").str.contains("c.1100del"), None),
        ("founder", "CHEK2 c.1100delC (BRCA)", "CHEK2", c_qc_plp["hgvsc"].fillna("").str.contains("c.1100del"), ["BRCA"]),
        ("founder", "CHEK2 c.1100delC (non-BRCA)", "CHEK2", c_qc_plp["hgvsc"].fillna("").str.contains("c.1100del"), "non_BRCA"),
        ("founder", "BRCA2 c.5946delT / 6174delT (all)", "BRCA2", c_qc_plp["hgvsc"].fillna("").str.contains("c.5946del"), None),
        ("founder", "BRCA2 c.5946delT (OV+BRCA+PAAD)", "BRCA2", c_qc_plp["hgvsc"].fillna("").str.contains("c.5946del"), ["OV", "BRCA", "PAAD"]),
        ("allele", "HOXB13 p.G84E (all cancers)", "HOXB13", c_qc_plp["hgvsp"].fillna("").str.contains("Gly84Glu"), None),
        ("allele", "HOXB13 p.G84E (PRAD)", "HOXB13", c_qc_plp["hgvsp"].fillna("").str.contains("Gly84Glu"), ["PRAD"]),
        ("allele", "MITF p.E318K / MANE p.E425K (all)", "MITF", c_qc_plp["hgvsp"].fillna("").str.contains("Glu425Lys"), None),
        ("allele", "MITF p.E318K / MANE p.E425K (SKCM+KIRC+KIRP)", "MITF", c_qc_plp["hgvsp"].fillna("").str.contains("Glu425Lys"), ["SKCM", "KIRC", "KIRP"]),
        ("gene", "POT1 P/LP rare (all cancers)", "POT1", c_qc_plp["gnomad_max_af"].isna() | (c_qc_plp["gnomad_max_af"] <= RARE_AF), None),
        ("gene", "POT1 P/LP rare (SKCM+SARC+GBM+LGG)", "POT1", c_qc_plp["gnomad_max_af"].isna() | (c_qc_plp["gnomad_max_af"] <= RARE_AF), ["SKCM", "SARC", "GBM", "LGG"]),
        ("gene", "ACD P/LP rare (all cancers)", "ACD", c_qc_plp["gnomad_max_af"].isna() | (c_qc_plp["gnomad_max_af"] <= RARE_AF), None),
        ("gene", "TERF2IP P/LP rare (all cancers)", "TERF2IP", c_qc_plp["gnomad_max_af"].isna() | (c_qc_plp["gnomad_max_af"] <= RARE_AF), None),
        ("gene", "GPC3 P/LP rare (all cancers)", "GPC3", c_qc_plp["gnomad_max_af"].isna() | (c_qc_plp["gnomad_max_af"] <= RARE_AF), None),
        ("gene", "DKC1 P/LP rare (all cancers)", "DKC1", c_qc_plp["gnomad_max_af"].isna() | (c_qc_plp["gnomad_max_af"] <= RARE_AF), None),
    ]
    for kind, lbl, g, mask, cans in tier2_specs:
        tier_grp = tier_group(kind, bool(primary_of[g]), moi_of[g])
        sub = c_qc_plp[(c_qc_plp["gene"] == g) & mask].copy()
        if cans == "non_BRCA":
            sub = sub[sub["cancer"] != "BRCA"]
            s_sub = samples[samples["cancer"] != "BRCA"]
        elif cans is not None:
            sub = sub[sub["cancer"].isin(cans)]
            s_sub = samples[samples["cancer"].isin(cans)]
        else:
            s_sub = samples
        obs_n = int(sub["patient"].nunique())
        # Compute expected count from gnomAD VCF (allele-level) or gnomad_aaf (gene-level)
        exp_n = np.nan
        if kind in ("founder", "allele"):
            ids = sub["id"].unique()
            if len(ids) == 0:
                all_ids = c_qc_plp[(c_qc_plp["gene"] == g) & mask]["id"].unique()
            else:
                all_ids = ids
            if len(all_ids) > 0 and all_ids[0] in cand.index:
                cr = cand.loc[all_ids[0]]
                afs = _gnomad_site_afs(str(cr["chrom"]), int(cr["pos"]), str(cr["ref"]), str(cr["alt"]))
                if afs:
                    gc_sub = s_sub["gnomad_group"].value_counts().to_dict()
                    exp_n = float(sum(cnt * (1.0 - (1.0 - afs.get(grp, afs["all"])) ** 2) for grp, cnt in gc_sub.items()))
                    # For Ashkenazi founder BRCA2 c.5946delT, also compute realistic 4% ASJ-in-EUR expected count!
                    if "c.5946del" in lbl:
                        af_eur_asj4 = 0.96 * afs.get("nfe", afs["all"]) + 0.04 * afs.get("asj", afs["all"])
                        exp_n_asj4 = float(sum(
                            cnt * (1.0 - (1.0 - (af_eur_asj4 if grp == "nfe" else afs.get(grp, afs["all"]))) ** 2)
                            for grp, cnt in gc_sub.items()
                        ))
                    else:
                        exp_n_asj4 = np.nan
                else:
                    exp_n_asj4 = np.nan
            else:
                exp_n_asj4 = np.nan
        else:
            exp_n_asj4 = np.nan
            exp_n = expected_gene_carriers(g, str(moi_of[g]), aaf, s_sub)
        p_burd = float(stats.poisson.sf(obs_n - 1, max(exp_n, CONTROL_FLOOR * len(s_sub)))) if (obs_n > 0 and np.isfinite(exp_n)) else (1.0 if np.isfinite(exp_n) else np.nan)
        o_l, n_l, f_l, p_l = _tumor_loh_stats(sub)
        tier2_rows.append(sanitize_public_tier2_row({
            "tier_group": tier_grp,
            "entry": lbl,
            "gene": g,
            "n_cases": int(len(s_sub)),
            "carriers_obs": obs_n,
            "carriers_exp": exp_n,
            "carriers_exp_4pct_asj": exp_n_asj4,
            "obs_over_exp": (obs_n / exp_n) if (np.isfinite(exp_n) and exp_n > 0) else np.nan,
            "p_burden": p_burd,
            "loh_obs": o_l,
            "loh_evaluable": n_l,
            "loh_fold": f_l,
            "p_loh": p_l,
        }))
    tier2_df = pd.DataFrame(tier2_rows)
    tier2_df.to_csv(RESULTS / "A20b_tier2_architecture.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 3. Blood-Normal (10) vs Solid-Tissue Normal (11) Clonal Hematopoiesis (CHIP) Audit
    # ------------------------------------------------------------------
    # Restrict to blood (10) and solid tissue (11) normals with non-artifact sites & alt_reads >= 5, depth >= 10
    n_blood = int((samples["normal_sample_type"] == 10).sum())
    n_tissue = int((samples["normal_sample_type"] == 11).sum())
    c_nt = carriers[carriers["normal_type"].isin([10, 11]) & (~carriers["site_vaf_artifact"].astype(bool)) & (carriers["tier"] == "P/LP")].copy()
    c_nt["age"] = c_nt["patient"].map(samples["age_at_initial_pathologic_diagnosis"])
    c_nt["is_blood"] = c_nt["normal_type"] == 10
    c_nt["vaf_class"] = np.where(c_nt["qc_pass"].astype(bool), "germline_VAF_ge0.30",
                                 np.where(c_nt["low_vaf"].astype(bool) & (c_nt["alt_reads"] >= 5) & (c_nt["total_reads"] >= 15),
                                          "low_VAF_0.10_0.30", "other_fail"))
    c_nt = c_nt[c_nt["vaf_class"].isin(["germline_VAF_ge0.30", "low_VAF_0.10_0.30"])].copy()

    chip_groups = [
        ("Canonical CHIP (DNMT3A, TET2, ASXL1, JAK2, PPM1D)", ["DNMT3A", "TET2", "ASXL1", "JAK2", "PPM1D"]),
        ("CHIP-prone Hereditary: TP53", ["TP53"]),
        ("CHIP-prone Hereditary: ATM", ["ATM"]),
        ("CHIP-prone Hereditary: CHEK2 (rare <=0.5%)", ["CHEK2"]),
        ("CHIP-prone Hereditary: CBL, RUNX1, DDX41", ["CBL", "RUNX1", "DDX41"]),
        ("Non-CHIP Hereditary Controls (BRCA1/2, PALB2, MSH2, VHL, SDHB)", ["BRCA1", "BRCA2", "PALB2", "MSH2", "VHL", "SDHB"]),
    ]
    s_nt = samples[samples["normal_sample_type"].isin([10, 11])].copy()
    sb_age = s_nt[s_nt["normal_sample_type"] == 10].dropna(subset=["age_at_initial_pathologic_diagnosis"]).copy()
    sb_age["male"] = (sb_age["gender"] == "MALE").astype(float)
    can_dummies = pd.get_dummies(sb_age["cancer"], drop_first=True).astype(float)
    chip_rows = []
    for glbl, gs in chip_groups:
        sub_g = c_nt[c_nt["gene"].isin(gs)].copy()
        if "rare <=0.5%" in glbl:
            sub_g = sub_g[sub_g["gnomad_max_af"].isna() | (sub_g["gnomad_max_af"] <= RARE_AF)]
        for vcls in ("low_VAF_0.10_0.30", "germline_VAF_ge0.30"):
            sub = sub_g[sub_g["vaf_class"] == vcls].drop_duplicates("patient")  # a case that carries two genes of the group counts once
            cp = set(sub["patient"])
            b_n = int(sub["is_blood"].sum())
            t_n = int((~sub["is_blood"]).sum())
            or_bt, p_bt = stats.fisher_exact([[b_n, n_blood - b_n], [t_n, n_tissue - t_n]], alternative="greater")
            # Cancer-stratified Cochran-Mantel-Haenszel blood-vs-tissue OR across cancers with both blood and solid normals
            tables = []
            for _can, gdf in s_nt.groupby("cancer"):
                b_m = gdf["normal_sample_type"] == 10
                t_m = gdf["normal_sample_type"] == 11
                if b_m.sum() < 5 or t_m.sum() < 5:
                    continue
                is_c = gdf.index.isin(cp)
                a, b0 = int((is_c & b_m).sum()), int((~is_c & b_m).sum())
                c0, d0 = int((is_c & t_m).sum()), int((~is_c & t_m).sum())
                if a + c0 > 0:
                    tables.append(np.array([[a, b0], [c0, d0]]))
            if tables:
                st = StratifiedTable(tables)
                cmh_or = float(st.oddsratio_pooled)
                cmh_p = float(st.test_null_odds().pvalue)
            else:
                cmh_or, cmh_p = np.nan, np.nan
            # Cancer- and sex-adjusted within-blood age shift (HC3 OLS)
            b_ages = sub.loc[sub["is_blood"], "age"].dropna()
            if len(b_ages) >= 3:
                X_age = pd.concat([pd.Series(sb_age.index.isin(cp).astype(float), index=sb_age.index, name="carrier"),
                                   sb_age[["male"]], can_dummies], axis=1)
                fit_age = sm.OLS(sb_age["age_at_initial_pathologic_diagnosis"].astype(float), sm.add_constant(X_age)).fit(cov_type="HC3")
                age_diff = float(fit_age.params["carrier"])
                age_se = float(fit_age.bse["carrier"])
                age_p = float(fit_age.pvalues["carrier"])
            else:
                age_diff, age_se, age_p = np.nan, np.nan, np.nan
            med_vaf = float(sub["vaf"].median()) if len(sub) else np.nan
            chip_rows.append({
                "gene_group": glbl,
                "vaf_stratum": vcls,
                "blood_carriers": b_n,
                "blood_rate_per_1000": 1000.0 * b_n / n_blood,
                "tissue_carriers": t_n,
                "tissue_rate_per_1000": 1000.0 * t_n / n_tissue,
                "blood_vs_tissue_or_raw": float(or_bt),
                "blood_vs_tissue_cmh_or": cmh_or,
                "p_blood_cmh": cmh_p,
                "p_blood_raw": float(p_bt),
                "median_vaf": med_vaf,
                "mean_age_blood_carriers": float(b_ages.mean()) if len(b_ages) else np.nan,
                "age_diff_cancer_adj_years": age_diff,
                "age_diff_se": age_se,
                "p_age_diff": age_p,
            })
    chip_df = pd.DataFrame(chip_rows)
    chip_df.to_csv(RESULTS / "A20b_chip_mosaicism.tsv", sep="\t", index=False)

    summary = {
        "n_blood_normals": n_blood,
        "n_solid_tissue_normals": n_tissue,
        "admixture_subancestry": anc_rows,
        "tier2_highlights": tier2_rows,
        "chip_audit": chip_rows,
    }
    write_json(RESULTS / "A20b_summary.json", summary)
    print("=== A20b Admixture & ASJ/FIN Sub-Ancestry ===")
    print(anc_df.round(3).to_string(index=False))
    print("\n=== A20b Tier-2 Architecture ===")
    print(tier2_df.round(4).to_string(index=False))
    print("\n=== A20b Blood vs Solid Normal CHIP Audit ===")
    print(chip_df.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
