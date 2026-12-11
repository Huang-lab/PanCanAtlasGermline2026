#!/usr/bin/env python3
"""A20: how far the excess over gnomAD depends on the control design, normal DNA analyte, founder ceilings and read-level QC.

The headline compares the cases that carry a P/LP allele of the primary set with the carriers expected from ancestry-matched gnomAD v4.1
(A3). This step asks, with aggregate counts only, where that comparison could be biased and by how much:

  uncertainty  the calibrated excess with a confidence interval that includes the error of the recessive-gene calibration factor
  ancestry     observed and expected carriers by the ancestry group of the case, and the excess without each group in turn
  centre       the same by sequencing centre, and a test of the heterogeneity of the recessive-gene factor between centres
  analyte      DNA normals vs whole-genome-amplified (WGA) normals (quantifying WGA allele dropout)
  age          the excess by age at diagnosis (clonal hematopoiesis of blood-derived normals would raise it with age, not lower it)
  novelty      carriers of alleles in the PASS gnomAD control table against alleles absent from it, partitioned without patient
               double-counting and with delta-method 95% confidence intervals
  qc           the same comparison under the 2018 read criteria, with and without the recurrent-site rule of the strict criteria
  controls     expectation from the non-UK-Biobank subset of gnomAD for European cases, established vs non-cancer recessive-gene
               calibration, sample-outlier exclusion, and founder alleles excluded by the 0.5% subpopulation AF ceiling

Usage: python3 -I analysis/A20_control_sensitivity.py
Outputs: results/A20_*.tsv and results/A20_summary.json (counts only, no case identifier)
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    LOF_PATTERN, MIN_PUBLIC_COUNT, RARE_AF, RESULTS, ROOT, carrier_matrix, gnomad_aaf, gnomad_plp_alleles, load_carriers,
    load_panel, load_samples, public_count, write_json,
)

AGE_BINS = [0, 45, 55, 65, 75, 200]
AGE_LABELS = ["<45", "45-54", "55-64", "65-74", "75+"]
CAND = ROOT / "data/controlled_derived/stage4/candidates.tsv.gz"
GN_VCF_DIR = ROOT / "data/public/reference/gnomad_v4.1_panel/vcf"


def expected_per_case(aaf: pd.DataFrame, genes: list[str], group: pd.Series) -> pd.Series:
    """Probability that each case carries at least one qualifying allele in `genes`, from the gnomAD group named in `group`."""
    a = aaf.reindex(genes).fillna(0.0)
    out = pd.Series(0.0, index=group.index)
    for grp, idx in group.groupby(group).groups.items():
        col = a[grp]
        out.loc[idx] = float(1.0 - (1.0 - col).prod())
    return out


def compare(obs: pd.Series, exp: pd.Series, obs_ar: pd.Series, exp_ar: pd.Series, mask: pd.Series | None = None) -> dict:
    """Observed and expected carriers of the primary set, the recessive-gene factor, and the raw and calibrated excess per 100 cases."""
    if mask is not None:
        obs, exp, obs_ar, exp_ar = obs[mask], exp[mask], obs_ar[mask], exp_ar[mask]
    n, o, e = len(obs), int(obs.sum()), float(exp.sum())
    o_ar, e_ar = int(obs_ar.sum()), float(exp_ar.sum())
    r = o_ar / e_ar if e_ar > 0 else np.nan
    return {"n_cases": n, "observed": o, "expected": e, "o_over_e": o / e if e > 0 else np.nan, "excess_per_100": 100 * (o - e) / n,
            "recessive_observed": o_ar, "recessive_expected": e_ar, "recessive_factor": r,
            "excess_calibrated_per_100": 100 * (o - e * r) / n if e_ar > 0 else np.nan}


def _founder_expected_from_vcf(chrom: str, pos: int, ref: str, alt: str, gcounts: dict[str, int]) -> float:
    """Expected carriers of one gnomAD allele among cases with the group counts `gcounts`, from its counts in the gnomAD panel VCF."""
    vcf = GN_VCF_DIR / f"gnomad.exomes.v4.1.panel.{chrom}.vcf.gz"
    if not vcf.exists():
        raise FileNotFoundError(f"{vcf}: run scripts/05_fetch_gnomad_panel.sh")
    fmt = "%CHROM:%POS:%REF:%ALT\t%INFO/AC\t%INFO/AN\t%INFO/AC_nfe\t%INFO/AN_nfe\t%INFO/AC_afr\t%INFO/AN_afr\t%INFO/AC_eas\t%INFO/AN_eas\t%INFO/AC_sas\t%INFO/AN_sas\t%INFO/AC_amr\t%INFO/AN_amr\n"
    out = subprocess.run(["bcftools", "query", "-r", f"{chrom}:{pos}-{pos}", "-f", fmt, str(vcf)],
                         capture_output=True, text=True, check=True).stdout
    target = f"{chrom}:{pos}:{ref}:{alt}"
    for line in out.splitlines():
        parts = line.split("\t")
        if parts[0] != target:
            continue
        vals = [float(x) if x != "." else np.nan for x in parts[1:]]
        af = {"all": vals[0] / vals[1], "nfe": vals[2] / vals[3], "afr": vals[4] / vals[5],
              "eas": vals[6] / vals[7], "sas": vals[8] / vals[9], "amr": vals[10] / vals[11]}
        return float(sum(n * (1.0 - (1.0 - (af[g] if np.isfinite(af[g]) else af["all"])) ** 2) for g, n in gcounts.items()))
    raise ValueError(f"{target} is not in {vcf.name}")


def main() -> int:
    samples = load_samples().set_index("patient")
    panel = load_panel()
    genes = sorted(panel[panel["primary"]]["gene"])
    ar_genes = sorted(panel[panel["moi_class"] == "AR"]["gene"])
    ar_est = sorted(panel[(panel["moi_class"] == "AR") & panel["established"]]["gene"])
    ar_nonest = sorted(panel[(panel["moi_class"] == "AR") & ~panel["established"]]["gene"])
    carriers = load_carriers()
    carriers = carriers[carriers["patient"].isin(samples.index)].copy()
    carriers["qc_lenient_site"] = carriers["qc_lenient"].astype(bool) & ~carriers["site_vaf_artifact"].astype(bool)
    aaf = gnomad_aaf("any")
    grp = samples["gnomad_group"]
    exp = expected_per_case(aaf, genes, grp)
    exp_ar = expected_per_case(aaf, ar_genes, grp)

    def obs_of(qc: str, sub: pd.DataFrame | None = None, gs: list[str] | None = None) -> pd.Series:
        m = carrier_matrix(carriers if sub is None else sub, gs or genes, qc=qc).reindex(samples.index, fill_value=False)
        return m.any(axis=1)

    obs, obs_ar = obs_of("qc_pass"), obs_of("qc_pass", gs=ar_genes)
    head = compare(obs, exp, obs_ar, exp_ar)
    n = head["n_cases"]
    # Uncertainty of the calibrated excess: Poisson error of the observed carriers plus the error of the recessive-gene factor
    # (observed recessive carriers are Poisson); the gnomAD sampling error is negligible (A3 and the fifth review).
    var = head["observed"] + (head["expected"] ** 2) * head["recessive_observed"] / head["recessive_expected"] ** 2
    se = float(np.sqrt(var))
    raw_se = float(np.sqrt(head["observed"]))
    unc = {**head, "excess_calibrated_se_per_100": 100 * se / n, "excess_calibrated_lo": head["excess_calibrated_per_100"] - 196 * se / n,
           "excess_calibrated_hi": head["excess_calibrated_per_100"] + 196 * se / n,
           "excess_raw_lo": head["excess_per_100"] - 196 * raw_se / n, "excess_raw_hi": head["excess_per_100"] + 196 * raw_se / n}

    # ancestry and centre
    anc = pd.DataFrame([{"ancestry": a, **compare(obs, exp, obs_ar, exp_ar, samples["ancestry"] == a)} for a in sorted(samples["ancestry"].unique())])
    loo = pd.DataFrame([{"left_out": a, **compare(obs, exp, obs_ar, exp_ar, samples["ancestry"] != a)} for a in sorted(samples["ancestry"].unique())])
    anc.to_csv(RESULTS / "A20_ancestry.tsv", sep="\t", index=False)
    loo.to_csv(RESULTS / "A20_leave_one_ancestry_out.tsv", sep="\t", index=False)
    cen = pd.DataFrame([{"centre": c, **compare(obs, exp, obs_ar, exp_ar, samples["center_group"] == c)} for c in sorted(samples["center_group"].unique())])
    cen.to_csv(RESULTS / "A20_centre.tsv", sep="\t", index=False)
    big = cen[cen["recessive_expected"] > 20]
    tot_o, tot_e = big["recessive_observed"].sum(), big["recessive_expected"].sum()
    exp_o = tot_o * big["recessive_expected"] / tot_e
    chi2 = float(((big["recessive_observed"] - exp_o) ** 2 / exp_o).sum())
    centre_het = {"chi2": chi2, "df": int(len(big) - 1), "p": float(stats.chi2.sf(chi2, len(big) - 1))}

    # Normal DNA analyte stratification (native DNA "D" vs whole-genome-amplified "W")
    an = pd.DataFrame([{"analyte": a, **compare(obs, exp, obs_ar, exp_ar, samples["normal_analyte"] == a)} for a in ("D", "W")])
    an.to_csv(RESULTS / "A20_analyte.tsv", sep="\t", index=False)
    a_tot_o, a_tot_e = an["recessive_observed"].sum(), an["recessive_expected"].sum()
    a_exp_o = a_tot_o * an["recessive_expected"] / a_tot_e
    a_chi2 = float(((an["recessive_observed"] - a_exp_o) ** 2 / a_exp_o).sum())
    analyte_summary = {
        "DNA": an[an["analyte"] == "D"].iloc[0].to_dict(),
        "WGA": an[an["analyte"] == "W"].iloc[0].to_dict(),
        "recessive_heterogeneity_chi2": a_chi2,
        "recessive_heterogeneity_p": float(stats.chi2.sf(a_chi2, 1)),
    }

    # Established-cancer AR vs non-cancer AR calibration breakdown
    exp_ar_est = expected_per_case(aaf, ar_est, grp)
    exp_ar_nonest = expected_per_case(aaf, ar_nonest, grp)
    obs_ar_est = obs_of("qc_pass", gs=ar_est)
    obs_ar_nonest = obs_of("qc_pass", gs=ar_nonest)
    recessive_subgroups = {
        "established_cancer_ar": {"n_genes": len(ar_est), "observed": int(obs_ar_est.sum()), "expected": float(exp_ar_est.sum()),
                                  "factor": float(obs_ar_est.sum() / exp_ar_est.sum()),
                                  "excess_calibrated_per_100": 100 * (head["observed"] - head["expected"] * (obs_ar_est.sum() / exp_ar_est.sum())) / n},
        "non_cancer_ar": {"n_genes": len(ar_nonest), "observed": int(obs_ar_nonest.sum()), "expected": float(exp_ar_nonest.sum()),
                          "factor": float(obs_ar_nonest.sum() / exp_ar_nonest.sum())},
    }

    # Sample-level artifact/swap sensitivity (excluding >=10 rare constrained-gene pLoFs matching A8, and low-TMB multi-primary-hit normal swaps)
    loeuf = pd.to_numeric(carriers["loeuf"], errors="coerce")
    absent_gn = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] == 0)
    lof_rare = carriers[carriers["qc_pass"].astype(bool) & carriers["consequence"].fillna("").str.contains(LOF_PATTERN) &
                        (carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= 0.001)) &
                        ~carriers["site_vaf_artifact"].astype(bool) & ~(absent_gn & (carriers["cohort_ac"] >= 5)) &
                        ((loeuf < 0.6) | carriers["gene"].isin(set(panel["gene"])))]
    n_plof = lof_rare.drop_duplicates(["patient", "gene"]).groupby("patient").size().reindex(samples.index, fill_value=0)
    prim_rare = carriers[(carriers["tier"] == "P/LP") & carriers["qc_pass"].astype(bool) & carriers["gene"].isin(genes) &
                         (carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF))]
    n_prim_alleles = prim_rare.groupby("patient").size().reindex(samples.index, fill_value=0)
    # Suspected tumor-normal swap: >= 4 primary P/LP calls in normal with tumor TMB < 0.1 mut/Mb (flags one UCEC case)
    swap_suspect = (n_prim_alleles >= 4) & (samples["tmb_nonsilent_per_mb"] < 0.1)
    clean_sample_mask = (n_plof < 10) & ~swap_suspect
    sample_qc_sensitivity = {
        "outlier_constrained_plof_ge10_samples": int((n_plof >= 10).sum()),
        "swap_suspect_samples": int(swap_suspect.sum()),
        "excluded_samples_total": int((~clean_sample_mask).sum()),
        "clean_samples": compare(obs, exp, obs_ar, exp_ar, clean_sample_mask),
    }

    # age at diagnosis
    age = pd.to_numeric(samples["age_at_initial_pathologic_diagnosis"], errors="coerce")
    band = pd.cut(age, AGE_BINS, labels=AGE_LABELS, right=False)
    age_tab = pd.DataFrame([{"age": a, **compare(obs, exp, obs_ar, exp_ar, band == a)} for a in AGE_LABELS])
    age_tab.to_csv(RESULTS / "A20_age.tsv", sep="\t", index=False)

    # Alleles present in the PASS gnomAD control table vs absent from it (matched strictly on GRCh38 ID so non-PASS gnomAD alleles
    # with zero expectation are not mixed into observed_known, and counting unique patients without double-counting overlap cases).
    gn_pass = set(gnomad_plp_alleles("any")["id"])
    cand_map = pd.read_csv(CAND, sep="\t", usecols=["id", "chrom", "pos", "ref", "alt"], dtype={"chrom": str}).drop_duplicates("id")
    cand_map["id38"] = "chr" + cand_map["chrom"] + ":" + cand_map["pos"].astype(str) + ":" + cand_map["ref"] + ":" + cand_map["alt"]
    id38_map = cand_map.set_index("id")["id38"].to_dict()
    in_gn_pass = carriers["id"].map(id38_map).isin(gn_pass)
    known = carriers[in_gn_pass]
    novel = carriers[~in_gn_pass]
    nov_rows = []
    for label, gs, e_vec in (("primary", genes, exp), ("recessive-class", ar_genes, exp_ar)):
        o_known, o_novel, o_all = obs_of("qc_pass", known, gs), obs_of("qc_pass", novel, gs), obs_of("qc_pass", None, gs)
        both_kn = int((o_known & o_novel).sum())
        o_novel_only = o_novel & ~o_known
        nov_rows.append({"genes": label, "observed_any": int(o_all.sum()), "observed_known": int(o_known.sum()),
                         "observed_novel": int(o_novel.sum()), "observed_novel_only": int(o_novel_only.sum()),
                         "observed_both_known_and_novel": both_kn,
                         "expected_known": float(e_vec.sum()), "known_over_expected": float(o_known.sum() / e_vec.sum()),
                         "novel_per_expected_known": float(o_novel_only.sum() / e_vec.sum()),
                         "novel_share": float(o_novel.sum() / max(o_all.sum(), 1))})
    nov = pd.DataFrame(nov_rows)
    nov.to_csv(RESULTS / "A20_novel_alleles.tsv", sep="\t", index=False)
    p_row, r_row = nov.iloc[0], nov.iloc[1]
    known_factor = float(r_row["known_over_expected"])
    e_p, e_r = float(p_row["expected_known"]), float(r_row["expected_known"])
    ok_p, ok_r = float(p_row["observed_known"]), float(r_row["observed_known"])
    on_p, on_r = float(p_row["observed_novel_only"]), float(r_row["observed_novel_only"])
    known_excess = 100 * (ok_p - e_p * known_factor) / n
    known_se = 100 * float(np.sqrt(ok_p + (e_p / e_r) ** 2 * ok_r)) / n
    novel_expected = float(r_row["novel_per_expected_known"] * e_p)
    novel_excess = 100 * (on_p - novel_expected) / n
    novel_se = 100 * float(np.sqrt(on_p + (e_p / e_r) ** 2 * on_r)) / n
    novelty = {"known_factor": known_factor,
               "excess_known_calibrated_per_100": float(known_excess),
               "excess_known_ci": [float(known_excess - 1.96 * known_se), float(known_excess + 1.96 * known_se)],
               "novel_observed": int(p_row["observed_novel"]),
               "novel_only_observed": int(on_p),
               "both_known_and_novel_observed": int(p_row["observed_both_known_and_novel"]),
               "novel_expected_from_recessive_rate": novel_expected,
               "excess_novel_per_100": float(novel_excess),
               "excess_novel_ci": [float(novel_excess - 1.96 * novel_se), float(novel_excess + 1.96 * novel_se)],
               "excess_known_plus_novel_per_100": float(known_excess + novel_excess)}

    # Founder alleles in primary genes excluded by the uniform 0.5% maximum-subpopulation AF ceiling
    gcounts = grp.value_counts().to_dict()
    founders = []
    for label, vid, ch38, pos38, ref38, alt38, reason in (
        ("BRCA2 c.5946delT (6174delT)", "37:13:32914437:GT:G", "chr13", 32340300, "GT", "G", "AF_asj=0.53% (>0.5% ceiling); gnomAD PASS"),
        ("CHEK2 c.1100delC", "37:22:29091856:AG:A", "chr22", 28695868, "AG", "A", "AF_fin=0.85% (>0.5% ceiling); gnomAD AS_VQSR"),
        ("MSH2 c.942+3A>T", "37:2:47641560:A:T", "chr2", 47414421, "A", "T", "AF_afr=0.68% (>0.5% ceiling; low-AN poly-A tract)"),
    ):
        k_f = int(carriers[(carriers["id"] == vid) & carriers["qc_pass"].astype(bool)]["patient"].nunique())
        e_f = _founder_expected_from_vcf(ch38, pos38, ref38, alt38, gcounts)
        founders.append({"allele": label, "carriers": public_count(k_f), "expected_gnomad": e_f,
                         "net_excess_carriers": (k_f - e_f) if k_f >= MIN_PUBLIC_COUNT else None, "reason_excluded": reason})

    # quality control: strict, the 2018 read criteria with the recurrent-site rule, the 2018 read criteria alone
    qc_rows = []
    for label, col in (("strict (default)", "qc_pass"), ("2018 read criteria and recurrent-site rule", "qc_lenient_site"), ("2018 read criteria", "qc_lenient")):
        qc_rows.append({"qc": label, **compare(obs_of(col), exp, obs_of(col, gs=ar_genes), exp_ar)})
    qc = pd.DataFrame(qc_rows)
    qc.to_csv(RESULTS / "A20_qc.tsv", sep="\t", index=False)
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    only = carriers[(carriers["tier"] == "P/LP") & carriers["gene"].isin(genes) & rare & carriers["qc_lenient"].astype(bool) & ~carriers["qc_pass"].astype(bool)]
    top = only.groupby("id").size().sort_values(ascending=False)
    flagged = only["site_vaf_artifact"].astype(bool)
    names = only.drop_duplicates("id").set_index("id").loc[top.head(6).index]
    top_alleles = [{"allele": f"{g} {str(h).split(':', 1)[-1]}", "rows": int(cnt)} for g, h, cnt in zip(names["gene"], names["hgvsc"], top.head(6))]
    qc_concentration = {"lenient_only_rows": int(len(only)), "alleles": int(len(top)), "rows_at_top6_alleles": int(top.head(6).sum()), "top_alleles": top_alleles,
                        "rows_at_flagged_sites": int(flagged.sum()), "top6_median_vaf": float(only[only["id"].isin(top.head(6).index)]["vaf"].median())}

    # expectation from the non-UK-Biobank subset of gnomAD for the cases of European ancestry
    eur = samples["ancestry"] == "EUR"
    grp_nu = grp.where(~eur, "non_ukb_nfe")
    exp_nu = expected_per_case(aaf, genes, grp_nu)
    exp_ar_nu = expected_per_case(aaf, ar_genes, grp_nu)
    non_ukb = {"eur_cases": int(eur.sum()), "nfe": compare(obs, exp, obs_ar, exp_ar, eur),
               "non_ukb_nfe": compare(obs, exp_nu, obs_ar, exp_ar_nu, eur), "all_cases_non_ukb_for_eur": compare(obs, exp_nu, obs_ar, exp_ar_nu)}

    summary = {"headline": unc, "centre_heterogeneity": centre_het, "analyte": analyte_summary,
               "recessive_subgroups": recessive_subgroups, "sample_qc_sensitivity": sample_qc_sensitivity,
               "founder_alleles_above_rare_af": founders, "novelty": novelty,
               "qc_concentration": qc_concentration, "non_ukb": non_ukb}
    write_json(RESULTS / "A20_summary.json", summary)
    pd.set_option("display.width", 250)
    for name, t in (("ancestry", anc), ("leave one ancestry out", loo), ("centre", cen), ("analyte", an), ("age", age_tab), ("novelty", nov), ("qc", qc)):
        print(f"\n{name}\n{t.round(3).to_string(index=False)}")
    print(json.dumps(summary, indent=2, default=float))
    return 0


if __name__ == "__main__":
    sys.exit(main())
