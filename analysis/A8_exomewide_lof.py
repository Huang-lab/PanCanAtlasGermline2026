#!/usr/bin/env python3
"""A8: exome-wide scan for cancer-type-specific enrichment of rare loss-of-function carriers (exploratory).

For every gene, a case is a carrier when it has a QC-pass rare predicted loss-of-function allele (frameshift, stop gained,
canonical splice, start lost; gnomAD maximum-population AF <= 0.1%) at a biallelic or allele-consistent site.
Artifact filters: sites whose carriers have an off-centre allele fraction, and alleles seen in at least 5 cases but never in gnomAD.
Within-TCGA exact test, stratified by sequencing centre and ancestry, of one cancer type against all other cases.
Panel genes are tested too, so that the known associations calibrate the scan; the discovery list excludes them.

Cancer type is almost completely confounded with sequencing centre and the calling pipeline, so the scan is restricted to
loss-of-function-intolerant genes (gnomAD LOEUF < 0.6, where pLoF carriers are rare and artifacts are least likely to dominate)
and is calibrated by permuting cancer labels within strata: the empirical FDR at a p-value threshold is the mean number of
pairs passing it under permutation divided by the number passing it in the real data.

Outputs: results/A8_lof_scan_<tag>.tsv, A8_summary_<tag>.json, A8_qq_<tag>.tsv

Usage: python3 -I analysis/A8_exomewide_lof.py [--carriers PATH] [--tag NAME] [--min-carriers 3] [--loeuf 0.6] [--perms 1000]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import LOF_PATTERN, RESULTS, load_carriers, load_panel, load_samples, write_json  # noqa: E402
from stats_lib import bh_fdr, stratified_fisher_enrichment  # noqa: E402

MAX_PATIENT_PLOF = 10  # exclude extreme sample-level WGA/sequencing artifact outliers (>=10 rare exome-wide pLoFs)


def scan(gene_carriers: dict[str, np.ndarray], cancer_codes: np.ndarray, cancer_names: list[str], strata_codes: np.ndarray,
         n_strata: int, min_carriers: int) -> list[tuple]:
    """Exact stratified test for every gene and cancer with at least min_carriers carriers in the cancer."""
    n_all = np.bincount(strata_codes, minlength=n_strata)
    out = []
    for gene, idx in gene_carriers.items():
        k_all = np.bincount(strata_codes[idx], minlength=n_strata)
        cc = cancer_codes[idx]
        for ci in np.unique(cc):
            k_c = int((cc == ci).sum())
            if k_c < min_carriers:
                continue
            in_c = cancer_codes == ci
            n_c = np.bincount(strata_codes[in_c], minlength=n_strata)
            kc_s = np.bincount(strata_codes[idx][cc == ci], minlength=n_strata)
            t = stratified_fisher_enrichment(kc_s, n_c, k_all, n_all)
            out.append((gene, cancer_names[ci], k_c, int(len(idx)), int(in_c.sum()), t["mh_or"], t["p"]))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--carriers", type=Path)
    ap.add_argument("--tag", default="main")
    ap.add_argument("--min-carriers", type=int, default=3)
    ap.add_argument("--loeuf", type=float, default=0.6)
    ap.add_argument("--perms", type=int, default=1000)
    ap.add_argument("--max-patient-plof", type=int, default=MAX_PATIENT_PLOF)
    args = ap.parse_args()

    samples = load_samples().reset_index(drop=True)
    panel_genes = set(load_panel()["gene"])
    c_raw = load_carriers(args.carriers)
    c_raw = c_raw[c_raw["qc_pass"].astype(bool) & c_raw["consequence"].fillna("").str.contains(LOF_PATTERN)]
    c_raw = c_raw[(c_raw["gnomad_max_af"].isna()) | (c_raw["gnomad_max_af"] <= 0.001)]
    c_raw = c_raw[~c_raw["site_vaf_artifact"].astype(bool)]
    absent_gnomad = c_raw["gnomad_max_af"].isna() | (c_raw["gnomad_max_af"] == 0)
    c_raw = c_raw[~(absent_gnomad & (c_raw["cohort_ac"] >= 5))]

    # Restrict to constrained (LOEUF < loeuf) or panel genes first, then apply the sample-level artifact filter:
    # whole-genome-amplified (WGA) normal aliquots include extreme pLoF burst outliers (up to 167 rare constrained pLoFs in one
    # normal, vs median 1 and 99.5th percentile 6); drop samples with >= max_patient_plof rare constrained pLoF genes.
    loeuf = pd.to_numeric(c_raw["loeuf"], errors="coerce")
    c_raw = c_raw[(loeuf < args.loeuf) | c_raw["gene"].isin(panel_genes)].copy()
    per_pat = c_raw.drop_duplicates(["patient", "gene"]).groupby("patient").size()
    outlier_pats = set(per_pat[per_pat >= args.max_patient_plof].index)
    samples = samples[~samples["patient"].isin(outlier_pats)].reset_index(drop=True)
    pos = {p: i for i, p in enumerate(samples["patient"])}
    c_all = c_raw[c_raw["patient"].isin(pos)].copy()
    # Keep allele-level counts per (gene, cancer) so single-allele paralog/WGA artifacts are explicitly visible
    pat_cancer = samples.set_index("patient")["cancer"]
    c_all["cancer"] = c_all["patient"].map(pat_cancer)
    allele_stats = (c_all.groupby(["gene", "cancer", "id"])["patient"].nunique().reset_index(name="n")
                    .groupby(["gene", "cancer"]).agg(n_distinct_alleles=("id", "nunique"), top_allele_carriers=("n", "max"))
                    .reset_index())
    c = c_all.drop_duplicates(["patient", "gene"])
    print(f"{len(c)} gene-level pLoF carrier calls in {c['gene'].nunique()} genes (LOEUF < {args.loeuf} or panel; "
          f"excluded {len(outlier_pats)} samples with >= {args.max_patient_plof} rare pLoFs)")

    gene_carriers = {g: np.array([pos[p] for p in grp["patient"]]) for g, grp in c.groupby("gene") if len(grp) >= args.min_carriers}
    cancer_names = sorted(samples["cancer"].unique())
    cancer_codes = samples["cancer"].map({n: i for i, n in enumerate(cancer_names)}).to_numpy()
    # Stratify by sequencing centre, ancestry AND normal DNA analyte (D vs WGA) so WGA-heavy cancers (such as OV) cannot inflate p-values
    if samples["normal_analyte"].isna().any():
        raise ValueError("the normal DNA analyte is missing for some cases: the strata would silently take them as native DNA")
    samples["stratum3"] = samples["stratum2"] + "|" + samples["normal_analyte"]
    strata_names = sorted(samples["stratum3"].unique())
    strata_codes = samples["stratum3"].map({n: i for i, n in enumerate(strata_names)}).to_numpy()

    real = pd.DataFrame(scan(gene_carriers, cancer_codes, cancer_names, strata_codes, len(strata_names), args.min_carriers),
                        columns=["gene", "cancer", "carriers", "carriers_total", "n_cases", "mh_or", "p"])
    if real.empty:
        print("no testable pairs")
        return 0
    real = real.merge(allele_stats, on=["gene", "cancer"], how="left")
    real["top_allele_share"] = real["top_allele_carriers"] / real["carriers"]
    real["in_panel"] = real["gene"].isin(panel_genes)
    # Compute BH FDR separately for non-panel discovery genes vs panel genes so known panel positives do not dilute non-panel FDR
    n_panel_tested = sum(1 for g in gene_carriers if g in panel_genes)
    n_nonpanel_tested = len(gene_carriers) - n_panel_tested
    real["fdr"] = np.nan
    for is_p, n_g in ((True, n_panel_tested), (False, n_nonpanel_tested)):
        mask = real["in_panel"] == is_p
        if mask.any():
            real.loc[mask, "fdr"] = bh_fdr(real.loc[mask, "p"].to_numpy(), m=n_g * len(cancer_names))
    real = real.sort_values("p")
    real.to_csv(RESULTS / f"A8_lof_scan_{args.tag}.tsv", sep="\t", index=False)

    # DNA-normals-only sensitivity (excluding WGA normals completely)
    dna_mask = samples["normal_analyte"] == "D"
    dna_idx_map = {old_i: new_i for new_i, old_i in enumerate(np.where(dna_mask)[0])}
    gc_dna = {g: np.array([dna_idx_map[i] for i in idx if i in dna_idx_map], dtype=int) for g, idx in gene_carriers.items()}
    gc_dna = {g: idx for g, idx in gc_dna.items() if len(idx) >= args.min_carriers}
    dna_cancers = cancer_codes[dna_mask]
    dna_strata = strata_codes[dna_mask]
    dna_real = pd.DataFrame(scan(gc_dna, dna_cancers, cancer_names, dna_strata, len(strata_names), args.min_carriers),
                            columns=["gene", "cancer", "carriers", "carriers_total", "n_cases", "mh_or", "p"])
    dna_non = dna_real[~dna_real["gene"].isin(panel_genes)] if len(dna_real) else pd.DataFrame(columns=["p"])

    # permutation null: shuffle cancer labels within centre x ancestry x analyte strata
    rng = np.random.default_rng(20261125)
    thresholds = [1e-3, 1e-4, 1e-5]
    null_hits = {t: [] for t in thresholds}
    null_min_p = []
    null_p = []  # every permuted p-value of the non-panel pairs, for a QQ plot against the null that the filter on carriers produces
    for _ in range(args.perms):
        perm = cancer_codes.copy()
        for s in range(len(strata_names)):
            ix = np.where(strata_codes == s)[0]
            perm[ix] = rng.permutation(perm[ix])
        res = pd.DataFrame(scan(gene_carriers, perm, cancer_names, strata_codes, len(strata_names), args.min_carriers),
                           columns=["gene", "cancer", "carriers", "carriers_total", "n_cases", "mh_or", "p"])
        res = res[~res["gene"].isin(panel_genes)]
        null_p.append(res["p"].to_numpy())
        for t in thresholds:
            null_hits[t].append(int((res["p"] < t).sum()))
        null_min_p.append(float(res["p"].min()) if len(res) else 1.0)
    non = real[~real["in_panel"]]
    summary = {"genes_tested": len(gene_carriers), "non_panel_genes_tested": n_nonpanel_tested,
               "outlier_samples_excluded": int(len(outlier_pats)), "max_patient_plof": args.max_patient_plof,
               "tested_pairs": int(len(real)), "tested_pairs_non_panel": int(len(non)),
               "loeuf_cutoff": args.loeuf, "permutations": args.perms,
               "panel_pairs_fdr_lt_0.05": int(((real["in_panel"]) & (real["fdr"] < 0.05)).sum()),
               "non_panel_pairs_fdr_lt_0.05": int((non["fdr"] < 0.05).sum()), "non_panel_pairs_fdr_lt_0.15": int((non["fdr"] < 0.15).sum()),
               "dna_only_non_panel_p_lt_0.001": int((dna_non["p"] < 1e-3).sum()),
               "dna_only_non_panel_tested_pairs": int(len(dna_non))}
    pooled = np.concatenate(null_p) if null_p else np.array([1.0])
    for t in thresholds:
        obs = int((non["p"] < t).sum())
        exp = float(np.mean(null_hits[t]))
        # share of permutations with at least as many pairs below the threshold as observed (add-one)
        tail = float((1 + (np.array(null_hits[t]) >= obs).sum()) / (args.perms + 1))
        summary[f"p_lt_{t:g}"] = {"observed": obs, "expected_under_permutation": exp, "empirical_fdr": (exp / obs) if obs else None,
                                  "permutation_tail_probability": tail}
    summary["median_p_observed"], summary["median_p_permuted"] = float(non["p"].median()), float(np.median(pooled))
    summary["share_p_lt_0.05_observed"], summary["share_p_lt_0.05_permuted"] = float((non["p"] < 0.05).mean()), float((pooled < 0.05).mean())
    summary["observed_min_p"] = float(non["p"].min())
    # add-one estimate: with a few permutations a count of zero only says that the p-value is below the resolution 1 / (perms + 1)
    summary["empirical_fwer_of_min_p"] = float((1 + (np.array(null_min_p) <= non["p"].min()).sum()) / (args.perms + 1))
    write_json(RESULTS / f"A8_summary_{args.tag}.json", summary)
    # The tested pairs need at least three carriers, so their p-values are not uniform under the null (the median permuted p-value is
    # well below the uniform 0.5). The QQ plot therefore uses the quantiles of the pooled permuted p-values as its expectation; the uniform
    # expectation is kept in its own column.
    obs_p = np.sort(non["p"].to_numpy())
    ranks = np.arange(1, len(non) + 1) / (len(non) + 1)
    pd.DataFrame({"expected": -np.log10(ranks), "expected_permuted": -np.log10(np.maximum(np.quantile(pooled, ranks), 1e-300)),
                  "observed": -np.log10(obs_p)}).to_csv(RESULTS / f"A8_qq_{args.tag}.tsv", sep="\t", index=False)
    print(json.dumps(summary, indent=2))
    print(non.head(15).round(6).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
