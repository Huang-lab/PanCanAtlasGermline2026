#!/usr/bin/env python3
"""A10b: how much does loss of heterozygosity at the locus say about a variant once the baseline LOH rate is accounted for?

Pathogenic variants sit in genes and cancers where LOH is common in every tumor (BRCA1 on 17q in ovarian cancer), so the plain
ratio P(LOH | pathogenic) / P(LOH | benign-like) mixes the variant's effect with where the variant is. Each carrier tumor has a
baseline: the LOH rate at the same locus among non-carrier tumors of the same cancer type (A4). This step

  1. reports observed over expected LOH for pathogenic and benign-like carrier tumors, and the ratio of the two folds,
  2. computes the likelihood ratio within five strata of the baseline (below 10%, 10 to 20%, 20 to 40%, 40 to 60%, above 60%)
     and a Mantel-Haenszel pooled ratio with a bootstrap interval over variants,
  3. estimates the excess-LOH share pi = (observed - expected) / (n - expected) overall and per baseline stratum (showing that pi
     increases with baseline rather than being constant across loci),
  4. repeats 1 for the out-of-time labels of A15, with variant-level bootstrap 95% intervals and exact Poisson-binomial p-values.

Sets: dominant tumor-suppressor-like genes of the primary set; pathogenic = P/LP, benign-like = rare missense VUS with REVEL <= 0.2;
all variants, missense pathogenic variants, and variants seen in one carrier.

Usage: python3 -I analysis/A10b_loh_lr_baseline.py [--tag main]
Outputs: results/A10b_loh_baseline_<tag>.tsv, results/A10b_summary_<tag>.json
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
from common import LOF_PATTERN, RESULTS, TABLES, load_variant_evidence, write_json  # noqa: E402
from stats_lib import poisson_binomial_sf  # noqa: E402

BINS = [0.0, 0.10, 0.20, 0.40, 0.60, 1.0001]
BIN_LABELS = ["below 10%", "10 to 20%", "20 to 40%", "40 to 60%", "above 60%"]


def mh_from_counts(lp: np.ndarray, np_: np.ndarray, ln: np.ndarray, nn: np.ndarray) -> float:
    """Mantel-Haenszel rate ratio of LOH, pathogenic against benign-like, from per-stratum LOH counts and tumor counts."""
    t = np_ + nn
    ok = (np_ > 0) & (nn > 0)
    num, den = (lp[ok] * nn[ok] / t[ok]).sum(), (ln[ok] * np_[ok] / t[ok]).sum()
    return float(num / den) if den > 0 else np.nan


def per_variant(g: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per variant: tumors and LOH tumors in each baseline stratum, and the sum of baselines."""
    ids = g["id"].astype("category")
    v, k = ids.cat.codes.to_numpy(), g["bin"].cat.codes.to_numpy()
    n = np.zeros((ids.cat.categories.size, len(BIN_LABELS)))
    loh = np.zeros_like(n)
    np.add.at(n, (v, k), 1.0)
    np.add.at(loh, (v, k), g["loh"].to_numpy(float))
    base = np.bincount(v, weights=g["baseline_loh"].to_numpy(float), minlength=n.shape[0])
    return n, loh, base


def summarize(d: pd.DataFrame, label: str, reps: int = 2000, seed: int = 17) -> tuple[dict, list[dict]]:
    pos, neg = d[d["pos"]], d[~d["pos"]]
    n_p, l_p, b_p = per_variant(pos)
    n_n, l_n, b_n = per_variant(neg)

    def stats_of(ip: np.ndarray, in_: np.ndarray) -> tuple[float, float, float, float]:
        np_s, lp_s, nn_s, ln_s = n_p[ip].sum(0), l_p[ip].sum(0), n_n[in_].sum(0), l_n[in_].sum(0)
        bp, bn = b_p[ip].sum(), b_n[in_].sum()
        tot_p, tot_n = np_s.sum(), nn_s.sum()
        rate_p = lp_s.sum() / tot_p if tot_p > 0 else np.nan
        rate_n = ln_s.sum() / tot_n if tot_n > 0 else np.nan
        crude = rate_p / rate_n if (rate_n and rate_n > 0) else np.nan
        ff = (lp_s.sum() / bp) / (ln_s.sum() / bn) if (bp > 0 and bn > 0 and ln_s.sum() > 0) else np.nan
        pi = (lp_s.sum() - bp) / (tot_p - bp) if tot_p > bp else np.nan
        return mh_from_counts(lp_s, np_s, ln_s, nn_s), crude, ff, pi

    all_p, all_n = np.arange(n_p.shape[0]), np.arange(n_n.shape[0])
    mh, crude, ff, pi = stats_of(all_p, all_n)
    rng = np.random.default_rng(seed)
    boots = np.array([stats_of(rng.choice(all_p, len(all_p)), rng.choice(all_n, len(all_n))) for _ in range(reps)])  # over variants

    def ci(j: int) -> list[float]:
        return [float(v) for v in np.nanpercentile(boots[:, j], [2.5, 97.5])]

    fold_p, fold_n = pos["loh"].sum() / pos["baseline_loh"].sum(), neg["loh"].sum() / neg["baseline_loh"].sum()
    s = {"set": label, "pathogenic_variants": int(pos["id"].nunique()), "pathogenic_tumors": int(len(pos)), "benign_like_variants": int(neg["id"].nunique()),
         "benign_like_tumors": int(len(neg)), "loh_rate_pathogenic": float(pos["loh"].mean()), "loh_rate_benign_like": float(neg["loh"].mean()),
         "baseline_pathogenic": float(pos["baseline_loh"].mean()), "baseline_benign_like": float(neg["baseline_loh"].mean()),
         "lr_crude": float(crude), "lr_crude_ci": ci(1),
         "fold_pathogenic": float(fold_p), "fold_benign_like": float(fold_n), "ratio_of_folds": float(ff), "ratio_of_folds_ci": ci(2),
         "lr_mantel_haenszel": float(mh), "lr_mantel_haenszel_ci": ci(0), "pi_excess_loh": float(pi), "pi_ci": ci(3)}
    rows = []
    for b, g in d.groupby("bin", observed=True):
        p, n = g[g["pos"]], g[~g["pos"]]
        bp_b = float(p["baseline_loh"].sum())
        pi_b = (float(p["loh"].sum()) - bp_b) / (len(p) - bp_b) if len(p) > bp_b else np.nan
        rows.append({"set": label, "baseline_bin": b, "pathogenic_tumors": len(p), "pathogenic_loh": int(p["loh"].sum()),
                     "benign_like_tumors": len(n), "benign_like_loh": int(n["loh"].sum()),
                     "rate_pathogenic": p["loh"].mean() if len(p) else np.nan,
                     "rate_benign_like": n["loh"].mean() if len(n) else np.nan,
                     "lr": (p["loh"].mean() / n["loh"].mean()) if len(p) and len(n) and n["loh"].sum() > 0 else np.nan,
                     "mean_baseline": g["baseline_loh"].mean(),
                     "mean_baseline_pathogenic": p["baseline_loh"].mean() if len(p) else np.nan,
                     "mean_baseline_benign_like": n["baseline_loh"].mean() if len(n) else np.nan,
                     "pi_excess_loh": pi_b})
    return s, rows


def oot_bootstrap(p: pd.DataFrame, n: pd.DataFrame, reps: int = 2000, seed: int = 23) -> dict:
    """Variant-level cluster bootstrap CIs for out-of-time LOH folds and their ratio, plus exact Poisson-binomial p-values."""
    vp = p.groupby("id").agg(loh=("loh", "sum"), base=("baseline_loh", "sum"))
    vn = n.groupby("id").agg(loh=("loh", "sum"), base=("baseline_loh", "sum"))
    lp, bp = vp["loh"].to_numpy(float), vp["base"].to_numpy(float)
    ln, bn = vn["loh"].to_numpy(float), vn["base"].to_numpy(float)
    rng = np.random.default_rng(seed)
    fp_b, fn_b, rf_b = [], [], []
    for _ in range(reps):
        ip = rng.integers(0, len(lp), len(lp))
        in_ = rng.integers(0, len(ln), len(ln))
        sp, sb = lp[ip].sum(), bp[ip].sum()
        sn, sbn = ln[in_].sum(), bn[in_].sum()
        f1 = sp / sb if sb > 0 else np.nan
        f0 = sn / sbn if sbn > 0 else np.nan
        fp_b.append(f1)
        fn_b.append(f0)
        rf_b.append(f1 / f0 if (np.isfinite(f1) and np.isfinite(f0) and f0 > 0) else np.nan)
    return {
        "fold_later_pathogenic_ci": [float(v) for v in np.nanpercentile(fp_b, [2.5, 97.5])],
        "fold_later_benign_ci": [float(v) for v in np.nanpercentile(fn_b, [2.5, 97.5])],
        "ratio_of_folds_ci": [float(v) for v in np.nanpercentile(rf_b, [2.5, 97.5])],
        "p_later_pathogenic": poisson_binomial_sf(int(p["loh"].sum()), p["baseline_loh"].to_numpy(float)),
        "p_later_benign": poisson_binomial_sf(int(n["loh"].sum()), n["baseline_loh"].to_numpy(float)),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="main")
    args = ap.parse_args()
    sh = pd.read_csv(RESULTS / f"A4_second_hits_{args.tag}.tsv", sep="\t", low_memory=False)
    sh = sh[(sh["moi"] == "AD") & (sh["gene_class"] == "TSG_like") & sh["has_seg"] & sh["baseline_loh"].notna()].copy()
    ev = load_variant_evidence(args.tag)[["id", "revel", "carriers"]]
    sh = sh.merge(ev, on="id", how="inner")
    cons = sh["consequence"].astype(str)
    sh["lof"] = cons.str.contains(LOF_PATTERN)
    sh["missense"] = cons.str.contains("missense") & ~sh["lof"]
    sh["bin"] = pd.cut(sh["baseline_loh"], BINS, labels=BIN_LABELS, right=False)
    plp = sh["tier"] == "P/LP"
    benign = (sh["tier"] == "VUS") & sh["missense"] & (pd.to_numeric(sh["revel"], errors="coerce") <= 0.2)
    d = sh[plp | benign].copy()
    d["pos"] = d["tier"] == "P/LP"
    summaries, strata = [], []
    for label, sel in (("all pathogenic variants", pd.Series(True, index=d.index)),
                       ("missense pathogenic variants", ~d["pos"] | d["missense"]),
                       ("missense pathogenic variants, one carrier", (~d["pos"] | d["missense"]) & (d["carriers"] == 1)),
                       ("all pathogenic variants, one carrier", d["carriers"] == 1)):
        s, rows = summarize(d[sel], label)
        summaries.append(s)
        strata += rows
    pd.DataFrame(strata).to_csv(RESULTS / f"A10b_loh_baseline_{args.tag}.tsv", sep="\t", index=False)
    out = {"calibration": summaries}
    lab = TABLES / "A15_variant_labels.tsv"
    if not lab.exists():
        lab = RESULTS / "A15_variant_labels.tsv"
    if lab.exists():  # out-of-time labels: observed over expected LOH among later-pathogenic and later-benign variants
        L = pd.read_csv(lab, sep="\t")
        m = sh.merge(L[["id", "later", "rare"]], on="id", how="inner")
        oot = []
        for label, sel in (("all SNVs", pd.Series(True, index=m.index)), ("missense", m["missense"]),
                           ("missense, rare, one carrier", m["missense"] & m["rare"].astype(bool) & (m["carriers"] == 1))):
            g = m[sel]
            p, n = g[g["later"] == "pathogenic"], g[g["later"] == "benign"]
            if len(p) < 5 or len(n) < 5:
                continue
            fp, fn = p["loh"].sum() / p["baseline_loh"].sum(), (n["loh"].sum() / n["baseline_loh"].sum())
            oot.append({"set": label, "later_pathogenic_variants": int(p["id"].nunique()), "later_pathogenic_tumors": int(len(p)),
                        "later_pathogenic_loh": int(p["loh"].sum()), "later_pathogenic_expected": float(p["baseline_loh"].sum()),
                        "fold_later_pathogenic": float(fp),
                        "later_benign_variants": int(n["id"].nunique()), "later_benign_tumors": int(len(n)),
                        "later_benign_loh": int(n["loh"].sum()), "later_benign_expected": float(n["baseline_loh"].sum()),
                        "fold_later_benign": float(fn), "ratio_of_folds": float(fp / fn) if fn > 0 else None,
                        **oot_bootstrap(p, n)})
        out["out_of_time"] = oot
    write_json(RESULTS / f"A10b_summary_{args.tag}.json", out)
    pd.set_option("display.width", 250)
    print(pd.DataFrame(summaries).round(3).T.to_string())
    print(pd.DataFrame(strata).round(3).to_string(index=False))
    print(json.dumps(out.get("out_of_time"), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
