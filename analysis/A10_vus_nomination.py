#!/usr/bin/env python3
"""A10: tumor-derived evidence for variants of uncertain significance, calibrated on pathogenic and benign controls.

Four lines of evidence per variant, pooled over its QC-pass carriers (pre-specified in analysis/PLAN.md, A8):
  E_freq   enrichment in the cohort over gnomAD: at least 2 carriers and an exact Poisson p <= 0.01 against the carriers expected from
           the gnomAD maximum-population allele frequency (2 * frequency * cohort size, with a floor for variants absent from gnomAD)
  E_loh    tumor-suppressor-like gene and at least half of the carriers (and at least one) with ABSOLUTE LOH at the locus
  E_expr   median expression percentile of the carriers at most 0.25 (tumor-suppressor-like) or at least 0.75 (oncogene-like)
  E_som    a MC3 non-silent somatic mutation in the same gene in at least one carrier's tumor
A variant is nominated when it is an on-mechanism VUS or prioritized VUS (final tier) with at least two lines of evidence.

Calibration. The same four lines are scored for P/LP variants (positive set), rare missense VUS with REVEL <= 0.2 (benign-like set),
and ClinVar >=2-star B/LB missense variants (secondary comparator). Per-line likelihood ratios use unsmoothed rates with Koopman
(1984) score 95% intervals (returning NaN when neither set has events, avoiding asymmetric continuity-correction artifacts).
Within-gene Mantel-Haenszel ratios report exact shared-stratum variant and event counts.

Privacy. The full internal variant-level table (used by A10b, A14, A15, A16) is written to gitignored analysis/tables/. Tracked
outputs in results/ bin carrier counts (1-2, 3-4, 5+) and suppress individual tumor flags for variants with fewer than 3 carriers.

Usage: python3 -I analysis/A10_vus_nomination.py [--carriers PATH] [--tag NAME]
needs results/A4_second_hits_<tag>.tsv (the A4 second-hit table)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (LOF_PATTERN, OFF_MECHANISM_TIER, RARE_AF, RESULTS, TABLES, load_carriers, load_panel,  # noqa: E402
                    load_samples, off_mechanism, write_json)
from stats_lib import carrier_enrichment_p, mh_risk_ratio_detail, risk_ratio_ci  # noqa: E402


def ratio_ci(pos_flag: np.ndarray, neg_flag: np.ndarray, reps: int = 2000, seed: int = 7) -> tuple[float, float, float]:
    """Likelihood ratio of a binary flag, (rate among pathogenic) / (rate among benign-like), with a bootstrap interval over variants.

    Retains +inf draws (when a replicate has zero negative events and positive numerator) so upper bounds are not biased downward.
    """
    pos_flag = np.asarray(pos_flag, dtype=float)
    neg_flag = np.asarray(neg_flag, dtype=float)
    mp, mn = float(pos_flag.mean()), float(neg_flag.mean())
    if mp == 0.0 and mn == 0.0:
        return np.nan, np.nan, np.nan
    point = mp / mn if mn > 0 else np.inf
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(reps):
        a, b = float(rng.choice(pos_flag, len(pos_flag)).mean()), float(rng.choice(neg_flag, len(neg_flag)).mean())
        if b > 0:
            boots.append(a / b)
        elif a > 0:
            boots.append(np.inf)
    if not boots:
        return float(point), np.nan, np.nan
    arr = np.sort(np.asarray(boots, dtype=float))

    def _pct(q: float) -> float:
        pos = q * (len(arr) - 1)
        i, j = int(np.floor(pos)), int(np.ceil(pos))
        if i == j or arr[i] == arr[j] or not np.isfinite(arr[j]):
            return float(arr[j] if not np.isfinite(arr[j]) else arr[i])
        return float(arr[i] + (pos - i) * (arr[j] - arr[i]))

    return float(point), _pct(0.025), _pct(0.975)


def sanitize_variant_table(df: pd.DataFrame) -> pd.DataFrame:
    """Replace exact carrier counts with bins (1-2, 3-4, 5+) and suppress per-variant tumor flags for variants with < 3 carriers.

    The rows are sorted by gene and variant: the order in which the tables are built (by evidence, then by carrier count) would give
    back the counts and flags that the bins and blanks hide.
    """
    out = df.copy()
    low = out["carriers"] < 3
    out["carriers_bin"] = pd.cut(out["carriers"], [0, 2, 4, 10**6], labels=["1-2", "3-4", "5+"]).astype(str)
    for col in ("p_freq", "E_freq", "E_loh", "E_expr", "E_som", "n_evidence", "n_evidence_nofreq"):
        if col in out.columns:
            out[col] = out[col].astype(object)
            out.loc[low, col] = np.nan
    cols = [c for c in out.columns if c != "carriers"]
    # Put carriers_bin where carriers was
    i = list(df.columns).index("carriers")
    cols.remove("carriers_bin")
    cols.insert(i, "carriers_bin")
    return out[cols].sort_values(["gene", "id"], kind="mergesort").reset_index(drop=True)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--carriers", type=Path)
    ap.add_argument("--tag", default="main")
    ap.add_argument("--centres", help="comma list of sequencing-centre groups (08, 09, 10, other) to restrict the cases to, for replication")
    ap.add_argument("--second-hits-tag", default="main", help="tag of the A4 table to read")
    args = ap.parse_args()

    samples = load_samples()
    if args.centres:
        samples = samples[samples["center_group"].isin(args.centres.split(","))]
    n_cases = len(samples)
    panel = load_panel().set_index("gene")
    c = load_carriers(args.carriers)
    ok_gene = panel.index[(panel["moi_class"] == "AD") & panel["established"]]
    c = c[c["patient"].isin(set(samples["patient"]))]
    c = c[c["qc_pass"].astype(bool) & c["gene"].isin(ok_gene) & (c["gnomad_max_af"].isna() | (c["gnomad_max_af"] <= RARE_AF))].copy()
    # Exclude off-mechanism alleles (both P/LP_offmech and off-mechanism VUS/VUS_PRI, such as POLE/POLD1 outside the exonuclease domain)
    c = c[(c["tier"] != OFF_MECHANISM_TIER) & ~off_mechanism(c["gene"], c["consequence"], c["hgvsp"])].copy()
    c["mechanism"] = c["gene"].map(panel["mechanism"])

    sh = pd.read_csv(RESULTS / f"A4_second_hits_{args.second_hits_tag}.tsv", sep="\t")[["patient", "id", "loh", "somatic_hit"]].drop_duplicates(["patient", "id"])
    expr = pd.read_parquet(TABLES / "expr_panel.parquet")
    expr = expr[~expr.index.duplicated()]
    cancer = samples.set_index("patient")["cancer"].reindex(expr.index)
    # Require at least 10 cases in a cancer type before ranking within-cancer expression (guards centre splits like LUAD n=4)
    cancer_sizes = cancer.value_counts()
    valid_cancers = set(cancer_sizes[cancer_sizes >= 10].index)
    keep_expr = cancer.isin(valid_cancers)
    expr, cancer = expr[keep_expr], cancer[keep_expr]
    pct = expr.groupby(cancer).rank(pct=True)
    c = c.merge(sh, on=["patient", "id"], how="left")
    c["pct"] = [pct.at[p, g] if (p in pct.index and g in pct.columns) else np.nan for p, g in zip(c["patient"], c["gene"])]
    c["loh"] = c["loh"].astype("boolean")  # missing when the tumor has no copy-number segment at the locus
    c["somatic_hit"] = c["somatic_hit"].astype("boolean")

    rows = []
    for vid, g in c.groupby("id"):
        first = g.iloc[0]
        k = len(g)
        af = first["gnomad_max_af"]
        p = carrier_enrichment_p(k, n_cases, af)
        e_freq = bool(k >= 2 and p <= 0.01)
        tsg = first["mechanism"] == "LoF"
        known_loh = g["loh"].dropna()  # carriers with a copy-number segment
        e_loh = bool(tsg and known_loh.sum() >= 1 and known_loh.mean() >= 0.5)
        med = g["pct"].median() if g["pct"].notna().any() else np.nan
        e_expr = bool(pd.notna(med) and ((tsg and med <= 0.25) or ((not tsg) and med >= 0.75)))
        known_som = g["somatic_hit"].dropna()
        e_som = bool(known_som.any()) if len(known_som) else False
        rows.append({"id": vid, "gene": first["gene"], "mechanism": first["mechanism"], "tier": first["tier"], "consequence": first["consequence"],
                     "hgvsp": first.get("hgvsp", ""), "revel": first.get("revel", np.nan), "carriers": k, "gnomad_max_af": af,
                     "p_freq": p, "E_freq": e_freq, "E_loh": e_loh, "E_expr": e_expr, "E_som": e_som,
                     "n_evidence": int(e_freq) + int(e_loh) + int(e_expr) + int(e_som),
                     "n_evidence_nofreq": int(e_loh) + int(e_expr) + int(e_som)})
    v = pd.DataFrame(rows)
    pos = v[v["tier"] == "P/LP"]
    revel = pd.to_numeric(v["revel"], errors="coerce")
    is_mis = v["consequence"].astype(str).str.contains("missense") & ~v["consequence"].astype(str).str.contains(LOF_PATTERN)
    neg = v[(v["tier"] == "VUS") & (revel <= 0.2) & is_mis]
    neg_blb = v[(v["tier"] == "B/LB") & is_mis]
    summ = {}
    for name, s in (("P/LP", pos), ("benign-like missense", neg), ("ClinVar B/LB missense", neg_blb),
                    ("VUS", v[v["tier"] == "VUS"]), ("prioritized VUS", v[v["tier"] == "VUS_PRI"])):
        if len(s):
            summ[name] = {"variants": len(s), **{col: float(s[col].mean()) for col in ("E_freq", "E_loh", "E_expr", "E_som")},
                          "ge2_evidence": float((s["n_evidence"] >= 2).mean())}
    cal = pd.DataFrame(summ).T
    cal.to_csv(RESULTS / f"A10_evidence_calibration_{args.tag}.tsv", sep="\t")
    print(cal.round(3).to_string())
    if "P/LP" in summ and "benign-like missense" in summ and summ["benign-like missense"]["ge2_evidence"] > 0:
        lr, lo, hi = ratio_ci((pos["n_evidence"] >= 2).to_numpy(), (neg["n_evidence"] >= 2).to_numpy())
        lof = pos["consequence"].astype(str).str.contains(LOF_PATTERN)
        print(f"empirical likelihood ratio for two or more lines of evidence: {lr:.1f} (95% bootstrap interval {lo:.1f} to {hi:.1f}); "
              f"{100 * lof.mean():.0f}% of the pathogenic variants are loss of function and all benign-like variants are missense")
        for k in (3, 4):
            sp, sn = float((pos["n_evidence"] >= k).mean()), float((neg["n_evidence"] >= k).mean())
            print(f"  {k}+ lines: P/LP {sp:.3f}, benign-like {sn:.3f}, ratio {sp / sn if sn else float('inf'):.1f}")
        pos_mis = pos[~lof & pos["consequence"].astype(str).str.contains("missense")]
        matched = {}
        for label, p_set, n_set in (("missense", pos_mis, neg), ("missense_singletons", pos_mis[pos_mis["carriers"] == 1], neg[neg["carriers"] == 1]),
                                    ("missense_vs_clinvar_blb", pos_mis, neg_blb)):
            if len(p_set) >= 10 and len(n_set) >= 10 and (n_set["n_evidence"] >= 2).any():
                m_lr, m_lo, m_hi = ratio_ci((p_set["n_evidence"] >= 2).to_numpy(), (n_set["n_evidence"] >= 2).to_numpy())
                matched[label] = {"lr_ge2": m_lr, "lr_ge2_ci": [m_lo, m_hi], "n_pos": int(len(p_set)), "n_neg": int(len(n_set)),
                                  "rate_pos": float((p_set["n_evidence"] >= 2).mean()), "rate_neg": float((n_set["n_evidence"] >= 2).mean())}
                print(f"  matched ({label}): {m_lr:.1f} ({m_lo:.1f} to {m_hi:.1f}); {len(p_set)} pathogenic against {len(n_set)} comparator")
        pos_mis1, neg1 = pos_mis[pos_mis["carriers"] == 1], neg[neg["carriers"] == 1]

        def lof_genes(d: pd.DataFrame) -> pd.DataFrame:
            return d[d["mechanism"] == "LoF"]

        by_gene = {}
        for label, p_set, n_set, col in (("missense", pos_mis, neg, "n_evidence"), ("missense_no_freq", pos_mis, neg, "n_evidence_nofreq"),
                                         ("missense_singletons", pos_mis1, neg1, "n_evidence"),
                                         ("missense_lof_genes", lof_genes(pos_mis), lof_genes(neg), "n_evidence"),
                                         ("missense_lof_genes_no_freq", lof_genes(pos_mis), lof_genes(neg), "n_evidence_nofreq"),
                                         ("missense_vs_clinvar_blb", pos_mis, neg_blb, "n_evidence"),
                                         ("missense_vs_clinvar_blb_no_freq", pos_mis, neg_blb, "n_evidence_nofreq"),
                                         ("all_variants", pos, neg, "n_evidence")):
            if len(p_set) >= 10 and len(n_set) >= 10:
                d_mh = mh_risk_ratio_detail((p_set[col] >= 2).to_numpy(), p_set["gene"].to_numpy(),
                                            (n_set[col] >= 2).to_numpy(), n_set["gene"].to_numpy())
                by_gene[label] = {"lr_ge2": d_mh["ratio"], "lr_ge2_ci": [d_mh["lo"], d_mh["hi"]],
                                  "n_pos": int(len(p_set)), "n_neg": int(len(n_set)),
                                  "n_pos_shared": d_mh["n_pos_shared"], "n_neg_shared": d_mh["n_neg_shared"],
                                  "events_pos": d_mh["events_pos"], "events_neg": d_mh["events_neg"],
                                  "genes_shared": d_mh["n_strata"]}
                print(f"  within genes ({label}): {d_mh['ratio']:.2f} ({d_mh['lo']:.2f} to {d_mh['hi']:.2f}); "
                      f"{d_mh['n_pos_shared']}/{len(p_set)} pos ({d_mh['events_pos']} events) vs {d_mh['n_neg_shared']}/{len(n_set)} neg ({d_mh['events_neg']} events) in {d_mh['n_strata']} genes")
        gof_share = {"benign_like_in_gain_of_function_genes": float((neg["mechanism"] == "GoF").mean()),
                     "pathogenic_missense_in_gain_of_function_genes": float((pos_mis["mechanism"] == "GoF").mean()),
                     "clinvar_blb_in_gain_of_function_genes": float((neg_blb["mechanism"] == "GoF").mean()) if len(neg_blb) else np.nan,
                     "frequency_missing_pathogenic_missense": float(pos_mis["gnomad_max_af"].isna().mean()),
                     "frequency_missing_benign_like": float(neg["gnomad_max_af"].isna().mean())}
        # Per-line unsmoothed risk ratios with exact Koopman (1984) score 95% intervals; E_freq is undefined for singletons (k < 2)
        per_line = {}
        for label, p_set, n_set in (("all", pos, neg), ("missense", pos_mis, neg), ("missense_singletons", pos_mis1, neg1)):
            per_line[label] = {}
            for line in ("E_freq", "E_loh", "E_expr", "E_som"):
                if label == "missense_singletons" and line == "E_freq":
                    continue
                a, b = p_set[line].to_numpy().astype(int), n_set[line].to_numpy().astype(int)
                if len(a) < 10 or len(b) < 10:
                    continue
                rr, r_lo, r_hi = risk_ratio_ci(int(a.sum()), len(a), int(b.sum()), len(b))
                per_line[label][line] = {"n_pos": int(len(a)), "n_neg": int(len(b)), "k_pos": int(a.sum()), "k_neg": int(b.sum()),
                                         "rate_pos": float(a.mean()), "rate_neg": float(b.mean()),
                                         "lr": None if np.isnan(rr) else float(rr),
                                         "lr_ci": [None if np.isnan(r_lo) else float(r_lo), None if np.isnan(r_hi) else float(r_hi)]}
        vus_all = v[v["tier"].isin(["VUS", "VUS_PRI"])]
        nom_all = vus_all[vus_all["n_evidence"] >= 2]
        write_json(RESULTS / f"A10_calibration_{args.tag}.json", {"per_line": per_line, "lr_ge2": lr, "lr_ge2_ci": [lo, hi],
            "ge3": {"plp": float((pos["n_evidence"] >= 3).mean()), "neg": float((neg["n_evidence"] >= 3).mean())},
            "n_pos": int(len(pos)), "n_neg": int(len(neg)), "n_neg_clinvar_blb": int(len(neg_blb)),
            "n_vus_total": int(len(vus_all)), "n_nominated_vus": int(len(nom_all)),
            "n_nominated_vus_ge3": int((nom_all["n_evidence"] >= 3).sum()),
            "pos_loss_of_function_share": float(lof.mean()), "matched": matched,
            "within_genes": by_gene, "composition": gof_share})

    nom = v[v["tier"].isin(["VUS", "VUS_PRI"]) & (v["n_evidence"] >= 2)].sort_values(["n_evidence", "carriers"], ascending=False)
    # Full unredacted internal tables go to gitignored analysis/tables/ (consumed by A10b, A14, A15, A16)
    TABLES.mkdir(parents=True, exist_ok=True)
    v.to_csv(TABLES / f"A10_variant_evidence_{args.tag}.tsv", sep="\t", index=False)
    nom.to_csv(TABLES / f"A10_nominated_vus_{args.tag}.tsv", sep="\t", index=False)
    # Tracked results/ outputs carry binned carrier counts and suppress individual tumor flags when carriers < 3.
    # Centre-split runs (--centres) write only the aggregate calibration files into results/ to prevent centre-by-variant linkage.
    if not args.centres:
        sanitize_variant_table(nom).to_csv(RESULTS / f"A10_nominated_vus_{args.tag}.tsv", sep="\t", index=False)
        sanitize_variant_table(v).to_csv(RESULTS / f"A10_variant_evidence_{args.tag}.tsv", sep="\t", index=False)
    print(f"nominated: {len(nom)} of {int(v['tier'].isin(['VUS', 'VUS_PRI']).sum())} VUS and prioritized VUS with carriers")
    print(nom.head(15)[["gene", "hgvsp", "tier", "carriers", "E_freq", "E_loh", "E_expr", "E_som"]].to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
