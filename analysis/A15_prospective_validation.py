#!/usr/bin/env python3
"""A15: out-of-time validation of the tumor evidence against later, independent ClinVar classifications.

Question: does tumor evidence measured in TCGA predict how variants that were unclassified in ClinVar in January 2018 were later
classified by other laboratories? The labels come from ClinVar of 2026-11-22 and were produced by other submitters, years after the
TCGA tumor data existed, so they are independent of the tumor evidence in a way that the engine's own tiers are not.

Cohort: on-mechanism SNV alleles in established dominant genes with at least one QC-pass carrier that, in ClinVar of 2018-01-28,
were absent, uncertain, conflicting or without a pathogenic or benign assertion (SNVs only, because ClinVar normalizes indels
differently from the source VCF and a mismatch would read as "absent").
Outcome: ClinVar 2026 class pathogenic or likely pathogenic ("later pathogenic") or benign or likely benign ("later benign"), one star or more.
Predictor: the number of tumor evidence lines (A10: enrichment over gnomAD, LOH, low expression, somatic hit in the same gene).

Statistical notes:
  - Per-line and ge1/ge2 likelihood ratios use unsmoothed rates with Koopman (1984) score 95% intervals (returning NaN when neither
    class has events; E_freq is omitted from rows labeled "without frequency line").
  - Within-gene conditional logistic regression is fit on non-LoF variants alone (and on missense alone) because LoF variants show
    complete separation (100% later-pathogenic in all shared genes, contributing zero Fisher information to n_evidence); informative
    gene and variant counts reflect the actual contributing strata.

Outputs: results/A15_prospective_validation.tsv, results/A15_summary.json, results/A15_variant_labels.tsv (sanitized counts)
Usage: python3 -I analysis/A15_prospective_validation.py
"""
from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.discrete.conditional_models import ConditionalLogit

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from annot_lib import clinvar_class, review_stars  # noqa: E402
from common import LOF_PATTERN, RESULTS, TABLES, load_variant_evidence, write_json  # noqa: E402
from stats_lib import auc, mh_risk_ratio_detail, risk_ratio_ci  # noqa: E402

CLINVAR_2018 = ROOT / "data/public/reference/clinvar_2018/clinvar_20180128.vcf.gz"
CAND = ROOT / "data/controlled_derived/stage4/candidates.tsv.gz"


def clinvar_2018_table(wanted: set[tuple[str, str, str, str]]) -> dict:
    out = {}
    with gzip.open(CLINVAR_2018, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            c, pos, _, ref, alt, _, _, info = line.rstrip("\n").split("\t")[:8]
            key = (c, pos, ref, alt)
            if key not in wanted:
                continue
            kv = dict(x.split("=", 1) for x in info.split(";") if "=" in x)
            out[key] = (kv.get("CLNSIG", ""), kv.get("CLNREVSTAT", ""))
    return out


def fit_clogit_subset(sub: pd.DataFrame, col: str = "n_evidence") -> dict:
    """Fit within-gene ConditionalLogit on a stratum-homogeneous subset (e.g. non-LoF or missense) and report true informative counts."""
    informative = sub.groupby("gene")["later"].nunique().eq(2)
    keep = sub[sub["gene"].isin(informative.index[informative])].copy()
    y = (keep["later"] == "pathogenic").astype(float).to_numpy()
    X = keep[[col]].astype(float).to_numpy()
    fit = ConditionalLogit(y, X, groups=keep["gene"].to_numpy()).fit(disp=0)
    b, se = float(fit.params[0]), float(fit.bse[0])
    return {
        "clogit_or_per_evidence_line": float(np.exp(b)),
        "clogit_ci": [float(np.exp(b - 1.96 * se)), float(np.exp(b + 1.96 * se))],
        "clogit_p": float(fit.pvalues[0]),
        "genes_informative": int(informative.sum()),
        "variants_informative": int(len(keep)),
        "pathogenic_informative": int((keep["later"] == "pathogenic").sum()),
        "benign_informative": int((keep["later"] == "benign").sum()),
    }


def main() -> int:
    ev = load_variant_evidence()
    ev = ev[ev["id"].str.split(":").str[3].str.len().eq(1) & ev["id"].str.split(":").str[4].str.len().eq(1)].copy()
    ids = set(ev["id"])
    parts = []
    for chunk in pd.read_csv(CAND, sep="\t", usecols=["id", "clinvar_sig", "clinvar_review"], chunksize=100_000, low_memory=False):
        parts.append(chunk[chunk["id"].isin(ids)])
    c26 = pd.concat(parts).drop_duplicates("id").set_index("id")
    ev = ev.merge(c26, left_on="id", right_index=True, how="left")
    ev["class_2026"] = ev["clinvar_sig"].fillna("").map(clinvar_class)
    ev["stars_2026"] = ev["clinvar_review"].fillna("").map(review_stars)

    keys = {tuple(i.split(":")[1:]) for i in ev["id"]}
    old = clinvar_2018_table(keys)
    ev["class_2018"] = [clinvar_class(old.get(tuple(i.split(":")[1:]), ("", ""))[0]) for i in ev["id"]]

    unclassified = ev["class_2018"].isin(["", "VUS", "conflicting", "other"])
    ev["later"] = np.select([ev["class_2026"].isin(["P", "LP"]) & (ev["stars_2026"] >= 1), ev["class_2026"].isin(["B", "LB"]) & (ev["stars_2026"] >= 1)],
                            ["pathogenic", "benign"], default="unresolved")
    d = ev[unclassified & ev["later"].isin(["pathogenic", "benign"])].copy()
    d["lof"] = d["consequence"].astype(str).str.contains(LOF_PATTERN)
    d["missense"] = d["consequence"].astype(str).str.contains("missense") & ~d["lof"]
    d["n_nofreq"] = d[["E_loh", "E_expr", "E_som"]].astype(int).sum(axis=1)
    d["rare"] = d["gnomad_max_af"].isna() | (d["gnomad_max_af"] < 1e-4)

    # Full internal labels go to gitignored analysis/tables/ (consumed by A10b); tracked results/ bins carrier counts
    d[["id", "gene", "later", "missense", "lof", "rare", "carriers"]].to_csv(TABLES / "A15_variant_labels.tsv", sep="\t", index=False)
    d_san = d[["id", "gene", "later", "missense", "lof", "rare"]].copy()
    d_san["carriers_bin"] = pd.cut(d["carriers"], [0, 2, 4, 10**6], labels=["1-2", "3-4", "5+"]).astype(str)
    d_san.to_csv(RESULTS / "A15_variant_labels.tsv", sep="\t", index=False)

    rows = []
    for name, sub, col, use_freq in (
        ("all SNVs", d, "n_evidence", True),
        ("missense only", d[d["missense"]], "n_evidence", True),
        ("loss of function only", d[d["lof"]], "n_evidence", True),
        ("all SNVs, without frequency line", d, "n_nofreq", False),
        ("missense, rare, one carrier, without frequency line", d[d["missense"] & d["rare"] & (d["carriers"] == 1)], "n_nofreq", False),
    ):
        pos, neg = sub[sub["later"] == "pathogenic"], sub[sub["later"] == "benign"]
        if len(pos) < 10 or len(neg) < 10:
            rows.append({"set": name, "later_pathogenic": len(pos), "later_benign": len(neg), "note": "too few"})
            continue
        row = {"set": name, "later_pathogenic": len(pos), "later_benign": len(neg), "auc_n_evidence": auc(pos[col].to_numpy(), neg[col].to_numpy())}
        for k in (1, 2):
            pf, nf = (pos[col] >= k).to_numpy().astype(int), (neg[col] >= k).to_numpy().astype(int)
            lr, lo, hi = risk_ratio_ci(int(pf.sum()), len(pf), int(nf.sum()), len(nf))
            row[f"share_pathogenic_ge{k}"], row[f"share_benign_ge{k}"] = float(pf.mean()), float(nf.mean())
            row[f"lr_ge{k}"], row[f"lr_ge{k}_lo"], row[f"lr_ge{k}_hi"] = lr, lo, hi
        for line in ("E_freq", "E_loh", "E_expr", "E_som"):
            if line == "E_freq" and not use_freq:
                row[f"share_pathogenic_{line}"], row[f"share_benign_{line}"] = np.nan, np.nan
                row[f"n_pathogenic_{line}"], row[f"n_benign_{line}"] = np.nan, np.nan
                row[f"lr_{line}"], row[f"lr_{line}_lo"], row[f"lr_{line}_hi"] = np.nan, np.nan, np.nan
                continue
            kp, kn = int(pos[line].sum()), int(neg[line].sum())
            row[f"share_pathogenic_{line}"], row[f"share_benign_{line}"] = float(pos[line].mean()), float(neg[line].mean())
            l_lr, l_lo, l_hi = risk_ratio_ci(kp, len(pos), kn, len(neg))
            row[f"n_pathogenic_{line}"], row[f"n_benign_{line}"] = kp, kn
            row[f"lr_{line}"], row[f"lr_{line}_lo"], row[f"lr_{line}_hi"] = l_lr, l_lo, l_hi
        rows.append(row)

    # Adjusted for consequence class: logistic regression of later-pathogenic on evidence lines and loss-of-function status
    X = pd.DataFrame({"n_evidence": d["n_evidence"].astype(float), "lof": d["lof"].astype(float)})
    y = (d["later"] == "pathogenic").astype(float)
    fit = sm.Logit(y, sm.add_constant(X)).fit(disp=0)
    adj = {"or_per_evidence_line": float(np.exp(fit.params["n_evidence"])),
           "ci": [float(np.exp(fit.params["n_evidence"] - 1.96 * fit.bse["n_evidence"])), float(np.exp(fit.params["n_evidence"] + 1.96 * fit.bse["n_evidence"]))],
           "p": float(fit.pvalues["n_evidence"])}

    # Within-gene conditional logistic regression fit on non-LoF variants (since LoF variants show complete separation: 100%
    # later-pathogenic in every shared gene and therefore contribute zero Fisher information) and separately on missense alone.
    cl_nonlof = fit_clogit_subset(d[~d["lof"]], "n_evidence")
    cl_missense = fit_clogit_subset(d[d["missense"]], "n_evidence")
    pos_d, neg_d = d[d["later"] == "pathogenic"], d[d["later"] == "benign"]

    def strata_fn(x: pd.DataFrame) -> pd.Series:
        return x["gene"].astype(str) + "|" + x["lof"].astype(str)

    mh = {}
    for label, col in (("ge2", "n_evidence"), ("ge2_without_frequency", "n_nofreq")):
        dm = mh_risk_ratio_detail((pos_d[col] >= 2).to_numpy(), strata_fn(pos_d).to_numpy(),
                                  (neg_d[col] >= 2).to_numpy(), strata_fn(neg_d).to_numpy())
        mh[label] = {"ratio": dm["ratio"], "ci": [dm["lo"], dm["hi"]], "n_strata": dm["n_strata"],
                     "n_pos_shared": dm["n_pos_shared"], "n_neg_shared": dm["n_neg_shared"],
                     "events_pos": dm["events_pos"], "events_neg": dm["events_neg"]}
    within_gene = {**cl_nonlof, "missense_only": cl_missense, "mantel_haenszel_gene_and_lof": mh}
    out = pd.DataFrame(rows)
    out.to_csv(RESULTS / "A15_prospective_validation.tsv", sep="\t", index=False)
    summary = {"variants_with_carriers_snv": int(len(ev)), "unclassified_in_2018": int(unclassified.sum()),
               "later_pathogenic": int((d["later"] == "pathogenic").sum()), "later_benign": int((d["later"] == "benign").sum()),
               "unresolved_in_2026": int((unclassified & (ev["later"] == "unresolved")).sum()),
               "adjusted_for_loss_of_function": adj, "within_gene": within_gene,
               "clinvar_2018_release": "2018-01-28"}
    write_json(RESULTS / "A15_summary.json", summary)
    pd.set_option("display.width", 250)
    print(json.dumps(summary, indent=2))
    print(out.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
