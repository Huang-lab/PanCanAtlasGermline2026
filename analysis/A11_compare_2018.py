#!/usr/bin/env python3
"""A11: compare the 2026 gene-cancer associations and carrier frequencies with the 2018 Tables S3A and S3B.

Outputs: results/A11_assoc_overlap_<tag>.tsv (every 2018 pair with its 2026 statistics),
         results/A11_summary_<tag>.json (overlap counts at FDR 0.05 and 0.15, correlation of carrier frequencies)
Usage: python3 -I analysis/A11_compare_2018.py [--tag main]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
from common import write_json  # noqa: E402

RES = ROOT / "results"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="main")
    args = ap.parse_args()
    s3b = pd.read_excel(ROOT / "data/supplementary_tables/mmc3.xlsx", sheet_name="S3B.Cancer_gene_association")
    s3b = s3b.rename(columns={"Gene": "gene", "Cancer": "cancer", "FDR": "fdr_2018", "OR": "or_2018", "cohort_AC": "carriers_2018"})
    new = pd.read_csv(RES / f"A3_gene_cancer_{args.tag}.tsv", sep="\t")
    m = s3b.merge(new, on=["gene", "cancer"], how="left")
    m.to_csv(RES / f"A11_assoc_overlap_{args.tag}.tsv", sep="\t", index=False)
    out = {"pairs_2018_fdr_lt_0.05": int((s3b["fdr_2018"] < 0.05).sum()), "pairs_2018_fdr_lt_0.15": int((s3b["fdr_2018"] < 0.15).sum())}
    for lab, thr in (("0.05", 0.05), ("0.15", 0.15)):
        old = m[m["fdr_2018"] < thr]
        out[f"2018_pairs_fdr_lt_{lab}_tested_2026"] = int(old["p_max"].notna().sum())
        for col in ("fdr_tcga", "fdr_gnomad", "fdr_max"):
            out[f"2018_pairs_fdr_lt_{lab}_replicated_{col}_lt_0.05"] = int((old[col] < 0.05).sum())
            out[f"2018_pairs_fdr_lt_{lab}_replicated_{col}_lt_0.15"] = int((old[col] < 0.15).sum())
    new_sig = new[new["fdr_max"] < 0.05]
    keys_old = set(zip(s3b["gene"], s3b["cancer"]))
    out["2026_pairs_fdr_max_lt_0.05"] = int(len(new_sig))
    out["2026_pairs_fdr_max_lt_0.05_not_in_2018_table"] = int(sum((g, c) not in keys_old for g, c in zip(new_sig["gene"], new_sig["cancer"])))
    gn = new[new["fdr_gnomad"] < 0.05]
    out["2026_pairs_fdr_gnomad_lt_0.05"] = int(len(gn))
    out["2026_gnomad_pairs_not_in_2018_table"] = [f"{g}-{c}" for g, c in zip(gn["gene"], gn["cancer"]) if (g, c) not in keys_old]
    out["2026_new_pairs"] = [f"{g}-{c}" for g, c in zip(new_sig["gene"], new_sig["cancer"]) if (g, c) not in keys_old]
    f18 = pd.read_excel(ROOT / "data/supplementary_tables/mmc3.xlsx", sheet_name="S3A.Cancer_carrier_freq").rename(columns={"Cancer": "cancer"})
    a1 = pd.read_csv(RES / f"A1_carrier_frequency_{args.tag}.tsv", sep="\t")
    j = a1.merge(f18[["cancer", "overall_freq"]], on="cancer")
    out["carrier_freq_correlation_2018_2026"] = float(np.corrcoef(j["freq"], j["overall_freq"])[0, 1])
    write_json(RES / f"A11_summary_{args.tag}.json", out)
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
