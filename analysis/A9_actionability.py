#!/usr/bin/env python3
"""A9: clinical actionability of the germline findings.

Fraction of cases of each cancer type with a QC-pass P/LP allele in
  acmg_sf     cancer-related genes of the ACMG secondary-findings list (returnable as incidental findings)
  hr_parpi_core      BRCA1, BRCA2 and PALB2, whose loss predicts PARP-inhibitor benefit in ovarian, breast, pancreatic and prostate cancer
  hr_parpi_extended  the core genes with RAD51C, RAD51D, BRIP1, ATM and CHEK2
  mmr                Lynch syndrome genes, relevant to immune checkpoint therapy and cascade testing
  any_dominant       any established dominant-class panel gene
The ACMG list leaves out the recessive-class genes (MUTYH is returned only for biallelic carriers, which A12 counts).
TCGA patients were treated between about 1995 and 2013, before universal germline testing, so the fraction is a minimum for
what a present-day tumor-normal sequencing program would return.

Usage: python3 -I analysis/A9_actionability.py [--carriers PATH] [--tag NAME]
Outputs: results/A9_actionability_<tag>.tsv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RESULTS, carrier_matrix, load_carriers, load_panel, load_samples  # noqa: E402

SETS = {
    "hr_parpi_core": ["BRCA1", "BRCA2", "PALB2"],
    "hr_parpi_extended": ["BRCA1", "BRCA2", "PALB2", "RAD51C", "RAD51D", "BRIP1", "ATM", "CHEK2"],
    "mmr": ["MLH1", "MSH2", "MSH6", "PMS2", "EPCAM"],
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--carriers", type=Path)
    ap.add_argument("--tag", default="main")
    args = ap.parse_args()
    samples = load_samples().set_index("patient")
    panel = load_panel()
    sets = dict(SETS)
    # ACMG SF v3 returns MUTYH only for biallelic carriers, so a monoallelic MUTYH carrier is not a secondary finding; recessive-class genes are
    # left out of this set (A12 handles biallelic carriers).
    sets["acmg_sf"] = sorted(panel[panel["in_acmg_sf"] & (panel["moi_class"] != "AR")]["gene"])
    sets["any_dominant"] = sorted(panel[(panel["moi_class"] == "AD") & panel["established"]]["gene"])
    genes = sorted(set().union(*sets.values()))
    mat = carrier_matrix(load_carriers(args.carriers), genes).reindex(samples.index, fill_value=False)
    rows = []
    for cancer, g in list(samples.groupby("cancer")) + [("ALL", samples)]:
        row = {"cancer": cancer, "n_cases": len(g)}
        for name, gl in sets.items():
            k = int(mat.loc[g.index, gl].any(axis=1).sum())
            row[name] = k
            row[name + "_pct"] = 100 * k / len(g)
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(RESULTS / f"A9_actionability_{args.tag}.tsv", sep="\t", index=False)
    print(out[["cancer", "n_cases", "acmg_sf_pct", "hr_parpi_core_pct", "hr_parpi_extended_pct", "mmr_pct", "any_dominant_pct"]]
          .round(2).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
