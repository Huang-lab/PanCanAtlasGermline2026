#!/usr/bin/env python3
"""A19: carriers of every primary-set gene in every cancer type, the complete table behind the gene-by-cancer heatmap (Figure 4).

A3 tests the gene-cancer pairs with at least two carriers and so does not list the cells with one carrier or none. This step lists all
cells (every primary-set gene by every cancer type), with the number of cases, the carriers, the carrier frequency and the carriers expected
from ancestry-matched gnomAD controls (the expectation of A3), and joins the A3 test results where a pair was tested. It then checks the table:

  - the carriers of a gene over all cancer types equal the carriers per gene of A1_gene_excess_main.tsv;
  - the carriers of every pair that A3 tested equal the count here;
  - the expected carriers of a gene over all cancer types equal the expectation per gene of A1_gene_excess_main.tsv;
  - the cases of the cancer types sum to the cohort.

A carrier is a case with a quality-controlled, rare P/LP allele of the gene (the carrier definition of A3). Counts only; no case identifier.

Usage: python3 -I analysis/A19_gene_cancer_counts.py
Outputs: results/A19_gene_cancer_counts.tsv, results/A19_gene_cancer_counts.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RESULTS, carrier_matrix, gnomad_aaf, load_carriers, load_panel, load_samples, write_json  # noqa: E402


def main() -> int:
    samples = load_samples().set_index("patient")
    panel = load_panel()
    genes = sorted(panel[panel["primary"]]["gene"].unique())
    mat = carrier_matrix(load_carriers(), genes).reindex(samples.index, fill_value=False)

    # expected carriers per case and gene from the gnomAD group of the case, as in A3
    aaf = gnomad_aaf("any").reindex(genes).fillna(0.0)
    exp = pd.DataFrame(index=samples.index, columns=genes, dtype=float)
    for grp, idx in samples.groupby("gnomad_group").groups.items():
        col = aaf[grp] if grp in aaf.columns else aaf["all"]
        exp.loc[idx, :] = np.tile(col.to_numpy(), (len(idx), 1))

    n_cases = samples.groupby("cancer").size()
    obs = mat.groupby(samples["cancer"]).sum()
    ex = exp.astype(float).groupby(samples["cancer"]).sum()
    rows = []
    for cancer in n_cases.index:
        for gene in genes:
            rows.append({"gene": gene, "cancer": cancer, "n_cases": int(n_cases[cancer]), "carriers": int(obs.loc[cancer, gene]),
                         "expected_gnomad": float(ex.loc[cancer, gene])})
    out = pd.DataFrame(rows)
    out["carrier_freq"] = out["carriers"] / out["n_cases"]
    a3 = pd.read_csv(RESULTS / "A3_gene_cancer_main.tsv", sep="\t", usecols=["gene", "cancer", "carriers", "fold_gnomad", "fdr_gnomad", "fdr_tcga", "fdr_max"])
    tested = a3.rename(columns={"carriers": "carriers_a3"})
    out = out.merge(tested, on=["gene", "cancer"], how="left")
    out["tested_in_a3"] = out["carriers_a3"].notna()

    # checks against the other result tables
    ge = pd.read_csv(RESULTS / "A1_gene_excess_main.tsv", sep="\t").set_index("gene")
    per_gene = out.groupby("gene")["carriers"].sum()
    common = ge.index.intersection(per_gene.index)
    assert (per_gene[common] == ge.loc[common, "carriers"]).all(), "gene totals differ from A1_gene_excess_main.tsv"
    exp_gene = out.groupby("gene")["expected_gnomad"].sum()
    assert np.allclose(exp_gene[common], ge.loc[common, "expected_gnomad"], rtol=1e-6, atol=1e-9), "expected carriers differ from A1_gene_excess_main.tsv"
    t = out[out["tested_in_a3"]]
    assert (t["carriers"] == t["carriers_a3"]).all(), "pair counts differ from A3_gene_cancer_main.tsv"
    assert int(n_cases.sum()) == len(samples)
    out = out.drop(columns="carriers_a3")
    out.to_csv(RESULTS / "A19_gene_cancer_counts.tsv", sep="\t", index=False)

    hit = out[out["carriers"] > 0]
    s = {"genes": len(genes), "cancer_types": int(n_cases.size), "cells": int(len(out)), "cells_with_a_carrier": int(len(hit)),
         "cells_with_two_or_more": int((out["carriers"] >= 2).sum()), "cells_tested_in_a3": int(out["tested_in_a3"].sum()),
         "cancer_types_with_a_carrier": int(hit["cancer"].nunique()), "carrier_gene_cancer_pairs_total": int(out["carriers"].sum()),
         "cancer_types_with_carriers_by_gene": {g: int(hit[hit["gene"] == g]["cancer"].nunique()) for g in ("BRCA1", "BRCA2", "ATM", "PALB2", "CHEK2")},
         "carriers_in_significant_pairs": int(out.loc[out["fdr_gnomad"] < 0.05, "carriers"].sum()),
         "checks": "gene totals and expectations equal A1_gene_excess_main; pair counts equal A3_gene_cancer_main; cases sum to the cohort"}
    write_json(RESULTS / "A19_gene_cancer_counts.json", s)
    print(json.dumps(s, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
