#!/usr/bin/env python3
"""A6b: is the tumor phenotype of carriers with a second hit more than what loss of heterozygosity at that locus means by itself?

A6 reports that tumors of homologous-recombination gene carriers have higher HRD scores when the tumor has LOH at the gene. But the
HRD score counts LOH segments genome-wide, so any tumor with LOH at BRCA1 or BRCA2 scores higher than one without, carrier or not.
This step compares each carrier with the non-carrier tumors of the same cancer type that have the same LOH state at the same locus.

  outcome        within-cancer z-score, residualized on tumor purity
  reference      mean outcome of non-carrier tumors of the same cancer with the same LOH state at the carrier's variant locus
                 (at least 5 such tumors), and their mean with the other state
  matched excess outcome of the carrier minus the reference, averaged over carriers with LOH and over carriers without LOH

Usage: python3 -I analysis/A6b_loh_matched_phenotype.py [--tag main]
Output: results/A6b_loh_matched_<tag>.tsv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RARE_AF, RESULTS, load_carriers, load_samples, residual_z  # noqa: E402
from seg_lib import load_segments  # noqa: E402

SETS = {
    "HR_strong": (["BRCA1", "BRCA2", "PALB2", "RAD51C", "RAD51D", "BRIP1"], "hrd_score", False),
    "HR_other": (["ATM", "CHEK2", "NBN", "FANCA", "FANCM"], "hrd_score", False),
    "MMR": (["MLH1", "MSH2", "MSH6", "PMS2", "EPCAM"], "tmb_nonsilent_per_mb", True),
}
LABEL = {"hrd_score": "HRD score", "tmb_nonsilent_per_mb": "log non-silent mutations per Mb"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="main")
    args = ap.parse_args()
    samples = load_samples().set_index("patient")
    seg = load_segments()
    by_chrom = {c: g for c, g in seg.groupby("chrom")}
    carriers = load_carriers()
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    carriers = carriers[(carriers["tier"] == "P/LP") & carriers["qc_pass"].astype(bool) & rare & carriers["patient"].isin(samples.index)].copy()
    carriers["chrom"], carriers["pos"] = carriers["chrom37"].astype(str), carriers["pos37"].astype("int64")
    hr_strong_carriers = set(carriers[carriers["gene"].isin(SETS["HR_strong"][0])]["patient"])
    rows = []
    for set_name, (genes, col, log) in SETS.items():
        y = residual_z(samples, np.log10(samples[col] + 0.01) if log else samples[col])
        c = carriers[carriers["gene"].isin(genes)].drop_duplicates(["patient", "gene"])
        # For HR_other, exclude HR_strong carriers from both the carrier set (double carriers) and the non-carrier reference pool
        if set_name == "HR_other":
            c = c[~c["patient"].isin(hr_strong_carriers)]
        set_carriers = set(c["patient"]) | (hr_strong_carriers if set_name == "HR_other" else set())
        cancer = samples["cancer"]
        rec = []
        for (chrom, pos), g in c.groupby(["chrom", "pos"]):
            sc = by_chrom.get(chrom)
            if sc is None:
                continue
            hit = sc[(sc["start"] <= pos) & (sc["end"] >= pos)]
            loh = hit.set_index("patient")["is_loh"]
            loh = loh[~loh.index.duplicated()].astype(bool)
            for pat in g["patient"]:
                if pat not in loh.index or pd.isna(y.get(pat)):
                    continue
                others = [p for p in cancer.index[cancer == cancer[pat]] if p not in set_carriers and p in loh.index and pd.notna(y[p])]
                lo = loh.reindex(others)
                same, other = y[lo.index[lo == loh[pat]]], y[lo.index[lo != loh[pat]]]
                if len(same) < 5:
                    continue
                rec.append({"patient": pat, "loh": bool(loh[pat]), "y": float(y[pat]), "ref_same": float(same.mean()),
                            "ref_other": float(other.mean()) if len(other) >= 5 else np.nan})
        r = pd.DataFrame(rec).sort_values("loh", ascending=False).drop_duplicates("patient")  # a carrier of two alleles counts once
        for state, g in r.groupby("loh"):
            exc = g["y"] - g["ref_same"]
            t = stats.ttest_1samp(exc, 0.0)
            noncarrier_gap = (g["ref_same"] - g["ref_other"]).mean() if state else (g["ref_other"] - g["ref_same"]).mean()
            rows.append({"gene_set": set_name, "outcome": LABEL[col], "carrier_group": "LOH at the locus" if state else "no LOH at the locus",
                         "carriers": int(len(g)), "mean_z_carriers": float(g["y"].mean()), "mean_z_noncarriers_same_loh_state": float(g["ref_same"].mean()),
                         "matched_excess": float(exc.mean()), "se": float(exc.std(ddof=1) / np.sqrt(len(g))), "p": float(t.pvalue),
                         "noncarrier_loh_minus_no_loh": float(noncarrier_gap)})
    out = pd.DataFrame(rows)
    out.to_csv(RESULTS / f"A6b_loh_matched_{args.tag}.tsv", sep="\t", index=False)
    print(out.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
