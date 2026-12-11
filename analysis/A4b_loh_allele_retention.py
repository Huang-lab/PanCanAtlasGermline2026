#!/usr/bin/env python3
"""A4b: which allele does LOH retain? Uses the 2018 catalog, the only set with tumor read counts.

ABSOLUTE tells us a tumor lost one parental copy at the locus but not which one.
For the 1,389 variants of the 2018 catalog the tumor and normal variant allele fractions (bam-readcount) answer it:
a tumor allele fraction above 0.6 means the variant allele was retained and the wild-type copy lost (the Knudson pattern),
below 0.4 means the variant allele was lost.
The proportion retained, by gene class and tier, is an empirical measure of how informative LOH is for pathogenicity.

Outputs: results/A4b_loh_retention.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import load_samples  # noqa: E402
from seg_lib import load_segments, state_at  # noqa: E402


def main() -> int:
    seg = load_segments()
    valid_patients = set(load_samples()["patient"])
    a2 = pd.read_csv(ROOT / "results/A2_reclassification_variants.tsv", sep="\t", low_memory=False)
    mp = pd.read_csv(ROOT / "data/controlled_derived/reclass2018/mapping.tsv", sep="\t", dtype={"chrom": str})
    d = a2.merge(mp[["tsv_row", "chrom", "pos"]], on="tsv_row")
    d["patient"] = d["bcr_patient_barcode"]
    d = d[d["patient"].isin(valid_patients)].copy()
    st = state_at(seg, d)
    d = pd.concat([d, st.add_prefix("abs_")], axis=1)
    d = d[d["abs_total_cn"].notna()].copy()
    d["loh"] = d["abs_is_loh"].astype(bool)
    d["cls"] = d["Gene_Classification"].fillna("unclassified")
    d["tier_group"] = np.where(d["tier_2026"] == "P/LP", "P/LP 2026", "not P/LP 2026")
    rows = []
    for (cls, tier), g in d.groupby(["cls", "tier_group"]):
        lt = g[g["loh"]].dropna(subset=["tumorVAF"])
        if len(lt) < 5:
            continue
        retained = int((lt["tumorVAF"] > 0.6).sum())
        lost = int((lt["tumorVAF"] < 0.4).sum())
        n = len(lt)
        informative = retained + lost  # tumors at 0.4 to 0.6 say nothing about which allele was kept, so they stay out of the test
        p = stats.binomtest(retained, informative, 0.5, alternative="greater").pvalue if informative else np.nan
        rows.append({"gene_class": cls, "tier": tier, "carriers": len(g), "loh_carriers": int(g["loh"].sum()),
                     "loh_rate": float(g["loh"].mean()), "with_tumor_vaf": n, "retained": retained, "lost": lost,
                     "fraction_retained": retained / n, "fraction_lost": lost / n,
                     "fraction_retained_of_informative": retained / informative if informative else np.nan, "p_retained_gt_half": float(p)})
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results/A4b_loh_retention.tsv", sep="\t", index=False)
    print(out.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
