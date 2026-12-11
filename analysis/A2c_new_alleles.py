#!/usr/bin/env python3
"""A2c: where do the 2026 P/LP carrier alleles come from? How many were never in the 2018 set?

A2 and A2b follow the 2018 calls forward: what is each of the 1,393 variants of 2018 under the 2026 rules? This step follows the 2026 calls
backward. For every QC-pass carrier row (one allele in one case) with final tier P/LP in a panel gene it asks whether the same allele in
the same case was in the 2018 table as pathogenic or likely pathogenic, as a prioritized VUS, whether the allele was listed for other cases
only, or whether the allele was never listed. The last group are alleles that the 2026 rules add to the set of 2018.

Carrier rows are those of the main analysis (QC-pass, rare: gnomAD maximum allele frequency of 0.005 or less, allele rule applied), so the
primary-set rows are the carriers behind the headline frequency. The output is counts only.

Usage: python3 -I analysis/A2c_new_alleles.py
Outputs: results/A2c_new_alleles.tsv, results/A2c_new_alleles.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import LOF_PATTERN, RARE_AF, RESULTS, load_carriers, load_panel, write_json  # noqa: E402

CATS = ["2018 pathogenic", "2018 likely pathogenic", "2018 prioritized VUS", "allele in the 2018 set, other cases only",
        "not in the 2018 set, gene on the 2018 panel", "not in the 2018 set, gene not on the 2018 panel"]
LISTED, NEW = CATS[:3], CATS[4:]
AF_2018 = 0.0005  # the population frequency ceiling of the 2018 selection (PM2 in its CharGer summaries)


def origin(c2018: str, id_in_2018: bool, in_panel_2018: bool) -> str:
    if c2018 == "Pathogenic":
        return CATS[0]
    if c2018 == "Likely Pathogenic":
        return CATS[1]
    if c2018 == "Prioritized VUS":
        return CATS[2]
    if id_in_2018:
        return CATS[3]
    return CATS[4] if in_panel_2018 else CATS[5]


def main() -> int:
    panel = load_panel().set_index("gene")
    c = load_carriers()
    c = c[c["qc_pass"].astype(bool) & c["gene"].isin(panel.index) & (c["tier"] == "P/LP")]
    c = c[c["gnomad_max_af"].isna() | (c["gnomad_max_af"] <= RARE_AF)].copy()
    old = pd.read_csv(RESULTS / "A2_reclassification_variants.tsv", sep="\t", usecols=["bcr_patient_barcode", "id", "class_2018"]).dropna(subset=["id"])
    old_parts = old["id"].str.split(":", expand=True)
    old["chrom37"] = old_parts[1].astype(str)
    old["pos37"] = old_parts[2].astype("int64")
    pair = old.drop_duplicates(["bcr_patient_barcode", "id"]).set_index(["bcr_patient_barcode", "id"])["class_2018"]
    # At multiallelic_consistent sites the union VCF genotype allele index can name a sibling ALT allele at the same position;
    # fall back to (patient, chrom37, pos37) so existing 2018 calls are not misclassified as newly added alleles.
    pair_site = old.drop_duplicates(["bcr_patient_barcode", "chrom37", "pos37"]).set_index(["bcr_patient_barcode", "chrom37", "pos37"])["class_2018"]
    ids = set(old["id"])
    sites_old = set(zip(old["chrom37"], old["pos37"]))
    c["primary"] = c["gene"].map(panel["primary"]).astype(bool)
    c["panel_2018"] = c["gene"].map(panel["in_2018_panel"]).astype(bool)
    origins, matched_multi_site = [], []
    for pat, vid, ch, pos, status, p18 in zip(c["patient"], c["id"], c["chrom37"].astype(str), c["pos37"].astype("int64"), c["allele_status"], c["panel_2018"]):
        c2018 = pair.get((pat, vid), "")
        in_old = vid in ids
        used_site = False
        if not c2018 and status == "multiallelic_consistent":
            c2018 = pair_site.get((pat, ch, pos), "")
            if c2018:
                used_site = True
                in_old = True
            elif (ch, pos) in sites_old:
                used_site = True
                in_old = True
        origins.append(origin(c2018, in_old, p18))
        matched_multi_site.append(used_site)
    c["origin"] = origins
    c["matched_multi_site"] = matched_multi_site

    rows, s = [], {}
    for scope, sub in (("primary dominant set", c[c["primary"]]), ("all panel genes", c)):
        by = sub.groupby("origin")
        assert (sub.loc[sub["origin"].isin(CATS[4:]), "id"].isin(ids) == False).all()  # noqa: E712
        for cat in CATS:
            g = sub[sub["origin"] == cat]
            rows.append({"scope": scope, "origin": cat, "carrier_alleles": len(g), "cases": g["patient"].nunique(), "unique_alleles": g["id"].nunique()})
        listed = sub["origin"].isin(LISTED)
        cases_listed = set(sub.loc[listed, "patient"])
        never = sub["origin"].isin(NEW)
        new = sub[never]  # alleles that no case has in the 2018 table; alleles listed for other cases only (or same-site multiallelic) are not counted as new
        key = "primary" if scope.startswith("primary") else "panel"
        s[f"{key}_carrier_alleles"] = int(len(sub))
        s[f"{key}_cases"] = int(sub["patient"].nunique())
        s[f"{key}_unique_alleles"] = int(sub["id"].nunique())
        s[f"{key}_alleles_listed_2018"] = int(sub.loc[listed, "id"].nunique())
        s[f"{key}_multiallelic_same_site_matched_2018"] = int(sub["matched_multi_site"].sum())
        s[f"{key}_new_carrier_alleles"] = int(len(new))
        s[f"{key}_new_unique_alleles"] = int(new["id"].nunique())
        s[f"{key}_carrier_alleles_listed_other_cases"] = int((sub["origin"] == CATS[3]).sum())
        s[f"{key}_cases_without_a_2018_listed_allele"] = int(sub["patient"].nunique() - len(cases_listed))
        s[f"{key}_new_in_2018_panel_gene"] = int((new["origin"] == CATS[4]).sum())
        s[f"{key}_new_gene_not_on_2018_panel"] = int((new["origin"] == CATS[5]).sum())
        s[f"{key}_new_by_basis"] = new["tier_basis"].value_counts().to_dict()
        # The 2018 selection asked for a population frequency of at most 0.0005 (the PM2 threshold of its CharGer summaries); the 2026 ceiling
        # is 0.005. Added alleles above 0.0005 are the part that the looser ceiling can explain.
        s[f"{key}_new_above_2018_af_ceiling"] = int((new["gnomad_max_af"] > AF_2018).sum())
        lof = new["consequence"].fillna("").str.contains(LOF_PATTERN)
        s[f"{key}_new_lof_carrier_alleles"] = int(lof.sum())
        s[f"{key}_new_missense_carrier_alleles"] = int(new["consequence"].fillna("").str.contains("missense").sum())
        s[f"{key}_new_top_genes"] = new["gene"].value_counts().head(8).to_dict()
        s[f"{key}_listed_2018_top_genes"] = sub[listed]["gene"].value_counts().head(8).to_dict()
        assert by.size().sum() == len(sub)
    pd.DataFrame(rows).to_csv(RESULTS / "A2c_new_alleles.tsv", sep="\t", index=False)
    write_json(RESULTS / "A2c_new_alleles.json", s)
    print(pd.DataFrame(rows).to_string(index=False))
    print(json.dumps(s, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
