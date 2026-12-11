#!/usr/bin/env python3
"""A14: export the re-curated variant catalog without any case identifier.

One row per P/LP or prioritized-VUS allele in a panel gene that has at least one QC-pass carrier in the cohort.
Columns are variant-level annotation (GRCh37 and GRCh38 identifiers, gene, consequence, HGVS, ACMG engine call and criteria, ClinVar of 2026-11-22,
gnomAD v4.1 frequency, REVEL, SpliceAI) and the final tier; the cohort carrier count is given as a bin (1-2, 3-4, 5+) so that no
row identifies an individual or splits a bin through tumor-evidence presence, and 2018 membership and rare-burden inclusion are flags.
Tumor evidence lines are included only for alleles with three or more carriers.

Output: results/catalog/germline_plp_catalog_2026.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OFF_MECHANISM_TIER, RARE_AF, RESULTS, load_carriers, load_panel, load_variant_evidence, one_letter  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
CANDIDATES = ROOT / "data/controlled_derived/stage4/candidates.tsv.gz"


def main() -> int:
    panel = load_panel().set_index("gene")
    c = load_carriers()
    # alleles that are P/LP by the tier rule but outside their gene's predisposition mechanism stay in the catalog under their own tier
    c = c[c["qc_pass"].astype(bool) & c["tier"].isin(["P/LP", OFF_MECHANISM_TIER, "VUS_PRI"]) & c["gene"].isin(panel.index)]
    n = c.groupby("id")["patient"].nunique().rename("n_carriers")
    cat = c.drop_duplicates("id").merge(n, left_on="id", right_index=True)
    # Add GRCh38 identifier from stage-4 candidates so both builds are provided
    cand = pd.read_csv(CANDIDATES, sep="\t", usecols=["id", "chrom", "pos", "ref", "alt"], dtype={"chrom": str}).drop_duplicates("id")
    cand["variant_id_grch38"] = "chr" + cand["chrom"] + ":" + cand["pos"].astype(str) + ":" + cand["ref"] + ":" + cand["alt"]
    cat = cat.merge(cand[["id", "variant_id_grch38"]], on="id", how="left")
    cat["carriers_bin"] = pd.cut(cat["n_carriers"], [0, 2, 4, 10**6], labels=["1-2", "3-4", "5+"]).astype(str)
    cat["moi_class"] = cat["gene"].map(panel["moi_class"])
    cat["hgvsp_one_letter"] = cat["hgvsp"].map(one_letter)
    cat["primary_dominant_set"] = cat["gene"].map(panel["primary"]).astype(bool)
    cat["in_rare_burden_set"] = (cat["tier"] == "P/LP") & cat["primary_dominant_set"] & (cat["gnomad_max_af"].isna() | (cat["gnomad_max_af"] <= RARE_AF))
    old = pd.read_csv(RESULTS / "A2_reclassification_variants.tsv", sep="\t", usecols=["id", "class_2018"]).dropna()
    cat["in_2018_catalog"] = cat["id"].isin(set(old["id"]))
    cat["class_2018"] = cat["id"].map(old.drop_duplicates("id").set_index("id")["class_2018"])
    ev = load_variant_evidence()
    ev = ev[ev["carriers"] >= 3][["id", "E_freq", "E_loh", "E_expr", "E_som", "n_evidence"]]
    cat = cat.merge(ev, on="id", how="left")
    cols = ["id", "variant_id_grch38", "gene", "moi_class", "primary_dominant_set", "in_rare_burden_set", "transcript", "consequence",
            "hgvsc", "hgvsp", "hgvsp_one_letter", "acmg", "acmg_criteria", "clinvar_sig", "clinvar_review", "gnomad_max_af", "revel",
            "spliceai_max", "tier", "tier_basis", "carriers_bin", "in_2018_catalog", "class_2018", "E_freq", "E_loh", "E_expr", "E_som", "n_evidence"]
    cat = cat[[x for x in cols if x in cat.columns]].rename(columns={"id": "variant_id_grch37"}).sort_values(["gene", "variant_id_grch37"])
    out = RESULTS / "catalog"
    out.mkdir(exist_ok=True)
    cat.to_csv(out / "germline_plp_catalog_2026.tsv", sep="\t", index=False)
    print(len(cat), "alleles;", cat["tier"].value_counts().to_dict(), "; in the primary dominant set:", int(cat["primary_dominant_set"].sum()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
