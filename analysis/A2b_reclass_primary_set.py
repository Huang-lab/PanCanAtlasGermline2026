#!/usr/bin/env python3
"""A2b: what the 2018 catalog amounts to as dominant cancer-predisposition alleles under the 2026 rules.

A2 asks whether each 2018 call is still pathogenic or likely pathogenic as a variant. This step adds the question that matters
for a cancer patient: is it a P/LP allele in a gene of the primary dominant set, acting through the mechanism by which that gene
predisposes? It reads the per-call table of A2 (controlled access) and writes counts only.

Usage: python3 -I analysis/A2b_reclass_primary_set.py
Outputs: results/A2b_reclass_primary_set.json, results/A2b_reclass_primary_set.tsv, results/A2b_variant_fate.tsv
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import PANEL_RENAMES, RESULTS, load_panel, off_mechanism, one_letter, write_json  # noqa: E402

ORDER = ["P/LP, primary dominant gene", "P/LP, allele outside the gene's mechanism", "P/LP, recessive-class gene", "P/LP, X-linked gene",
         "P/LP, gene not in the primary set", "prioritized VUS", "VUS", "benign or likely benign", "not mapped"]


def resolve_gene(symbol_2018: pd.Series, symbol_2026: pd.Series, panel_genes) -> pd.Series:
    """The panel gene of a 2018 call.
    The 2018 symbol decides when it is on the panel, so that a call can never be attributed to a neighbouring panel gene (with the single
    transcript per variant of the first run, a 2018 NTHL1 call was annotated as an upstream variant of TSC2; A2 now prefers the 2018 gene).
    The annotated symbol only translates a 2018 symbol that is no longer on the panel (an alias)."""
    h2018, h2026 = symbol_2018.replace(PANEL_RENAMES), symbol_2026.replace(PANEL_RENAMES)
    return h2018.where(h2018.isin(panel_genes), h2026.where(h2026.isin(panel_genes), h2018))


def main() -> int:
    df = pd.read_csv(RESULTS / "A2_reclassification_variants.tsv", sep="\t", low_memory=False)
    panel = load_panel().set_index("gene")
    gene = resolve_gene(df["HUGO_Symbol"], df["gene_2026"], panel.index)
    df["gene_panel"] = gene
    df["primary"] = gene.map(panel["primary"]).fillna(False).astype(bool)
    df["moi"] = gene.map(panel["moi_class"])
    off = off_mechanism(gene, df["consequence_2026"], df["hgvsp_2026"])

    def category(r) -> str:
        if r["tier_2026"] == "P/LP":
            if r["primary"]:
                return ORDER[1] if r["off"] else ORDER[0]
            if r["moi"] == "AR":
                return ORDER[2]
            if r["moi"] in ("XL", "Y"):
                return ORDER[3]
            return ORDER[4]
        return {"VUS_PRI": ORDER[5], "VUS": ORDER[6], "B/LB": ORDER[7]}.get(r["tier_2026"], ORDER[8])

    df["off"] = off
    df["category_2026"] = df.apply(category, axis=1)
    # variant-level table without case identifiers: one row per variant and 2018 class, number of calls binned
    keep = ["id", "gene_panel", "HGVSp_short", "Variant_Classification", "class_2018", "consequence_2026", "hgvsc_2026", "hgvsp_2026", "engine_acmg",
            "engine_criteria", "clinvar_sig_2026", "clinvar_stars_2026", "gnomad_max_af", "tier_2026", "tier_basis", "reason_2026", "category_2026"]
    key = df["id"].fillna(df["HUGO_Symbol"] + ":" + df["HGVSp_short"].astype(str))
    fate = df.assign(_key=key).groupby(["_key", "class_2018"], sort=False).agg(**{c: (c, "first") for c in keep if c != "class_2018"}, calls=("tsv_row", "size")).reset_index()
    fate["calls"] = pd.cut(fate["calls"], [0, 2, 4, 10**6], labels=["1-2", "3-4", "5+"]).astype(str)  # no exact count below 3 leaves the machine
    fate["hgvsp_2026_one_letter"] = fate["hgvsp_2026"].map(one_letter)  # protein change of the MANE Select transcript, one-letter amino acids
    fate = fate.drop(columns="_key").rename(columns={"id": "variant_id_grch37", "gene_panel": "gene", "Variant_Classification": "consequence_2018",
                                                     "HGVSp_short": "hgvsp_2018"}).sort_values(["gene", "variant_id_grch37"])
    fate.to_csv(RESULTS / "A2b_variant_fate.tsv", sep="\t", index=False)
    tab = pd.crosstab(df["class_2018"], df["category_2026"]).reindex(columns=[c for c in ORDER if c in set(df["category_2026"])], fill_value=0)
    tab = tab.reindex([r for r in ["Pathogenic", "Likely Pathogenic", "Prioritized VUS"] if r in tab.index])
    tab.to_csv(RESULTS / "A2b_reclass_primary_set.tsv", sep="\t")
    plp = df[df["class_2018"].isin(["Pathogenic", "Likely Pathogenic"])]
    vus = df[df["class_2018"] == "Prioritized VUS"]
    in_primary = plp[plp["primary"]]
    s = {
        "n_plp_2018": int(len(plp)),
        "plp_2018_by_category_2026": plp["category_2026"].value_counts().reindex(ORDER).dropna().astype(int).to_dict(),
        "plp_2018_in_primary_genes": int(len(in_primary)),
        "plp_2018_in_primary_genes_still_plp_on_mechanism": int((in_primary["category_2026"] == ORDER[0]).sum()),
        "plp_2018_in_primary_genes_off_mechanism": int((in_primary["category_2026"] == ORDER[1]).sum()),
        "plp_2018_dominant_predisposition_allele_2026": int((plp["category_2026"] == ORDER[0]).sum()),
        "plp_2018_still_plp_but_not_dominant_predisposition": int(plp["category_2026"].isin(ORDER[1:5]).sum()),
        "plp_2018_still_plp_not_dominant_top_genes": plp[plp["category_2026"].isin(ORDER[1:5])]["gene_panel"].value_counts().head(12).to_dict(),
        "n_vus_2018": int(len(vus)),
        "vus_2018_by_category_2026": vus["category_2026"].value_counts().reindex(ORDER).dropna().astype(int).to_dict(),
        "vus_2018_now_dominant_predisposition_allele": int((vus["category_2026"] == ORDER[0]).sum()),
        "vus_2018_now_plp_recessive_class": int((vus["category_2026"] == ORDER[2]).sum()),
        "vus_2018_now_plp_top_genes": vus[vus["tier_2026"] == "P/LP"]["gene_panel"].value_counts().head(12).to_dict(),
    }
    write_json(RESULTS / "A2b_reclass_primary_set.json", s)
    print(tab.to_string())
    print(json.dumps(s, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
