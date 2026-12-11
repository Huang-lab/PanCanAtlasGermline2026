#!/usr/bin/env python3
"""A2: reclassify the 1,393 prioritized variants of the 2018 study with the 2026 evidence and engine.

Inputs : data/controlled_access/PCA_pathVar_integrated_filtered_adjusted.tsv   (2018 variants, with CharGer calls)
         data/controlled_derived/reclass2018/mapping.tsv                        (2018 row to exact VCF allele)
         data/controlled_derived/reclass2018/sites38.annotated.vcf.gz           (fastVEP, ClinVar 2026-11-22, gnomAD v4.1)
Outputs: results/A2_reclassification_variants.tsv   one row per 2018 variant with old and new calls
         results/A2_reclassification_summary.json   headline counts
         results/A2_transition_matrix.tsv           2018 class by 2026 tier
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from annot_lib import (choose_entry, clinvar_class, clinvar_parts, csq_entries, csq_fields, final_tier, first, gene_entry,  # noqa: E402
                       load_mane_genes, max_af, review_stars, spliceai_max)
from common import LOF_PATTERN, PANEL_RENAMES, load_panel, write_json  # noqa: E402

CTRL = ROOT / "data/controlled_derived/reclass2018"
RES = ROOT / "results"


def parse_annotated(vcf: Path, gene_2018: dict[str, str]) -> pd.DataFrame:
    """One row per allele. The annotation has one entry per gene (fastVEP --pick-allele-gene); the entry of the gene that the 2018 call
    names is used when it exists, otherwise the entry of a panel gene, otherwise the most severe consequence."""
    panel = set((ROOT / "analysis/gene_panel/gene_panel_2026.genes.txt").read_text().split()) | {"GBA1", "FAS"}
    mane_genes = load_mane_genes()
    fields = csq_fields(str(vcf))
    idx = {n: i for i, n in enumerate(fields)}
    fmt = "%ID\t%INFO/CSQ\t%INFO/FV_CLINVAR\t%INFO/FV_GNOMAD\t%INFO/FV_REVEL\t%INFO/SpliceAI\t%INFO/FV_OMIM\n"
    out = subprocess.run(["bcftools", "query", "-f", fmt, str(vcf)], capture_output=True, text=True, check=True).stdout
    rows = []
    for line in out.splitlines():
        vid, csq_s, cv, gn, revel, sp, omim = line.split("\t")
        csq = choose_entry(csq_entries(csq_s, len(fields)), idx, panel, preferred_gene=gene_2018.get(vid), mane_genes=mane_genes)
        if csq is None:
            continue
        cv_sig, cv_review = clinvar_parts(cv)
        af, pop = max_af(gn)
        tier, basis = final_tier(csq[idx["ACMG"]], csq[idx["ACMG_CRITERIA"]], cv_sig, cv_review)
        rows.append({"id": vid, "gene_2026": csq[idx["SYMBOL"]], "consequence_2026": csq[idx["Consequence"]],
                     "hgvsc_2026": csq[idx["HGVSc"]], "hgvsp_2026": csq[idx["HGVSp"]], "engine_acmg": csq[idx["ACMG"]],
                     "engine_criteria": csq[idx["ACMG_CRITERIA"]], "clinvar_sig_2026": cv_sig,
                     "clinvar_review_2026": cv_review, "clinvar_class_2026": clinvar_class(cv_sig),
                     "clinvar_stars_2026": review_stars(cv_review), "gnomad_max_af": af, "gnomad_max_pop": pop,
                     "revel": (first(revel).split("|") + [""])[1], "spliceai_max": spliceai_max(sp),
                     "clingen": gene_entry(omim, csq[idx["SYMBOL"]]).replace("%20", " ").replace("%2C", ","), "tier_2026": tier, "tier_basis": basis})
    return pd.DataFrame(rows)


def main() -> int:
    RES.mkdir(exist_ok=True)
    old = pd.read_csv(ROOT / "data/controlled_access/PCA_pathVar_integrated_filtered_adjusted.tsv", sep="\t", low_memory=False)
    old = old.reset_index().rename(columns={"index": "tsv_row"})
    mp = pd.read_csv(CTRL / "mapping.tsv", sep="\t", dtype={"chrom": str})
    mp["id"] = "37:" + mp["chrom"] + ":" + mp["pos"].astype(str) + ":" + mp["ref"] + ":" + mp["alt"]
    first_symbol = old[["tsv_row", "HUGO_Symbol"]].merge(mp[["tsv_row", "id"]], on="tsv_row").drop_duplicates("id")
    gene_2018 = dict(zip(first_symbol["id"], first_symbol["HUGO_Symbol"].replace(PANEL_RENAMES)))
    new = parse_annotated(CTRL / "sites38.annotated.vcf.gz", gene_2018)
    keep = ["tsv_row", "bcr_patient_barcode", "HUGO_Symbol", "cancer", "HGVSp_short", "Variant_Classification",
            "Overall_Classification", "CharGer_Classification", "CharGer_Score", "Positive_Evidence", "ClinVar_Pathogenicity",
            "ExAC_adj_AF", "normalVAF", "tumorVAF", "binary_type", "Gene_Classification", "AIM_ethnicity", "LOH_Sig",
            "expressionQuantile"]
    df = old[keep].merge(mp[["tsv_row", "id", "allele_source"]], on="tsv_row", how="left").merge(new, on="id", how="left")
    df["mapped"] = df["id"].notna() & df["tier_2026"].notna()
    df = df.rename(columns={"Overall_Classification": "class_2018", "ClinVar_Pathogenicity": "clinvar_2018"})
    df["tier_2026"] = df["tier_2026"].fillna("unmapped")
    panel = load_panel().set_index("gene")
    gene_resolved = df["HUGO_Symbol"].replace(PANEL_RENAMES)
    df["moi_class"] = gene_resolved.map(panel["moi_class"]).fillna(df["gene_2026"].map(panel["moi_class"]))
    was_lof = df["Variant_Classification"].astype(str).str.contains(LOF_PATTERN)
    now_lof = df["consequence_2026"].astype(str).str.contains(LOF_PATTERN)

    def reason(r) -> str:
        if r["tier_2026"] == "P/LP":
            return "still_plp"
        if r["tier_2026"] == "unmapped":
            return "unmapped"
        if r["tier_2026"] == "B/LB":
            return "clinvar_benign" if r["clinvar_class_2026"] in ("B", "LB") else "other"
        if r["was_lof"] and not r["now_lof"]:
            return "consequence_not_lof_on_mane_transcript"
        if r["clinvar_class_2026"] in ("VUS", "conflicting", "LB", "B"):
            return "clinvar_vus_or_conflicting"
        if pd.notna(r["gnomad_max_af"]) and r["gnomad_max_af"] > 0.001:
            return "population_frequency"
        return "insufficient_evidence"

    df["was_lof"], df["now_lof"] = was_lof, now_lof
    df["reason_2026"] = df.apply(reason, axis=1)
    df.to_csv(RES / "A2_reclassification_variants.tsv", sep="\t", index=False)

    mat = pd.crosstab(df["class_2018"], df["tier_2026"])
    mat.to_csv(RES / "A2_transition_matrix.tsv", sep="\t")
    print(mat.to_string())

    plp18 = df[df["class_2018"].isin(["Pathogenic", "Likely Pathogenic"])]
    s = {"n_variants_2018": int(len(df)), "n_mapped": int(df["mapped"].sum()),
         "n_plp_2018": int(len(plp18)),
         "plp_2018_still_plp": int((plp18["tier_2026"] == "P/LP").sum()),
         "plp_2018_now_vus_pri": int((plp18["tier_2026"] == "VUS_PRI").sum()),
         "plp_2018_now_vus": int((plp18["tier_2026"] == "VUS").sum()),
         "plp_2018_now_benign": int((plp18["tier_2026"] == "B/LB").sum()),
         "plp_2018_clinvar_now_benign_or_lb": int(plp18["clinvar_class_2026"].isin(["B", "LB"]).sum()),
         "plp_2018_clinvar_now_vus": int((plp18["clinvar_class_2026"] == "VUS").sum()),
         "plp_2018_clinvar_now_conflicting": int((plp18["clinvar_class_2026"] == "conflicting").sum()),
         "plp_2018_not_in_clinvar": int((plp18["clinvar_class_2026"].fillna("") == "").sum()),
         "plp_2018_gnomad_af_gt_0_1pct": int((plp18["gnomad_max_af"] > 0.001).sum()),
         "plp_2018_engine_plp": int(plp18["engine_acmg"].isin(["P", "LP"]).sum()),
         "vus_2018": int((df["class_2018"] == "Prioritized VUS").sum()),
         "vus_2018_now_plp": int(((df["class_2018"] == "Prioritized VUS") & (df["tier_2026"] == "P/LP")).sum())}
    s["plp_2018_reasons_not_plp_now"] = plp18[plp18["tier_2026"] != "P/LP"]["reason_2026"].value_counts().to_dict()
    s["vus_2018_now_plp_basis"] = df[(df["class_2018"] == "Prioritized VUS") & (df["tier_2026"] == "P/LP")]["tier_basis"].value_counts().to_dict()
    dom = plp18[plp18["moi_class"] == "AD"]
    s["plp_2018_in_dominant_genes"] = int(len(dom))
    s["plp_2018_in_dominant_genes_still_plp"] = int((dom["tier_2026"] == "P/LP").sum())
    s["plp_2018_in_recessive_genes"] = int((plp18["moi_class"] == "AR").sum())
    s["unique_plp_variants_2018"] = int(plp18["id"].nunique())
    s["unique_plp_variants_2018_still_plp"] = int(plp18[plp18["tier_2026"] == "P/LP"]["id"].nunique())
    write_json(RES / "A2_reclassification_summary.json", s)
    print(json.dumps(s, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
