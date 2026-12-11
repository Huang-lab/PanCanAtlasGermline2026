#!/usr/bin/env python3
"""A17: how the ACMG engine compares with ClinVar assertions of two or more review stars.

The engine does not use a variant's own ClinVar assertion (PP5/BP6 are off), though PS1 and PM5 query ClinVar protein-change tables,
so sensitivity is reported both overall and excluding variants where PS1 or PM5 fired. The comparison restricts to genic variants in
the 186 panel genes, applies the primary-set allele rule (off_mechanism) when evaluating the primary dominant set, and reports
engine P/LP calls among ClinVar >=2-star VUS and 1-star conflicting variants alongside B/LB false positives so consequence-specific
precision and false-positive rates are transparent.

Usage: python3 -I analysis/A17_engine_benchmark.py
Outputs: results/A17_engine_benchmark.tsv, results/A17_summary.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from annot_lib import clinvar_class, review_stars  # noqa: E402
from common import LOF_PATTERN, RESULTS, TABLES, is_genic, load_panel, off_mechanism, write_json  # noqa: E402


def has_ps1_or_pm5(criteria: pd.Series) -> pd.Series:
    return criteria.fillna("").map(lambda s: any(c.split("_")[0] in ("PS1", "PM5") for c in s.split("&") if c))


def main() -> int:
    v = pd.read_csv(TABLES / "gnomad_panel_variants.tsv.gz", sep="\t", low_memory=False,
                    usecols=["id", "gene", "consequence", "hgvsp", "acmg", "acmg_criteria", "clinvar_sig", "clinvar_review", "tier", "tier_basis"])
    panel = load_panel().set_index("gene")
    # Restrict strictly to genic variants of the 186 panel genes (excluding neighboring non-panel genes and upstream/downstream entries)
    v = v[v["gene"].isin(panel.index) & is_genic(v["consequence"])].copy()
    v["cv"] = v["clinvar_sig"].fillna("").map(clinvar_class)
    v["stars"] = v["clinvar_review"].fillna("").map(review_stars)
    cons = v["consequence"].fillna("")
    v["class"] = "other"
    v.loc[cons.str.contains("missense"), "class"] = "missense"
    v.loc[cons.str.contains("synonymous"), "class"] = "synonymous"
    v.loc[cons.str.contains(LOF_PATTERN), "class"] = "loss of function"
    v["engine"] = v["acmg"].map({"P": "P/LP", "LP": "P/LP", "B": "B/LB", "LB": "B/LB"}).fillna("VUS")
    v["ps1_pm5"] = has_ps1_or_pm5(v["acmg_criteria"])
    v["truth"] = v["cv"].map({"P": "P/LP", "LP": "P/LP", "B": "B/LB", "LB": "B/LB"})
    v["primary"] = v["gene"].map(panel["primary"]).fillna(False).astype(bool)
    v["off_mech"] = off_mechanism(v["gene"], v["consequence"], v["hgvsp"])

    rows = []
    for ref_label, min_stars in (("ClinVar, two or more stars", 2), ("ClinVar, expert panel or practice guideline", 3)):
        for gene_label, g_all in (("all panel genes", v), ("primary dominant set", v[v["primary"] & ~v["off_mech"]])):
            for cls in ("all", "loss of function", "missense", "synonymous", "other"):
                d_all = g_all if cls == "all" else g_all[g_all["class"] == cls]
                ref = d_all[(d_all["stars"] >= min_stars) & d_all["truth"].notna()]
                p, b = ref[ref["truth"] == "P/LP"], ref[ref["truth"] == "B/LB"]
                vus = d_all[(d_all["stars"] >= min_stars) & (d_all["cv"] == "VUS")]
                conf = d_all[d_all["cv"] == "conflicting"]
                called_pb = ref[ref["engine"] == "P/LP"]
                tp = int((p["engine"] == "P/LP").sum())
                tp_no_cv_prot = int(((p["engine"] == "P/LP") & ~p["ps1_pm5"]).sum())
                fp_blb = int((b["engine"] == "P/LP").sum())
                called_vus = int((vus["engine"] == "P/LP").sum())
                rows.append({"reference": ref_label, "genes": gene_label, "consequence": cls,
                             "clinvar_plp": len(p), "engine_plp_of_clinvar_plp": tp,
                             "engine_plp_no_ps1_pm5": tp_no_cv_prot,
                             "engine_vus_of_clinvar_plp": int((p["engine"] == "VUS").sum()),
                             "engine_blb_of_clinvar_plp": int((p["engine"] == "B/LB").sum()),
                             "sensitivity": tp / len(p) if len(p) else None,
                             "sensitivity_no_ps1_pm5": tp_no_cv_prot / len(p) if len(p) else None,
                             "clinvar_blb": len(b), "engine_plp_of_clinvar_blb": fp_blb,
                             "engine_blb_of_clinvar_blb": int((b["engine"] == "B/LB").sum()),
                             "false_positive_rate": fp_blb / len(b) if len(b) else None,
                             "clinvar_vus": len(vus), "engine_plp_of_clinvar_vus": called_vus,
                             "clinvar_conflicting": len(conf), "engine_plp_of_clinvar_conflicting": int((conf["engine"] == "P/LP").sum()),
                             "precision": (called_pb["truth"] == "P/LP").mean() if len(called_pb) else None,
                             "precision_vs_blb_and_vus": tp / (tp + fp_blb + called_vus) if (tp + fp_blb + called_vus) else None})
    out = pd.DataFrame(rows)
    out.to_csv(RESULTS / "A17_engine_benchmark.tsv", sep="\t", index=False)

    # Engine P/LP calls in primary genes, how many the allele rule removes, and on-mechanism calls without >=2-star ClinVar P/LP
    eng_all = v[(v["engine"] == "P/LP") & v["primary"]]
    off = eng_all["off_mech"]
    eng_on = eng_all[~off]
    no_ref = ~((eng_on["stars"] >= 2) & (eng_on["truth"] == "P/LP"))
    main_row = out[(out["reference"] == "ClinVar, two or more stars") & (out["genes"] == "primary dominant set") & (out["consequence"] == "all")].iloc[0]
    mis_row = out[(out["reference"] == "ClinVar, two or more stars") & (out["genes"] == "primary dominant set") & (out["consequence"] == "missense")].iloc[0]
    lof_row = out[(out["reference"] == "ClinVar, two or more stars") & (out["genes"] == "primary dominant set") & (out["consequence"] == "loss of function")].iloc[0]
    s = {"variants": int(len(v)), "clinvar_2plus_stars_classified": int(((v["stars"] >= 2) & v["truth"].notna()).sum()),
         "primary_set": {"sensitivity": float(main_row["sensitivity"]), "sensitivity_no_ps1_pm5": float(main_row["sensitivity_no_ps1_pm5"]),
                         "false_positive_rate": float(main_row["false_positive_rate"]),
                         "precision": float(main_row["precision"]),
                         "precision_vs_blb_and_vus": float(main_row["precision_vs_blb_and_vus"]),
                         "clinvar_plp": int(main_row["clinvar_plp"]), "clinvar_blb": int(main_row["clinvar_blb"]),
                         "clinvar_vus": int(main_row["clinvar_vus"]), "engine_plp_of_clinvar_vus": int(main_row["engine_plp_of_clinvar_vus"]),
                         "missense_sensitivity": float(mis_row["sensitivity"]),
                         "missense_sensitivity_no_ps1_pm5": float(mis_row["sensitivity_no_ps1_pm5"]),
                         "missense_precision_vs_blb_and_vus": float(mis_row["precision_vs_blb_and_vus"]),
                         "lof_false_positive_rate": float(lof_row["false_positive_rate"]),
                         "lof_fp_count": int(lof_row["engine_plp_of_clinvar_blb"]), "lof_clinvar_blb": int(lof_row["clinvar_blb"])},
         "engine_plp_primary_genes": int(len(eng_all)), "engine_plp_primary_genes_off_mechanism": int(off.sum()),
         "engine_plp_primary_genes_off_mechanism_by_gene": eng_all[off]["gene"].value_counts().to_dict(),
         "engine_plp_primary_genes_without_2star_plp": int(no_ref.sum()),
         "engine_plp_primary_genes_without_2star_plp_loss_of_function_share": float((eng_on[no_ref]["class"] == "loss of function").mean())}
    write_json(RESULTS / "A17_summary.json", s)
    pd.set_option("display.width", 250)
    print(out.round(4).to_string(index=False))
    print(json.dumps(s, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
