#!/usr/bin/env python3
"""Export turnkey per-case controlled-access companion table (PCA_pathVar_2026_v2.tsv.gz) for dbGaP phs000178 holders.

Supersedes the 2018 GDC table PCA_pathVar_integrated_filtered_adjusted.tsv by providing a clean, automated,
MANE-annotated, mechanism-filtered, VCEP/AlphaMissense/MAVE-enriched per-patient germline + tumor-context table.

SECURITY / dbGaP NOTICE:
  Writes EXCLUSIVELY to data/controlled_derived/PCA_pathVar_2026_v2.tsv.gz (mode 600 inside mode-700 directory,
  listed in .gitignore). Never commit or share outside approved dbGaP phs000178 storage!

Usage: python3 -I scripts/export_controlled_case_catalog.py
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from common import OFF_MECHANISM_TIER, RARE_AF, RESULTS, TABLES, classify_nmd_ptc, load_carriers, load_nmd_rules, load_panel, load_samples, one_letter  # noqa: E402

OUT = ROOT / "data/controlled_derived/PCA_pathVar_2026_v2.tsv.gz"
CAND = ROOT / "data/controlled_derived/stage4/candidates.tsv.gz"


def main() -> int:
    samples = load_samples().set_index("patient")
    panel = load_panel().set_index("gene")
    nmd_rules = load_nmd_rules()
    c = load_carriers()
    c = c[c["qc_pass"].astype(bool) & c["tier"].isin(["P/LP", OFF_MECHANISM_TIER, "VUS_PRI"]) & c["gene"].isin(panel.index) & c["patient"].isin(samples.index)].copy()

    cand = pd.read_csv(CAND, sep="\t", usecols=["id", "chrom", "pos", "ref", "alt"], dtype={"chrom": str}).drop_duplicates("id")
    cand["variant_id_grch38"] = "chr" + cand["chrom"] + ":" + cand["pos"].astype(str) + ":" + cand["ref"] + ":" + cand["alt"]
    c = c.merge(cand[["id", "variant_id_grch38"]], on="id", how="left")
    c["cancer"] = c["patient"].map(samples["cancer"])
    c["ancestry"] = c["patient"].map(samples["ancestry"])
    c["moi_class"] = c["gene"].map(panel["moi_class"])
    c["primary_dominant_set"] = c["gene"].map(panel["primary"]).astype(bool)
    c["mechanism"] = c["gene"].map(panel["mechanism"])
    c["in_rare_burden_set"] = (c["tier"] == "P/LP") & c["primary_dominant_set"] & (c["gnomad_max_af"].isna() | (c["gnomad_max_af"] <= RARE_AF))
    c["hgvsp_one_letter"] = c["hgvsp"].map(one_letter)
    c["mane_nmd_class"] = [classify_nmd_ptc(tx, co, hp, hc, nmd_rules) for tx, co, hp, hc in zip(c["transcript"], c["consequence"], c["hgvsp"], c["hgvsc"])]

    # Join 2018 catalog migration status
    a2 = (
        pd.read_csv(RESULTS / "A2_reclassification_variants.tsv", sep="\t", usecols=["bcr_patient_barcode", "id", "class_2018"])
        .rename(columns={"bcr_patient_barcode": "patient"})
        .drop_duplicates(["patient", "id"])
    )
    c = c.merge(a2, on=["patient", "id"], how="left")
    c["in_2018_same_patient"] = c["class_2018"].notna()

    # Join Phase 2 VCEP/AlphaMissense/MAVE scores, Phase 1 tumor LOH, and COSMIC signatures
    if (TABLES / "tcga_vcep_ai_mave_scores.parquet").exists():
        ai = pd.read_parquet(TABLES / "tcga_vcep_ai_mave_scores.parquet")[["patient", "id", "am_score", "mave_call", "mave_pts", "pts_track4_vcep_am_mave"]].drop_duplicates(["patient", "id"])
        c = c.merge(ai, on=["patient", "id"], how="left")
    if (RESULTS / "A4_second_hits_main.tsv").exists():
        sh = pd.read_csv(RESULTS / "A4_second_hits_main.tsv", sep="\t")[["patient", "id", "abs_total_cn", "abs_loh_type", "loh", "baseline_loh", "somatic_hit", "biallelic"]].drop_duplicates(["patient", "id"])
        c = c.merge(sh, on=["patient", "id"], how="left")
    if (TABLES / "tumor_signatures.parquet").exists():
        sigs = pd.read_parquet(TABLES / "tumor_signatures.parquet")[["del_mh_ge5_count", "indel_1bp_hp_count", "SBS3_frac", "SBS_MMR_frac", "SBS36_frac"]].reset_index()
        c = c.merge(sigs, on="patient", how="left")

    cols = [
        "patient", "cancer", "ancestry", "normal_type", "id", "variant_id_grch38", "gene", "moi_class",
        "primary_dominant_set", "mechanism", "in_rare_burden_set", "transcript", "consequence", "hgvsc", "hgvsp",
        "hgvsp_one_letter", "mane_nmd_class", "vaf", "alt_reads", "total_reads", "acmg", "acmg_criteria",
        "clinvar_sig", "clinvar_review", "gnomad_max_af", "revel", "spliceai_max", "am_score", "mave_call",
        "mave_pts", "pts_track4_vcep_am_mave", "tier", "tier_basis", "in_2018_same_patient", "class_2018",
        "abs_total_cn", "abs_loh_type", "loh", "baseline_loh", "somatic_hit", "biallelic",
        "del_mh_ge5_count", "indel_1bp_hp_count", "SBS3_frac", "SBS_MMR_frac", "SBS36_frac",
    ]
    out_df = c[[x for x in cols if x in c.columns]].rename(columns={"id": "variant_id_grch37"})
    OUT.parent.mkdir(parents=True, exist_ok=True)
    tmp = OUT.with_suffix(".gz.tmp")
    out_df.to_csv(tmp, sep="\t", index=False, compression="gzip")
    os.chmod(tmp, 0o600)
    tmp.replace(OUT)
    print(f"Wrote {len(out_df):,} controlled-access rows ({out_df['patient'].nunique():,} patients) -> {OUT} (mode 600)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
