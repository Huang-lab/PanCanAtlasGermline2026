#!/usr/bin/env python3
"""A14b: Export enriched 2026 de-identified variant atlas (Data S2) with VCEP, SVC v4.0, AlphaMissense, MaveDB, 3D structure & NMD.

Enriches results/catalog/germline_plp_catalog_2026.tsv (strictly preserving privacy-safe binned carrier counts
1-2 / 3-4 / 5+ and zero case identifiers) with every 2026 annotation layer computed in Phases 2-3:
  - alphamissense_score, alphamissense_pp3_bp4_pts (Bergquist & Pejaver 2025)
  - svc_v4_points_vcep_am_mave, svc_v4_tier (P / LP / VUS_Hot / VUS_Warm / VUS_Tepid / LB / B)
  - mave_damage_z, mave_call, mave_ps3_bs3_pts (17-gene >150k-variant MaveDB SGE/DMS atlas)
  - alphafold_plddt, alphafold_contacts_10A, alphafold_burial_class (missense variants in the core proteins with an AlphaFold model)
  - mane_nmd_class (3'-UTR-intron-aware Ensembl 115 MANE Select PTC NMD-escape rules)

The SVC v4.0 points come from A17b, which scores the alleles at or below the 0.5% frequency ceiling that a QC-pass carrier holds; the
catalog's P/LP alleles above the ceiling (founder alleles such as GJB2, GBA1, CHEK2 c.1100delC) have no points and an empty sub-tier.
All three annotation sources are required: run A16b, A17b and scripts/11_fetch_alphafold_structures.py first.

Usage: python3 -I analysis/A14b_export_enriched_catalog_2026.py
Output (strictly de-identified, zero case identifiers):
  results/catalog/germline_variant_atlas_2026_enriched.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from common import LOF_PATTERN, RARE_AF, RESULTS, TABLES, classify_nmd_ptc, load_nmd_rules, strip_prefix  # noqa: E402

BASE_CAT = RESULTS / "catalog/germline_plp_catalog_2026.tsv"
AI_SCORES = TABLES / "tcga_vcep_ai_mave_scores.parquet"
MAVE_CACHE = TABLES / "mave_panel_scores.parquet"
STRUCT_PATH = ROOT / "data/public/reference/structures/alphafold_residue_features.parquet"
OUT = RESULTS / "catalog/germline_variant_atlas_2026_enriched.tsv"


def main() -> int:
    for path, step in ((AI_SCORES, "A17b"), (MAVE_CACHE, "A16b"), (STRUCT_PATH, "scripts/11_fetch_alphafold_structures.py")):
        if not path.exists():
            raise FileNotFoundError(f"{path} is missing: run {step} first")
    cat = pd.read_csv(BASE_CAT, sep="\t", low_memory=False)
    n_catalog = len(cat)
    nmd_rules = load_nmd_rules()

    # 1. Attach per-variant AlphaMissense, VCEP, SVC v4.0 points, MAVE pts from tcga_vcep_ai_mave_scores.parquet (deduplicated by variant id)
    ai = pd.read_parquet(AI_SCORES).drop_duplicates("id")
    ai = ai.rename(columns={
        "id": "variant_id_grch37",
        "am_score": "alphamissense_score",
        "am_pts": "alphamissense_pp3_bp4_pts",
        "mave_pts": "mave_ps3_bs3_pts",
        "pts_track4_vcep_am_mave": "svc_v4_points_vcep_am_mave",
    })
    keep_ai = ["variant_id_grch37", "alphamissense_score", "alphamissense_pp3_bp4_pts", "mave_call",
               "mave_ps3_bs3_pts", "svc_v4_points_vcep_am_mave"]
    cat = cat.merge(ai[keep_ai], on="variant_id_grch37", how="left")
    unscored = cat["svc_v4_points_vcep_am_mave"].isna()
    above_ceiling = pd.to_numeric(cat["gnomad_max_af"], errors="coerce") > RARE_AF
    if (unscored & ~above_ceiling).any():
        raise ValueError(f"{int((unscored & ~above_ceiling).sum())} catalog alleles at or below the frequency ceiling have no A17b score")

    # 2. Attach continuous MAVE damage_z
    mave = pd.read_parquet(MAVE_CACHE)
    pm = mave[~mave["role"].isin(["abundance_vampseq", "abundance_dms"])].sort_values("prio")
    nt_map = pm[pm["key_type"] == "nt"].drop_duplicates(["gene", "key"]).set_index(["gene", "key"])["damage_z"]
    pro_map = pm[pm["key_type"] == "pro"].drop_duplicates(["gene", "key"]).set_index(["gene", "key"])["damage_z"]
    nt_k = strip_prefix(cat["hgvsc"].fillna(""))
    pro_k = strip_prefix(cat["hgvsp"].fillna(""))
    z_nt = pd.MultiIndex.from_arrays([cat["gene"], nt_k]).map(nt_map)
    z_pro = pd.MultiIndex.from_arrays([cat["gene"], pro_k]).map(pro_map)
    cat["mave_damage_z"] = pd.Series(z_nt, index=cat.index).combine_first(pd.Series(z_pro, index=cat.index)).round(3)

    # 3. Attach 3D AlphaFold structural features for missense variants (a frameshift, a stop or an in-frame change has no residue to look up)
    st = pd.read_parquet(STRUCT_PATH)[["gene", "aa_pos", "plddt", "cb_contacts_10A", "burial_class"]].drop_duplicates(["gene", "aa_pos"])
    consequence = cat["consequence"].fillna("")
    is_missense = consequence.str.contains("missense") & ~consequence.str.contains(LOF_PATTERN)
    aa_pos = pd.to_numeric(cat["hgvsp"].fillna("").astype(str).str.extract(r"p\.[A-Za-z]{3}(\d+)[A-Za-z]{3}", expand=False), errors="coerce")
    cat["_aa_pos"] = aa_pos.where(is_missense)
    cat = cat.merge(st.rename(columns={"plddt": "alphafold_plddt", "cb_contacts_10A": "alphafold_contacts_10A",
                                       "burial_class": "alphafold_burial_class"}),
                    left_on=["gene", "_aa_pos"], right_on=["gene", "aa_pos"], how="left").drop(columns=["_aa_pos", "aa_pos"])
    cat["alphafold_plddt"] = cat["alphafold_plddt"].round(1)
    if len(cat) != n_catalog:
        raise ValueError(f"the annotation joins changed the number of catalog rows from {n_catalog} to {len(cat)}")

    # 4. Attach Ensembl 115 MANE 3'-UTR-intron-aware NMD-escape class
    cat["mane_nmd_class"] = [
        classify_nmd_ptc(tx, co, hp, hc, nmd_rules)
        for tx, co, hp, hc in zip(cat["transcript"], cat["consequence"], cat["hgvsp"], cat["hgvsc"])
    ]

    # 5. Compute human-readable ACMG SVC v4.0 sub-tier
    pts = pd.to_numeric(cat["svc_v4_points_vcep_am_mave"], errors="coerce")
    cat["svc_v4_subtier"] = np.select(
        [pts.isna(), pts >= 10, pts >= 6, pts >= 4, pts >= 2, pts >= 0, pts >= -3],
        ["", "P (>=10)", "LP (6-9)", "VUS_Hot (4-5)", "VUS_Warm (2-3)", "VUS_Tepid (0-1)", "LB (-3 to -1)"],
        default="B (<=-4)",
    )

    cat.to_csv(OUT, sep="\t", index=False)
    print(f"Exported {len(cat):,} enriched de-identified variants -> {OUT}")
    print("AlphaMissense annotated:", int(cat["alphamissense_score"].notna().sum()))
    print("MaveDB annotated:", int(cat["mave_damage_z"].notna().sum()))
    print("AlphaFold 3D annotated:", int(cat["alphafold_burial_class"].notna().sum()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
