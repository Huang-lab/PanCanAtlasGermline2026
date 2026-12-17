"""Regression tests for PR 2: MAVE OOF per-assay/codon calibration, multi-gene AF expectations, X-linked expectations, HGVS labels, segment deduplication, and AR biallelic filtering."""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))

import seg_lib  # noqa: E402


def _load_analysis(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "analysis" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


a12 = _load_analysis("A12_recessive_biallelic")
a16b = _load_analysis("A16b_mave_calibrated_track")
a17b = _load_analysis("A17b_vcep_ai_benchmark")
a18 = _load_analysis("A18_variant_excess")
a20b = _load_analysis("A20b_subancestry_founders_chip")
a21 = _load_analysis("A21_exomewide_loh_atlas")


def test_a16b_expected_multigene_vus_carriers_combines_independent_genes_without_0p5_cap():
    # 10 genes each with allele frequency 0.08 in NFE (sum = 0.80 > 0.5, yet each locus has q_g = 0.08)
    rows = [{"gene": f"G{i}", "af_nfe": 0.08, "af_all": 0.08} for i in range(10)]
    sub_g = pd.DataFrame(rows)
    got = a16b.expected_multigene_vus_carriers(sub_g, {"nfe": 1000})
    want = 1000.0 * (1.0 - (1.0 - 0.08) ** 20)
    assert got == pytest.approx(want, rel=1e-9)
    assert got > 800.0  # old single-locus min(sum, 0.5) formula capped at 750.0


def test_a16b_gate_missense_assay_points_zeros_chance_level_missense_assays():
    # CHEK2-like assay: overall stop_gain vs synonymous calibrated to (+4, -2), but auc_missense = 0.50 on >=2 pos & >=2 neg missense controls
    assert a16b.gate_missense_assay_points(4, -2, auc_mis=0.50, n_mis_pos=4, n_mis_neg=30) == (0, 0)
    # Well-discriminating missense DMS assay (e.g. TP53 / BRCA1) keeps full calibrated points
    assert a16b.gate_missense_assay_points(4, -4, auc_mis=0.94, n_mis_pos=25, n_mis_neg=80) == (4, -4)


def test_a16b_filter_qualifying_vus_carriers_excludes_off_mechanism_and_ambiguous():
    panel = pd.DataFrame({"primary": [True, True, True]}, index=["ALK", "POLE", "BRCA1"])
    carriers = pd.DataFrame([
        {"patient": "P1", "id": "37:2:1:G:A", "gene": "ALK", "consequence": "stop_gained", "hgvsp": "p.Arg10Ter",
         "hgvsc": "c.28C>T", "tier": "VUS", "qc_pass": True, "gnomad_max_af": 0.0, "allele_status": "biallelic"},
        {"patient": "P2", "id": "37:17:2:G:A", "gene": "BRCA1", "consequence": "missense_variant", "hgvsp": "p.Ala10Val",
         "hgvsc": "c.29C>T", "tier": "VUS", "qc_pass": True, "gnomad_max_af": 0.0, "allele_status": "ambiguous"},
        {"patient": "P3", "id": "37:17:3:G:A", "gene": "BRCA1", "consequence": "missense_variant", "hgvsp": "p.Ala11Val",
         "hgvsc": "c.32C>T", "tier": "VUS_PRI", "qc_pass": True, "gnomad_max_af": 1e-4, "allele_status": "biallelic"},
    ])
    kept = a16b.filter_qualifying_vus_carriers(carriers, panel, {"P1", "P2", "P3"})
    assert kept["patient"].tolist() == ["P3"]


def test_a17b_oof_mave_points_does_not_pool_uncalibrated_assay_with_sge_of_same_gene():
    rng = np.random.default_rng(7)
    rows = []
    # Calibrated SGE assay on PALB2 (30 P/LP at high z, 120 B/LB at low z)
    for i in range(30):
        rows.append({"gene": "PALB2", "mave_urn": "urn:sge", "mave_key_type": "nt",
                     "nt_key": f"c.{100+i}A>G", "pro_key": f"Arg{i}Gln",
                     "stars": 2, "cv": "P", "mave_damage_z": float(rng.normal(3.5, 0.3)), "mave_pts": 4})
    for i in range(120):
        rows.append({"gene": "PALB2", "mave_urn": "urn:sge", "mave_key_type": "nt",
                     "nt_key": f"c.{500+i}A>G", "pro_key": f"Ala{i}Ala",
                     "stars": 2, "cv": "B", "mave_damage_z": float(rng.normal(-0.4, 0.4)), "mave_pts": -4})
    # Uncalibrated supplement DMS on the SAME gene PALB2 (only 3 P and 5 B controls < 10 B minimum; noisy benign tail at z=2.5)
    for i, z in enumerate([2.2, 0.1, -0.3]):
        rows.append({"gene": "PALB2", "mave_urn": "urn:dms_uncal", "mave_key_type": "pro",
                     "nt_key": f"c.{900+i}C>T", "pro_key": f"Leu{i}Pro",
                     "stars": 2, "cv": "P", "mave_damage_z": z, "mave_pts": 0})
    for i, z in enumerate([2.6, 2.4, -0.2, 0.0, -0.5]):
        rows.append({"gene": "PALB2", "mave_urn": "urn:dms_uncal", "mave_key_type": "pro",
                     "nt_key": f"c.{950+i}C>T", "pro_key": f"Val{i}Ile",
                     "stars": 2, "cv": "B", "mave_damage_z": z, "mave_pts": 0})
    df = pd.DataFrame(rows)
    oof = a17b.compute_oof_mave_points(df, seed=20261202)
    # Uncalibrated DMS variants must receive 0 OOF points (never borrow SGE benign controls!)
    assert (oof[df["mave_urn"].to_numpy() == "urn:dms_uncal"] == 0).all()
    # Calibrated SGE P/LP variants still receive positive OOF PS3 points
    assert (oof[(df["mave_urn"].to_numpy() == "urn:sge") & (df["cv"].to_numpy() == "P")] > 0).sum() >= 25


def test_a17b_oof_mave_points_groups_protein_dms_folds_by_pro_key():
    # Build a protein-keyed DMS dataset where one outlier amino-acid substitution has 10 synonymous/multi-codon rows;
    # grouping by pro_key ensures all codons of that amino-acid substitution land in the SAME validation fold.
    folds = a17b.assign_stratified_group_folds(
        groups=np.array(["AA_HOT"] * 10 + [f"AA_P{i}" for i in range(10)] + [f"AA_B{i}" for i in range(25)]),
        labels=np.array([True] * 20 + [False] * 25),
        n_splits=5,
        rng=np.random.default_rng(123),
    )
    assert len(set(folds[:10])) == 1  # all 10 nucleotide rows of AA_HOT stay in one fold


def test_a17b_oof_mave_points_gates_chance_level_missense_and_prevents_multicodon_leakage():
    rows = []
    # CHEK2-like assay: 15 nonsense P/LP at z=3.5, 40 synonymous B/LB at z=-0.5, plus 10 missense P/LP and 15 missense B/LB both at z=2.8 (chance AUC=0.50)
    for i in range(15):
        rows.append({"gene": "CHEK2", "mave_urn": "urn:chek2", "mave_key_type": "nt", "nt_key": f"c.{10+i}C>T",
                     "pro_key": f"p.Arg{10+i}Ter", "stars": 2, "cv": "P", "missense": False, "mave_damage_z": 3.5, "mave_pts": 4})
    for i in range(40):
        rows.append({"gene": "CHEK2", "mave_urn": "urn:chek2", "mave_key_type": "nt", "nt_key": f"c.{100+i}G>A",
                     "pro_key": f"p.Ala{100+i}Ala", "stars": 2, "cv": "B", "missense": False, "mave_damage_z": -0.5, "mave_pts": -2})
    for i in range(10):
        rows.append({"gene": "CHEK2", "mave_urn": "urn:chek2", "mave_key_type": "nt", "nt_key": f"c.{300+i}A>G",
                     "pro_key": f"p.Ile{300+i}Thr", "stars": 2, "cv": "P", "missense": True, "mave_damage_z": 2.8, "mave_pts": 0})
    for i in range(15):
        rows.append({"gene": "CHEK2", "mave_urn": "urn:chek2", "mave_key_type": "nt", "nt_key": f"c.{400+i}A>G",
                     "pro_key": f"p.Val{400+i}Ala", "stars": 2, "cv": "B", "missense": True, "mave_damage_z": 2.8, "mave_pts": 0})
    # Also add a pro-keyed DMS assay where 6 multi-codon rows of one benign substitution p.Pro99Ser sit at z=2.6 while 15 P sit at z=2.2 and 30 B sit at z=-0.5:
    # grouping by pro_key holds out all 6 codons of p.Pro99Ser together (training 95th-pct B = -0.5 -> thr_abn = 1.5 -> OOF reveals p.Pro99Ser FP and scores P at z=2.2),
    # whereas splitting by nt_key leaks 4-5 codons of p.Pro99Ser into every training fold and inflates thr_abn to 2.6!
    for c in range(6):
        rows.append({"gene": "TP53", "mave_urn": "urn:dms_pro", "mave_key_type": "pro", "nt_key": f"c.{500+c}C>T",
                     "pro_key": "p.Pro99Ser", "stars": 2, "cv": "B", "missense": True, "mave_damage_z": 2.6, "mave_pts": 4})
    for i in range(15):
        rows.append({"gene": "TP53", "mave_urn": "urn:dms_pro", "mave_key_type": "pro", "nt_key": f"c.{600+i}G>A",
                     "pro_key": f"p.Gly{200+i}Asp", "stars": 2, "cv": "P", "missense": True, "mave_damage_z": 3.5, "mave_pts": 4})
    for i in range(30):
        rows.append({"gene": "TP53", "mave_urn": "urn:dms_pro", "mave_key_type": "pro", "nt_key": f"c.{800+i}C>T",
                     "pro_key": f"p.Leu{10+i}Val", "stars": 2, "cv": "B", "missense": True, "mave_damage_z": -0.5, "mave_pts": -4})
    # Borderline assay with 5 P and 12 B (<13 distinct B groups -> 2 of 5 training folds hold 9 < 10 B while 3 hold 10 B): must uniformly get 0 OOF points
    for i in range(5):
        rows.append({"gene": "BAP1", "mave_urn": "urn:small_fold", "mave_key_type": "nt", "nt_key": f"c.{900+i}A>G",
                     "pro_key": f"p.Tyr{10+i}Cys", "stars": 2, "cv": "P", "missense": True, "mave_damage_z": 3.2, "mave_pts": 4})
    for i in range(12):
        rows.append({"gene": "BAP1", "mave_urn": "urn:small_fold", "mave_key_type": "nt", "nt_key": f"c.{950+i}A>G",
                     "pro_key": f"p.Ser{30+i}Asn", "stars": 2, "cv": "B", "missense": True, "mave_damage_z": -0.6, "mave_pts": -2})

    df = pd.DataFrame(rows)
    oof = a17b.compute_oof_mave_points(df, seed=20261202)
    chek2_mis = (df["mave_urn"] == "urn:chek2") & df["missense"]
    chek2_non = (df["mave_urn"] == "urn:chek2") & (~df["missense"]) & (df["cv"] == "P")
    assert (oof[chek2_mis.to_numpy()] == 0).all()
    assert (oof[chek2_non.to_numpy()] > 0).all()
    tp53_p = ((df["mave_urn"] == "urn:dms_pro") & (df["cv"] == "P")).to_numpy()
    assert (oof[tp53_p] >= 2).all()
    assert (oof[(df["pro_key"] == "p.Pro99Ser").to_numpy()] == 4).all()
    assert (oof[(df["mave_urn"] == "urn:small_fold").to_numpy()] == 0).all()


def test_a20b_expected_gene_carriers_handles_x_linked_sex_and_missing_genes():
    aaf = pd.DataFrame({"nfe": [0.002], "afr": [0.004], "all": [0.002]}, index=["GPC3"])
    # 500 male NFE + 500 female NFE
    s_sub = pd.DataFrame({
        "gnomad_group": ["nfe"] * 1000,
        "gender": ["MALE"] * 500 + ["FEMALE"] * 500,
    })
    exp_xl = a20b.expected_gene_carriers("GPC3", "XL", aaf, s_sub)
    p_dip = 0.002
    p_male = 1.0 - np.sqrt(1.0 - p_dip)
    want_xl = 500 * p_male + 500 * p_dip
    assert exp_xl == pytest.approx(want_xl, rel=1e-12)
    assert exp_xl < 1000 * p_dip  # hemizygous males have ~half the diploid probability

    # Missing gene (0 gnomAD P/LP variants, e.g. TERF2IP) returns 0.0 rather than NaN
    exp_zero = a20b.expected_gene_carriers("TERF2IP", "AD", aaf, s_sub)
    assert exp_zero == 0.0


def test_a18_format_variant_labels_omits_spurious_stop_asterisk_on_multiallelic_sites():
    hc, hp, hp1 = a18.format_variant_labels("ENST1:c.1852T>C", "ENSP1:p.Cys618Arg", is_multi=True, alt_tag="multiallelic site (2 P/LP alleles)")
    assert hc == "c.1852T>C [multi-allelic]"
    assert hp == "p.Cys618Arg [multi-allelic]"
    assert hp1 == "p.C618R"  # NOT p.C618R*

    _, _, hp1_splice = a18.format_variant_labels("ENST1:c.444+1G>A", "", is_multi=True, alt_tag="multiallelic site")
    assert hp1_splice == "p.?"  # NOT p.?*

    # Genuine nonsense stop_gained keeps its trailing Ter '*'
    _, _, hp1_stop = a18.format_variant_labels("ENST1:c.628C>T", "ENSP1:p.Arg210Ter", is_multi=True, alt_tag="multiallelic site")
    assert hp1_stop == "p.R210*"


def test_a21_compute_atlas_deduplicates_overlapping_segments_per_patient():
    loci = pd.DataFrame([{"gene": "SYN1", "chrom37": "17", "start37": 41200000, "end37": 41280000, "mid37": 41240000,
                          "chrom38": "17", "start38": 43000000, "end38": 43080000}])
    samples = pd.DataFrame([{"patient": f"P{i:02d}", "cancer": "CA1", "abs_wgd": 0} for i in range(20)]).set_index("patient")
    seg_rows = []
    # Patients P00, P01, P02 each have a broad neutral segment AND a shorter focal LOH deletion segment covering mid37
    for i in range(3):
        seg_rows.append({"patient": f"P{i:02d}", "chrom": "17", "start": 40000000, "end": 43000000,
                         "is_loh": False, "loh_type": "none", "total_cn": 2.0})
        seg_rows.append({"patient": f"P{i:02d}", "chrom": "17", "start": 41220000, "end": 41260000,
                         "is_loh": True, "loh_type": "deletion", "total_cn": 1.0})
    for i in range(3, 20):
        seg_rows.append({"patient": f"P{i:02d}", "chrom": "17", "start": 40000000, "end": 43000000,
                         "is_loh": False, "loh_type": "none", "total_cn": 2.0})
    seg = pd.DataFrame(seg_rows)
    pts = a21.load_bin_points()
    out = a21.compute_atlas(loci, seg, samples, pts, by_wgd=False)
    out_wgd = a21.compute_atlas(loci, seg, samples, pts, by_wgd=True)
    ref = seg_lib.locus_states_for_patients(seg, "17", 41240000, samples.index)

    assert int(out["n_tumors"].iloc[0]) == 20
    assert float(out["any_loh_rate"].iloc[0]) == pytest.approx(float(ref["is_loh"].mean()), abs=1e-4)
    assert int(out_wgd.loc[out_wgd["wgd_stratum"] == "all", "n_tumors"].iloc[0]) == 20


def test_a12_recessive_biallelic_excludes_ambiguous_and_same_site_multiallelic_duplicates():
    samples = pd.DataFrame({"cancer": ["BRCA"] * 100, "ancestry": ["EUR"] * 100}, index=[f"P{i:03d}" for i in range(100)])
    panel = pd.DataFrame({"moi_class": ["AR"], "mechanism": ["LoF"]}, index=["MUTYH"])
    carriers = pd.DataFrame([
        # P000: two un-remapped ALT rows at the SAME multi-allelic site 37:1:45797228:C -> NOT compound het!
        {"patient": "P000", "id": "37:1:45797228:C:T", "pos37": 45797228, "gene": "MUTYH", "tier": "P/LP",
         "qc_pass": True, "gnomad_max_af": 1e-4, "zygosity": "het", "allele_status": "multiallelic_consistent", "consequence": "stop_gained", "hgvsp": "p.Arg10Ter"},
        {"patient": "P000", "id": "37:1:45797228:C:A", "pos37": 45797228, "gene": "MUTYH", "tier": "P/LP",
         "qc_pass": True, "gnomad_max_af": 1e-4, "zygosity": "het", "allele_status": "multiallelic_consistent", "consequence": "stop_gained", "hgvsp": "p.Arg10Ter"},
        # P001: ambiguous multi-allelic call -> excluded
        {"patient": "P001", "id": "37:1:45798000:G:A", "pos37": 45798000, "gene": "MUTYH", "tier": "P/LP",
         "qc_pass": True, "gnomad_max_af": 1e-4, "zygosity": "hom", "allele_status": "ambiguous", "consequence": "stop_gained", "hgvsp": "p.Gln20Ter"},
        # P002: true compound het at two distinct sites -> biallelic (contributes 2 mutant chromosomes)
        {"patient": "P002", "id": "37:1:45797228:C:T", "pos37": 45797228, "gene": "MUTYH", "tier": "P/LP",
         "qc_pass": True, "gnomad_max_af": 1e-4, "zygosity": "het", "allele_status": "biallelic", "consequence": "stop_gained", "hgvsp": "p.Arg10Ter"},
        {"patient": "P002", "id": "37:1:45799100:G:A", "pos37": 45799100, "gene": "MUTYH", "tier": "P/LP",
         "qc_pass": True, "gnomad_max_af": 1e-4, "zygosity": "het", "allele_status": "biallelic", "consequence": "missense_variant", "hgvsp": "p.Gly396Asp"},
    ])
    summary_df, cases_df = a12.summarize_recessive_biallelic(carriers, samples, panel)
    row = summary_df.set_index("gene").loc["MUTYH"]
    assert int(row["carriers"]) == 2  # P000 (het) and P002 (compound het); P001 excluded
    assert int(row["biallelic_cases"]) == 1 and cases_df["patient"].tolist() == ["P002"]
    # Total mutant alleles = 1 (P000) + 2 (P002) = 3 across 200 chromosomes -> h = 3 / 200
    assert float(row["expected_by_chance"]) == pytest.approx(100 * (3.0 / 200.0) ** 2, rel=1e-12)
