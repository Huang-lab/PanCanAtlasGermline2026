"""Unit tests for the 2026 Phase 1-4 expansion modules (A4d, A6c, A6d, A16b, A17b, A10c, A13b, A21, portal)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
sys.path.insert(0, str(ROOT / "scripts"))

from A6c_mutational_signatures import _classify_indel, _sbs96_channel  # noqa: E402
from A17b_vcep_ai_benchmark import alphamissense_pp3_bp4_pts, parse_acmg_points  # noqa: E402
from A20b_subancestry_founders_chip import tier_group  # noqa: E402
from A21_exomewide_loh_atlas import load_bin_points, loh_prior_guidance  # noqa: E402
from common import load_panel  # noqa: E402
from stats_lib import lr_to_acmg_v4, oddspath_strength  # noqa: E402


def test_sbs96_channel_pyrimidine_normalization():
    # C>T in ACA context stays A[C>T]A
    assert _sbs96_channel("C", "T", "NNNNACANNNN") == "A[C>T]A"
    # Purine G>A in TGT context reverse-complements to A[C>T]A
    assert _sbs96_channel("G", "A", "NNNNTGTNNNN") == "A[C>T]A"
    # Mismatched reference returns None
    assert _sbs96_channel("C", "T", "NNNNATANNNN") is None


def test_indel_microhomology_and_homopolymer_classification():
    # Observed MC3 DEL with 5bp microhomology: ref=ATTTGGTGG, 3' flank=ATTTG -> del_mh_ge5
    assert _classify_indel("DEL", "ATTTGGTGG", "-", "AAAAGTATTTGGTGGATTTG") == "del_mh_ge5"
    # 1-bp deletion in a 6-bp poly-A homopolymer -> del_1bp_hp (MSI)
    assert _classify_indel("DEL", "A", "-", "CCAAAAAGTCGA") == "del_1bp_hp"
    # 1-bp insertion in a 6-bp poly-T homopolymer -> ins_1bp_hp (MSI)
    assert _classify_indel("INS", "-", "T", "CGTTTTTTTTA") == "ins_1bp_hp"
    # Short non-homopolymer deletion -> other_indel
    assert _classify_indel("DEL", "A", "-", "CGTACGATCGA") == "other_indel"


def test_alphamissense_bergquist_pejaver_2025_thresholds():
    assert alphamissense_pp3_bp4_pts(0.995) == 4
    assert alphamissense_pp3_bp4_pts(0.980) == 2
    assert alphamissense_pp3_bp4_pts(0.850) == 1
    assert alphamissense_pp3_bp4_pts(0.500) == 0
    assert alphamissense_pp3_bp4_pts(0.250) == -1
    assert alphamissense_pp3_bp4_pts(0.100) == -2
    assert alphamissense_pp3_bp4_pts(float("nan")) == 0


def test_acmg_svc_v4_point_parsing():
    assert parse_acmg_points("PVS1&PM2_Supporting") == 9
    assert parse_acmg_points("PVS1&PM2_Supporting&PP3_Strong", drop_codes={"PP3"}) == 9
    assert parse_acmg_points("BA1&BP4_Moderate") == -10
    assert parse_acmg_points("") == 0


def test_mave_oddspath_and_acmg_v4_lr_mapping():
    assert oddspath_strength(400.0) == ("PS3_Strong", 4)
    assert oddspath_strength(25.0) == ("PS3_Strong", 4)
    assert oddspath_strength(5.0) == ("PS3_Moderate", 2)
    assert oddspath_strength(2.5) == ("PS3_Supporting", 1)
    assert oddspath_strength(0.02) == ("BS3_Strong", -4)
    assert lr_to_acmg_v4(6.8, 4.9, 9.5) == ("Moderate_P (+2 pts)", 2)
    assert lr_to_acmg_v4(3.1, 1.3, 5.6) == ("Supporting_P (+1 pt)", 1)
    assert lr_to_acmg_v4(1.6, 1.4, 1.8) == ("Neutral (0 pts)", 0)
    assert lr_to_acmg_v4(0.37, 0.20, 0.65) == ("Supporting_B (-1 pt)", -1)


def test_exome_loh_prior_guidance():
    points = {"<10%": (1, 1), "10-20%": (1, 1), "20-40%": (0, 1), "40-60%": (0, 1), ">60%": (0, 0)}
    assert loh_prior_guidance(0.05, points) == ("<10%", 1, 1)
    assert loh_prior_guidance(0.15, points) == ("10-20%", 1, 1)
    assert loh_prior_guidance(0.35, points) == ("20-40%", 0, 1)
    assert loh_prior_guidance(0.55, points) == ("40-60%", 0, 1)
    assert loh_prior_guidance(0.75, points) == (">60%", 0, 0)
    assert loh_prior_guidance(0.10, points)[0] == "10-20%"  # an edge belongs to the stratum above it, as in A13b (right=False)
    assert loh_prior_guidance(1.0, points)[0] == ">60%"
    assert loh_prior_guidance(float("nan"), points) == ("unknown", 0, 0)


def test_exome_loh_points_follow_the_msk_likelihood_ratios():
    # The Loss_of_WT stratum <10% has LR 4.59 with CI 1.99-9.34: Moderate needs the interval to clear 2.08, so it is Supporting
    assert lr_to_acmg_v4(4.587, 1.988, 9.342)[1] == 1
    table = pd.read_csv(ROOT / "results/A13b_msk_baseline_stratified_lr.tsv", sep="\t")
    assert load_bin_points(table) == {"<10%": (1, 1), "10-20%": (1, 1), "20-40%": (0, 1), "40-60%": (0, 1), ">60%": (0, 0)}
    # a stratum missing from the table is an error, not a silent zero
    with pytest.raises(ValueError):
        load_bin_points(table[table["stratum"] != "bg LOH 20-40%"])


def test_tier2_group_of_an_entry_follows_the_panel():
    """The group labels of A20b come from the panel: POT1 is in the primary set and must not be labelled as outside it."""
    panel = load_panel().set_index("gene")

    def group(kind, gene):
        return tier_group(kind, bool(panel.at[gene, "primary"]), panel.at[gene, "moi_class"])

    assert group("founder", "CHEK2") == "Tier2B_founder_gt0.5pct"
    assert group("founder", "BRCA2") == "Tier2B_founder_gt0.5pct"
    assert group("gene", "POT1") == "Primary_set_gene"
    assert group("allele", "HOXB13") == "Tier2A_nonGCEP_gene"
    assert group("allele", "MITF") == "Tier2A_nonGCEP_gene"
    assert group("gene", "GPC3") == "Tier2A_X_linked"


def test_expansion_result_files_and_portal_integrity():
    import gzip

    expected_results = [
        "results/A4d_summary_main.json",
        "results/A6c_summary_main.json",
        "results/A6d_summary_main.json",
        "results/A20b_summary.json",
        "results/A16b_summary.json",
        "results/A17b_summary.json",
        "results/A5c_summary.json",
        "results/A5d_summary_main.json",
        "results/A10c_summary_main.json",
        "results/A13b_summary.json",
        "results/A21_summary.json",
        "results/catalog/germline_variant_atlas_2026_enriched.tsv",
        "results/catalog/tcga_exomewide_loh_background_atlas_2026.tsv.gz",
        "results/catalog/tcga_panel_loh_wgd_lookup_2026.tsv",
        "portal/data/atlas_bundle.json",
        "portal/data/exome_loh_atlas.json.gz",
        "portal/index.html",
        "portal/styles.css",
        "portal/app.js",
        "portal/favicon.svg",
        "vercel.json",
        ".vercelignore",
    ]
    for rel in expected_results:
        p = ROOT / rel
        assert p.exists() and p.stat().st_size > 100, f"missing or empty {rel}"
    bundle = json.loads((ROOT / "portal/data/atlas_bundle.json").read_text())
    assert len(bundle["genes"]) == 186
    assert len(bundle["variants"]) >= 2500
    assert bundle["meta"]["exome_loh_atlas"]["exome_genes_covered"] >= 17000
    assert bundle["meta"]["kpis"]["oot_missense_mh_lr"] >= 4.33
    # Verify no TCGA patient barcode leaked into either portal bundle
    raw = (ROOT / "portal/data/atlas_bundle.json").read_text()
    assert "TCGA-" not in raw
    ex_raw = gzip.decompress((ROOT / "portal/data/exome_loh_atlas.json.gz").read_bytes()).decode("utf-8")
    assert "TCGA-" not in ex_raw
    ex_bundle = json.loads(ex_raw)
    assert len(ex_bundle["genes"]) >= 17000
    # Verify ninth-review gnomAD population-reference terminology in portal HTML
    html = (ROOT / "portal/index.html").read_text()
    assert "gnomAD v4.1 controls" not in html
    # Verify Vercel config targets portal output directory
    vcfg = json.loads((ROOT / "vercel.json").read_text())
    assert vcfg.get("outputDirectory") == "portal"


def test_review8_statistical_guarantees_and_figures():
    """Guard all Eighth-Review statistical/methodological fixes and 7.2-inch Figures 1-9 / S1-S9."""
    import pandas as pd

    R = ROOT / "results"
    # 1. A16b PS3/BS3 capped at ClinGen SVI Strong (+/-4 pts)
    op = pd.read_csv(R / "A16b_mave_assay_oddspath.tsv", sep="\t")
    assert op["ps3_points"].max() <= 4 and op["bs3_points"].min() >= -4

    # 2. A17b strict 5-fold OOF MAVE recall >4x generic v2 with 0 benign FPs in 16 MAVE genes
    b17 = pd.read_csv(R / "A17b_engine_comparison_clinvar.tsv", sep="\t")
    m_all = b17[(b17["reference"] == "ClinVar >=2*") & (b17["consequence"] == "missense")].set_index("track")
    m_16 = b17[(b17["reference"] == "ClinVar >=2*") & (b17["consequence"] == "missense_in_16_mave_genes")].set_index("track")
    assert m_all.at["T4_VCEP_AlphaMissense_MAVE", "sensitivity"] >= 4.0 * m_all.at["T1_fastVEP_generic_v2", "sensitivity"]
    assert int(m_16.at["T4_VCEP_AlphaMissense_MAVE", "fp_blb"]) == 0

    # 3. A10c strict within-gene Mantel-Haenszel LRs >= Moderate (4.33) at >=+2 calibrated tumor points
    v10c = pd.read_csv(R / "A10c_bayesian_model_validation_main.tsv", sep="\t").set_index("benchmark")
    for bm in (
        "In-sample: All LoF P/LP vs Benign-like",
        "In-sample: Missense-only P/LP vs Benign-like",
        "In-sample: Singleton Missense P/LP vs Benign-like",
        "Out-of-time ClinVar 2018->2026: Missense only",
        "16-gene MaveDB SGE: Missense only (abnormal vs normal)",
    ):
        assert v10c.at[bm, "mh_gene_lr_ge2pts"] >= 4.33
        assert v10c.at[bm, "mh2_lo"] >= 2.08

    # 4. A13b exact Gene x Cancer MH pooling and MSK MMR MSI-H Fisher test
    mlr = pd.read_csv(R / "A13b_msk_baseline_stratified_lr.tsv", sep="\t").set_index(["metric", "stratum"])
    assert mlr.at[("Any LOH (matches TCGA segment-level LOH)", "MH Stratified (exact Gene x Cancer)"), "lr"] < 2.08
    assert mlr.at[("Allele-specific Loss_of_WT (mutant retained!)", "MH Stratified (exact Gene x Cancer)"), "lr"] > 2.08
    assert mlr.at[("Allele-specific Loss_of_Mut (WT retained -> benign signal!)", "MH Stratified (exact Gene x Cancer)"), "lr"] < 0.70
    assert mlr.at[("Allele-specific Loss_of_WT (mutant retained!)", "bg LOH >60%"), "lr"] < 2.08
    msi = pd.read_csv(R / "A13b_msk_age_and_msi_replication.tsv", sep="\t").set_index(["domain", "group"])
    assert float(msi.at[("MMR_MSI_replication", "MMR Biallelic"), "p"]) < 1e-10

    # 5. A5c CN+purity+geneFE+variant-clustered contrast & 1-obs/variant Welch test
    st5c = pd.read_csv(R / "A5c_structural_protein_stability.tsv", sep="\t").set_index(["variant_set", "burial_class"])
    con = st5c.loc[("High-AlphaMissense (>=0.792) missense", "CONTRAST_core_minus_surface_idr_CN_geneFE_clustered")]
    assert con["mean_rppa_z"] < -0.5 and con["p_vs_zero"] < 0.01 and con["p_variant_level"] < 0.005

    # 6. A5d CPTAC small-sample t-test + MWU + amplified-8q21 NBN proof
    ms5d = pd.read_csv(R / "A5d_cptac_ms_cis_main.tsv", sep="\t").set_index(["scope", "gene"])
    assert ms5d.at[("gene", "NBN"), "fdr"] < 0.05 and ms5d.at[("gene", "NBN"), "carrier_min_total_cn"] >= 3.0
    assert ms5d.at[("gene", "BRCA1"), "fdr"] > 0.05

    # 7. A6c non-parametric MWU + permutation FDR for BER unmasking
    rec6c = pd.read_csv(R / "A6c_recessive_mechanism_signatures_main.tsv", sep="\t").set_index(["test", "signature"])
    assert rec6c.at[("MUTYH with 1p34 LOH", "mutyh_ca_frac"), "fdr_mwu"] < 0.01
    assert rec6c.at[("MUTYH with 1p34 LOH", "SBS36_frac"), "fdr_mwu"] < 0.05
    assert rec6c.at[("MBD4 with 3q21 LOH", "cpg_ct_frac"), "fdr_mwu"] < 0.05
    assert rec6c.at[("MUTYH without LOH", "SBS36_frac"), "p_mwu"] > 0.30

    # 8. A6d Firth TMB-adjusted epistasis (no NaN on zero-cell BRCA1-PIK3CA) & direct survival contrast
    ep6d = pd.read_csv(R / "A6d_somatic_epistasis_main.tsv", sep="\t")
    b1_pik = ep6d[(ep6d["germline_gene"] == "BRCA1") & (ep6d["somatic_driver"] == "PIK3CA")].iloc[0]
    assert b1_pik["or_tmb_adj"] < 0.1 and b1_pik["fdr_tmb_adj"] < 0.01
    # the restricted fit of the Firth likelihood-ratio test keeps the penalty of the full design (tenth review): two pairs pass, three more sit at FDR 0.057 to 0.066
    assert int((ep6d["fdr_tmb_adj"] < 0.05).sum()) == 2
    assert int((ep6d["fdr_tmb_adj"] < 0.10).sum()) == 5
    sv6d = pd.read_csv(R / "A6d_biallelic_survival_main.tsv", sep="\t")
    assert "HR_strong biallelic vs monoallelic (direct)" in set(sv6d["group"])
    assert sv6d["fdr"].min() > 0.10

    # 9. A20b cancer-stratified CMH CHIP audit
    ch = pd.read_csv(R / "A20b_chip_mosaicism.tsv", sep="\t").set_index(["gene_group", "vaf_stratum"])
    c_low = ch.loc[("Canonical CHIP (DNMT3A, TET2, ASXL1, JAK2, PPM1D)", "low_VAF_0.10_0.30")]
    assert c_low["blood_vs_tissue_cmh_or"] > 3.0 and c_low["p_blood_cmh"] < 0.005 and c_low["age_diff_cancer_adj_years"] > 8.0

    # 10. All 9 main figures and 9 supplemental figures exist in PNG and PDF (submission/ is not part of the public source archive of the data release)
    fdir = ROOT / "submission/figures"
    if (ROOT / "submission").exists():
        for name in [f"Figure{i}" for i in range(1, 10)] + [f"FigureS{i}" for i in range(1, 10)]:
            assert (fdir / f"{name}.png").exists(), f"missing {name}.png"
            assert (fdir / f"{name}.pdf").exists(), f"missing {name}.pdf"
