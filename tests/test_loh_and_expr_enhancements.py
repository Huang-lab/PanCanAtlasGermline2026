"""Unit tests for the gene- and variant-level LOH (A4c) and expression/RPPA (A5b) methods."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))

import A4c_loh_gene_variant as a4c  # noqa: E402
import A5b_expr_gene_variant as a5b  # noqa: E402
import common  # noqa: E402
import seg_lib  # noqa: E402
from stats_lib import rank_int  # noqa: E402


def test_rank_int_bounds_outliers_and_preserves_nans():
    # Single +100 outlier should not dominate rank-INT the way it dominates raw z-score
    x = np.r_[np.linspace(-1.0, 1.0, 99), 100.0, np.nan]
    z = (x[:-1] - np.mean(x[:-1])) / np.std(x[:-1])
    ri = rank_int(x, min_n=10)
    assert np.isnan(ri[-1])
    assert z[-1] > 9.0
    assert ri[-2] < 3.0  # bounded by Phi^-1(99.5/100) ~ 2.58
    assert abs(np.nanmean(ri)) < 1e-12
    # Below min_n -> all NaN
    assert np.isnan(rank_int(np.array([1.0, 2.0, 3.0]), min_n=10)).all()


def test_classify_nmd_ptc_matches_known_escape_and_nmd_alleles():
    rules = common.load_nmd_rules()
    assert len(rules) >= 180
    # BRCA1 c.68_69del p.E23Vfs*17 -> PTC at aa 39 (117 bp <= 150 bp) -> start_proximal_escape
    assert common.classify_nmd_ptc("ENST00000357654", "frameshift_variant", "p.Glu23ValfsTer17", "c.68_69del", rules) == "start_proximal_escape"
    # BRCA1 c.5266dup p.Q1756Pfs*74 -> PTC at aa 1829 (5487 bp >= last_junction - 50) -> terminal_50nt_escape
    assert common.classify_nmd_ptc("ENST00000357654", "frameshift_variant", "p.Gln1756ProfsTer74", "c.5266dup", rules) == "terminal_50nt_escape"
    # BRCA1 c.2457del p.D821Ifs*25 -> internal exon 11 -> canonical_NMD
    assert common.classify_nmd_ptc("ENST00000357654", "frameshift_variant", "p.Asp821IlefsTer25", "c.2457del", rules) == "canonical_NMD"
    # NTHL1 p.Q82* (canonical NMD) vs p.Q279* (last exon escape)
    nthl1_tx = rules[rules["gene"] == "NTHL1"].index[0]
    assert common.classify_nmd_ptc(nthl1_tx, "stop_gained", "p.Gln82Ter", "c.244C>T", rules) == "canonical_NMD"
    assert common.classify_nmd_ptc(nthl1_tx, "stop_gained", "p.Gln279Ter", "c.835C>T", rules) == "terminal_50nt_escape"
    # FANCF single-exon gene -> single_exon_escape
    fancf_tx = rules[rules["gene"] == "FANCF"].index[0]
    assert common.classify_nmd_ptc(fancf_tx, "frameshift_variant", "p.Leu162AspfsTer103", "c.484_485del", rules) == "single_exon_escape"
    # Canonical splice and missense
    assert common.classify_nmd_ptc("ENST00000357654", "splice_donor_variant", "", "c.444+1G>A", rules) == "canonical_splice_or_start"
    assert common.classify_nmd_ptc("ENST00000357654", "missense_variant", "p.Cys61Gly", "c.181T>G", rules) == "non_truncating"
    # 3' UTR intron awareness: CDKN2A p14ARF (ENST00000579755) and FAN1 (ENST00000362065) have a 3' UTR intron downstream of the stop codon,
    # so PTCs in the final CDS exon > 50 nt upstream of the last mRNA exon-exon junction remain canonical_NMD rather than terminal_50nt_escape.
    assert bool(rules.loc["ENST00000579755", "has_3utr_intron"])
    assert common.classify_nmd_ptc("ENST00000579755", "frameshift_variant", "p.Glu33GlyfsTer30", "c.97dup", rules) == "canonical_NMD"
    assert bool(rules.loc["ENST00000362065", "has_3utr_intron"])
    assert common.classify_nmd_ptc("ENST00000362065", "stop_gained", "p.Lys986Ter", "c.2956A>T", rules) == "canonical_NMD"
    # Complex delins stop-gained pattern
    assert common.classify_nmd_ptc("ENST00000233146", "stop_gained&inframe_insertion", "p.Thr495_Leu496insAsnGluTer", "c.1484_1485insTAATGA", rules) == "canonical_NMD"


def test_locus_states_for_patients_handles_overlaps_and_missing():
    seg = pd.DataFrame({
        "patient": ["P1", "P1", "P2"],
        "chrom": ["17", "17", "17"],
        "start": [1, 100, 1],
        "end": [5000, 300, 5000],
        "total_cn": [2.0, 4.0, 1.0],
        "is_loh": pd.Series([True, False, True], dtype="boolean"),
        "loh_type": ["copy_neutral", "none", "deletion"],
    })
    st = seg_lib.locus_states_for_patients(seg, "17", 200, ["P1", "P2", "P3"])
    assert st.loc["P1", "loh_type"] == "copy_neutral"  # prefers longest covering segment
    assert st.loc["P2", "loh_type"] == "deletion"
    assert pd.isna(st.loc["P3", "total_cn"])


def test_a4c_exact_empirical_biallelic_and_wgd_baseline():
    # Construct 20 non-carrier tumors + 1 carrier in C1 (10 WGD, 10 noWGD):
    # WGD tumors have 50% LOH (5/10), noWGD have 10% LOH (1/10); 2 tumors have somatic hits,
    # 1 of which overlaps with LOH -> exact biallelic = (6 + 2 - 1) / 20 = 7/20 = 0.35 (not 1 - 0.7*0.9 = 0.37)
    pats = [f"P{i}" for i in range(21)]
    samples = pd.DataFrame({
        "patient": pats,
        "cancer": ["C1"] * 21,
        "abs_wgd": [0] * 10 + [1] * 10 + [0],
        "mc3_sequenced": [True] * 21,
    })
    loh_flags = [True] + [False] * 9 + [True] * 5 + [False] * 5 + [True]  # P20 is the carrier (excluded!)
    seg = pd.DataFrame({
        "patient": pats,
        "chrom": ["1"] * 21,
        "start": [1] * 21,
        "end": [1000] * 21,
        "total_cn": [1.0 if f else 2.0 for f in loh_flags],
        "is_loh": pd.Series(loh_flags, dtype="boolean"),
        "loh_type": ["deletion" if f else "none" for f in loh_flags],
    })
    mc3 = pd.DataFrame({"patient": ["P0", "P1"], "Hugo_Symbol": ["G1", "G1"]})  # P0 overlaps LOH; P1 does not
    loci = pd.DataFrame({"gene": ["G1"], "chrom": ["1"], "pos": [500]})
    c_df, w_df = a4c._compute_locus_baselines(seg, mc3, samples, loci, plp_by_gene={"G1": {"P20"}}, min_wgd_stratum=10)
    assert abs(c_df.iloc[0]["base_loh_exact"] - 6 / 20) < 1e-12
    assert abs(c_df.iloc[0]["base_biallelic"] - 7 / 20) < 1e-12
    w_idx = w_df.set_index("wgd_bin")
    assert abs(w_idx.loc["noWGD", "base_loh_wgd"] - 0.1) < 1e-12
    assert abs(w_idx.loc["WGD", "base_loh_wgd"] - 0.5) < 1e-12


def test_a5b_cn_adjustment_and_rank_int_outlier_resistance():
    rng = np.random.default_rng(11)
    n = 300
    pts = [f"P{i}" for i in range(n)]
    idx = pd.Index(pts)
    cn = pd.Series(rng.normal(0, 1, n), index=idx)
    purity = pd.Series(rng.uniform(0.3, 0.9, n), index=idx)
    # 5 carriers have low CN (-2) and NO cis effect beyond CN
    car_pts = set(pts[:5])
    cn.iloc[:5] = -2.5
    y_raw = pd.Series(0.8 * cn + rng.normal(0, 0.5, n), index=idx)
    y_z = (y_raw - y_raw.mean()) / y_raw.std(ddof=0)
    y_int = pd.Series(rank_int(y_raw.to_numpy()), index=idx)
    fit = a5b._fit_carrier_models(y_int, y_z, car_pts, purity, cn_z=cn, min_carriers=3)
    assert fit is not None
    # Unadjusted shows strong spurious drop from CN deletion; CN-adjusted removes it
    assert fit["p_int"] < 0.01
    assert abs(fit["beta_cn_int"]) < 0.5 and fit["p_cn_int"] > 0.1

    # Single +15 SD outlier among 3 carriers: raw z p-value is tiny, rank-INT resists it
    y2 = pd.Series(rng.normal(0, 1, n), index=idx)
    y2.iloc[0] = 15.0
    y2.iloc[1] = -0.3
    y2.iloc[2] = 0.1
    y2_z = (y2 - y2.mean()) / y2.std(ddof=0)
    y2_int = pd.Series(rank_int(y2.to_numpy()), index=idx)
    fit2 = a5b._fit_carrier_models(y2_int, y2_z, set(pts[:3]), purity, min_carriers=3)
    assert fit2 is not None
    assert fit2["p_z_raw"] < 1e-4
    assert fit2["p_int"] > 0.1

    # Cancer fixed effects eliminate cross-cancer purity confounding when carriers cluster in a high-purity cancer
    ca = pd.Series(["LOW_PUR"] * 150 + ["HIGH_PUR"] * 150, index=idx)
    pur_conf = pd.Series(np.r_[rng.normal(0.35, 0.20, 150), rng.normal(0.80, 0.20, 150)], index=idx)
    # Within each cancer, y increases with purity AND is centered at 0 (within-cancer rank-INT); carriers in HIGH_PUR have TRUE beta = 0
    y_conf = pd.Series(0.0, index=idx)
    for grp in ("LOW_PUR", "HIGH_PUR"):
        m = ca == grp
        vals = 5.0 * (pur_conf[m] - pur_conf[m].mean()) + rng.normal(0, 0.2, int(m.sum()))
        y_conf.loc[m] = rank_int(vals.to_numpy())
    car_hp = set(pts[150:165])  # 15 carriers all in HIGH_PUR
    fit_no_fe = a5b._fit_carrier_models(y_conf, y_conf, car_hp, pur_conf, cancer=None, min_carriers=3)
    fit_fe = a5b._fit_carrier_models(y_conf, y_conf, car_hp, pur_conf, cancer=ca, min_carriers=3)
    assert fit_no_fe is not None and fit_fe is not None
    assert abs(fit_no_fe["beta_int"]) > 0.30 and fit_no_fe["p_int"] < 0.05  # biased without cancer FE
    assert abs(fit_fe["beta_int"]) < 0.15 and fit_fe["p_int"] > 0.1  # unbiased with cancer FE


def test_a4c_and_a5b_outputs_have_no_identifiers_and_enforce_min_carriers():
    import re

    res = ROOT / "results"
    barcode = re.compile(r"TCGA[-_][A-Z0-9]{2}[-_][A-Z0-9]{4}", re.IGNORECASE)
    for name in (
        "A4c_gene_second_hits_main.tsv",
        "A4c_gene_cancer_second_hits_main.tsv",
        "A4c_variant_second_hits_main.tsv",
        "A5b_gene_expression_main.tsv",
        "A5b_gene_cancer_expression_main.tsv",
        "A5b_variant_expression_main.tsv",
        "A5b_nmd_validation_main.tsv",
        "A5b_rppa_gene_main.tsv",
        "A5b_rppa_variant_main.tsv",
    ):
        p = res / name
        if not p.exists():
            continue
        text = p.read_text()
        assert not barcode.search(text), f"barcode leaked into {name}"
        df = pd.read_csv(p, sep="\t", keep_default_na=False)
        assert not ({"patient", "barcode", "sample_id"} & set(df.columns))
        if "variant" in name:
            count_col = "carriers_seg" if "carriers_seg" in df.columns else "carriers"
            assert (pd.to_numeric(df[count_col]) >= 3).all(), f"variant row with <3 carriers in {name}"
            # Multi-allelic missense/splice rows must never carry a fake stop-codon '*' suffix
            if "hgvsp_one_letter" in df.columns:
                bad_star = df["hgvsp_one_letter"].str.contains(r"^p\.\?\*$|^p\.[A-Z]\d+[A-Z]\*$", regex=True)
                assert not bad_star.any(), f"spurious '*' on non-stop hgvsp in {name}"
