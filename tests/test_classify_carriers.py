"""Stage 5 carrier QC, multi-allelic resolution, and A10 variant-table privacy redaction."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent


def _load(rel: str, name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


s08 = _load("scripts/08_classify_carriers.py", "classify_carriers")
a10 = _load("analysis/A10_vus_nomination.py", "a10_nom")


def test_het_vaf_ok_is_monotonic_across_depth_and_rescues_high_vaf_hets():
    # RET p.Cys618Ser (45/66 = 0.682) and BRCA2 c.1813dup (16/22 = 0.727, p_bin = 0.052) must both pass;
    # extreme skew 9/10 (0.90) and low VAF 5/25 (0.20) must fail.
    alt = np.array([45, 16, 9, 5])
    dp = np.array([66, 22, 10, 25])
    vaf = pd.Series(alt / dp)
    n_reads = pd.Series(dp)
    p_bin = s08.binom_two_sided(alt, dp)
    ok = s08.compute_het_vaf_ok(vaf, n_reads, p_bin)
    assert ok.tolist() == [True, True, False, False]


def test_multiallelic_sites_does_not_overwrite_sibling_records_or_collide_biallelic(tmp_path):
    # Create all 24 chrom stage-1 site files (required by multiallelic_sites safety check)
    for chrom in [str(i) for i in range(1, 23)] + ["X", "Y"]:
        (tmp_path / f"{chrom}.tsv").write_text("")
    # Three records at (1, 100, A): biallelic A->C, multiallelic A->G,T, and second multiallelic A->G,CG
    (tmp_path / "1.tsv").write_text("1\t100\tA\tC\t1\n1\t100\tA\tG,T\t2\n1\t100\tA\tG,CG\t2\n")
    mp = s08.multiallelic_sites({"37:1:100:A"}, sites_dir=tmp_path)
    assert ("37:1:100:A", "C") not in mp  # biallelic record must not collide with multiallelic record
    assert mp[("37:1:100:A", "G")] == {"G", "T", "CG"}  # unioned, not overwritten
    assert mp[("37:1:100:A", "T")] == {"G", "T"}


def test_classify_allele_status_checks_mechanism_and_rarity_not_just_tier():
    # Two sibling alleles at the same site both have tier P/LP, but one is off-mechanism:
    # the site must be marked ambiguous rather than multiallelic_consistent.
    mp = {("37:1:100:A", "G"): {"G", "T"}, ("37:1:100:A", "T"): {"G", "T"},
          ("37:2:200:C", "A"): {"A", "G"}, ("37:2:200:C", "G"): {"A", "G"}}
    cand = pd.DataFrame({
        "id": ["37:1:100:A:G", "37:1:100:A:T", "37:2:200:C:A", "37:2:200:C:G"],
        "gene": ["RET", "RET", "BRCA1", "BRCA1"],
        "consequence": ["missense_variant", "stop_gained", "stop_gained", "frameshift_variant"],
        "hgvsp": ["p.Cys618Arg", "p.Cys618Ter", "p.Arg100Ter", "p.Arg100fs"],
        "tier": ["P/LP", "P/LP", "P/LP", "P/LP"],
        "gnomad_max_af": [0.0001, 0.0001, 0.0001, 0.0002],
    })
    status = s08.classify_allele_status(cand["id"], mp, cand)
    out = dict(zip(cand["id"], status))
    assert out["37:1:100:A:G"] == "ambiguous"  # sibling RET stop_gained is off-mechanism
    assert out["37:2:200:C:A"] == "multiallelic_consistent"  # both BRCA1 LoF, rare, P/LP


def test_a10_sanitize_variant_table_bins_counts_and_suppresses_low_carrier_flags():
    df = pd.DataFrame({
        "id": ["v1", "v2", "v3"],
        "gene": ["BRCA1", "BRCA2", "ATM"],
        "carriers": [1, 3, 6],
        "p_freq": [0.5, 0.002, 1e-5],
        "E_freq": [False, True, True],
        "E_loh": [True, True, False],
        "n_evidence": [1, 2, 3],
    })
    s = a10.sanitize_variant_table(df)
    # sorted by gene and variant, not by the evidence or the carrier count the table was built in
    assert s["id"].tolist() == ["v3", "v1", "v2"]
    s = s.set_index("id")
    assert "carriers" not in s.columns and s["carriers_bin"].to_dict() == {"v1": "1-2", "v2": "3-4", "v3": "5+"}
    assert pd.isna(s.loc["v1", "p_freq"]) and pd.isna(s.loc["v1", "E_loh"]) and pd.isna(s.loc["v1", "n_evidence"])
    assert s.loc["v2", "E_loh"] is True and s.loc["v3", "n_evidence"] == 3
