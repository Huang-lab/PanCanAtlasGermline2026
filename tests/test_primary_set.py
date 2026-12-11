"""The rule-based primary gene set (version 2) and its allele rule."""
import pandas as pd

import common
from common import OFF_MECHANISM_TIER, load_carriers, load_panel, off_mechanism


def _primary(version):
    p = load_panel(version)
    return set(p[(p["moi_class"] == "AD") & p["established"]]["gene"])


def test_v1_reproduces_the_first_set_of_119_genes():
    assert len(_primary("v1")) == 119
    assert {"COL7A1", "FANCM", "MPL", "TSHR"} <= _primary("v1")


def test_v2_drops_recessive_and_unsupported_genes_and_keeps_the_textbook_ones():
    v2 = _primary("v2")
    assert not ({"COL7A1", "FANCM", "DDB2", "MPL", "TSHR", "SETBP1", "ATR", "MRE11", "RECQL", "XRCC2", "EXO1"} & v2)
    assert {"BRCA1", "BRCA2", "PALB2", "ATM", "CHEK2", "MLH1", "MSH2", "MSH6", "PMS2", "TP53", "NF1", "RET", "SDHB", "VHL", "TSC1", "TSC2"} <= v2
    assert "MUTYH" not in v2  # returned by ACMG for biallelic carriers only


def test_selection_expression_equals_the_primary_column_in_both_versions():
    for version in ("v1", "v2"):
        p = load_panel(version)
        assert ((p["moi_class"] == "AD") & p["established"]).equals(p["primary"])


def test_recessive_only_clingen_genes_join_the_negative_control_class():
    p = load_panel("v2").set_index("gene")
    assert p.loc[["COL7A1", "FANCM", "DDB2"], "moi_class"].tolist() == ["AR", "AR", "AR"]
    assert p.loc["FANCM", "established"]  # recessive and X-linked genes keep their flag


def test_haploinsufficient_leukemia_genes_are_not_labelled_gain_of_function():
    p = load_panel("v2").set_index("gene")
    assert p.loc[["RUNX1", "GATA2", "ETV6", "CEBPA"], "mechanism"].tolist() == ["LoF"] * 4
    assert p.loc[["RET", "MET", "ALK", "POLE"], "mechanism"].tolist() == ["GoF"] * 4


def test_allele_rule():
    rows = [("ALK", "stop_gained", "ENSP1:p.Arg1248Ter", True),            # loss of function in an activating gene
            ("RET", "missense_variant", "ENSP1:p.Cys634Arg", False),        # MEN2 allele
            ("RET", "frameshift_variant", "ENSP1:p.Gly10ValfsTer3", True),  # Hirschsprung allele, not MEN2
            ("MET", "missense_variant", "ENSP1:p.His1094Arg", False),
            ("POLE", "missense_variant", "ENSP1:p.Leu424Val", False),       # inside the exonuclease domain
            ("POLE", "missense_variant", "ENSP1:p.Ala1967Val", True),       # outside it
            ("POLE", "frameshift_variant", "ENSP1:p.Leu424ValfsTer2", True),
            ("POLE", "intron_variant", None, True),
            ("POLD1", "missense_variant", "ENSP1:p.Ser478Asn", False),
            ("POLD1", "missense_variant", "ENSP1:p.Arg534Gln", True),       # one residue past the domain
            ("PRSS1", "stop_gained", "ENSP1:p.Gln86Ter", True),             # trypsinogen loss of function is not hereditary pancreatitis
            ("PRSS1", "missense_variant", "ENSP1:p.Arg122His", False),
            ("SAMD9L", "frameshift_variant", "ENSP1:p.Ile876LeufsTer3", True),
            ("EPCAM", "stop_gained", "ENSP1:p.Gln100Ter", True),            # small EPCAM variants never count
            ("EPCAM", "missense_variant", "ENSP1:p.Cys66Tyr", True),
            ("BRCA1", "stop_gained", "ENSP1:p.Gln1756Ter", False),          # loss-of-function gene: the rule does not apply
            ("BRCA1", "missense_variant", "ENSP1:p.Cys61Gly", False)]
    d = pd.DataFrame(rows, columns=["gene", "consequence", "hgvsp", "expected"])
    assert off_mechanism(d["gene"], d["consequence"], d["hgvsp"]).tolist() == d["expected"].tolist()


def test_allele_rule_without_protein_positions_keeps_activating_missense_and_drops_all_polymerase_alleles():
    d = pd.DataFrame({"gene": ["RET", "POLE"], "consequence": ["missense_variant", "missense_variant"]})
    assert off_mechanism(d["gene"], d["consequence"]).tolist() == [False, True]


def _row(**kw):
    base = {"id": "37:1:100:A:T", "patient": "TCGA-AA-0001", "normal_type": 10, "qc_pass": True, "alt_reads": 20,
            "allele_status": "biallelic", "consequence": "stop_gained", "gene": "ALK", "tier": "P/LP", "hgvsp": "ENSP1:p.Arg1248Ter"}
    return {**base, **kw}


def test_load_carriers_retiers_off_mechanism_alleles_only_in_v2(tmp_path, monkeypatch):
    rows = [_row(), _row(id="37:1:200:A:T", gene="BRCA2"), _row(id="37:1:300:A:T", gene="ALK", tier="VUS"),
            _row(id="37:1:400:A:T", gene="RET", consequence="missense_variant", hgvsp="ENSP1:p.Cys634Arg")]
    path = tmp_path / "carriers.tsv"
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    monkeypatch.setattr(common, "PRIMARY_SET", "v2")
    got = load_carriers(path).set_index("id")["tier"].to_dict()
    assert got == {"37:1:100:A:T": OFF_MECHANISM_TIER, "37:1:200:A:T": "P/LP", "37:1:300:A:T": "VUS", "37:1:400:A:T": "P/LP"}
    monkeypatch.setattr(common, "PRIMARY_SET", "v1")
    assert set(load_carriers(path)["tier"]) == {"P/LP", "VUS"}


def test_controls_get_the_same_allele_rule(tmp_path, monkeypatch):
    v = pd.DataFrame({"id": ["a", "b", "c"], "gene": ["ALK", "ALK", "BRCA2"], "consequence": ["stop_gained", "missense_variant", "stop_gained"],
                      "hgvsp": ["p.Arg1248Ter", "p.Arg1275Gln", "p.Gln100Ter"], "tier": ["P/LP"] * 3, "tier_basis": ["engine"] * 3,
                      "AC": [1, 1, 1], "AN": [1000] * 3, "AC_nfe": [1, 1, 1], "AN_nfe": [1000] * 3})  # 0.1%, under the 0.5% ceiling
    v.to_csv(tmp_path / "gnomad_panel_variants.tsv.gz", sep="\t", index=False)
    monkeypatch.setattr(common, "TABLES", tmp_path)
    monkeypatch.setattr(common, "PRIMARY_SET", "v2")
    q2 = common.gnomad_aaf()
    monkeypatch.setattr(common, "PRIMARY_SET", "v1")
    q1 = common.gnomad_aaf()
    assert q1.loc["ALK", "nfe"] > q2.loc["ALK", "nfe"] > 0   # the truncating allele is dropped, the missense allele stays
    assert q1.loc["BRCA2", "nfe"] == q2.loc["BRCA2", "nfe"]


def test_grem1_egfr_and_hnf1a_rules():
    p = load_panel("v2").set_index("gene")
    # HNF1A has an autosomal-dominant ClinGen monogenic diabetes curation and must not be in the AR negative control
    assert p.loc["HNF1A", "moi_class"] == "AD"
    assert not bool(p.loc["HNF1A", "primary"])
    assert int((p["moi_class"] == "AR").sum()) == 54
    # GREM1 small variants are always off-mechanism (predisposition is upstream duplication only);
    # EGFR only counts missense/inframe inside its kinase domain (residues 712-979)
    rows = [("GREM1", "missense_variant", "ENSP1:p.Arg100Gln", True),
            ("GREM1", "stop_gained", "ENSP1:p.Arg100Ter", True),
            ("EGFR", "missense_variant", "ENSP1:p.Thr790Met", False),
            ("EGFR", "missense_variant", "ENSP1:p.Gly428Asp", True),
            ("EGFR", "stop_gained", "ENSP1:p.Arg776Ter", True),
            ("RET", "transcript_ablation", "ENSP1:p.?", True)]
    d = pd.DataFrame(rows, columns=["gene", "consequence", "hgvsp", "expected"])
    assert off_mechanism(d["gene"], d["consequence"], d["hgvsp"]).tolist() == d["expected"].tolist()
