"""A2c: the status of a 2026 P/LP carrier allele in the 2018 table."""
import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location("A2c_new_alleles", Path(__file__).resolve().parent.parent / "analysis" / "A2c_new_alleles.py")
a2c = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a2c)


def test_the_class_of_the_same_allele_in_the_same_case_decides():
    assert a2c.origin("Pathogenic", True, True) == "2018 pathogenic"
    assert a2c.origin("Likely Pathogenic", True, True) == "2018 likely pathogenic"
    assert a2c.origin("Prioritized VUS", True, False) == "2018 prioritized VUS"


def test_an_allele_listed_only_for_other_cases_is_not_new():
    o = a2c.origin("", True, True)
    assert o == "allele in the 2018 set, other cases only"
    assert o not in a2c.NEW


def test_an_allele_never_listed_is_new_and_split_by_the_2018_panel():
    assert a2c.origin("", False, True) == "not in the 2018 set, gene on the 2018 panel"
    assert a2c.origin("", False, False) == "not in the 2018 set, gene not on the 2018 panel"
    assert set(a2c.NEW) == {a2c.origin("", False, True), a2c.origin("", False, False)}


def test_a2b_gene_label_is_not_taken_from_a_neighbouring_panel_gene():
    import pandas as pd
    from A2b_reclass_primary_set import resolve_gene

    panel = pd.Index(["TSC2", "NTHL1", "RAD51D", "GBA1"])
    h2018 = pd.Series(["NTHL1", "RAD51L3", "GBA", "OLDGENE"])
    h2026 = pd.Series(["TSC2", "RAD51D", "GBA1", None])
    # NTHL1 stays NTHL1 (not its neighbour TSC2); an alias off the panel is translated; a renamed gene is renamed; unmapped keeps the 2018 symbol
    assert resolve_gene(h2018, h2026, panel).tolist() == ["NTHL1", "RAD51D", "GBA1", "OLDGENE"]
