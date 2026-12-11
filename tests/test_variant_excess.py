"""A18: the per-allele expectation of carriers from the gnomAD frequency of each case's ancestry group."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

spec = importlib.util.spec_from_file_location("A18_variant_excess", Path(__file__).resolve().parent.parent / "analysis" / "A18_variant_excess.py")
a18 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a18)


def _row(**kw):
    base = {"AC": 10.0, "AN": 1000.0}
    base.update(kw)
    return pd.Series(base)


def test_expected_uses_the_group_of_each_case():
    row = _row(AC_nfe=1.0, AN_nfe=1000.0, AC_afr=0.0, AN_afr=500.0)
    got = a18.expected_carriers(row, pd.Series({"nfe": 100, "afr": 50}))
    assert got == pytest.approx(100 * (1 - (1 - 0.001) ** 2))


def test_expected_for_unresolved_ancestry_uses_all_populations():
    got = a18.expected_carriers(_row(), pd.Series({"all": 10}))
    assert got == pytest.approx(10 * (1 - (1 - 0.01) ** 2))


def test_a_group_without_data_falls_back_to_all_populations():
    row = _row(AC_amr=np.nan, AN_amr=np.nan)
    assert a18.expected_carriers(row, pd.Series({"amr": 10})) == pytest.approx(10 * (1 - (1 - 0.01) ** 2))


def test_one_letter_protein_changes():
    assert a18.one_letter("p.Gln1756ProfsTer74") == "p.Q1756Pfs*74"
    assert a18.one_letter("p.Arg798Ter") == "p.R798*"
    assert a18.one_letter("p.Cys61Gly") == "p.C61G"
    assert a18.one_letter("p.Tyr28%3D") == "p.Y28="
    assert a18.one_letter("p.Glu23ValfsTer17") == "p.E23Vfs*17"


def test_a_variant_without_a_protein_change_is_p_question_mark():
    assert a18.one_letter(float("nan")) == "p.?"
    assert a18.one_letter("") == "p.?"
