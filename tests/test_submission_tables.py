"""Tests of the supplemental workbook builder (submission/build_supplementary_tables.py): the small-count guard and the stop before any write.

They do not read results/ (tests/test_submission_results.py builds the sheets of the current results).
"""
from __future__ import annotations

import sys
from pathlib import Path

import openpyxl
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
# submission/ is not part of the public source archive of the data release
if not (ROOT / "submission" / "build_supplementary_tables.py").exists():
    pytest.skip("submission/ is not in this checkout", allow_module_level=True)
sys.path.insert(0, str(ROOT / "submission"))

import build_supplementary_tables as bst  # noqa: E402


def variants(**columns) -> pd.DataFrame:
    return pd.DataFrame({"hgvsp": ["p.R1C", "p.R2C", "p.R3C"], **columns})


@pytest.mark.parametrize("count_column", ["carriers", "calls", "n_carriers", "carriers_cn", "carriers_dual", "Carriers"])
def test_exact_one_or_two_in_a_count_column_of_a_variant_table_is_refused(count_column):
    problems = bst.small_count_problems("S9", variants(**{count_column: [1, 5, 7]}))
    assert len(problems) == 1 and count_column in problems[0] and "[1]" in problems[0]
    assert "[2]" in bst.small_count_problems("S9", variants(**{count_column: [2, 5, 7]}))[0]


def test_exact_counts_as_text_or_float_are_refused_because_the_bin_label_is_1_2():
    assert bst.small_count_problems("S9", variants(calls=["1", "3-4", "5+"]))
    assert bst.small_count_problems("S9", variants(carriers=[1.0, 4.0, 9.0]))
    assert bst.small_count_problems("S9", variants(carriers=["2", "3", "4"]))


def test_text_that_is_not_a_bin_of_the_policy_is_refused_such_as_the_old_bin_2_4():
    problems = bst.small_count_problems("S2C", variants(calls=["1-2", "2-4", "5+"]))
    assert len(problems) == 1 and "2-4" in problems[0] and "not a bin" in problems[0]
    assert bst.small_count_problems("S2C", variants(calls=["1-2", "3-4", "5+"])) == []


def test_bins_counts_from_three_zero_and_other_columns_pass():
    assert bst.small_count_problems("S9", variants(carriers_bin=["1-2", "3-4", "5+"], calls=["1-2", "3-4", "5+"])) == []
    assert bst.small_count_problems("S9", variants(carriers=[3, 4, 100], carriers_cn=[3, 3, 3])) == []
    assert bst.small_count_problems("S9", variants(carriers=[0, 3, 4])) == []                      # no carrier identifies nobody
    assert bst.small_count_problems("S9", variants(n_cancers=[1, 2, 2], n_loh=[1, 1, 2])) == []    # not a count of carriers
    assert bst.small_count_problems("S9", variants(carriers=[1.5, 3.5, 7.5])) == []


def test_a_table_without_a_variant_column_may_count_one_or_two_carriers():
    gene_level = pd.DataFrame({"gene": ["HAVCR2", "MLH3"], "carriers": [2, 1]})
    assert bst.small_count_problems("S5B", gene_level) == []
    for column in ("id", "variant_id_grch37", "hgvsc", "hgvsp_one_letter", "hgvsp_2018", "hgvsc_2026", "variant", "protein_change"):
        assert bst.small_count_problems("S9", pd.DataFrame({column: ["x"], "carriers": [1]})), column


def test_every_problem_of_a_table_is_reported_at_once():
    problems = bst.small_count_problems("S9", variants(carriers=[1, 5, 7], calls=["2", "3", "4"], carriers_cn=[1, 2, 3]))
    assert len(problems) == 3


def test_per_case_columns_and_barcodes_are_refused():
    assert bst.table_problems("S9", pd.DataFrame({"patient": ["x"], "value": [1]}))
    fake_barcode = "-".join(["TCGA", "ZZ", "0000"])          # made up and assembled here; it is not the barcode of a case
    assert bst.table_problems("S9", pd.DataFrame({"note": [f"seen in {fake_barcode}-01"]}))
    assert bst.table_problems("S9", pd.DataFrame({"gene": ["BRCA1"], "n": [3]})) == []


def test_data_files_obey_the_same_rules(tmp_path, monkeypatch):
    (tmp_path / "catalog").mkdir()
    monkeypatch.setattr(bst, "R", tmp_path)
    good = "variant_id_grch37\tcarriers_bin\n1:100:A:T\t1-2\n1:200:A:T\t5+\n"
    (tmp_path / "catalog" / "good.tsv").write_text(good)
    assert bst.data_file_problems("catalog/good.tsv", "DataS9.tsv") == []
    (tmp_path / "catalog" / "exact.tsv").write_text(good.replace("1-2", "1"))
    assert len(bst.data_file_problems("catalog/exact.tsv", "DataS9.tsv")) == 2    # an exact count and a bin that is not one
    (tmp_path / "catalog" / "odd_bin.tsv").write_text(good.replace("5+", "10+"))
    assert any("outside" in p for p in bst.data_file_problems("catalog/odd_bin.tsv", "DataS9.tsv"))


def test_main_writes_nothing_when_a_sheet_breaks_the_rules(tmp_path, monkeypatch):
    monkeypatch.setattr(bst, "HERE", tmp_path)
    monkeypatch.setattr(bst, "DATA_FILES", [])
    monkeypatch.setattr(bst, "build_sheets", lambda: [("S1", "fine", pd.DataFrame({"gene": ["A"]})), ("S9", "breaks the rule", variants(calls=["1", "3-4", "5+"]))])
    with pytest.raises(SystemExit) as stop:
        bst.main()
    assert "nothing was written" in str(stop.value) and "S9" in str(stop.value)
    assert list(tmp_path.iterdir()) == []


def test_workbook_keeps_numbers_numeric_and_blanks_empty(tmp_path, monkeypatch):
    table = pd.DataFrame({"gene": ["A", "B", "C"], "revel": [0.5, float("nan"), 0.25], "p": [1.0, 0.01, float("nan")], "carriers": [3, 4, 5]})
    monkeypatch.setattr(bst, "HERE", tmp_path)
    monkeypatch.setattr(bst, "DATA_FILES", [])
    monkeypatch.setattr(bst, "build_sheets", lambda: [("S1", "a table", table)])
    assert bst.main() == 0
    sheet = openpyxl.load_workbook(tmp_path / "Supplemental_Tables_S1-S8.xlsx")["S1"]
    header = [c.value for c in sheet[3]]
    column = lambda name: [sheet.cell(row=r, column=header.index(name) + 1).value for r in range(4, 7)]  # noqa: E731
    assert column("revel") == [0.5, None, 0.25] and column("p") == [1, 0.01, None] and column("carriers") == [3, 4, 5]
    assert sheet["A1"].value == "Table S1. a table"
