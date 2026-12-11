"""Tests of the checks of the manuscript builder (submission/build_manuscript.py) that do not read results/.

The build of the manuscript from the current results is tested in tests/test_submission_results.py.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
# submission/ is not part of the public source archive of the data release
if not (ROOT / "submission" / "build_manuscript.py").exists():
    pytest.skip("submission/ is not in this checkout", allow_module_level=True)
sys.path.insert(0, str(ROOT / "submission" / "figures"))
sys.path.insert(0, str(ROOT / "submission"))

import build_manuscript as bm  # noqa: E402


def test_a_missing_key_of_a_result_file_stops_with_the_analysis_step_to_rerun():
    bm.need(True, "anything", "A0.py")
    with pytest.raises(SystemExit) as stop:
        bm.need(False, "msk_patients in A13b_summary.json", "A13b_external_replication.py")
    assert "msk_patients" in str(stop.value) and "rerun analysis/A13b_external_replication.py" in str(stop.value)


def test_words_for_small_numbers():
    assert [bm.word(n) for n in (0, 4, 16, 20, 34, 100)] == ["Zero", "Four", "Sixteen", "Twenty", "Thirty-four", "100"]


@pytest.fixture
def tiny_template(tmp_path, monkeypatch):
    """A template of the right sections, a value table of one number, and no figure embedding."""
    def make(abstract: str, supplement: str, body: str = "See Figure S1.") -> None:
        text = f"## Abstract\n\n{abstract}\n\n## Keywords\n\nx\n\n## Introduction\n\n{body}\n\n## Supplemental information\n\n{supplement}\n"
        (tmp_path / "manuscript.template.md").write_text(text)

    monkeypatch.setattr(bm, "HERE", tmp_path)
    monkeypatch.setattr(bm, "values", lambda: ({"x": "1"}, []))
    monkeypatch.setattr(bm, "embed_figures", lambda text: text)
    return make


def test_the_abstract_limit_is_one_named_constant(tiny_template, monkeypatch):
    tiny_template(" ".join(["word"] * (bm.ABSTRACT_MAX_WORDS + 1)), "**Figure S1. A legend.**")
    with pytest.raises(SystemExit) as stop:
        bm.build()
    assert f"{bm.ABSTRACT_MAX_WORDS + 1} words" in str(stop.value) and f"limit is {bm.ABSTRACT_MAX_WORDS}" in str(stop.value)
    tiny_template(" ".join(["word"] * bm.ABSTRACT_MAX_WORDS), "**Figure S1. A legend.**")
    bm.build()
    monkeypatch.setattr(bm, "ABSTRACT_MAX_WORDS", 10)
    tiny_template(" ".join(["word"] * 11), "**Figure S1. A legend.**")
    with pytest.raises(SystemExit):
        bm.build()


def test_a_second_mention_of_the_supplement_heading_does_not_hide_the_items_after_it(tiny_template):
    tiny_template("A short abstract.", "Items are listed below the heading ## Supplemental information of this file.\n\n**Figure S1. A legend.**")
    text, _ = bm.build()
    assert "**Figure S1. A legend.**" in text


def test_a_supplemental_item_must_be_cited_and_defined(tiny_template):
    tiny_template("A short abstract.", "**Figure S1. A legend.**\n\n**Figure S2. Another legend.**")
    with pytest.raises(SystemExit) as stop:
        bm.build()
    assert "defined but never cited" in str(stop.value) and "'2'" in str(stop.value)
    tiny_template("A short abstract.", "**Figure S1. A legend.**", body="See Figures S1 and S3.")
    with pytest.raises(SystemExit) as stop:
        bm.build()
    assert "cited but not defined" in str(stop.value) and "'3'" in str(stop.value)


def test_supplemental_items_must_be_first_cited_in_the_order_of_their_numbers(tiny_template):
    two = "**Figure S1. A legend.**\n\n**Figure S2. Another legend.**"
    tiny_template("A short abstract.", two, body="See Figure S2, and then Figure S1.")
    with pytest.raises(SystemExit) as stop:
        bm.build()
    assert "not first cited in the order of their numbers" in str(stop.value) and "S2, S1" in str(stop.value)
    tiny_template("A short abstract.", two, body="See Figures S1 and S2, and again Figure S1.")     # a later citation of an earlier item is in order
    bm.build()


def test_the_citations_of_supplemental_items_are_read_from_groups_of_items():
    body = "See Table S2B (and Tables S1, S2F–K, and S3). Data S1 is a file; Note S2 and Figures S10A and S2 follow, and Figure 3 is not one."
    assert bm.supplemental_items(body, "Table") == ["S2B", "S1", "S2F–K", "S3"]
    assert bm.supplemental_citations(body, "Table") == ["2", "1", "3"]
    assert bm.supplemental_citations(body, "Figure") == ["10", "2"]
    assert bm.supplemental_citations(body, "Data") == ["1"] and bm.supplemental_citations(body, "Note") == ["2"]


def test_the_rounds_of_review_are_counted_from_the_headings_of_the_record_and_a_gap_stops_the_build():
    record = "# Reviews\n\nThe first review has no heading.\n\n## Second review, 2026-11-25\n\n## Third review (2026-11-26): gene set\n\n## Changes after the third review\n"
    assert bm.review_rounds(record) == 3
    with pytest.raises(SystemExit) as stop:
        bm.review_rounds("## Second review\n\n## Fourth review\n")
    assert "not in order" in str(stop.value)
    with pytest.raises(SystemExit):
        bm.review_rounds("a record without a heading of a review")
    assert bm.review_rounds((ROOT / "analysis" / "REVIEW.md").read_text()) >= 10


def test_the_driver_list_of_the_methods_is_the_list_of_the_analysis():
    drivers = bm.driver_list()
    assert len(drivers) == len(set(drivers)) and {"TP53", "PIK3CA", "KRAS"} <= set(drivers)
    source = (ROOT / "analysis" / "A6d_subtypes_epistasis_immune.py").read_text()
    assert all(f'"{gene}"' in source for gene in drivers)


def test_citations_are_numbered_in_order_of_first_appearance_and_an_unknown_key_is_an_error():
    text, order = bm.number_citations("A [@lu2015] and B [@huang2018; @lu2015] and C [@huang2018].")
    assert order == ["lu2015", "huang2018"] and text == "A^1^ and B^2,1^ and C^2^."
    with pytest.raises(KeyError):
        bm.number_citations("A [@nobody1900].")


def test_gene_symbols_are_set_in_italics_and_a_symbol_marked_as_protein_stays_upright():
    genes = ["BRCA1", "BRCA2", "CHEK2", "ATM", "MSH2", "MSH6", "NBN", "PALB2"]
    text = ("BRCA1 and CHEK2 (ATM, BRCA1/2-pathway). The MSH2" + bm.PROTEIN + "-MSH6" + bm.PROTEIN + " dimer; MSH2 variants.\n"
            "*NBN c.657_661del.* For NBN, see `ATM` 7NI4, https://example.org/BRCA1 and [BRCA2](https://example.org).\n"
            "**Table S1. PALB2 carriers.** TCGA code BRCA, HR, CHEK2\\*1100delC, non-BRCA1, XBRCA1 and BRCA11.\n")
    italic = bm.italicize_genes(text, genes)
    assert italic == ("_BRCA1_ and _CHEK2_ (_ATM_, _BRCA1/2_-pathway). The MSH2-MSH6 dimer; _MSH2_ variants.\n"
                      "*NBN c.657_661del.* For _NBN_, see `ATM` 7NI4, https://example.org/BRCA1 and [BRCA2](https://example.org).\n"
                      "**Table S1. _PALB2_ carriers.** TCGA code BRCA, HR, _CHEK2_\\*1100delC, non-_BRCA1_, XBRCA1 and BRCA11.\n")
    assert bm.italicize_genes("_BRCA1_ and _BRCA1/2_-pathway", genes) == "_BRCA1_ and _BRCA1/2_-pathway"      # a symbol that is marked already is left alone
    with pytest.raises(SystemExit) as stop:                          # a mark that follows no gene symbol is an error and not dropped
        bm.italicize_genes("MSH2 variants.\nThe dimer" + bm.PROTEIN + " is stable.", genes)
    assert "line 2" in str(stop.value) and "protein mark" in str(stop.value)


def test_the_asterisk_of_a_stop_codon_is_escaped_and_any_other_lone_asterisk_stops_the_build():
    # Markdown reads two unescaped asterisks of one paragraph as italics and drops them: p.E23Vfs*17 ... p.E1978* lost both in Word
    text = "ATM c.5932G>T (p.E1978*), BRCA1 c.68_69del (p.E23Vfs*17), **bold**, *italic*, CHEK2\\*1100delC and p.R31\\*."
    assert bm.escape_protein_asterisks(text) == "ATM c.5932G>T (p.E1978\\*), BRCA1 c.68_69del (p.E23Vfs\\*17), **bold**, *italic*, CHEK2\\*1100delC and p.R31\\*."
    with pytest.raises(SystemExit) as stop:
        bm.escape_protein_asterisks("A paired *run-in heading.* is fine.\nVUS* marks prioritized VUS.")
    assert "line 2" in str(stop.value) and "asterisk" in str(stop.value)


def test_the_cohort_counts_of_the_manuscript_need_no_barcode_table():
    source = (ROOT / "submission" / "build_manuscript.py").read_text()
    assert "load_samples" not in source and "sample_table" not in source and "gnomad_panel_variants" not in source and "analysis/tables" not in source


def test_every_legend_of_the_template_is_one_paragraph_so_that_the_figure_embedding_finds_all_of_it():
    template = (ROOT / "submission" / "manuscript.template.md").read_text()
    assert len(re.findall(r"^\*\*Figure S?\d+\. ", template, re.MULTILINE)) == 18      # nine main and nine supplemental figures
    assert re.search(r"\n\n\([A-H]\) ", template) is None                              # a legend ends at its first blank line, so no panel may start after one


def test_the_sources_of_the_submission_have_no_em_dash():
    em_dash = "\u2014"
    files = [*(ROOT / "submission").glob("*.py"), *(ROOT / "submission" / "figures").glob("*.py"), *(ROOT / "submission").glob("*.sh"),
             ROOT / "submission" / "README.md", ROOT / "submission" / "manuscript.template.md", *ROOT.glob("tests/test_submission*.py")]
    assert len(files) >= 12
    assert [str(f.relative_to(ROOT)) for f in files if em_dash in f.read_text()] == []


def test_a_gene_cancer_row_is_formatted_field_by_field_so_that_blank_fields_that_the_text_does_not_quote_are_not_touched():
    blank = float("nan")
    row = pd.Series({"loh_obs": 3.0, "carriers_seg": 7, "loh_fold": 2.0, "loh_fdr": 0.0004,
                     "biallelic_obs": blank, "carriers_dual": blank, "biallelic_fold": blank, "biallelic_fdr": blank})   # fewer than 3 tumors with both assays
    assert [bm.gene_cancer_text(row, f) for f in ("loh", "loh_fold", "loh_fdr")] == ["3/7", "2.00", "4.0e-4"]
    for field in ("bi", "bi_fold", "bi_fdr"):
        with pytest.raises(ValueError):                 # a sentence that quotes a blank result is an error and not the text nan
            bm.gene_cancer_text(row, field)
    with pytest.raises(KeyError):
        bm.gene_cancer_text(row, "unknown")


def test_a_value_of_the_text_that_is_a_missing_number_is_found():
    assert bm.missing_number_values({"a": "12.5", "b": "nan", "c": "NaN%", "d": "None", "e": "inf", "f": "Nanog", "g": "binf", "h": "+0.31", "i": "3/7", "j": "none", "k": "-inf"}) == ["b", "c", "d", "e", "k"]
