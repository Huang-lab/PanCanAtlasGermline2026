"""Tests of the submission build against the current files of results/ and the built figures.

These tests read results/ and submission/figures/*.png and write nothing into the repository (the figures go to a temporary folder).
The other tests/test_submission*.py files do not read results/, so they can run while the analysis is being rerun.
"""
from __future__ import annotations

import re
import struct
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
# submission/ is not part of the public source archive of the data release
if not (ROOT / "submission" / "build_manuscript.py").exists():
    pytest.skip("submission/ is not in this checkout", allow_module_level=True)
FIGURES = ROOT / "submission" / "figures"
sys.path.insert(0, str(FIGURES))
sys.path.insert(0, str(ROOT / "submission"))

import build_manuscript as bm  # noqa: E402
import build_supplementary_tables as bst  # noqa: E402

STAGE_CODE = re.compile(r"\bA\d+[a-z]?\b")


# ---------------------------------------------------------------------------------------------------------- manuscript

def test_the_manuscript_builds_from_the_current_results_and_every_legend_stays_one_paragraph():
    text, _ = bm.build()    # stops with the failed claims, the placeholders without a value, or the unused values
    assert re.search(r"\{[a-z0-9_]+\}", text) is None
    assert re.search(r"\n\n\([A-H]\) ", text) is None      # a generated sentence of a legend must not open a new paragraph


# ---------------------------------------------------------------------------------------------------------- workbook

def test_every_gene_symbol_of_the_built_text_is_in_italics_and_only_the_marked_proteins_stay_upright():
    text, _ = bm.build()
    template = (ROOT / "submission" / "manuscript.template.md").read_text()
    known = bm.gene_symbols()
    assert len(re.findall(r"(?<![A-Za-z0-9])_(?:" + "|".join(known) + r")(?:/\d)?_(?![A-Za-z0-9])", text)) > 400
    written = bm.NOT_ITALICIZED.sub("", text)                         # code, links, and text that is in italics already are left as written
    words = re.findall(r"(?<![A-Za-z0-9_])[A-Z][A-Za-z0-9]*(?![A-Za-z0-9_])", written)
    upright = [w for w in words if w in set(known)]
    assert len(upright) == template.count(bm.PROTEIN) and bm.PROTEIN not in text
    assert sorted(set(upright)) == ["ATM", "EGFR", "MSH2", "MSH3", "MSH6", "POLD1", "POLE", "PTEN"]
    # A gene that the text names must be in the panel or in GENES_OUTSIDE_PANEL. These four symbols of protein-coding genes mean
    # something else here: autosomal recessive, homologous recombination, MSK-IMPACT, and the cBioPortal REST API.
    coding = set((ROOT / "analysis" / "gene_panel" / "mane_select_genes.txt").read_text().split())
    assert {w for w in words if w in coding and w not in set(known)} == {"AR", "HR", "IMPACT", "REST"}
    assert re.search(r"p\.[A-Z][A-Za-z0-9_]*\*", text) is None      # every stop-codon asterisk is escaped


def test_the_builder_stops_with_a_message_when_the_msk_patient_count_is_missing(monkeypatch):
    real_js = bst.js
    monkeypatch.setattr(bst, "js", lambda name: {k: v for k, v in real_js(name).items() if k != "msk_patients"} if name == "A13b_summary.json" else real_js(name))
    with pytest.raises(SystemExit) as stop:
        bst.build_sheets()
    assert "msk_patients" in str(stop.value) and "A13b_external_replication.py" in str(stop.value) and "nothing was written" in str(stop.value)


@pytest.fixture(scope="module")
def sheets():
    return bst.build_sheets()


def test_the_workbook_has_the_tables_that_the_readme_counts_and_no_stage_code_in_a_title(sheets):
    readme = (ROOT / "submission" / "README.md").read_text()
    assert len({name for name, _, _ in sheets}) == len(sheets)
    assert f"{len(sheets) + 1} worksheets (Contents and {len(sheets)} tables)" in readme
    assert [name for name, title, _ in sheets if STAGE_CODE.search(title)] == []
    assert all(title.strip() == title and "  " not in title and "\u2014" not in title for _, title, _ in sheets)


def test_every_sheet_that_the_manuscript_cites_by_letter_is_in_the_workbook(sheets):
    text, _ = bm.build()
    names = {name for name, _, _ in sheets}
    cited = set()
    for item in bm.supplemental_items(text, "Table"):
        number, first, last = re.fullmatch(r"(S\d+)([A-Z])?(?:–([A-Z]))?", item).groups()
        if first:
            cited.update(number + chr(c) for c in range(ord(first), ord(last or first) + 1))        # S7F–K names the sheets S7F to S7K
    assert len(cited) >= 30 and sorted(cited - names) == []


def test_counts_in_the_titles_are_the_counts_of_the_tables(sheets):
    by_name = {name: (title, df) for name, title, df in sheets}
    subtiers = pd.read_csv(ROOT / "results" / "A17b_vus_subtiers_svc_v4.tsv", sep="\t")
    assert f"{int(subtiers['unique_variants'].sum()):,} VUS of dominant genes" in by_name["S2I"][0]
    title, table = by_name["S8N"]
    assert f"across {len(table)} panel genes" in title
    title, table = by_name["S2J"]
    assert f"across {len(table)} MaveDB functional assays in {table['gene'].nunique()} hereditary cancer genes" in title
    title, table = by_name["S6D"]
    assert f"over {len(table)} models" in title
    title, table = by_name["S8J"]
    assert f"in {len(table)} benchmarks" in title


def test_no_table_of_the_workbook_breaks_the_rules_of_the_release(sheets):
    assert [p for name, _, df in sheets for p in bst.table_problems(name, df)] == []


def test_variant_tables_read_blanks_as_missing_and_numbers_as_numbers():
    for name, numeric in [("A4c_variant_second_hits_main.tsv", ["revel", "biallelic_p", "biallelic_fdr"]),
                          ("A5b_variant_expression_main.tsv", ["revel", "beta_cn_int", "se_cn_int", "p_cn_int", "cn_slope", "fdr_cn_int"]),
                          ("A5b_rppa_variant_main.tsv", ["revel", "mavedb_damage_z", "beta_cn_int", "se_cn_int", "p_cn_int", "cn_slope", "fdr_cn_int"])]:
        table = bst.variant_tsv(name)
        for column in numeric:
            assert pd.api.types.is_numeric_dtype(table[column]), (name, column)


# ---------------------------------------------------------------------------------------------------------- figures

@pytest.fixture(scope="module")
def drawn(tmp_path_factory):
    import make_expansion_figures as mef
    import make_figures as mf
    import supp_figures as sf

    mf.OUT = tmp_path_factory.mktemp("figures")  # save() writes here and not into submission/figures (supp_figures and make_expansion_figures use the same save)
    return {"mf": mf, "sf": sf, "mef": mef}


@pytest.mark.parametrize("module, function, name", [("mf", "figure2", "Figure2"), ("mf", "figure6", "Figure6"), ("sf", "figure_s1", "FigureS1"),
                                                    ("sf", "figure_s6", "FigureS6"), ("mef", "build_figureS3", "FigureS3"), ("mef", "build_figureS7", "FigureS7")])
def test_a_figure_is_drawn_from_the_current_results_without_small_or_overlapping_text(drawn, capsys, module, function, name):
    getattr(drawn[module], function)()
    out = capsys.readouterr().out
    assert f"QA {name}:" in out and "no overlapping text" in out and "BELOW 8 pt" not in out
    assert (drawn["mf"].OUT / f"{name}.png").exists() and (drawn["mf"].OUT / f"{name}.pdf").exists()


def test_figure_s1a_draws_every_cancer_type_that_enters_its_correlation(drawn):
    import matplotlib.pyplot as plt

    a = pd.read_csv(ROOT / "results" / "A1_carrier_frequency_main.tsv", sep="\t").set_index("cancer").excess_per_100
    b = pd.read_csv(ROOT / "results" / "A1_carrier_frequency_panel_v1.tsv", sep="\t").set_index("cancer").excess_per_100
    values = pd.concat([a, b], axis=1).drop(index="ALL")
    assert len(values) == 33 and values.notna().all().all()
    seen = {}
    sf = drawn["sf"]
    real_save = sf.save
    sf.save = lambda fig, name: seen.update(limits=(fig.axes[0].get_xlim(), fig.axes[0].get_ylim())) or plt.close(fig)
    try:
        sf.figure_s1()
    finally:
        sf.save = real_save
    (x0, x1), (y0, y1) = seen["limits"]
    assert x0 <= values.min().min() and values.max().max() <= x1 and y0 <= values.min().min() and values.max().max() <= y1


def test_the_figure_images_have_the_widths_that_the_readme_states():
    widths = {}
    for path in sorted(FIGURES.glob("Figure*.png")):
        width_px, = struct.unpack(">I", path.read_bytes()[16:20])
        widths[path.stem] = width_px / 300
    assert len(widths) == 18
    assert widths.pop("FigureS4") == pytest.approx(4.1, abs=0.1)
    assert min(widths.values()) >= 7.05 and max(widths.values()) <= 7.95, widths
    readme = (ROOT / "submission" / "README.md").read_text()
    assert "7.1 to 7.9 inches wide (Figure S4: 4.1 inches)" in readme and "exact 7.2" not in readme
