"""Tests of the figure scripts of submission/ that do not read results/: what the figures and the legends share (figure_data.py), the figure command line, and the figure map of the README.

The figures drawn from the current results are tested in tests/test_submission_results.py.
"""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
# submission/ is not part of the public source archive of the data release
if not (ROOT / "submission" / "figures" / "figure_data.py").exists():
    pytest.skip("submission/ is not in this checkout", allow_module_level=True)
FIGURES = ROOT / "submission" / "figures"
sys.path.insert(0, str(FIGURES))
sys.path.insert(0, str(ROOT / "submission"))

import figure_data as fd  # noqa: E402


# ---------------------------------------------------------------------------------------------------------- figure_data

@pytest.mark.parametrize("value, text", [(0.0004605, "4.6e-4"), (2.3e-7, "2.3e-7"), (0.005846, "0.0058"), (0.0104, "0.010"), (0.0464, "0.046"), (0.5, "0.500"), (1.0, "1.000")])
def test_p_values_are_written_in_one_format(value, text):
    assert fd.fmt_p(value) == text


@pytest.mark.parametrize("missing", [float("nan"), None])  # the blank of a results table and the null of a results JSON
def test_a_missing_p_value_is_an_error_unless_the_caller_names_the_text(missing):
    with pytest.raises(ValueError):
        fd.fmt_p(missing)
    assert fd.fmt_p(missing, na="NA") == "NA"


def test_a_number_is_written_with_a_fixed_count_of_decimals_and_a_missing_number_is_an_error():
    assert fd.fixed(2.0, 2) == "2.00" and fd.fixed(-0.304, 1) == "-0.3" and fd.fixed(7, 0) == "7"
    for missing in (float("nan"), None):
        with pytest.raises(ValueError):
            fd.fixed(missing, 2)


def test_lists_are_joined_with_and():
    assert fd.join_and(["A"]) == "A"
    assert fd.join_and(["A", "B"]) == "A and B"
    assert fd.join_and(["A", "B", "C"]) == "A, B and C"
    with pytest.raises(ValueError):
        fd.join_and([])


def pairs_table() -> pd.DataFrame:
    nan = float("nan")
    rows = [  # gene, cancer, mechanism, carriers, fdr_int, beta_cn_int, se_cn_int, fdr_cn_int
        ("A", "X", "LoF", 7, 0.001, -2.0, 0.4, 0.001),   # significant with and without the adjustment
        ("B", "X", "LoF", 6, 0.01, -0.5, 0.4, 0.20),     # significant only without the adjustment: drawn open
        ("C", "Y", "LoF", 5, 0.20, -1.0, 0.4, 0.03),     # significant only with the adjustment: drawn filled
        ("D", "Z", "LoF", 3, 0.02, nan, nan, nan),       # selected, but no adjusted fit: not drawn
        ("E", "Z", "LoF", 9, 0.30, -0.1, 0.4, 0.50),     # not selected
        ("MET", "KIRP", "GoF", 3, 0.13, 0.9, 0.5, 0.11), # named in the text: drawn open
    ]
    return pd.DataFrame(rows, columns=["gene", "cancer", "mechanism", "carriers", "fdr_int", "beta_cn_int", "se_cn_int", "fdr_cn_int"])


def test_figure_6b_calls_a_pair_significant_only_by_the_adjusted_fdr_and_omits_pairs_without_an_adjusted_fit():
    drawn, omitted = fd.fig6b_pairs(pairs_table())
    assert list(omitted.gene) == ["D"]
    assert list(drawn.gene) == ["MET", "B", "C", "A"]                       # by the adjusted estimate, largest first (0.9, -0.5, -1.0, -2.0)
    assert dict(zip(drawn.gene, drawn.significant)) == {"A": True, "B": False, "C": True, "MET": False}


def test_figure_6b_refuses_an_adjusted_fdr_without_an_adjusted_estimate():
    table = pairs_table()
    table.loc[table.gene == "A", "beta_cn_int"] = float("nan")
    with pytest.raises(ValueError):
        fd.fig6b_pairs(table)


def test_figure_s6b_draws_the_dominant_genes_with_a_positive_fold_under_both_expectations():
    table = pd.DataFrame({"gene": list("ABCDE"), "moi": ["AD", "AD", "AD", "AD", "AR"], "loh_obs": [3, 0, 4, 2, 5],
                          "loh_fold": [1.5, 0.0, 2.0, 1.0, 3.0], "loh_wgd_fold": [1.4, 0.0, 1.9, 0.0, 2.5]})
    drawn, omitted = fd.wgd_comparison(table)
    assert list(drawn.gene) == ["A", "C"] and list(omitted.gene) == ["B", "D"]


def test_the_label_of_the_genes_with_an_assay_is_found_once_and_gives_their_number():
    assert fd.mave_gene_label(["missense", "missense_in_16_mave_genes", "all", "missense_in_16_mave_genes"]) == ("missense_in_16_mave_genes", 16)
    for labels in (["missense", "all"], ["missense_in_16_mave_genes", "missense_in_9_mave_genes"]):
        with pytest.raises(ValueError):
            fd.mave_gene_label(labels)


# ---------------------------------------------------------------------------------------------------------- text of a figure

def test_the_qa_of_a_figure_refuses_a_text_that_shows_a_missing_number():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import make_figures as mf

    fig = plt.figure(figsize=(3, 2))
    fig.text(0.1, 0.5, "fold 2.1 (n = 7)", fontsize=9)
    mf.qa(fig, "Fine")                                                                    # does not raise
    fig = plt.figure(figsize=(3, 2))
    fig.text(0.1, 0.5, "none", fontsize=9)                                                # the label of an evidence strength is text
    mf.qa(fig, "Label")
    for shown in ("fold nan", "OR = inf", "p = None"):
        fig = plt.figure(figsize=(3, 2))
        fig.text(0.1, 0.5, shown, fontsize=9)
        with pytest.raises(ValueError, match="missing number"):
            mf.qa(fig, "Broken")
    plt.close("all")


# ---------------------------------------------------------------------------------------------------------- command line

def run_figures(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, "-I", str(FIGURES / "make_figures.py"), *args], capture_output=True, text=True, timeout=120)


@pytest.mark.parametrize("name", ["7", "9", "S2", "x"])
def test_make_figures_rejects_a_figure_it_does_not_draw_before_drawing_anything(name):
    done = run_figures(name)
    assert done.returncode == 2 and f"unknown figure {name}" in done.stderr and "wrote" not in done.stdout


def test_make_figures_names_every_unknown_argument_even_next_to_a_good_one():
    done = run_figures("2", "7", "S9")
    assert done.returncode == 2 and "7, S9" in done.stderr and "wrote" not in done.stdout


# ---------------------------------------------------------------------------------------------------------- README

FIGURE_MAP = {"make_figures.py": {"Figure1", "Figure2", "Figure3", "Figure4", "Figure5", "Figure6", "Figure8"},
              "supp_figures.py": {f"FigureS{n}" for n in (1, 2, 4, 5, 6, 8, 9)},
              "make_expansion_figures.py": {"Figure7", "Figure9", "FigureS3", "FigureS7"}}


def test_the_figure_map_of_the_scripts_is_the_figure_map_of_the_readme():
    saved = {script: set(re.findall(r'\bsave\(fig, "(Figure\w+)"\)', (FIGURES / script).read_text())) for script in FIGURE_MAP}
    assert saved == FIGURE_MAP
    every = [name for names in saved.values() for name in names]
    assert len(every) == len(set(every)) == 18                                         # nine main and nine supplemental figures, each drawn by one script
    readme = (ROOT / "submission" / "README.md").read_text()
    assert ("`figures/make_figures.py` draws Figures 1 to 6 and 8, `figures/supp_figures.py` draws Figures S1, S2, S4 to S6, S8, and S9 (`make_figures.py` calls it), "
            "and `figures/make_expansion_figures.py` draws Figures 7, 9, S3, and S7") in readme
    assert "[1 2 3 4 5 6 8 S]" in (FIGURES / "make_figures.py").read_text()          # the names that make_figures.py accepts
    assert "(Figure 7, Figure 9, Figure S3, Figure S7)" in (FIGURES / "make_expansion_figures.py").read_text()
    assert "Figures S1, S2, S4 to S6, S8, and S9" in (FIGURES / "supp_figures.py").read_text()


def test_the_legends_of_the_expansion_figures_name_the_panels_that_the_script_draws():
    """A panel that moves between figures has to move in both legends (the missense panel went from Figure 9C to Figure S7B)."""
    source = (FIGURES / "make_expansion_figures.py").read_text()
    template = (ROOT / "submission" / "manuscript.template.md").read_text()
    drawn = {m.group(1): re.findall(r'\bptitle\(fig, W, H, [\d.]+, [\w.]+, "([A-Z])"', m.group(2))
             for m in re.finditer(r"^def build_figure(\w+)\(\) -> None:\n(.*?)(?=^def |\Z)", source, flags=re.M | re.S)}
    assert set(drawn) == {"7", "9", "S3", "S7"}
    for label, letters in drawn.items():
        legend = re.search(rf"^\*\*Figure {label}\. .*?(?=\n\n)", template, flags=re.M | re.S).group(0)
        assert letters and re.findall(r"^\(([A-Z])\) ", legend, flags=re.M) == letters, f"Figure {label}: the script draws {letters}"


def test_the_readme_names_every_script_of_the_build():
    readme = (ROOT / "submission" / "README.md").read_text()
    for script in ["build.sh", "build_manuscript.py", "build_supplementary_tables.py", "make_figures.py", "make_expansion_figures.py", "supp_figures.py", "figure_data.py"]:
        assert script in readme, script
