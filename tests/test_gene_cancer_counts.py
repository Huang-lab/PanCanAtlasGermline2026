"""A19 and A18: the complete gene-by-cancer table and the per-allele table agree with the gene totals and the tested pairs."""
from pathlib import Path

import pandas as pd

R = Path(__file__).resolve().parent.parent / "results"


def _tsv(name, **kw):
    return pd.read_csv(R / name, sep="\t", **kw)


def test_every_gene_by_cancer_cell_is_listed():
    a19 = _tsv("A19_gene_cancer_counts.tsv")
    assert len(a19) == a19.gene.nunique() * a19.cancer.nunique()
    assert a19.cancer.nunique() == 33
    assert (a19.groupby("cancer").n_cases.nunique() == 1).all()


def test_carriers_of_a_gene_over_all_cancers_equal_the_gene_table():
    a19 = _tsv("A19_gene_cancer_counts.tsv").groupby("gene").carriers.sum()
    ge = _tsv("A1_gene_excess_main.tsv").set_index("gene")
    assert (a19[ge.index] == ge["carriers"]).all()


def test_tested_pairs_have_the_same_counts_as_a3():
    a19 = _tsv("A19_gene_cancer_counts.tsv").set_index(["gene", "cancer"])
    a3 = _tsv("A3_gene_cancer_main.tsv").set_index(["gene", "cancer"])
    assert (a19.loc[a3.index, "carriers"] == a3["carriers"]).all()


def test_no_pair_that_was_tested_has_fewer_than_two_carriers_and_none_with_two_is_missing():
    a19 = _tsv("A19_gene_cancer_counts.tsv")
    assert int((a19.carriers >= 2).sum()) == int(a19.tested_in_a3.sum())


def test_an_allele_has_no_more_carriers_than_its_gene_has():
    a18 = _tsv("A18_variant_excess.tsv", keep_default_na=False)
    gene_total = _tsv("A19_gene_cancer_counts.tsv").groupby("gene").carriers.sum()
    assert (a18["carriers"].astype(int) <= a18["gene"].map(gene_total)).all()


def test_expected_carriers_of_a_gene_over_all_cancers_equal_the_gene_table():
    a19 = _tsv("A19_gene_cancer_counts.tsv").groupby("gene").expected_gnomad.sum()
    ge = _tsv("A1_gene_excess_main.tsv").set_index("gene")
    assert abs(a19[ge.index] - ge["expected_gnomad"]).max() < 1e-6


def test_cancer_level_carriers_lie_between_the_largest_gene_and_the_sum_of_genes():
    a19 = _tsv("A19_gene_cancer_counts.tsv")
    a1 = _tsv("A1_carrier_frequency_main.tsv").set_index("cancer").drop(index="ALL")
    by = a19.groupby("cancer").carriers
    assert (a1["n_carriers"] >= by.max()[a1.index]).all() and (a1["n_carriers"] <= by.sum()[a1.index]).all()


def test_figure_2_rows_add_up_to_the_2018_class_sizes():
    tab = _tsv("A2b_reclass_primary_set.tsv", index_col=0)
    assert tab.sum(axis=1).to_dict() == {"Pathogenic": 435, "Likely Pathogenic": 418, "Prioritized VUS": 540}


def _raw_carriers():
    """Carrier rows of the main analysis rebuilt with plain pandas, without carrier_matrix or the analysis scripts of A18 and A19."""
    import sys

    import pytest

    needed = [R.parent / "data/controlled_derived/stage5/carriers_classified.tsv.gz", R.parent / "analysis/tables/sample_table.tsv"]
    absent = [f.relative_to(R.parent).as_posix() for f in needed if not f.exists()]
    if absent:
        pytest.skip(f"needs {', '.join(absent)}: controlled-access data and the tables built from it, which a checkout or the release archive does not hold")
    sys.path.insert(0, str(R.parent / "analysis"))
    from common import load_carriers, load_panel, load_samples

    s = load_samples()[["patient", "cancer"]].drop_duplicates("patient").set_index("patient")
    primary = set(load_panel().query("primary").gene)
    c = load_carriers()
    c = c[c["qc_pass"].astype(bool) & (c["tier"] == "P/LP") & c["gene"].isin(primary) & c["patient"].isin(s.index)]
    c = c[c["gnomad_max_af"].isna() | (c["gnomad_max_af"] <= 0.005)]
    return c.assign(cancer=c["patient"].map(s["cancer"])), s


def test_every_gene_cancer_cell_matches_a_recount_from_the_carrier_rows():
    c, _ = _raw_carriers()
    recount = c.drop_duplicates(["gene", "patient"]).groupby(["gene", "cancer"]).size()
    a19 = _tsv("A19_gene_cancer_counts.tsv").set_index(["gene", "cancer"]).carriers
    shown = a19[a19 > 0]
    assert shown.sum() == recount.sum()
    assert (recount.reindex(shown.index).fillna(0).astype(int) == shown).all()
    assert (a19[a19.index.difference(recount.index)] == 0).all()


def test_every_recurrent_allele_matches_a_recount_from_the_carrier_rows():
    c, _ = _raw_carriers()
    # A18 pools allele-consistent multi-allelic records at the site level (37:chrom:pos:ref)
    site_key = c["id"].str.split(":").str[:4].str.join(":")
    key = c["id"].where(c["allele_status"] != "multiallelic_consistent", site_key)
    recount = c.assign(key=key).groupby("key").patient.nunique()
    a18 = _tsv("A18_variant_excess.tsv", keep_default_na=False)
    assert len(a18) == int((recount >= 3).sum())
    assert sorted(a18["carriers"].astype(int)) == sorted(recount[recount >= 3])
