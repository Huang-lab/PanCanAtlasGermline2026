"""One tumor sample type per patient across the tumor tables."""
from tumor_sample import choose_types, sample_type


def test_sample_type_reads_characters_14_and_15():
    assert sample_type("TCGA-AA-0001-01A-11D-0000-00") == "01"
    assert sample_type("TCGA-AA-0001-06") == "06"
    assert sample_type("TCGA-AA-0001") == ""


def test_primary_tumor_wins_over_metastasis_and_normals_are_ignored():
    types = choose_types(["TCGA-AA-0001-06A", "TCGA-AA-0001-01A", "TCGA-AA-0001-11A", "TCGA-AA-0002-06A", "TCGA-AA-0003-03A",
                          "TCGA-AA-0003-09A", "TCGA-AA-0004-10A"])
    assert types == {"TCGA-AA-0001": "01", "TCGA-AA-0002": "06", "TCGA-AA-0003": "03"}  # the blood normal (10) gives no tumor type


def test_file_specific_type_falls_back_only_when_the_file_lacks_the_chosen_type():
    from tumor_sample import types_for_file

    chosen = {"TCGA-AA-0001": "01", "TCGA-AA-0002": "01"}
    # AA-0001 was sequenced in MC3 only as a metastasis: use 06. AA-0002 has an MC3 sample of the chosen type: keep 01 even if it
    # also has a metastasis. AA-0003 is not in the other tables: best type that the file has.
    barcodes = ["TCGA-AA-0001-06A-11D", "TCGA-AA-0002-01A-11D", "TCGA-AA-0002-06A-11D", "TCGA-AA-0003-06A-11D", "TCGA-AA-0003-02A-11D"]
    assert types_for_file(chosen, barcodes) == {"TCGA-AA-0001": "06", "TCGA-AA-0002": "01", "TCGA-AA-0003": "06"}
