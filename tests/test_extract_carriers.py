import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location("extract", Path(__file__).resolve().parent.parent / "scripts/05_extract_carriers.py")
extract = importlib.util.module_from_spec(spec)
spec.loader.exec_module(extract)


def test_gatk_layout_reads_the_entry_of_the_allele():
    assert extract.read_counts(["30", "12", "8"], 1, ".") == (30, 12)
    assert extract.read_counts(["30", "12", "8"], 2, ".") == (30, 8)


def test_varscan_layout_uses_rd_and_the_single_alternate_count():
    assert extract.read_counts(["17"], 1, "41") == (41, 17)


def test_merged_multiallelic_record_with_two_values_uses_the_source_pair():
    # the genotype names allele 3 of a 4-allele record but AD holds the ref and one alt of the source record
    assert extract.read_counts(["25", "9"], 3, ".") == (25, 9)


def test_unreadable_depths_are_marked_missing():
    assert extract.read_counts([], 1, ".") == (-1, -1)
    assert extract.read_counts(["."], 1, ".") == (-1, -1)
    assert extract.read_counts(["17"], 1, ".") == (-1, -1)
    assert extract.read_counts(["30", "x"], 1, ".") == (-1, -1)
