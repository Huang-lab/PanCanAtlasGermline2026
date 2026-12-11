import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import common
from common import is_genic, load_carriers, load_variant_evidence, write_json

ROOT = Path(__file__).resolve().parent.parent


def test_upstream_and_downstream_only_variants_are_not_genic():
    s = pd.Series(["upstream_gene_variant", "downstream_gene_variant", "missense_variant", "splice_donor_variant&intron_variant",
                   "intron_variant&upstream_gene_variant", "", None])
    assert is_genic(s).tolist() == [False, False, True, True, True, False, False]


def _carrier_rows(**overrides):
    base = {"id": "37:1:100:A:T", "patient": "TCGA-AA-0001", "normal_type": 10, "qc_pass": True, "alt_reads": 20,
            "allele_status": "biallelic", "consequence": "stop_gained"}
    return {**base, **overrides}


def test_primary_tumor_normal_is_excluded_even_when_read_back_as_integer(tmp_path):
    """normal_type is the sample-type code, and read_csv turns "01" into 1, so the filter must compare numbers."""
    rows = [_carrier_rows(), _carrier_rows(patient="TCGA-AA-0002", normal_type="01")]
    path = tmp_path / "carriers.tsv"
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    kept = load_carriers(path)
    assert kept["patient"].tolist() == ["TCGA-AA-0001"]


def test_one_row_per_allele_and_case_keeps_the_row_that_passes_qc(tmp_path):
    rows = [_carrier_rows(qc_pass=False, alt_reads=3), _carrier_rows(qc_pass=True, alt_reads=15),
            _carrier_rows(patient="TCGA-AA-0003", qc_pass=True, alt_reads=9)]
    path = tmp_path / "carriers.tsv"
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    kept = load_carriers(path).sort_values("patient")
    assert kept["patient"].tolist() == ["TCGA-AA-0001", "TCGA-AA-0003"]
    assert kept["alt_reads"].tolist() == [15, 9] and kept["qc_pass"].all()


def test_samples_whose_normal_is_a_primary_tumor_leave_the_cohort(tmp_path, monkeypatch):
    table = pd.DataFrame({"patient": ["a", "b", "c"], "normal_barcode": ["TCGA-A-1-10A-01D-0000-08", "TCGA-B-2-01A-01D-0000-09",
                                                                         "TCGA-C-3-11A-01D-0000-10"],
                          "normal_sample_type": [10, 1, 11], "ancestry": ["EUR", "AFR", "EAS"]})
    table.to_csv(tmp_path / "sample_table.tsv", sep="\t", index=False)
    monkeypatch.setattr(common, "TABLES", tmp_path)
    assert common.load_samples()["patient"].tolist() == ["a", "c"]


def test_write_json_is_strict_json_and_keeps_every_finite_number(tmp_path):
    """NaN and Infinity are not JSON (jq, R and JavaScript refuse them): they become null, numpy scalars become plain numbers."""
    obj = {"p": float("nan"), "or": float("inf"), "n": np.int64(7), "x": np.float64(0.25), "flag": np.bool_(True),
           "rows": [{"v": np.nan}, {"v": -np.inf}, {"v": 1.5}], "arr": np.array([1.0, np.nan]), "text": "kept", "none": None}
    path = tmp_path / "out.json"
    write_json(path, obj)
    back = json.loads(path.read_text(), parse_constant=lambda c: pytest.fail(f"non-JSON constant {c}"))
    assert back == {"p": None, "or": None, "n": 7, "x": 0.25, "flag": True,
                    "rows": [{"v": None}, {"v": None}, {"v": 1.5}], "arr": [1.0, None], "text": "kept", "none": None}
    assert list(back) == list(obj), "key order is kept"


def test_result_and_portal_json_files_are_strict_json():
    """Every JSON file the analyses and the portal build write must parse without NaN or Infinity."""
    def reject(constant):
        raise AssertionError(f"non-JSON constant {constant}")
    files = sorted((ROOT / "results").glob("**/*.json")) + sorted((ROOT / "portal/data").glob("*.json"))
    assert files
    for f in files:
        json.loads(f.read_text(), parse_constant=reject)


def test_variant_evidence_comes_from_the_private_table_and_never_from_the_public_copy(tmp_path, monkeypatch):
    """The copy in results/ has blanked counts; a missing private table must stop the run instead of giving other numbers."""
    monkeypatch.setattr(common, "TABLES", tmp_path)
    with pytest.raises(FileNotFoundError, match="A10_vus_nomination"):
        load_variant_evidence("main")
    pd.DataFrame({"id": ["37:1:1:C:T"], "carriers": [2]}).to_csv(tmp_path / "A10_variant_evidence_main.tsv", sep="\t", index=False)
    assert load_variant_evidence("main")["carriers"].tolist() == [2]
