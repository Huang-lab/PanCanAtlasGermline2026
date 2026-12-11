"""A22: the public reclassification export keeps the variant-level calls and withholds exact counts and case identifiers."""
import ast
import gzip
import importlib.util
import itertools
import json
import re
import subprocess
from pathlib import Path

import check_no_case_identifiers as guard
import pandas as pd
import pytest
import zenodo_release as zr

ROOT = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("A22", ROOT / "analysis" / "A22_export_comprehensive_reclassification.py")
a22 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a22)

# Assembled at run time so that this file never holds a barcode that the guard would flag, nor a local path that the release check would flag
PATIENT = "-".join(["TCGA", "ZZ", "9999"])
FAKE_HOME = "/".join(["", "Users", "someone"])

BASE = dict(chrom="17", pos=43045000, ref="C", alt="T", cohort_ac=7, cohort_ns=7, cohort_het=7, cohort_hom=0, transcript="ENST1",
            consequence="missense_variant", impact="MODERATE", hgvsc="c.1A>G", hgvsp="p.Met1Val", exon="1/10", intron="", mane_select="NM_1",
            acmg="VUS", acmg_criteria="PM2_Supporting", clinvar_sig="", clinvar_review="", gnomad_max_af=None, gnomad_max_pop="", gnomad_ac=None,
            gnomad_an=None, revel=0.5, spliceai_max=0.0, phylop=1.0, pli=0.9, loeuf=0.3, clingen="", in_panel=1, reason="panel_protein_altering",
            tier="VUS", tier_basis="")


def cand(*rows):
    return pd.DataFrame([{**BASE, **r} for r in rows])


PANEL = pd.DataFrame({"gene": ["BRCA1", "GREM1", "EGFR", "TP53"], "moi_class": ["AD", "AD", "AD", "AD"], "primary": [True, False, False, True]})
NONE = pd.Series(dtype="int64")
NO2018 = pd.Series(dtype="object")
# the header that scripts/07_gnomad_controls.py writes
GNOMAD_HEADER = (["id", "gene", "consequence", "hgvsc", "hgvsp", "acmg", "acmg_criteria", "clinvar_sig", "clinvar_review", "tier", "tier_basis", "AC", "AN"]
                 + [f"{k}_{g}" for g in a22.GNOMAD_GROUPS for k in ("AC", "AN")])
ANNOTATION = {"date": "2026-11-26T19:12:51Z", "fastvep": "fastvep 0.6.1 sha256 abc", "fastvep repo commit": "d3ba803", "max_ac": "200"}


def test_carrier_bins_follow_the_catalog_and_add_zero():
    n = pd.Series([0, 1, 2, 3, 4, 5, 6, 400, None])
    assert a22.bin_carriers(n).tolist() == ["0", "1-2", "1-2", "3-4", "3-4", "5+", "5+", "5+", "0"]


def test_exact_cohort_counts_are_not_exported():
    out, _ = a22.build_tcga_table(cand({"id": "37:17:1:C:T", "gene": "BRCA1"}), NONE, NO2018, PANEL)
    assert not (a22.FORBIDDEN_COLUMNS & {c.lower() for c in out.columns})
    assert list(out.columns) == a22.TCGA_COLUMNS
    # the value 7 was the exact cohort count; it must not survive as a carrier count anywhere
    assert out["carriers_bin"].tolist() == ["0"]


def test_long_alleles_are_dropped_by_the_stage_5_rule():
    long_id = "37:17:1:" + "A" * 200 + ":T"
    out, counts = a22.build_tcga_table(cand({"id": "37:17:1:C:T", "gene": "BRCA1"}, {"id": long_id, "gene": "BRCA1"}), NONE, NO2018, PANEL)
    assert out["variant_id_grch37"].tolist() == ["37:17:1:C:T"]
    assert counts["dropped_long_alleles"] == 1 and counts["exported_alleles"] == 1


def test_max_id_len_equals_the_stage_5_constant():
    stage5 = (ROOT / "scripts" / "08_classify_carriers.py").read_text()
    assert int(re.search(r"^MAX_ID_LEN = (\d+)", stage5, re.M).group(1)) == a22.MAX_ID_LEN


def test_scope_panel_keeps_panel_genes_and_scope_all_adds_the_rest():
    rows = cand({"id": "37:17:1:C:T", "gene": "BRCA1", "in_panel": 1}, {"id": "37:2:1:C:T", "gene": "OTHER", "in_panel": 0, "reason": "other_lof"})
    panel_only, _ = a22.build_tcga_table(rows, NONE, NO2018, PANEL, "panel")
    everything, _ = a22.build_tcga_table(rows, NONE, NO2018, PANEL, "all")
    assert panel_only["gene"].tolist() == ["BRCA1"]
    assert sorted(everything["gene"]) == ["BRCA1", "OTHER"]


def test_the_allele_rule_of_the_primary_set_is_applied_to_every_row():
    rows = cand({"id": "37:17:1:C:T", "gene": "BRCA1", "tier": "P/LP", "consequence": "frameshift_variant"},
                {"id": "37:1:1:C:T", "gene": "GREM1", "tier": "P/LP", "consequence": "frameshift_variant"},
                {"id": "37:7:1:C:T", "gene": "EGFR", "tier": "P/LP", "hgvsp": "p.Gly428Asp"},
                {"id": "37:7:2:C:T", "gene": "EGFR", "tier": "P/LP", "hgvsp": "p.Arg776His"})
    out = a22.build_tcga_table(rows, NONE, NO2018, PANEL)[0].set_index("variant_id_grch37")["tier"]
    assert out["37:17:1:C:T"] == "P/LP"
    assert out["37:1:1:C:T"] == "P/LP_offmech"       # GREM1: structural variants only
    assert out["37:7:1:C:T"] == "P/LP_offmech"       # EGFR outside the kinase domain
    assert out["37:7:2:C:T"] == "P/LP"                # EGFR kinase domain missense


def test_carriers_are_binned_and_an_allele_without_a_carrier_is_zero():
    rows = cand(*[{"id": f"37:17:{i}:C:T", "gene": "BRCA1"} for i in range(1, 6)])
    n = pd.Series({"37:17:1:C:T": 1, "37:17:2:C:T": 2, "37:17:3:C:T": 3, "37:17:4:C:T": 9})
    out = a22.build_tcga_table(rows, n, NO2018, PANEL)[0].set_index("variant_id_grch37")["carriers_bin"]
    assert out.to_dict() == {"37:17:1:C:T": "1-2", "37:17:2:C:T": "1-2", "37:17:3:C:T": "3-4", "37:17:4:C:T": "5+", "37:17:5:C:T": "0"}


def test_2018_membership_and_class_come_from_the_allele_id():
    rows = cand({"id": "37:17:1:C:T", "gene": "BRCA1"}, {"id": "37:17:2:C:T", "gene": "BRCA1"})
    out = a22.build_tcga_table(rows, NONE, pd.Series({"37:17:1:C:T": "Pathogenic"}), PANEL)[0].set_index("variant_id_grch37")
    assert out.loc["37:17:1:C:T", "in_2018_catalog"] and out.loc["37:17:1:C:T", "class_2018"] == "Pathogenic"
    assert not out.loc["37:17:2:C:T", "in_2018_catalog"] and pd.isna(out.loc["37:17:2:C:T", "class_2018"])


def test_duplicate_candidate_rows_collapse_to_one_allele():
    rows = cand({"id": "37:17:1:C:T", "gene": "BRCA1"}, {"id": "37:17:1:C:T", "gene": "BRCA1"})
    out, counts = a22.build_tcga_table(rows, NONE, NO2018, PANEL)
    assert len(out) == 1 and counts["candidate_rows"] == 2 and counts["candidate_alleles"] == 1


def test_grch38_identifier_matches_the_catalog_format():
    out = a22.build_tcga_table(cand({"id": "37:17:1:C:T", "gene": "BRCA1", "chrom": "17", "pos": 43045000, "ref": "C", "alt": "T"}), NONE, NO2018, PANEL)[0]
    assert out["variant_id_grch38"].tolist() == ["chr17:43045000:C:T"]


def test_the_guard_refuses_a_barcode_in_any_text_column():
    df = pd.DataFrame({"gene": ["BRCA1"], "clingen": ["note " + PATIENT + "-10A-01W-0000-00"], "carriers_bin": ["1-2"]})
    with pytest.raises(SystemExit, match="barcode"):
        a22.assert_public_safe(df, "t")


def test_the_guard_refuses_exact_counts_and_unknown_bins():
    with pytest.raises(SystemExit, match="forbidden"):
        a22.assert_public_safe(pd.DataFrame({"gene": ["X"], "cohort_ac": [3]}), "t")
    with pytest.raises(SystemExit, match="outside"):
        a22.assert_public_safe(pd.DataFrame({"gene": ["X"], "carriers_bin": ["7"]}), "t")
    a22.assert_public_safe(pd.DataFrame({"gene": ["X"], "carriers_bin": ["5+"]}), "t")  # a clean table passes


def test_a_written_table_is_reproducible_and_clean(tmp_path):
    out, _ = a22.build_tcga_table(cand({"id": "37:17:1:C:T", "gene": "BRCA1"}), NONE, NO2018, PANEL)
    a, b = tmp_path / "a.tsv.gz", tmp_path / "b" / "a.tsv.gz"
    a22.write_table(out, a)
    a22.write_table(out, b)
    assert a.read_bytes() == b.read_bytes()
    text = gzip.decompress(a.read_bytes()).decode()
    assert "cohort_ac" not in text and not a22.BARCODE.search(text)
    assert not list(tmp_path.glob("*.tmp"))


def test_every_exported_column_is_documented():
    assert set(a22.TCGA_COLUMNS) == set(a22.DICTIONARY[a22.TCGA_FILE])
    assert a22.undocumented_gnomad_columns(GNOMAD_HEADER) == []
    assert a22.undocumented_gnomad_columns(GNOMAD_HEADER + ["new_column"]) == ["new_column"]


def test_gnomad_groups_equal_those_of_the_control_script():
    script = (ROOT / "scripts" / "07_gnomad_controls.py").read_text()
    groups = re.search(r"^GROUPS = (\[.*\])", script, re.M).group(1)
    assert ast.literal_eval(groups) == a22.GNOMAD_GROUPS


def test_provenance_keeps_only_public_lines(tmp_path):
    p = tmp_path / "annotate_provenance.txt"
    p.write_text("date: 2026-11-26T19:12:51Z\nfastvep: fastvep 0.6.1 sha256 abc\nfastvep repo commit: d3ba803\n"
                 f"stack: {FAKE_HOME}/Projects/x/data\nmax_ac: 200\ngff3: {FAKE_HOME}/Projects/fastVEP/test.gff3\n")
    kept = a22.stage3_provenance(p)
    assert kept == {"date": "2026-11-26T19:12:51Z", "fastvep": "fastvep 0.6.1 sha256 abc", "fastvep repo commit": "d3ba803", "max_ac": "200"}
    assert FAKE_HOME not in str(kept)
    assert a22.stage3_provenance(tmp_path / "missing.txt") is None


def test_gnomad_counts_are_written_as_whole_numbers(tmp_path):
    rows = cand({"id": "37:17:1:C:T", "gene": "BRCA1", "gnomad_ac": 5.0, "gnomad_an": 1461700.0}, {"id": "37:17:2:C:T", "gene": "BRCA1", "gnomad_ac": None, "gnomad_an": None})
    out, _ = a22.build_tcga_table(rows, NONE, NO2018, PANEL)
    path = tmp_path / "t.tsv.gz"
    a22.write_table(out, path)
    written = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).set_index("variant_id_grch37")
    assert written.loc["37:17:1:C:T", ["gnomad_ac", "gnomad_an"]].tolist() == ["5", "1461700"]
    assert written.loc["37:17:2:C:T", ["gnomad_ac", "gnomad_an"]].tolist() == ["", ""]


def test_counts_split_the_exported_alleles_into_panel_and_exome_wide():
    rows = cand({"id": "37:17:1:C:T", "gene": "BRCA1", "in_panel": 1}, {"id": "37:2:1:C:T", "gene": "OTHER", "in_panel": 0}, {"id": "37:2:2:C:T", "gene": "OTHER2", "in_panel": 0})
    _, counts = a22.build_tcga_table(rows, NONE, NO2018, PANEL, "all")
    assert (counts["exported_alleles"], counts["exported_panel_alleles"], counts["exported_other_alleles"]) == (3, 1, 2)
    _, counts = a22.build_tcga_table(rows, NONE, NO2018, PANEL, "panel")
    assert (counts["exported_alleles"], counts["exported_panel_alleles"], counts["exported_other_alleles"]) == (1, 1, 0)


# ---------------------------------------------------------------------------------------------------------------------------------
# which row of a duplicated allele is kept, and how often the rows disagreed
# ---------------------------------------------------------------------------------------------------------------------------------
def test_the_row_kept_for_a_duplicated_allele_does_not_depend_on_the_order_of_the_input():
    rows = [{"id": "37:17:1:C:T", "gene": "OTHER", "in_panel": 0, "transcript": "ENST0", "tier": "VUS"},
            {"id": "37:17:1:C:T", "gene": "BRCA1", "in_panel": 1, "transcript": "ENST9", "tier": "P/LP"},
            {"id": "37:17:1:C:T", "gene": "BRCA1", "in_panel": 1, "transcript": "ENST1", "tier": "VUS"},
            {"id": "37:17:2:C:T", "gene": "BRCA1"}]
    chosen = set()
    for order in itertools.permutations(rows):
        kept, stats = a22.dedupe_candidates(cand(*order))
        one = kept[kept["id"] == "37:17:1:C:T"]
        assert len(kept) == 2 and len(one) == 1
        chosen.add((one["gene"].item(), one["transcript"].item(), one["tier"].item()))
        assert stats == {"duplicate_ids": 1, "duplicate_ids_disagreeing": 1}
    assert chosen == {("BRCA1", "ENST1", "VUS")}       # a panel gene first, then by gene and transcript in text order


def test_rows_that_differ_only_in_the_last_column_are_ordered_by_their_text():
    rows = [{"id": "37:17:1:C:T", "gene": "BRCA1", "acmg": a} for a in ("VUS", "LP", "LB")]
    for order in itertools.permutations(rows):
        assert a22.dedupe_candidates(cand(*order))[0]["acmg"].tolist() == ["LB"]


def test_identical_rows_and_differences_outside_the_exported_columns_are_not_disagreement():
    rows = cand({"id": "37:17:1:C:T", "gene": "BRCA1"}, {"id": "37:17:1:C:T", "gene": "BRCA1"},
                {"id": "37:17:2:C:T", "gene": "BRCA1", "cohort_ac": 7}, {"id": "37:17:2:C:T", "gene": "BRCA1", "cohort_ac": 8})
    kept, stats = a22.dedupe_candidates(rows)
    assert len(kept) == 2 and stats == {"duplicate_ids": 2, "duplicate_ids_disagreeing": 0}
    assert a22.dedupe_candidates(cand({"id": "37:17:1:C:T", "gene": "BRCA1"}))[1] == {"duplicate_ids": 0, "duplicate_ids_disagreeing": 0}


def test_a_column_that_is_empty_in_one_row_and_filled_in_the_other_is_a_disagreement():
    rows = cand({"id": "37:17:1:C:T", "gene": "BRCA1", "clinvar_sig": ""}, {"id": "37:17:1:C:T", "gene": "BRCA1", "clinvar_sig": "Pathogenic"})
    _, stats = a22.dedupe_candidates(rows)
    assert stats == {"duplicate_ids": 1, "duplicate_ids_disagreeing": 1}


def test_disagreeing_rows_of_one_allele_are_counted_in_the_provenance_and_warned_about(capsys):
    rows = cand({"id": "37:17:1:C:T", "gene": "BRCA1", "acmg": "VUS"}, {"id": "37:17:1:C:T", "gene": "BRCA1", "acmg": "LP"},
                {"id": "37:17:2:C:T", "gene": "BRCA1"}, {"id": "37:17:3:C:T", "gene": "BRCA1"}, {"id": "37:17:3:C:T", "gene": "BRCA1"})
    out, counts = a22.build_tcga_table(rows, NONE, NO2018, PANEL)
    assert len(out) == 3 and counts["candidate_rows"] == 5 and counts["candidate_alleles"] == 3
    assert (counts["duplicate_ids"], counts["duplicate_ids_disagreeing"]) == (2, 1)
    err = capsys.readouterr().err
    assert err.startswith("WARNING: 1 of 2 allele ids") and "counts.duplicate_ids_disagreeing" in err
    a22.build_tcga_table(cand({"id": "37:17:3:C:T", "gene": "BRCA1"}, {"id": "37:17:3:C:T", "gene": "BRCA1"}), NONE, NO2018, PANEL)
    assert capsys.readouterr().err == ""                 # no warning when the rows agree


# ---------------------------------------------------------------------------------------------------------------------------------
# what the export writes
# ---------------------------------------------------------------------------------------------------------------------------------
def test_the_gzip_header_holds_no_file_name_and_no_time_and_equal_tables_are_equal_bytes(tmp_path):
    out, _ = a22.build_tcga_table(cand({"id": "37:17:1:C:T", "gene": "BRCA1"}), NONE, NO2018, PANEL)
    first, second = tmp_path / "first_name.tsv.gz", tmp_path / "other" / "second_name.tsv.gz"
    a22.write_table(out, first)
    a22.write_table(out, second)
    data = first.read_bytes()
    assert data[:2] == b"\x1f\x8b" and data[3] & 0x08 == 0       # the FNAME flag is clear
    assert data[4:8] == b"\x00\x00\x00\x00"                       # the time is zero
    assert data == second.read_bytes()
    assert b"first_name" not in data and b".tmp" not in data
    assert gzip.decompress(data).decode().startswith("\t".join(a22.TCGA_COLUMNS) + "\n")


def test_write_release_records_checksums_counts_and_scope_that_the_release_check_accepts(tmp_path):
    inputs = {"candidates.tsv.gz": tmp_path / "candidates.tsv.gz", "gnomad_panel_variants.tsv.gz": tmp_path / "gnomad_panel_variants.tsv.gz"}
    for name, path in inputs.items():
        path.write_bytes(name.encode())
    gnomad = pd.DataFrame([{c: "" for c in GNOMAD_HEADER} | {"id": "chr17:1:C:T", "gene": "BRCA1", "AC": 3, "AN": 1000}])
    rows = cand({"id": "37:17:1:C:T", "gene": "BRCA1"}, {"id": "37:17:2:C:T", "gene": "BRCA1"}, {"id": "37:2:1:C:T", "gene": "OTHER", "in_panel": 0})
    git = {"commit": "a" * 40, "dirty": False}
    out_dir = tmp_path / "data"
    prov = a22.write_release(out_dir, rows, pd.Series({"37:17:1:C:T": 4}), NO2018, PANEL, gnomad, scope="all", inputs=inputs, git=git, annotation=ANNOTATION)
    assert prov == json.loads((out_dir / "provenance.json").read_text())
    assert prov["git"] == git and prov["stage3_annotation"] == ANNOTATION
    assert prov["output_sha256"] == {f: a22.sha256(out_dir / f) for f in (a22.TCGA_FILE, a22.GNOMAD_FILE)}
    assert prov["input_sha256"] == {name: a22.sha256(path) for name, path in inputs.items()}
    counts = prov["counts"]
    assert counts["scope"] == "all" and counts["exported_alleles"] == 3 and counts["gnomad_variants"] == 1
    assert counts["carriers_bin"] == {"0": 2, "3-4": 1} and sum(counts["tier"].values()) == 3 and sum(counts["acmg"].values()) == 3
    assert (counts["duplicate_ids"], counts["duplicate_ids_disagreeing"]) == (0, 0)
    assert (out_dir / "data_dictionary.tsv").is_file() and not list(out_dir.glob("*.tmp"))
    zr.verify_provenance(prov, out_dir, inputs=inputs)            # the check that scripts/zenodo_release.py build makes accepts it
    panel = a22.write_release(tmp_path / "panel", rows, NONE, NO2018, PANEL, gnomad, scope="panel", inputs=inputs, git=git, annotation=ANNOTATION)
    assert panel["counts"]["scope"] == "panel" and panel["counts"]["exported_alleles"] == 2
    with pytest.raises(zr.ReleaseError, match="--scope panel"):   # and a table of the panel genes only is refused
        zr.verify_provenance(panel, tmp_path / "panel", inputs=inputs)
    (out_dir / a22.TCGA_FILE).write_bytes(b"changed")
    with pytest.raises(zr.ReleaseError, match="does not match its output_sha256"):
        zr.verify_provenance(prov, out_dir, inputs=inputs)


def test_a_gnomad_table_with_an_undocumented_column_is_not_written(tmp_path):
    gnomad = pd.DataFrame([{c: "" for c in GNOMAD_HEADER + ["new_column"]}])
    with pytest.raises(SystemExit, match="new_column"):
        a22.write_release(tmp_path / "data", cand({"id": "37:17:1:C:T", "gene": "BRCA1"}), NONE, NO2018, PANEL, gnomad, scope="all", inputs={},
                          git={"commit": "a" * 40, "dirty": False}, annotation=ANNOTATION)


def test_untracked_files_do_not_make_the_exporting_tree_dirty(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    (repo / "a.txt").write_text("one\n")
    for cmd in (["init", "-q"], ["config", "user.email", "t@example.org"], ["config", "user.name", "t"], ["add", "-A"], ["commit", "-q", "-m", "c"]):
        subprocess.run(["git", "-C", str(repo), *cmd], check=True)
    state = a22.git_state(repo)
    assert state["dirty"] is False and re.fullmatch(r"[0-9a-f]{40}", state["commit"])
    (repo / "release").mkdir()
    (repo / "release" / "table.tsv.gz").write_bytes(b"an exported table, untracked")
    (repo / "notes.txt").write_text("untracked\n")
    assert a22.git_state(repo) == state                              # the data of the export and other new files are not a change of the code
    (repo / "a.txt").write_text("two\n")
    assert a22.git_state(repo)["dirty"] is True                      # a tracked file that differs from the commit is


def test_the_export_covers_the_whole_cohort_by_default_and_has_no_option_that_skips_gnomad():
    assert a22.parser().parse_args([]).scope == "all"
    assert a22.parser().parse_args(["--scope", "panel"]).scope == "panel"
    with pytest.raises(SystemExit):
        a22.parser().parse_args(["--skip-gnomad"])
    with pytest.raises(SystemExit):
        a22.parser().parse_args(["--scope", "everything"])
    assert "skip-gnomad" not in (ROOT / "analysis" / "A22_export_comprehensive_reclassification.py").read_text()


# ---------------------------------------------------------------------------------------------------------------------------------
# the release table and the catalogs of A14 and A14b describe the same alleles in the same way
# ---------------------------------------------------------------------------------------------------------------------------------
RELEASE_DIR = ROOT / "release" / "data"
RELEASE_TABLE = RELEASE_DIR / a22.TCGA_FILE
CATALOGS = [ROOT / "results" / "catalog" / "germline_plp_catalog_2026.tsv", ROOT / "results" / "catalog" / "germline_variant_atlas_2026_enriched.tsv"]
# the columns that the catalogs and the release table both hold, besides the allele id that joins them
SHARED_FIELDS = ["variant_id_grch38", "gene", "moi_class", "primary_dominant_set", "transcript", "consequence", "hgvsc", "hgvsp", "hgvsp_one_letter", "acmg",
                 "acmg_criteria", "clinvar_sig", "clinvar_review", "gnomad_max_af", "revel", "spliceai_max", "tier", "tier_basis", "carriers_bin",
                 "in_2018_catalog", "class_2018"]
NUMERIC_FIELDS = {"gnomad_max_af", "revel", "spliceai_max"}


def disagreements(catalog: pd.DataFrame, release: pd.DataFrame) -> dict[str, int]:
    """By column, the number of alleles of the catalog whose value differs in the release table; "missing" counts alleles that it lacks.

    Both tables are read as text. Numbers are equal when they agree to a relative 1e-6 (the catalogs round the scores they print).
    """
    merged = catalog.merge(release, on="variant_id_grch37", how="left", suffixes=("_cat", "_rel"), indicator=True)
    problems = {}
    if (merged["_merge"] == "left_only").any():
        problems["missing"] = int((merged["_merge"] == "left_only").sum())
    both = merged[merged["_merge"] == "both"]
    for col in SHARED_FIELDS:
        a, b = both[col + "_cat"], both[col + "_rel"]
        same = a == b
        if col in NUMERIC_FIELDS:
            x, y = pd.to_numeric(a, errors="coerce"), pd.to_numeric(b, errors="coerce")
            same = same | (x.notna() & y.notna() & ((x - y).abs() <= 1e-9 + 1e-6 * y.abs()))
        if not same.all():
            problems[col] = int((~same).sum())
    return problems


def agreement_frames(values: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """A catalog and a release table of two alleles that agree, with `values` replacing columns of the second allele in the release table."""
    base = {c: ["x", "y"] for c in SHARED_FIELDS}
    base |= {"variant_id_grch37": ["37:1:1:C:T", "37:1:2:C:T"], "gnomad_max_af": ["0.0001", ""], "revel": ["0.5", "0.25"], "spliceai_max": ["0", "0.5"]}
    catalog = pd.DataFrame(base)
    release = catalog.assign(extra=["e1", "e2"])
    for col, value in values.items():
        release.loc[1, col] = value
    return catalog, pd.concat([release, release.assign(variant_id_grch37=["37:1:3:C:T", "37:1:4:C:T"])], ignore_index=True)


def test_the_agreement_check_notices_each_kind_of_difference():
    assert disagreements(*agreement_frames({})) == {}
    assert disagreements(*agreement_frames({"revel": "0.2500000001"})) == {}                 # a rounded score is the same score
    assert disagreements(*agreement_frames({"revel": "0.26"})) == {"revel": 1}
    assert disagreements(*agreement_frames({"carriers_bin": "3-4"})) == {"carriers_bin": 1}
    assert disagreements(*agreement_frames({"hgvsp": ""})) == {"hgvsp": 1}                    # an annotation that went missing
    assert disagreements(*agreement_frames({"gnomad_max_af": "0"})) == {"gnomad_max_af": 1}   # a blank frequency is not a frequency of 0
    catalog, release = agreement_frames({})
    assert disagreements(catalog, release[release["variant_id_grch37"] != "37:1:2:C:T"]) == {"missing": 1}


@pytest.mark.parametrize("catalog", CATALOGS, ids=[p.name for p in CATALOGS])
def test_the_release_table_agrees_with_the_catalog_on_every_shared_field(catalog):
    if not (RELEASE_TABLE.is_file() and catalog.is_file()):
        pytest.skip("release/data (the controlled-access export) or the catalog is not on this machine")
    cat = pd.read_csv(catalog, sep="\t", dtype=str, keep_default_na=False)
    ids = set(cat["variant_id_grch37"])
    parts = [c[c["variant_id_grch37"].isin(ids)] for c in pd.read_csv(RELEASE_TABLE, sep="\t", dtype=str, keep_default_na=False, chunksize=25_000)]
    rel = pd.concat(parts, ignore_index=True)
    assert cat["variant_id_grch37"].is_unique and rel["variant_id_grch37"].is_unique
    assert set(SHARED_FIELDS) <= set(cat.columns) and set(SHARED_FIELDS) <= set(rel.columns)    # a renamed column must not shrink the check
    assert disagreements(cat, rel) == {}
    assert len(rel) == len(cat)


def test_the_exported_tables_pass_the_identifier_guard_and_the_exact_count_audit():
    files = [RELEASE_DIR / name for name in (a22.TCGA_FILE, "data_dictionary.tsv", "provenance.json")]
    if not all(f.is_file() for f in files):
        pytest.skip("release/data (the controlled-access export) is not on this machine")
    cohort = guard.COHORT_LIST
    assert guard.scan_paths(files, cohort_list=cohort) == []
    assert zr.audit_release(files, guard.load_cohort(cohort) if cohort.is_file() else frozenset()) == []
