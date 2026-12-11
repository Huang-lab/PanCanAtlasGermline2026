"""Checks that keep the pipeline scripts, their documentation and the analysis code in step.

They read only tracked files: no network, no controlled-access data.
"""
from __future__ import annotations

import ast
import hashlib
import importlib.util
import inspect
import json
import re
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS = ROOT / "scripts"


def load(rel: str, name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_lof_definitions_agree():
    import common
    from annot_lib import LOF

    assert LOF == set(common.LOF_PATTERN.split("|"))


def test_panel_rename_maps_agree_and_are_defined_once_under_scripts():
    import common
    from annot_lib import PANEL_RENAMES

    assert PANEL_RENAMES == common.PANEL_RENAMES
    copies = [p.name for p in sorted(SCRIPTS.iterdir()) if p.suffix in (".py", ".sh") and p.name != "annot_lib.py"
              and re.search(r"""["']TNFRSF6["']\s*:""", p.read_text())]
    assert not copies, copies


def test_cptac_studies_list_each_pan_can_atlas_study_before_its_legacy_study():
    tags = [tag for tag, _, _ in load("scripts/12_fetch_cptac_tcga_ms.py", "cptac").STUDIES]
    legacy = [t for t in tags if t.endswith("_legacy")]
    assert legacy
    for tag in legacy:
        assert tags.index(tag.removesuffix("_legacy")) < tags.index(tag)


def test_downloader_sets_match_the_directories_that_the_scripts_read():
    dl = load("scripts/download_open_pancanatlas.py", "dl")
    (main_dir, main_files), (anc_dir, anc_files) = dl.SETS["main"], dl.SETS["ancillary"]
    assert main_dir == ROOT / "data/public/pancanatlas"
    assert anc_dir == ROOT / "data/public/pancanatlas_ancillary"
    assert (len(main_files), len(anc_files)) == (9, 20)
    assert not set(main_files) & set(anc_files)
    assert len(set(main_files.values()) | set(anc_files.values())) == 29  # one GDC file id per file
    wanted: dict[str, set[str]] = {"PUB": set(), "ANC": set()}
    for path in sorted(SCRIPTS.glob("*.py")):
        for var, name in re.findall(r'\b(PUB|ANC) / "([^"]+)"', path.read_text()):
            wanted[var].add(name)
    assert wanted["PUB"] and wanted["ANC"]
    assert wanted["PUB"] <= set(main_files), sorted(wanted["PUB"] - set(main_files))
    assert wanted["ANC"] <= set(anc_files), sorted(wanted["ANC"] - set(anc_files))


def test_downloader_select_maps_arguments_to_sets(monkeypatch, capsys):
    dl = load("scripts/download_open_pancanatlas.py", "dl")
    both = dl.select([])
    assert {k: len(v) for k, v in both.items()} == {"main": 9, "ancillary": 20}
    assert set(dl.select(["ancillary"])) == {"ancillary"}
    assert dl.select(["TCGA-CDR-SupplementalTableS1.xlsx"]) == {"main": ["TCGA-CDR-SupplementalTableS1.xlsx"]}
    with pytest.raises(ValueError):
        dl.select(["no_such_file"])
    monkeypatch.setattr(sys, "argv", ["download_open_pancanatlas.py", "no_such_file"])
    assert dl.main() == 2  # refused before anything is downloaded
    assert "no_such_file" in capsys.readouterr().err


def test_downloader_checksum_file_lists_the_present_files_of_one_set(tmp_path):
    dl = load("scripts/download_open_pancanatlas.py", "dl")
    (tmp_path / "b.txt").write_bytes(b"bb")
    (tmp_path / "a.txt").write_bytes(b"a")
    dl.write_sums(tmp_path, {"b.txt": "id-b", "a.txt": "id-a", "missing.txt": "id-m"})
    assert (tmp_path / "SHA256SUMS").read_text().splitlines() == [
        f"{hashlib.sha256(b'a').hexdigest()}  a.txt", f"{hashlib.sha256(b'bb').hexdigest()}  b.txt"]


def test_liftover_python_and_shell_share_one_fasta_variable(monkeypatch):
    lift = load("scripts/02_liftover_sites.py", "lift")
    shell = (SCRIPTS / "02_run_liftover.sh").read_text()
    default = re.search(r'^GRCH38_FASTA="\$\{GRCH38_FASTA:-\$HOME/([^}]+)\}"$', shell, re.M)
    assert default and Path.home() / default.group(1) == lift.DEFAULT_GRCH38_FASTA
    monkeypatch.delenv("GRCH38_FASTA", raising=False)
    assert lift.fasta_index_path() == lift.DEFAULT_GRCH38_FASTA.with_name(lift.DEFAULT_GRCH38_FASTA.name + ".fai")
    monkeypatch.setenv("GRCH38_FASTA", "/somewhere/ref.fa")
    assert lift.fasta_index_path() == Path("/somewhere/ref.fa.fai")
    for path in SCRIPTS.iterdir():
        if path.suffix in (".py", ".sh"):
            assert not re.search(r"GRCH38_FAI\b", path.read_text()), path.name


def test_the_stage_runner_reads_two_chromosomes_at_a_time_unless_told_otherwise():
    text = (SCRIPTS / "run_stage3_to_5.sh").read_text()
    assert 'JOBS="${JOBS:-2}"' in text
    assert re.search(r'05_extract_carriers\.py .*"\$JOBS"', text)


def test_every_script_is_documented_and_every_documented_script_exists():
    readme = (SCRIPTS / "README.md").read_text()
    present = {p.name for p in SCRIPTS.iterdir() if p.suffix in (".py", ".sh")}
    assert not [name for name in sorted(present) if name not in readme]
    named_in_scripts_readme = set(re.findall(r"`([A-Za-z0-9_]+\.(?:py|sh))[ `]", readme))
    named_in_data_readme = set(re.findall(r"scripts/([A-Za-z0-9_]+\.(?:py|sh))", (ROOT / "data/README.md").read_text()))
    assert named_in_scripts_readme and named_in_data_readme
    assert not named_in_scripts_readme - present, sorted(named_in_scripts_readme - present)
    assert not named_in_data_readme - present, sorted(named_in_data_readme - present)


def test_removed_scripts_are_no_longer_referenced_where_the_pipeline_lives():
    removed = "09_fetch_mavedb" + "_v2"
    hits = [str(p.relative_to(ROOT)) for p in [*SCRIPTS.iterdir(), *(ROOT / "tests").glob("*.py"), ROOT / "data/README.md"]
            if p.is_file() and removed in p.read_text(errors="ignore")]
    assert not hits, hits


def test_candidate_rule_thresholds_in_the_docstring_are_the_coded_ones():
    cand = load("scripts/04_select_candidates.py", "cand")
    tree = ast.parse(inspect.getsource(cand.site_reasons))
    coded = {n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float)}
    assert coded == {0.005, 0.001, 0.05, 0.2}
    assert coded <= {float(x) for x in re.findall(r"\d+\.\d+", cand.__doc__)}


def test_gene_and_set_counts_in_the_fetcher_docstrings_match_their_lists():
    af = load("scripts/11_fetch_alphafold_structures.py", "af")
    assert int(re.search(r"for (\d+) core", af.__doc__).group(1)) == len(af.GENE_UNIPROT)
    assert int(re.search(r"(\d+) AlphaFold models", af.__doc__).group(1)) == len(af.GENE_UNIPROT) - len(af.EXP_FALLBACK)
    assert int(re.search(r"(\d+) experimental", af.__doc__).group(1)) == len(af.EXP_FALLBACK)
    mv = load("scripts/09_fetch_mavedb.py", "mv")
    assert int(re.search(r"(\d+) score sets of", mv.__doc__).group(1)) == len(mv.URNS) == len(set(mv.URNS))


def test_alphamissense_docstring_counts_match_the_tracked_panel():
    am = load("scripts/10_fetch_alphamissense_panel.py", "am")
    panel = set((ROOT / "analysis/gene_panel/gene_panel_2026.genes.txt").read_text().split()) | {"GBA1", "FAS"}
    distinct = {am.PANEL_RENAMES.get(g, g) for g in panel}
    with_span = set(pd.read_csv(ROOT / "analysis/gene_panel/ensembl115_protein_coding_genes.tsv", sep="\t", header=None, usecols=[4])[4])
    found = re.search(r"has (\d+) distinct genes.*?(\d+) have a span", " ".join(am.__doc__.split()))
    assert found
    assert (int(found.group(1)), int(found.group(2))) == (len(distinct), len(distinct & with_span))


def test_mavedb_urn_list_matches_the_fetched_index():
    folder = ROOT / "data/public/functional_assays"
    if not (folder / "index_v2.json").exists():
        pytest.skip("the MaveDB score sets have not been fetched on this machine")
    mv = load("scripts/09_fetch_mavedb.py", "mv")
    assert set(mv.URNS) == set(json.loads((folder / "index_v2.json").read_text()))
