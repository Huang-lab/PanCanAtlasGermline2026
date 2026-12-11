"""Behaviour of the stage 4b merge and of the reference fetchers, with the network and the controlled-access data replaced by fakes."""
from __future__ import annotations

import gzip
import importlib.util
import json
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
HEADER = "id\tsample\tpatient\tgt\tzygosity\tref_reads\talt_reads\tdepth\tgq\tvaf\n"


def load(rel: str, name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def write_gz(path: Path, text: str) -> None:
    with gzip.open(path, "wt") as fh:
        fh.write(text)


# stage 4b -------------------------------------------------------------------------------------------------------------------------

def test_merge_joins_the_chromosome_files_in_order_and_deletes_them_afterwards(tmp_path):
    extract = load("scripts/05_extract_carriers.py", "extract")
    write_gz(tmp_path / "carriers.X.tsv.gz", HEADER + "x1\n")
    write_gz(tmp_path / "carriers.2.tsv.gz", HEADER + "b1\nb2\n")
    write_gz(tmp_path / "carriers.1.tsv.gz", HEADER + "a1\n")
    merged = extract.merge_chromosome_files(tmp_path)
    assert merged == tmp_path / "carriers.tsv.gz"
    with gzip.open(merged, "rt") as fh:
        assert fh.read() == HEADER + "a1\nb1\nb2\nx1\n"
    assert [p.name for p in tmp_path.iterdir()] == ["carriers.tsv.gz"]


def test_a_failed_merge_keeps_every_chromosome_file(tmp_path, monkeypatch):
    extract = load("scripts/05_extract_carriers.py", "extract")
    write_gz(tmp_path / "carriers.1.tsv.gz", HEADER + "a1\n")
    write_gz(tmp_path / "carriers.2.tsv.gz", HEADER + "b1\n")
    real_replace = Path.replace

    def replace(self, target):
        if self.name == "carriers.tsv.gz.tmp":
            raise OSError("No space left on device")
        return real_replace(self, target)

    monkeypatch.setattr(Path, "replace", replace)
    with pytest.raises(OSError):
        extract.merge_chromosome_files(tmp_path)
    assert (tmp_path / "carriers.1.tsv.gz").exists()
    assert (tmp_path / "carriers.2.tsv.gz").exists()
    assert not (tmp_path / "carriers.tsv.gz").exists()


def test_a_chromosome_without_candidates_drops_the_stale_file_of_an_interrupted_run(tmp_path):
    extract = load("scripts/05_extract_carriers.py", "extract")
    stale = tmp_path / "carriers.5.tsv.gz"
    write_gz(stale, HEADER + "stale\n")
    assert extract.one_chrom(("5", set(), str(tmp_path))) == ("5", 0, 0)
    assert not stale.exists()


def test_stage_4b_runs_two_chromosomes_at_a_time_unless_told_otherwise(tmp_path, monkeypatch):
    extract = load("scripts/05_extract_carriers.py", "extract")
    write_gz(tmp_path / "candidates.tsv.gz", "id\tgene\n")
    seen: list[int] = []

    class Pool:
        def __init__(self, max_workers):
            seen.append(max_workers)

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def map(self, fn, items):
            return map(fn, items)

    monkeypatch.setattr(extract, "ProcessPoolExecutor", Pool)
    argv = ["05_extract_carriers.py", str(tmp_path / "candidates.tsv.gz"), str(tmp_path / "out")]
    monkeypatch.setattr(sys, "argv", argv)
    assert extract.main() == 0
    monkeypatch.setattr(sys, "argv", [*argv, "5"])
    assert extract.main() == 0
    assert seen == [2, 5]


# panel genes without a span -------------------------------------------------------------------------------------------------------

def write_panel_files(root: Path, panel_genes: list[str], panel_file: str, ensembl_rows: list[str]) -> None:
    folder = root / "analysis/gene_panel"
    folder.mkdir(parents=True)
    (folder / panel_file).write_text("\n".join(panel_genes) + "\n")
    (folder / "ensembl115_protein_coding_genes.tsv").write_text("".join(row + "\n" for row in ensembl_rows))


ENSEMBL_ROWS = ["1\t1000\t2000\t+\tAAA", "2\t5000\t6000\t-\tGBA1", "3\t7000\t8000\t+\tFAS", "X\t9000\t9500\t+\tXXX"]


def test_alphamissense_names_the_panel_genes_that_it_cannot_scan(tmp_path, monkeypatch, capsys):
    am = load("scripts/10_fetch_alphamissense_panel.py", "am")
    # GBA and TNFRSF6 are the 2018 symbols of GBA1 and FAS and must not be reported
    write_panel_files(tmp_path, ["AAA", "GBA", "NOSPAN", "TNFRSF6", "XXX"], "gene_panel_2026.genes.txt", ENSEMBL_ROWS)
    monkeypatch.setattr(am, "ROOT", tmp_path)
    intervals = am.load_panel_intervals()
    assert capsys.readouterr().out.strip().endswith("not scanned: NOSPAN")
    assert set(intervals) == {"chr1", "chr2", "chr3", "chrX"}


def test_alphamissense_is_silent_when_every_panel_gene_has_a_span(tmp_path, monkeypatch, capsys):
    am = load("scripts/10_fetch_alphamissense_panel.py", "am")
    write_panel_files(tmp_path, ["AAA", "GBA", "TNFRSF6", "XXX"], "gene_panel_2026.genes.txt", ENSEMBL_ROWS)
    monkeypatch.setattr(am, "ROOT", tmp_path)
    am.load_panel_intervals()
    assert capsys.readouterr().out == ""


def test_gnomad_window_builder_names_the_panel_genes_without_a_window(tmp_path):
    script = (ROOT / "scripts/05_fetch_gnomad_panel.sh").read_text()
    snippet = re.search(r"<<'PY'\n(.*?)\nPY\n", script, re.S).group(1)
    code = tmp_path / "windows.py"
    code.write_text(snippet)
    (tmp_path / "scripts").symlink_to(ROOT / "scripts")  # the snippet imports annot_lib from <root>/scripts
    write_panel_files(tmp_path, ["gene", "AAA", "GBA", "NOWINDOW", "TNFRSF6", "XXX"], "gene_panel_2026.tsv", ENSEMBL_ROWS)
    out = tmp_path / "out"
    (out / "regions").mkdir(parents=True)
    run = subprocess.run([sys.executable, "-I", str(code), str(tmp_path), str(out), "25"], capture_output=True, text=True, check=True)
    assert run.stdout.splitlines()[0] == "4 genes in 4 chromosomes"
    assert run.stdout.strip().endswith("not fetched: NOWINDOW")
    assert (out / "regions/chr1.bed").read_text() == "chr1\t974\t2025\tAAA\n"


# AlphaFold ------------------------------------------------------------------------------------------------------------------------

def test_alphafold_pdb_is_written_through_a_temporary_file(tmp_path, monkeypatch):
    af = load("scripts/11_fetch_alphafold_structures.py", "af")
    target = tmp_path / "AAA_P00001_canonical.pdb"
    real_replace = Path.replace

    def interrupted(self, _destination):
        raise OSError("interrupted")

    monkeypatch.setattr(Path, "replace", interrupted)
    with pytest.raises(OSError):
        af.write_atomic(target, b"ATOM" * 500)
    assert not target.exists()  # no partial file under the final name, so the next run fetches it again
    monkeypatch.setattr(Path, "replace", real_replace)
    af.write_atomic(target, b"ATOM" * 500)
    assert af.have_pdb(target)
    assert not list(tmp_path.glob("*.tmp"))


def fake_alphafold(tmp_path: Path, monkeypatch, failing_fetch: str | None, empty_parse: str | None):
    af = load("scripts/11_fetch_alphafold_structures.py", "af")
    monkeypatch.setattr(af, "GENE_UNIPROT", {"AAA": "P00001", "BBB": "P00002", "CCC": "P00003"})
    monkeypatch.setattr(af, "EXP_FALLBACK", {})
    monkeypatch.setattr(af, "PDB_DIR", tmp_path / "pdb")
    monkeypatch.setattr(af, "FEAT_OUT", tmp_path / "features.parquet")
    monkeypatch.setattr(af.time, "sleep", lambda _seconds: None)

    def fetch_canonical(gene, acc, pdb_path):
        if gene == failing_fetch:
            return "HTTP 500"
        pdb_path.write_bytes(b"ATOM" * 500)
        return None

    def parse_pdb_features(pdb_path, gene, uniprot, chain_filter=None, is_experimental=False):
        if gene == empty_parse:
            return pd.DataFrame()
        return pd.DataFrame({"gene": [gene], "residue": [1]})

    monkeypatch.setattr(af, "fetch_canonical", fetch_canonical)
    monkeypatch.setattr(af, "parse_pdb_features", parse_pdb_features)
    return af


def test_alphafold_reports_the_failed_genes_and_writes_no_table(tmp_path, monkeypatch, capsys):
    af = fake_alphafold(tmp_path, monkeypatch, failing_fetch="BBB", empty_parse="CCC")
    assert af.main() == 1
    err = capsys.readouterr().err
    assert "BBB: AlphaFold P00002: HTTP 500" in err
    assert "CCC: no residues" in err
    assert "AAA" not in err
    assert not (tmp_path / "features.parquet").exists()


def test_alphafold_writes_the_table_when_every_gene_succeeds(tmp_path, monkeypatch):
    af = fake_alphafold(tmp_path, monkeypatch, failing_fetch=None, empty_parse=None)
    assert af.main() == 0
    assert sorted(pd.read_parquet(tmp_path / "features.parquet")["gene"]) == ["AAA", "BBB", "CCC"]


def test_alphafold_returns_the_last_error_when_every_attempt_fails(tmp_path, monkeypatch):
    af = load("scripts/11_fetch_alphafold_structures.py", "af")
    monkeypatch.setattr(af.time, "sleep", lambda _seconds: None)

    def fetch_json(url):
        raise OSError("connection reset")

    monkeypatch.setattr(af, "fetch_json", fetch_json)
    target = tmp_path / "AAA_P00001_canonical.pdb"
    assert af.fetch_canonical("AAA", "P00001", target) == "connection reset"
    assert not target.exists()


# MaveDB ---------------------------------------------------------------------------------------------------------------------------

def test_mavedb_lists_the_sets_it_could_not_fetch_and_exits_with_one(tmp_path, monkeypatch, capsys):
    mv = load("scripts/09_fetch_mavedb.py", "mv")
    monkeypatch.setattr(mv, "OUT", tmp_path)
    monkeypatch.setattr(mv, "INDEX", tmp_path / "index_v2.json")
    monkeypatch.setattr(mv, "URNS", ["urn:mavedb:1-a-1", "urn:mavedb:2-a-1"])
    calls: list[str] = []

    def get(url, attempts=5):
        calls.append(url)
        if "urn:mavedb:2-a-1" in url:
            raise RuntimeError("HTTP 500")
        if url.endswith("/scores"):
            return b"accession,score\n" + b"x,1\n" * 400
        return json.dumps({"title": "T", "targetGenes": [{"name": "GENE1"}], "numVariants": 400, "abstractText": "a"}).encode()

    monkeypatch.setattr(mv, "get", get)
    assert mv.main() == 1
    assert "urn:mavedb:2-a-1: HTTP 500" in capsys.readouterr().err
    assert list(json.loads((tmp_path / "index_v2.json").read_text())) == ["urn:mavedb:1-a-1"]
    assert (tmp_path / "urn_mavedb_1-a-1.csv").exists()
    assert not (tmp_path / "urn_mavedb_2-a-1.csv").exists()
    assert not list(tmp_path.glob("*.tmp"))
    # a second run asks again only for the set that is missing
    calls.clear()
    assert mv.main() == 1
    assert calls and not any("urn:mavedb:1-a-1" in url for url in calls)


# CPTAC ----------------------------------------------------------------------------------------------------------------------------

def test_cptac_merge_keeps_the_pan_can_atlas_value_over_the_legacy_one(tmp_path, monkeypatch):
    cptac = load("scripts/12_fetch_cptac_tcga_ms.py", "cptac")
    rows = {
        "brca_tcga_pan_can_atlas_2018_protein_quantification": [("TCGA-AA-0003", 3.0)],
        "ov_tcga_pan_can_atlas_2018_protein_quantification": [("TCGA-AA-0001", 1.0)],
        "ov_tcga_protein_quantification": [("TCGA-AA-0001", 9.0), ("TCGA-AA-0002", 2.0)],
    }

    def api_req(path, payload=None):
        if path.startswith("/genes/fetch"):
            return [{"entrezGeneId": 672, "hugoGeneSymbol": "BRCA1"}]
        if path.endswith("/sample-lists"):
            return [{"sampleListId": path.split("/")[2] + "_protein_quantification"}]
        if path.startswith("/sample-lists/"):
            return {"sampleIds": ["s"]}
        profile = path.split("/")[2]
        return [{"patientId": p, "sampleId": p + "-01", "entrezGeneId": 672, "value": v} for p, v in rows.get(profile, [])]

    monkeypatch.setattr(cptac, "api_req", api_req)
    monkeypatch.setattr(cptac, "OUT", tmp_path / "cptac.parquet")
    monkeypatch.setattr(sys, "argv", ["12_fetch_cptac_tcga_ms.py"])
    assert cptac.main() == 0
    table = pd.read_parquet(tmp_path / "cptac.parquet")
    assert table.loc["TCGA-AA-0001", "BRCA1"] == 1.0  # the legacy study says 9.0
    assert table.loc["TCGA-AA-0002", "BRCA1"] == 2.0  # only the legacy study has this patient
    assert table.loc["TCGA-AA-0003", "BRCA1"] == 3.0
