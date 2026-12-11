"""Tests of submission/build.sh that need no data: it runs in a scratch tree with a stub interpreter.

The defects guarded here: an empty array expanded under `set -u` aborts the macOS bash 3.2 after the manuscript was built,
a failed build left a BUILD.txt of an earlier run, and BUILD.txt hashed the controlled-access per-case result tables and the gitignored Word and PDF files.
"""
from __future__ import annotations

import os
import re
import shutil
import stat
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
BUILD_SH = ROOT / "submission" / "build.sh"
# submission/ is not part of the public source archive of the data release
pytestmark = pytest.mark.skipif(not BUILD_SH.exists(), reason="submission/build.sh is not in this checkout")

# macOS ships bash 3.2 as /bin/bash, the shell in which the empty-array defect showed; elsewhere any bash will do
BASH = "/bin/bash" if Path("/bin/bash").exists() else (shutil.which("bash") or "bash")
PRIVATE = ["A2_reclassification_variants.tsv", "A4_second_hits_main.tsv", "A5_carrier_expression_main.tsv", "A12_biallelic_cases_main.tsv"]
PUBLIC_RESULTS = ["A0_pipeline_counts.json", "A1_carrier_frequency_main.tsv", "A12_recessive_biallelic_main.tsv", "A4_second_hit_summary_main.tsv", "A5_summary_main.json"]
SUBMISSION_FILES = [
    "manuscript.template.md", "build_manuscript.py", "build_supplementary_tables.py",
    "figures/make_figures.py", "figures/make_expansion_figures.py", "figures/supp_figures.py", "figures/figure_data.py",
    "manuscript.md", "manuscript_with_figures.md", "Supplemental_Tables_S1-S8.xlsx",
    "DataS1_variant_catalog.tsv", "DataS2_variant_atlas_2026_enriched.tsv", "DataS3_panel_loh_wgd_lookup_2026.tsv",
    "figures/Figure1.png", "figures/Figure2.png",
]


def make_tree(tmp_path: Path) -> Path:
    """A repository tree with every file that build.sh hashes (empty), the four private tables, and a copy of the real build.sh."""
    for rel in SUBMISSION_FILES:
        (tmp_path / "submission" / rel).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / "submission" / rel).write_text("content of " + rel + "\n")
    (tmp_path / "analysis" / "gene_panel").mkdir(parents=True)
    (tmp_path / "analysis" / "gene_panel" / "primary_set_v2.tsv").write_text("gene\n")
    (tmp_path / "results").mkdir()
    for name in PRIVATE + PUBLIC_RESULTS:
        (tmp_path / "results" / name).write_text("stand-in for " + name + "\n")
    shutil.copy(BUILD_SH, tmp_path / "submission" / "build.sh")
    return tmp_path


def run_build(tree: Path, *, py: str = "true", pandoc: str = "/nonexistent", path_prefix: Path | None = None) -> subprocess.CompletedProcess:
    env = dict(os.environ, PY=py, PANDOC=pandoc)
    if path_prefix is not None:
        env["PATH"] = f"{path_prefix}{os.pathsep}{env['PATH']}"
    return subprocess.run([BASH, str(tree / "submission" / "build.sh")], cwd=tree, env=env, capture_output=True, text=True, timeout=120)


def listed_files(build_txt: Path) -> list[str]:
    return [m.group(1) for m in re.finditer(r"^  [0-9a-f]{64}  (\S+)$", build_txt.read_text(), flags=re.M)]


def make_fake_tools(bindir: Path) -> None:
    """A pandoc that writes its -o target and a LaTeX engine that only has to be found on the PATH."""
    bindir.mkdir()
    pandoc = bindir / "pandoc"
    pandoc.write_text(
        '#!/bin/sh\n'
        'if [ "$1" = "--version" ]; then echo "pandoc 0.0 (stand-in)"; echo "a second line"; exit 0; fi\n'
        'while [ $# -gt 0 ]; do if [ "$1" = "-o" ]; then echo built > "$2"; fi; shift; done\n'
    )
    xelatex = bindir / "xelatex"
    xelatex.write_text("#!/bin/sh\nexit 0\n")
    for tool in (pandoc, xelatex):
        tool.chmod(tool.stat().st_mode | stat.S_IXUSR)


def test_build_sh_parses():
    assert subprocess.run([BASH, "-n", str(BUILD_SH)], capture_output=True, text=True).returncode == 0


def test_build_without_word_and_pdf_does_not_abort_and_replaces_a_stale_build_txt(tmp_path):
    tree = make_tree(tmp_path)
    (tree / "submission" / "BUILD.txt").write_text("stale record of an earlier build\n")
    (tree / "submission" / "manuscript.docx").write_text("stale Word file of an earlier build\n")
    (tree / "submission" / "manuscript.pdf").write_text("stale PDF of an earlier build\n")
    done = run_build(tree)
    assert done.returncode == 0, done.stderr
    assert "unbound variable" not in done.stderr
    text = (tree / "submission" / "BUILD.txt").read_text()
    assert "stale record" not in text
    assert "Word: not built" in text and "PDF: not built" in text
    # the Word and PDF files of an earlier build are not described as products of this one
    assert "manuscript.docx" not in text and "manuscript.pdf" not in text
    assert not (tree / "submission" / "BUILD.txt.tmp").exists()


def test_failed_build_leaves_no_build_txt(tmp_path):
    tree = make_tree(tmp_path)
    (tree / "submission" / "BUILD.txt").write_text("stale record of an earlier build\n")
    done = run_build(tree, py="false")
    assert done.returncode != 0
    assert not (tree / "submission" / "BUILD.txt").exists()
    assert not (tree / "submission" / "BUILD.txt.tmp").exists()


def test_missing_tracked_file_fails_without_leaving_a_build_txt(tmp_path):
    tree = make_tree(tmp_path)
    (tree / "submission" / "Supplemental_Tables_S1-S8.xlsx").unlink()
    done = run_build(tree)
    assert done.returncode != 0
    assert not (tree / "submission" / "BUILD.txt").exists()
    assert not (tree / "submission" / "BUILD.txt.tmp").exists()


def test_build_txt_hashes_public_files_and_build_sh_but_no_private_table(tmp_path):
    tree = make_tree(tmp_path)
    done = run_build(tree)
    assert done.returncode == 0, done.stderr
    files = listed_files(tree / "submission" / "BUILD.txt")
    assert "build.sh" in files
    for name in PUBLIC_RESULTS:
        assert f"../results/{name}" in files
    for name in PRIVATE:
        assert not any(f.endswith(name) for f in files), name
    for rel in SUBMISSION_FILES:
        assert rel in files


def test_word_and_pdf_of_this_build_are_listed_as_local_only(tmp_path):
    tree = make_tree(tmp_path)
    fakebin = tmp_path / "fakebin"
    make_fake_tools(fakebin)
    done = run_build(tree, pandoc=str(fakebin / "pandoc"), path_prefix=fakebin)
    assert done.returncode == 0, done.stderr
    text = (tree / "submission" / "BUILD.txt").read_text()
    assert "Word: built with pandoc 0.0 (stand-in)" in text and "PDF: built with xelatex" in text
    tracked_part, local_part = text.split("local-only products of this build")
    assert "manuscript.docx" not in tracked_part and "manuscript.pdf" not in tracked_part
    assert "manuscript.docx" in local_part and "manuscript.pdf" in local_part
    assert "gitignored" in local_part.splitlines()[0]


def test_private_table_list_of_build_sh_is_the_gitignored_per_case_tables():
    script = BUILD_SH.read_text()
    listed = re.search(r"^PRIVATE_TABLES=\(([^)]*)\)", script, flags=re.M)
    assert listed, "build.sh has no PRIVATE_TABLES list"
    assert script.count("PRIVATE_TABLES=(") == 1
    ignored = re.findall(r"^/results/(A\S+\.tsv)$", (ROOT / ".gitignore").read_text(), flags=re.M)
    assert sorted(listed.group(1).split()) == sorted(ignored) == sorted(PRIVATE)


def test_build_txt_hashes_every_python_file_of_the_build():
    tracked = re.search(r"^TRACKED=\((.*?)^\)", BUILD_SH.read_text(), flags=re.M | re.S).group(1).split()
    scripts = sorted(str(f.relative_to(ROOT / "submission")) for f in [*(ROOT / "submission").glob("*.py"), *(ROOT / "submission" / "figures").glob("*.py")])
    assert scripts and [s for s in scripts if s not in tracked] == []
