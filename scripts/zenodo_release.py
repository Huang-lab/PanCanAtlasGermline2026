#!/usr/bin/env python3
"""Build the public data release of this repository and upload it to Zenodo.

One Zenodo record holds
  - the source archive: `git archive` of one commit (code, tests, aggregate results, catalogs, portal); the `submission/` directory (the
    manuscript text, its figures and supplemental tables, and the code that builds them) is left out unless --include-manuscript is given, and
    the `archive/` directory (the superseded first version with its first manuscript and its unsanitized variant tables) is never included,
  - the variant-level reclassification tables of analysis/A22_export_comprehensive_reclassification.py (release/data/),
  - README.md, data_dictionary.tsv, provenance.json and MANIFEST.sha256.

Nothing that links a case to a germline variant goes in, and no table of variants gives an exact count of carriers below 3 for any allele.
Three tables of results that list alleles with at least 3 carriers also count, per allele, the carriers whose tumor shows a feature and the
cancer types among them; these parts of a group of 3 or more carriers may be 1 or 2 (GROUP_PARTS).
Every file is scanned with scripts/check_no_case_identifiers.py (containers member by member, file names included) and audited for exact
counts of 1 or 2 in the columns of every table of variants when the release is built, before it is uploaded and again before it is published;
the data tables are also held to the column and bin rules of the exporter, and provenance.json must match the files it describes.
The short cohort identifiers are checked against data/controlled_derived/samples.txt, so these commands refuse to run on a machine without
that list unless --no-cohort-list says that the short-id layer may stay inactive.

  build    assemble release/<version>/ from a commit and release/data/
  check    scan and verify an assembled release directory
  upload   create or update a DRAFT on Zenodo and upload the files; this never publishes
  status   show the draft or record on Zenodo
  publish  publish the reviewed draft; this registers a DOI and cannot be undone, so it needs --yes

Order of use.
A draft reserves the DOI of its record, so a README that names the DOI can only be built after the draft exists.
  python3 -I analysis/A22_export_comprehensive_reclassification.py                              # --scope all is the default, the release needs it
  python3 -I scripts/zenodo_release.py build --version 2.0.0                                     # a first build names no DOI
  python3 -I scripts/zenodo_release.py upload --version 2.0.0 --sandbox                          # rehearsal on sandbox.zenodo.org (own account and token)
  python3 -I scripts/zenodo_release.py upload --version 2.0.0                                    # DRAFT on zenodo.org; prints the DOI that it reserved
  python3 -I scripts/zenodo_release.py build --version 2.0.0 --doi 10.5281/zenodo.NNNNNNNN --force   # the same release, now naming that DOI
  python3 -I scripts/zenodo_release.py upload --version 2.0.0 --deposition-id <id of the draft>  # replaces README.md, provenance.json and MANIFEST.sha256
  python3 -I scripts/zenodo_release.py publish --version 2.0.0 --yes                             # after reviewing the draft at the printed link
A later version is a new build (build --version 2.1.0, no --doi), uploaded with --new-version-of <id of the published record>; then the DOI
steps above follow for the new draft.
A published version is never uploaded again.

The token is read from ZENODO_TOKEN (ZENODO_SANDBOX_TOKEN with --sandbox) or from ~/.config/zenodo/token (token.sandbox), which must not be
readable by others.
It needs the scopes deposit:write and deposit:actions.
It is sent only to the Zenodo host in use, only in the Authorization header (never on a redirect; a redirect to another host is refused), and
is never printed or written to the state file.
Only the Python standard library is used for the transfer.
"""
from __future__ import annotations

import argparse
import functools
import hashlib
import http.client
import importlib.util
import io
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote, urljoin, urlparse

ROOT = Path(__file__).resolve().parent.parent  # the repository that build() archives by default
TOOL_ROOT = ROOT  # where this tool and the exporter live; unlike ROOT it is never redirected
sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_no_case_identifiers as guard  # noqa: E402

PREFIX = "PanCanAtlasGermline2026"
RELEASE_DIR = ROOT / "release"
DATA_DIR = RELEASE_DIR / "data"
METADATA = ROOT / ".zenodo.json"
PRODUCTION = "https://zenodo.org"
SANDBOX = "https://sandbox.zenodo.org"
USER_AGENT = "zenodo-release-uploader/1.0"  # generic on purpose: no account name or contact detail is sent
MAX_BYTES = 50 * 1024**3  # per record, and per file, on Zenodo unless a larger quota was granted
MAX_FILES = 100
TABLES = ["tcga_candidate_reclassification_2026.tsv.gz", "gnomad_v4.1_panel_reclassification_2026.tsv.gz"]
DATA_FILES = [*TABLES, "data_dictionary.tsv", "provenance.json"]
# The manuscript and everything that builds or accompanies it (text, figures, supplemental tables, the copies of Data S1 to S3, the build scripts)
# live in submission/ and stay out of the source archive, because the manuscript is released separately; --include-manuscript keeps the directory.
# The Data S files are byte copies of the files in results/catalog/, so no data is lost, and tests/test_expansion_2026.py checks the figures
# only where submission/ exists.
MANUSCRIPT_EXCLUDES = ["submission"]
# Never released, with or without --include-manuscript: the superseded first version holds its first manuscript and variant tables from before
# the privacy sanitization (exact carrier counts of 1 with per-variant tumor flags).
NEVER_RELEASED = ["archive"]
VERSION_PATTERN = re.compile(r"[0-9]+\.[0-9]+\.[0-9]+")  # matched with fullmatch: "$" would also accept a trailing newline
MIN_EXACT_COUNT = 3  # README.md: a table that lists variants may give an exact carrier count only from three carriers; below that it is a bin
DOI_PATTERN = re.compile(r"10\.(5281|5072)/zenodo\.[0-9]+")  # a Zenodo DOI (matched with fullmatch); 10.5072 is the sandbox prefix
STATE_NAMES = ("zenodo_state.json", "zenodo_state.sandbox.json")
LOCAL_PATH = re.compile(
    r"/(?:Users|home|sc/arion|hpc/users)/[A-Za-z0-9_.-]+/"
    r"|[A-Za-z]:\\Users\\[A-Za-z0-9_.-]+\\"
    r"|\b(?:wb|aou-rw|fc-secure)-[A-Za-z0-9_-]{4,}"
    r"|\bgs://[A-Za-z0-9_.-]{3,}"
)
PLACEHOLDER = re.compile(r"TO COMPLETE|TODO|FIXME|CHANGEME", re.IGNORECASE)
TOKEN_PATTERN = re.compile(r"[\x21-\x7e]+")  # printable ASCII without white space, matched with fullmatch: what an HTTP header value can hold
REQUIRED_ANNOTATION_KEYS = ("date", "fastvep", "fastvep repo commit")  # provenance["stage3_annotation"]; the README names all three


class ReleaseError(RuntimeError):
    """A problem that the person running the script has to fix; the message is safe to print."""


def validate_version(version: str) -> str:
    """A release version is MAJOR.MINOR.PATCH in digits: it names a directory below release/, so nothing else may pass."""
    if not isinstance(version, str) or not VERSION_PATTERN.fullmatch(version):
        raise ReleaseError(f"{version!r} is not a release version; use digits as in 2.0.0 (MAJOR.MINOR.PATCH)")
    return version


# ---------------------------------------------------------------------------------------------------------------------------------
# build
# ---------------------------------------------------------------------------------------------------------------------------------
def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def md5(path: Path) -> str:
    h = hashlib.md5(usedforsecurity=False)
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def git(*args: str, root: Path = ROOT) -> str:
    res = subprocess.run(["git", "-C", str(root), *args], capture_output=True, text=True)
    if res.returncode != 0:
        raise ReleaseError(f"git {' '.join(args)} failed: {res.stderr.strip()}")
    return res.stdout.strip()


def release_files(rel: Path) -> list[Path]:
    """The files of an assembled release, which are the files that are uploaded (the state files are not)."""
    return sorted(p for p in rel.iterdir() if p.is_file() and p.name not in STATE_NAMES and not p.name.endswith(".tmp"))


def annotation(provenance: dict) -> dict:
    """The annotation provenance of the export (fastVEP version, its commit, the date); a release refuses to be built without them."""
    ann = provenance.get("stage3_annotation")
    missing = [k for k in REQUIRED_ANNOTATION_KEYS if not isinstance(ann, dict) or not str(ann.get(k) or "").strip()]
    if missing:
        raise ReleaseError(f"provenance.json lacks the annotation record {missing} (stage3_annotation); the README names the fastVEP version, so rerun "
                           "analysis/A22_export_comprehensive_reclassification.py on the machine that annotated the cohort")
    return ann


def render_readme(version: str, commit: str, provenance: dict, files: dict[str, str], manuscript_included: bool) -> str:
    """README.md of the record. One sentence per line."""
    counts = provenance.get("counts", {})
    ann = annotation(provenance)
    bins = counts.get("carriers_bin", {})
    n_alleles = counts.get("exported_alleles")
    n_gnomad = counts.get("gnomad_variants")
    doi = (provenance.get("release") or {}).get("doi")
    n_panel, n_other = counts.get("exported_panel_alleles"), counts.get("exported_other_alleles")
    whole_cohort = counts.get("scope") == "all" and isinstance(n_panel, int) and isinstance(n_other, int)
    if whole_cohort:
        tcga_size = f" ({n_alleles:,} alleles: {n_panel:,} in the 186 genes of the 2026 panel and {n_other:,} in other genes)"
    else:
        tcga_size = f" ({n_alleles:,} alleles in the 186 genes of the 2026 panel)" if isinstance(n_alleles, int) else ""
    gnomad_size = f" ({n_gnomad:,} variants)" if isinstance(n_gnomad, int) else ""
    lines = [
        "# Pathogenic germline variants in 10,389 TCGA cancers revisited: data release " + f"v{version}",
        "",
        "This record archives the code, the aggregate results and the variant-level reclassification tables of the 2026 re-analysis of Huang et al., Cell 173:355 (2018).",
        f"It is version {version} of the analysis, built from git commit `{commit}`.",
        *([f"The DOI of this record is `{doi}`, https://doi.org/{doi}."] if doi else []),
        "",
        "## Files",
        "",
        "| File | Content |",
        "| --- | --- |",
    ]
    lines += [f"| `{name}` | {text} |" for name, text in files.items()]
    lines += [
        "",
        "`MANIFEST.sha256` lists the SHA-256 sum of every file; check it with `shasum -a 256 -c MANIFEST.sha256`.",
        "",
        "## The reclassification tables",
        "",
        f"`tcga_candidate_reclassification_2026.tsv.gz` has one row per candidate allele that the 2026 engine evaluated in the cohort{tcga_size}.",
        "Each row gives the allele in GRCh37 and GRCh38, the gene and its mechanism class, the MANE consequence and HGVS names, the ACMG/AMP engine call with its criteria, ClinVar of 2026-11-22, the gnomAD v4.1 frequency, REVEL, SpliceAI, the final tier and its basis, the class of the same allele in the 2018 catalog, and a bin of the number of cases that carry it.",
        "The catalogs of the repository (`results/catalog`) hold the prioritized alleles only; this table adds every other evaluated allele, including variants of uncertain significance and benign calls.",
    ]
    if whole_cohort:
        lines += [
            "In the panel genes an allele is a candidate when it is protein-altering or splice-affecting (including a SpliceAI delta score of 0.20 or more) at a maximum population frequency of 0.5% or less, or has a ClinVar P/LP assertion at 5% or less.",
            "In the other genes (`in_panel` is 0) it is a candidate when it is a high-confidence loss-of-function variant or has a ClinVar P/LP assertion, at a maximum population frequency of 0.1% or less; the column `reason` says which rule applied.",
            "The table lists candidates and is not a list of every variant of the cohort: most other variants of the other genes are not evaluated here.",
        ]
    lines += [
        "",
        f"`gnomad_v4.1_panel_reclassification_2026.tsv.gz` holds the gnomAD v4.1 exome variants of the panel windows{gnomad_size}, classified by the same engine, with allele counts by ancestry group.",
        "It is built from public data only and is the population reference of the analysis; it holds no cases and is not matched to the cohort.",
        "",
        "`data_dictionary.tsv` describes every column.",
        "",
        "## What is not in this record, and why",
        "",
        "The TCGA germline genotypes are controlled-access data (dbGaP phs000178) and stay with the investigators who hold the approval.",
        "This record contains no genotype, no TCGA barcode or other case identifier, and no exact count of carriers below 3 for any allele.",
        "The number of carriers of an allele is given as a bin in the candidate table: 0, 1-2, 3-4 or 5+ (`carriers_bin`), where 0 means that no case of the analysis set carries the allele with a genotype that passes read-level QC.",
        "The aggregate tables of the source archive give an exact count of the cases that carry an allele only from 3 carriers on, and a count of 1 or 2 only as the bin 1-2.",
        "Tables of the source archive that list alleles with at least 3 carriers also give, per allele, the number of those carriers whose tumor shows a feature (for example loss of heterozygosity) and the number of cancer types among them.",
        "Such a part of a group of 3 or more carriers can be 1 or 2; it describes some of the carriers of the group and never a group of fewer than 3.",
        "Per-case tables (the 2018 catalog call by call, second hits and expression per carrier, biallelic cases) and the annotated site-level VCF of the cohort are not released.",
        "Every file was scanned for case identifiers and audited for small exact counts before it was built and again before it was uploaded.",
    ]
    if not manuscript_included:
        lines += ["The `submission/` directory of the repository (the manuscript text, its figures and supplemental tables, and the code that builds them) is not in the source archive; it is released with the manuscript."]
    lines += ["The `archive/` directory (the superseded first version of the analysis, with its first manuscript) is not in the source archive either."]
    lines += [
        "",
        "## Provenance",
        "",
        f"The cohort was annotated with fastVEP ({ann['fastvep']}, repository commit {ann['fastvep repo commit']}) on {ann['date']}.",
        "Re-annotating the same sites with a later fastVEP release can change ACMG/AMP calls, so the version above is the one that produced these tables.",
        "ClinVar is the release of 2026-11-22, the population reference is gnomAD v4.1 exomes, and genes are annotated on the MANE Select or MANE Plus Clinical transcript.",
        "`provenance.json` records the commit, the checksums of the inputs and outputs, and the counts at each filter.",
    ]
    if bins:
        lines += [f"Alleles of the candidate table by carrier bin: {', '.join(f'{k}: {v:,}' for k, v in sorted(bins.items()))}."]
    lines += [
        "",
        "## Licenses and third-party resources",
        "",
        "The files of this record are released under the license shown on the record page.",
        "Some columns are derived from third-party resources that keep their own terms: ClinVar and ClinGen (NCBI and ClinGen terms), gnomAD (gnomAD terms), REVEL and SpliceAI scores (research use; check their terms before any commercial use), and PhyloP.",
        "",
        "## Reproducing and citing",
        "",
        "The analysis cannot be rerun from this record alone, because the cohort genotypes are controlled access; the code, the unit tests and the aggregate results are in the source archive.",
        "The `README.md` inside the source archive explains the pipeline, and `analysis/REVIEW.md` there records the code and method reviews.",
        (f"Please cite this record by its DOI, {doi}, and Huang et al., Cell 173:355 (2018), doi:10.1016/j.cell.2018.03.039." if doi
         else "Please cite this record by its DOI and Huang et al., Cell 173:355 (2018), doi:10.1016/j.cell.2018.03.039."),
        "",
    ]
    return "\n".join(lines)


FILE_DESCRIPTIONS = {
    "README.md": "This description",
    "data_dictionary.tsv": "Every column of the two tables, with its meaning",
    "provenance.json": "Commit, input and output checksums, annotation provenance and counts",
    "tcga_candidate_reclassification_2026.tsv.gz": "Candidate alleles of the cohort with the 2026 ACMG/AMP engine call, final tier, 2018 class and binned carrier count (no case identifiers, carrier counts only as bins)",
    "gnomad_v4.1_panel_reclassification_2026.tsv.gz": "gnomAD v4.1 exome variants of the panel windows classified by the same engine (public data only)",
}


def write_manifest(rel: Path) -> None:
    lines = [f"{sha256(p)}  {p.name}" for p in release_files(rel) if p.name != "MANIFEST.sha256"]
    (rel / "MANIFEST.sha256").write_text("\n".join(lines) + "\n")


@functools.lru_cache(maxsize=1)
def _load_exporter():
    spec = importlib.util.spec_from_file_location("A22", TOOL_ROOT / "analysis" / "A22_export_comprehensive_reclassification.py")
    mod = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(TOOL_ROOT / "analysis"))
    spec.loader.exec_module(mod)
    return mod


def exporter_inputs() -> dict[str, Path]:
    """Where the exporter reads its inputs, by the file names that provenance.json lists under input_sha256."""
    return dict(_load_exporter().input_files())


def verify_provenance(provenance: dict, data_dir: Path, *, inputs: dict[str, Path] | None = None, allow_panel_scope: bool = False) -> None:
    """Refuse an export whose provenance.json does not describe the files at hand.

    The checksums of the output tables must match the tables, the checksums of the inputs must match the inputs on this machine (the tables
    were exported from other data otherwise), the annotation record must be complete, and the export must cover the whole cohort.
    """
    problems: list[str] = []
    out = provenance.get("output_sha256")
    if not isinstance(out, dict) or not out:
        problems.append("provenance.json lists no output_sha256")
        out = {}
    for name in TABLES:
        if name not in out:
            problems.append(f"output_sha256 does not list {name}")
    for name, digest in out.items():
        path = data_dir / name
        if not path.is_file():
            problems.append(f"output_sha256 lists {name}, which is not in {data_dir.name}/")
        elif sha256(path) != digest:
            problems.append(f"{name} does not match its output_sha256 (the table was changed after the export)")
    declared = provenance.get("input_sha256")
    if not isinstance(declared, dict) or not declared:
        problems.append("provenance.json lists no input_sha256")
        declared = {}
    located = exporter_inputs() if inputs is None else inputs
    for name, digest in declared.items():
        path = located.get(name)
        if path is None:
            problems.append(f"input {name} has no known location on this machine")
        elif not Path(path).is_file():
            problems.append(f"input {name} is not on this machine, so its checksum cannot be verified; build where the tables were exported")
        elif sha256(Path(path)) != digest:
            problems.append(f"input {name} changed after the export; rerun analysis/A22_export_comprehensive_reclassification.py")
    scope = (provenance.get("counts") or {}).get("scope")
    if scope not in ("all", "panel"):
        problems.append("provenance.json does not say which scope was exported (counts.scope)")
    elif scope != "all" and not allow_panel_scope:
        problems.append(f"the tables were exported with --scope {scope}, but the release needs --scope all (the default of analysis/A22); "
                        "rerun the export, or pass --allow-panel-scope for a rehearsal")
    try:
        annotation(provenance)
    except ReleaseError as exc:
        problems.append(str(exc))
    if problems:
        raise ReleaseError("provenance.json does not describe these tables:\n  " + "\n  ".join(problems))


def build(version: str, commit: str = "HEAD", *, include_manuscript: bool = False, allow_dirty: bool = False, force: bool = False,
          doi: str | None = None, data_dir: Path | None = None, release_dir: Path | None = None, root: Path | None = None,
          allow_panel_scope: bool = False, inputs: dict[str, Path] | None = None, cohort_list: Path | None = None,
          allow_no_cohort_list: bool = False) -> Path:
    validate_version(version)
    data_dir, release_dir, root = data_dir or DATA_DIR, release_dir or RELEASE_DIR, root or ROOT   # looked up when called, so that they can be redirected
    if doi is not None and not DOI_PATTERN.fullmatch(doi):
        raise ReleaseError(f"{doi!r} is not a Zenodo DOI such as 10.5281/zenodo.24972888 (the DOI that the draft on Zenodo reserved)")
    rel = release_dir / version
    if rel.resolve().parent != release_dir.resolve():
        raise ReleaseError(f"{rel} is not a directory directly below {release_dir}")
    exists = rel.exists() and any(rel.iterdir())
    if exists and not force:
        raise ReleaseError(f"{rel} exists and is not empty; use --force to rebuild it (its Zenodo state file is kept)")
    commit_hash = git("rev-parse", "--verify", f"{commit}^{{commit}}", root=root)
    if git("status", "--porcelain", "--untracked-files=no", root=root) and not allow_dirty:
        raise ReleaseError("tracked files have uncommitted changes; the archive is built from the commit, not from the working tree. Commit first or use --allow-dirty")
    missing = [f for f in DATA_FILES if not (data_dir / f).is_file()]
    if missing:
        raise ReleaseError(f"{data_dir} lacks {missing}; run analysis/A22_export_comprehensive_reclassification.py first")
    provenance = json.loads((data_dir / "provenance.json").read_text())
    verify_provenance(provenance, data_dir, inputs=inputs, allow_panel_scope=allow_panel_scope)
    exported = provenance.get("git") or {}
    if not allow_dirty and (exported.get("dirty") or exported.get("commit") != commit_hash):
        raise ReleaseError(
            f"the tables were exported from {str(exported.get('commit'))[:12]}{' with uncommitted changes' if exported.get('dirty') else ''}, but the release is built from "
            f"{commit_hash[:12]}. Commit first, then rerun analysis/A22_export_comprehensive_reclassification.py so that the tables come from the archived code (or use --allow-dirty for a dry run)")
    if exists:  # --force: clear the previous build only now that every check has passed, keeping the Zenodo state files
        for p in rel.iterdir():
            if p.name not in STATE_NAMES:
                p.unlink() if p.is_file() or p.is_symlink() else shutil.rmtree(p)
    rel.mkdir(parents=True, exist_ok=True)
    archive = rel / f"{PREFIX}-v{version}-source.zip"
    # icase: the file systems of Windows and macOS do not tell Submission/ from submission/, so neither may the exclusion
    pathspec = ["."] + [f":(exclude,icase){p}" for p in [*NEVER_RELEASED, *([] if include_manuscript else MANUSCRIPT_EXCLUDES)]]
    res = subprocess.run(["git", "-C", str(root), "archive", "--format=zip", f"--prefix={PREFIX}-v{version}/", "-o", str(archive), commit_hash, "--", *pathspec],
                         capture_output=True, text=True)
    if res.returncode != 0:
        raise ReleaseError(f"git archive failed: {res.stderr.strip()}")
    for f in DATA_FILES:
        shutil.copyfile(data_dir / f, rel / f)
    # the record's provenance names the release as well as the export
    provenance["release"] = {"version": version, "commit": commit_hash, "source_archive": f"{PREFIX}-v{version}-source.zip", **({"doi": doi} if doi else {})}
    (rel / "provenance.json").write_text(json.dumps(provenance, indent=1) + "\n")
    source_text = "The repository at the commit above: code, unit tests, aggregate results, catalogs and the portal"
    descriptions = {
        "README.md": FILE_DESCRIPTIONS["README.md"],
        archive.name: source_text + (" (without the superseded `archive/`)" if include_manuscript else " (without the manuscript folder `submission/` and the superseded `archive/`)"),
        **{f: FILE_DESCRIPTIONS[f] for f in DATA_FILES},
        "MANIFEST.sha256": "SHA-256 sums of all files",
    }
    (rel / "README.md").write_text(render_readme(version, commit_hash, provenance, descriptions, include_manuscript))
    write_manifest(rel)
    problems = check(rel, cohort_list=cohort_list, allow_no_cohort_list=allow_no_cohort_list)
    if problems:
        raise ReleaseError("the assembled release failed its checks:\n  " + "\n  ".join(problems))
    return rel


# ---------------------------------------------------------------------------------------------------------------------------------
# audit of exact counts
# ---------------------------------------------------------------------------------------------------------------------------------
# A table lists variants when a column names the variant or when chromosome and position columns do. Columns are compared in their
# normalised form: lower case, every run of other characters one underscore (guard.column_key).
VARIANT_KEY = re.compile(
    r"id|variant|variants|variant_?id(_grch3[78]|_hg(19|38))?|var_?id|variation_?id|allele_?id|variant_key|locus|rs_?id|dbsnp"
    r"|hgvs[a-z]*(_[a-z0-9]+)*|protein_change|aa_change|amino_acid_change|mutation|mutation_id"
)
CHROM_COLUMN = re.compile(r"chrom(osome)?|chr|contig|seqname|seqid")
POSITION_COLUMN = re.compile(r"pos|position|bp|coordinate|genomic_position|(pos|position)_(grch3[78]|hg(19|38))|(grch3[78]|hg(19|38))_(pos|position)")
# Integer columns that may hold 1 or 2 because they do not count the cases of the cohort. Anything else that is integer valued in a table of
# variants is a count until shown otherwise, whatever its name (carriers, n_cases, calls, loh_obs, ...). This is the only list of excuses:
# keep it short, and give the reason for every entry.
EXEMPT_COLUMNS = (
    (r"chrom(?:osome)?|chr|contig|strand", "chromosome and strand"),
    (r"(?:\w+_)?(?:pos|position|start|end|stop|length)(?:_\w+)?", "positions and lengths on a sequence"),
    (r"exon|intron|(?:exon|intron)_\w+|n_exons|n_introns", "exon and intron numbers of the transcript (written number/total)"),
    (r"(?:\w+_)?dist(?:ance)?(?:_\w+)?", "distances along the sequence"),
    (r"(?:\w+_)?stars?(?:_\w+)?", "ClinVar review stars, 0 to 4"),
    (r"(?:\w+_)?(?:pts|points)(?:_\w+)?|svc_\w+|damaging|n_damaging", "points of ACMG/AMP criteria and predictors that call damaging: functions of public resources"),
    (r"(?:\w+_)?(?:p|pval|pvalue|q|qval|qvalue|fdr|padj|bonf|bonferroni)(?:_\w+)?", "p-values and q-values (a Bonferroni-adjusted p-value is capped at 1)"),
    (r"in_panel|in_2018_catalog|in_rare_burden_set|in_gnomad_table|in_2018_table", "membership of the allele or its gene in a fixed set, written 0 and 1"),
    (r"n_evidence(?:_\w+)?", "number of evidence lines, 0 to 4; analysis/A10 blanks it for alleles with fewer than 3 carriers, which this audit cannot check"),
    (r"year|\w+_year", "calendar year"),
)
EXEMPT_COLUMN = re.compile("|".join(f"(?:{pattern})" for pattern, _ in EXEMPT_COLUMNS))
# Parts of a group. These tables list alleles with at least 3 carriers. For each row, the group column gives the size of the group, an exact count that
# this audit holds to 3 or more like any other count. The parts are the carriers of that group whose tumor shows a feature (loss of heterozygosity of a
# type, a somatic hit, a protein or RNA estimate that needed copy number) and the number of cancer types among them. A 1 or 2 in a part describes
# some of the carriers of a group of 3 or more and never a group of fewer than 3, so it is allowed here, in these tables only, and only in the rows
# where the group column shows 3 or more. Without its group column in the table a part is audited like any other count.
GROUP_PARTS = {
    "A4c_variant_second_hits_main.tsv": {
        "carriers_seg": ("loh_obs", "del_loh", "cn_loh", "amp_loh", "n_cancers"),
        "carriers_dual": ("somatic_obs", "biallelic_obs"),
    },
    "A5b_rppa_variant_main.tsv": {"carriers": ("n_loh", "n_cancers")},
    "A5b_variant_expression_main.tsv": {"carriers": ("n_loh", "n_cancers")},
}
RESULTS_TABLE = re.compile(r"(?:^|[/:])results/([^/:]+)$")  # the name of a table of results as it is shown: a file, or a member of the source archive
# Allele counts and numbers of the public population reference (gnomAD) are exempt, but only in its own tables or when the column says gnomad
REFERENCE_TABLE = re.compile(r"gnomad", re.IGNORECASE)
REFERENCE_COLUMN = re.compile(r"(?:ac|an|ns|nhomalt|n_hom|n_het|hom|het)(?:_[a-z0-9_]+)?")
GNOMAD_COLUMN = re.compile(r"gnomad\w*")
UNAUDITABLE_SUFFIXES = (".vcf", ".bcf", ".bam", ".cram", ".sam", ".h5", ".hdf5", ".sqlite", ".sqlite3", ".db", ".feather", ".arrow", ".pkl", ".pickle",
                        ".rds", ".rdata", ".npz", ".npy", ".mat")  # records that this audit cannot read; none belongs in a release
_MISSING = frozenset({"", "na", "n/a", "nan", "null", "none", ".", "-", "--", "?"})
_COMPOSITE = r"\s*[+-]?\d+(?:\.0+)?\s*(?:\([^)]*\)|\[[^\]]*\]|/\s*\d+(?:\.\d+)?)\s*"  # 2 (0.01%), 2 [0.01], 2/150: a count with its share or its total
_BIN = r"\s*(?:[<>]=?|\u2264|\u2265)?\s*\d+\s*(?:[-\u2013]\s*\d+|\+)?\s*"  # 1-2, 3-4, 5+, <3: a bin of counts
_COUNT_OR_BIN = f"(?:(?:{_COMPOSITE})|(?:{_BIN}))"
PROBE = 64 * 1024  # bytes of a text file that decide whether it is a table
MAX_COLUMNS = 5000  # a table of variants has dozens of columns; a text with more fields in a line (a line of JSON) is not read as one
ROWS = 20_000  # rows of a table that are examined at a time


_ENTRY_HGVS = re.compile(r"(?:^|[\s(/])(?:c|p)\.[0-9A-Za-z_*+>?-]{2,}")


def lists_variants(columns) -> bool:
    keys = {guard.column_key(c) for c in columns}
    return any(VARIANT_KEY.fullmatch(k) for k in keys) or (any(CHROM_COLUMN.fullmatch(k) for k in keys) and any(POSITION_COLUMN.fullmatch(k) for k in keys))


def has_variant_entries(columns, rows_df) -> bool:
    """Detect mixed gene/variant tables whose 'entry' label column names specific HGVS coding or protein alleles."""
    keys = [guard.column_key(c) for c in columns]
    if "entry" not in keys or rows_df is None or len(rows_df) == 0:
        return False
    col = rows_df.iloc[:, keys.index("entry")].astype(str)
    return bool(col.str.contains(_ENTRY_HGVS).any())


def exempt_column(name: str, reference: bool) -> bool:
    key = guard.column_key(name)
    return bool(EXEMPT_COLUMN.fullmatch(key) or GNOMAD_COLUMN.fullmatch(key) or (reference and REFERENCE_COLUMN.fullmatch(key)))


def parts_of_groups(table: str) -> dict[str, tuple[str, ...]]:
    """The group columns of a table of results and their parts (GROUP_PARTS); empty for every other table and for a table that is not shown as results/<name>."""
    found = RESULTS_TABLE.search(table)
    return GROUP_PARTS.get(found.group(1), {}) if found else {}


def _small_cells(s):
    """A boolean Series that marks the cells of `s` (text, no missing values) that are exactly 1 or 2, or None when `s` is not a column of counts.

    A column of counts holds whole numbers, a count with its share ("2 (0.01%)", "2/150") or bins ("1-2", "5+"); a bin is never small.
    """
    import pandas as pd

    num = pd.to_numeric(s, errors="coerce")
    rest = s[num.isna()]
    small = pd.Series(False, index=s.index)
    if len(rest):
        if not rest.str.fullmatch(_COUNT_OR_BIN).all():
            return None  # text or fractions
        composite = rest[rest.str.fullmatch(_COMPOSITE)]
        if len(composite):
            small[composite.index] = pd.to_numeric(composite.str.extract(r"^\s*([+-]?\d+)")[0], errors="coerce").isin([1, 2])
    whole = num.dropna()
    if len(whole):
        if ((whole % 1) != 0).any():
            return None  # a score or a frequency
        small[whole.index] = whole.isin([1, 2])
    return small


class CountAudit:
    """Finds exact counts of 1 or 2 in the integer-valued columns of one table of variants, fed in chunks of rows (all text).

    A column is a column of counts when every cell in it is a whole number, a count with its share ("2 (0.01%)", "2/150") or a bin
    ("1-2", "5+"), whatever its name; the columns of the exemption list above are left out. Missing values (empty, NA, ...) are ignored.
    A column of counts with a cell that is exactly 1 or 2 breaks the policy that such counts are given as the bin 1-2.
    The parts of a group (GROUP_PARTS, chosen by `table`, the name under which the table is shown) may be 1 or 2 in the rows where their group
    column shows 3 or more; in any other row a 1 or 2 in a part is a violation too.
    """

    def __init__(self, columns, *, reference: bool = False, table: str = ""):
        self.columns = [str(c) for c in columns]
        keys = [guard.column_key(c) for c in self.columns]
        self.parts: dict[int, tuple[int, str]] = {}  # column of a part -> (column of its group, name of the group column)
        for group, parts in parts_of_groups(table).items():
            if group in keys:
                for part in parts:
                    if part in keys:
                        self.parts[keys.index(part)] = (keys.index(group), group)
        self.live = {i for i, c in enumerate(self.columns) if not exempt_column(c, reference) and i not in self.parts}
        self.small = dict.fromkeys(self.live, 0)
        self.part_small = dict.fromkeys(self.parts, 0)

    @staticmethod
    def _cells(chunk, i):
        s = chunk.iloc[:, i].astype(str).str.strip()
        return s[~s.str.lower().isin(_MISSING)]

    def feed(self, chunk) -> None:
        import pandas as pd

        for i in sorted(self.live):
            s = self._cells(chunk, i)
            if s.empty:
                continue
            small = _small_cells(s)
            if small is None:
                self.live.discard(i)  # not a column of counts
                continue
            self.small[i] += int(small.sum())
        for i, (group, _) in self.parts.items():
            s = self._cells(chunk, i)
            small = _small_cells(s) if len(s) else None
            if small is None or not small.any():
                continue
            size = pd.to_numeric(chunk.iloc[:, group].astype(str).str.strip().str.extract(r"^\s*(\d+)")[0], errors="coerce")  # 3, 3-4 and 5+ all read as their lower end
            self.part_small[i] += int((small & ~(size.reindex(s.index) >= MIN_EXACT_COUNT)).sum())

    def violations(self) -> list[tuple[str, int]]:
        """(column, number of cells that are exactly 1 or 2) for each column of counts that has such cells."""
        return [(self.columns[i], n) for i, n in sorted(self.small.items()) if i in self.live and n]

    def part_violations(self) -> list[tuple[str, str, int]]:
        """(part, group column, number of cells that are exactly 1 or 2 in a row where the group column does not show 3 or more)."""
        return [(self.columns[i], self.parts[i][1], n) for i, n in sorted(self.part_small.items()) if n]

    def messages(self, shown: str) -> list[str]:
        """The problems of this table in words, `shown` being the name that the report gives the table."""
        return ([_small_message(shown, c, n) for c, n in self.violations()]
                + [_part_message(shown, c, g, n) for c, g, n in self.part_violations()])


def _pandas_encoding(mode: str) -> str:
    return "latin-1" if mode == "legacy" else mode


def audit_frame(frame, name: str, *, reference: bool = False) -> list[str]:
    """Problems of one table that is already in memory (all text), as audit_release() would report them; for sheets and small tables."""
    columns = [str(c) for c in frame.columns]
    if not (lists_variants(columns) or has_variant_entries(columns, frame)):
        return []
    audit = CountAudit(columns, reference=reference, table=name)
    audit.feed(frame)
    return audit.messages(name)


def _small_message(shown: str, column: str, n: int) -> str:
    return (f"{shown}: exact counts of 1 or 2 in column {column!r} of a table of variants ({n} cells); the policy gives counts below "
            f"{MIN_EXACT_COUNT} as the bin 1-2")


def _part_message(shown: str, column: str, group: str, n: int) -> str:
    return (f"{shown}: exact counts of 1 or 2 in column {column!r} of a table of variants in {n} rows where {group!r} does not show {MIN_EXACT_COUNT} or "
            f"more; a part of a group may be below {MIN_EXACT_COUNT} only when the group has at least {MIN_EXACT_COUNT} members")


class _Tap(io.RawIOBase):
    """A stream that charges every byte to the walker's budget and hands it to a callback, so that one pass serves several checks."""

    def __init__(self, walker, stream, callback):
        super().__init__()
        self._walker, self._stream, self._callback = walker, stream, callback

    def readable(self) -> bool:  # noqa: V105 - called by io.BufferedReader
        return True

    def readinto(self, b) -> int:  # noqa: V105 - called by io.BufferedReader
        data = self._stream.read(len(b))
        n = len(data)
        b[:n] = data
        self._walker.charge(n)
        if n:
            self._callback(bytes(data))
        return n


class _PathScan:
    """Counts the local paths of the build machine (a home directory below /Users or /home) in a byte stream that arrives in pieces."""

    TAIL = 64

    def __init__(self, head: bytes):
        self.mode = guard.text_mode(head)
        self.views = [guard.Decoder(self.mode), guard.Decoder("legacy" if self.mode == "legacy" else "utf-8")]
        self.tails = ["", ""]
        self.hits = 0

    def feed(self, chunk: bytes) -> None:
        texts = [self.views[0].decode(chunk), self.views[1].decode(chunk.replace(b"\x00", b"")) if self.mode in ("utf-8", "legacy") and b"\x00" in chunk else ""]
        for k, text in enumerate(texts):
            full = self.tails[k] + text
            self.hits += sum(1 for m in LOCAL_PATH.finditer(full) if m.end() > len(self.tails[k]))
            self.tails[k] = full[-self.TAIL:]


class _AuditWalker(guard.Walker):
    """Walks a release file and every container inside it; audits each table of variants for small exact counts and each file for local paths."""

    def __init__(self, short, exporter=None, limits: guard.Limits = guard.DEFAULT_LIMITS):
        super().__init__(limits)
        self.short = short
        self.exporter = exporter
        self.problems: list[str] = []
        self.paths: dict[str, int] = {}

    def refuse(self, shown: str, text: str) -> None:
        self.problems.append(f"{guard.mask(shown, self.short)}: {text}")

    def leaf(self, shown: str, name: str, head: bytes, stream) -> None:
        low = guard.type_name(name)
        scan = _PathScan(head)
        reader = io.BufferedReader(_Tap(self, stream, scan.feed), buffer_size=1 << 20)
        try:
            if low.endswith(UNAUDITABLE_SUFFIXES):
                self.refuse(shown, f"a {Path(low).suffix} file holds records that this audit cannot read; it does not belong in a release")
            elif head.startswith(b"PAR1"):
                self._parquet(shown, name, reader)
            elif not (guard.is_image(head) or head.startswith(b"%PDF-")):
                self._text(shown, name, low, head, reader)
        finally:
            while reader.read(guard.CHUNK):  # whatever was not read is still searched for local paths
                pass
            if scan.hits:
                self.paths[shown] = self.paths.get(shown, 0) + scan.hits

    # --- tables --------------------------------------------------------------------------------------------------------------
    def _text(self, shown: str, name: str, low: str, head: bytes, reader) -> None:
        first = reader.read(PROBE)
        mode = guard.text_mode(head)
        text = guard.Decoder(mode).decode(first)
        lines = guard.split_lines(text)
        if len(first) == PROBE and len(lines) > 1:
            lines = lines[:-1]  # the last line was cut off
        layout = guard.table_layout(lines)
        explicit = low.endswith(guard.EXPLICIT_TABLE_SUFFIXES)
        by_name = low.endswith(guard.TABLE_SUFFIXES)
        data_table = shown in TABLES  # the tables of the release itself are always read: the exporter rules apply to them
        if layout is None:
            if (explicit or data_table) and first.strip():
                self.refuse(shown, "cannot be read as a table (no header found), so its counts cannot be audited")
            return
        if layout.delimiter and layout.width > MAX_COLUMNS:
            if explicit or data_table:
                self.refuse(shown, f"has lines with more than {MAX_COLUMNS} fields, so it cannot be read as a table of variants and its counts cannot be audited")
            return  # otherwise a single line of JSON or another text with many separators, not a table
        delimited = bool(layout.delimiter) and layout.width >= 2 and layout.rows >= 2  # a header without a row has no counts
        table_like = delimited and layout.coverage >= (0.5 if (by_name or data_table) else 0.9)
        if not (table_like or explicit or data_table):
            return  # prose, code or data of another kind: no common structure and no name of a table
        variants = lists_variants(layout.header)  # a table without variant columns (genes, cancers, parameters) is not about alleles
        if delimited and not variants and any(lists_variants(row) for row in layout.lead):
            # the line that looks like the header is above the one that most rows agree with (a header with fewer fields than its rows, as when every
            # row ends in a delimiter): the table cannot be read with certainty
            self.refuse(shown, "has a line that looks like the header of a table of variants, but its rows do not have that number of fields, so its counts cannot be audited")
            return
        if not table_like and not (explicit and variants and delimited):  # a table of variants with an explicit table suffix is read whatever its rows look like
            if data_table:
                self.refuse(shown, "is not a delimited table, so its counts cannot be audited")
            return
        entry_candidate = "entry" in {guard.column_key(c) for c in layout.header}
        if variants or entry_candidate or data_table:
            self._read_table(shown, layout, mode, guard.Stream(first, reader), variants)

    def _read_table(self, shown: str, layout, mode: str, stream, variants: bool) -> None:
        import pandas as pd

        sep = r"\s+" if layout.delimiter == "ws" else layout.delimiter
        audit = None
        hook = self.exporter.assert_public_safe if (self.exporter is not None and shown in TABLES) else None
        try:
            chunks = pd.read_csv(io.BufferedReader(stream, buffer_size=1 << 20), sep=sep, skiprows=layout.header_index, header=0, dtype=str, keep_default_na=False,
                                 na_filter=False, encoding=_pandas_encoding(mode), encoding_errors="replace", chunksize=ROWS, index_col=False,
                                 compression=None)
            seen_chunks = []
            for chunk in chunks:
                if audit is None and (variants or has_variant_entries(chunk.columns, chunk)):
                    audit = CountAudit(chunk.columns, reference=bool(REFERENCE_TABLE.search(shown)), table=shown)
                    for prev in seen_chunks:
                        audit.feed(prev)
                    seen_chunks.clear()
                if audit is not None:
                    audit.feed(chunk)
                elif not variants:
                    seen_chunks.append(chunk)
                if hook is not None:
                    try:
                        hook(chunk, shown)
                    except SystemExit as exc:
                        self.problems.append(str(exc))
                        hook = None  # one report per table is enough
        except (ValueError, UnicodeError, OSError) as exc:  # pandas.errors.ParserError and EmptyDataError are ValueErrors
            self.refuse(shown, f"cannot be read as a table of variants ({guard.error_name(exc)}), so its counts cannot be audited")
            return
        if audit is not None:
            self.problems += audit.messages(guard.mask(shown, self.short))

    def _parquet(self, shown: str, name: str, reader) -> None:
        import pyarrow.parquet as pq

        data = reader.read(self.limits.memory + 1)
        if len(data) > self.limits.memory:
            raise guard.Unscannable(f"too large to open in memory (more than {self.limits.memory} bytes)")
        try:
            pf = pq.ParquetFile(io.BytesIO(data))
            columns = list(pf.schema_arrow.names)
            if not lists_variants(columns):
                return
            audit = CountAudit(columns, reference=bool(REFERENCE_TABLE.search(shown)), table=shown)
            for batch in pf.iter_batches(batch_size=ROWS):
                audit.feed(batch.to_pandas().astype(str))
        except (ValueError, OSError) as exc:
            self.refuse(shown, f"cannot be read as a table of variants ({guard.error_name(exc)}), so its counts cannot be audited")
            return
        self.problems += audit.messages(guard.mask(shown, self.short))

    def workbook(self, shown: str, zf) -> None:
        import pandas as pd

        for rows in guard.sheet_rows(zf, max_rows=None):
            index = guard.header_row_index(rows)
            if index is None:
                continue
            header = rows[index]
            if not (lists_variants(header) or "entry" in {guard.column_key(c) for c in header}):
                continue
            body = [r[:len(header)] + [""] * (len(header) - len(r)) for r in rows[index + 1:]]
            frame = pd.DataFrame(body, columns=[c or f"column_{k}" for k, c in enumerate(header)], dtype=str)
            self.problems += audit_frame(frame, guard.mask(shown, self.short), reference=bool(REFERENCE_TABLE.search(shown)))


def audit_release(files: list[Path], short, exporter=None) -> list[str]:
    """The exact-count audit, the exporter rules and the local-path check of every file of a release, containers opened member by member."""
    problems: list[str] = []
    for p in files:
        walker = _AuditWalker(short, exporter)
        with open(p, "rb") as fh:
            walker.run(p.name, fh)
        problems += walker.problems
        problems += [f"{guard.mask(shown, short)}: a local path of the build machine appears x{n}" for shown, n in walker.paths.items()]
        problems += [f"{guard.mask(shown, short)}: cannot be audited: {reason}" for shown, reason in dict.fromkeys(walker.failures)]
    return problems


# ---------------------------------------------------------------------------------------------------------------------------------
# check
# ---------------------------------------------------------------------------------------------------------------------------------
def check(rel: Path, *, cohort_list: Path | None = None, allow_no_cohort_list: bool = False, say=print) -> list[str]:
    """Everything that must hold before a release is built, uploaded or published. Returns the problems (an empty list is a pass).

    The short-id layer of the guard needs the cohort list; without it the check refuses, unless `allow_no_cohort_list` says so.
    """
    problems: list[str] = []
    if not rel.is_dir():
        return [f"{rel} is not a directory"]
    files = release_files(rel)
    if not files:
        return [f"{rel} holds no files"]
    # 1. case identifiers and per-case columns (also in names), containers member by member, short cohort identifiers from the cohort list
    path = guard.COHORT_LIST if cohort_list is None else cohort_list
    try:
        short = guard.load_cohort(path)
    except guard.CohortListError as exc:
        return [str(exc)]
    say(guard.layer_message(path, short, accepted=allow_no_cohort_list))
    if not short and not allow_no_cohort_list:
        problems.append("the short-id layer of the case-identifier guard is inactive because the cohort list is not usable on this machine; run on the machine "
                        "that holds data/controlled_derived/samples.txt, or pass --no-cohort-list to release without that layer")
    problems += [f"{name}: {what} x{n}" for name, what, n in guard.scan_paths(files, cohort_list=path)]
    # 2. exact counts of 1 or 2 in every table of variants, the exporter rules for the data tables, and paths of the machine that built the release
    exporter = _load_exporter() if any(p.name in TABLES for p in files) else None
    problems += audit_release(files, short, exporter)
    # 3. provenance.json describes the data tables that are in the release
    prov = rel / "provenance.json"
    if prov.is_file():
        try:
            written = json.loads(prov.read_text())
        except ValueError:
            problems.append("provenance.json is not valid JSON")
        else:
            for name, digest in ((written.get("output_sha256") if isinstance(written, dict) else None) or {}).items():
                if not (rel / name).is_file():
                    problems.append(f"provenance.json lists output {name}, which is not in the release")
                elif sha256(rel / name) != digest:
                    problems.append(f"{name} does not match its output_sha256 in provenance.json")
    # 4. the manifest names every file and every sum is right
    manifest = rel / "MANIFEST.sha256"
    if not manifest.is_file():
        problems.append("MANIFEST.sha256 is missing")
    else:
        listed = {}
        for line in manifest.read_text().splitlines():
            digest, _, name = line.partition("  ")
            listed[name] = digest
        for p in files:
            if p.name == "MANIFEST.sha256":
                continue
            if p.name not in listed:
                problems.append(f"{p.name} is not in MANIFEST.sha256")
            elif listed[p.name] != sha256(p):
                problems.append(f"{p.name} does not match its SHA-256 in MANIFEST.sha256")
        problems += [f"MANIFEST.sha256 lists {n}, which is not in the release" for n in listed if not (rel / n).is_file()]
    # 5. Zenodo limits
    total = sum(p.stat().st_size for p in files)
    if len(files) > MAX_FILES:
        problems.append(f"{len(files)} files exceed the limit of {MAX_FILES} per record")
    if total > MAX_BYTES:
        problems.append(f"{total / 1024**3:.1f} GiB exceeds the limit of {MAX_BYTES / 1024**3:.0f} GiB per record")
    return problems


# ---------------------------------------------------------------------------------------------------------------------------------
# metadata and token
# ---------------------------------------------------------------------------------------------------------------------------------
def validate_metadata(meta: dict) -> list[str]:
    problems = [f"metadata lacks {k}" for k in ("upload_type", "title", "creators", "description", "access_right") if not meta.get(k)]
    for i, c in enumerate(meta.get("creators") or []):
        if not isinstance(c, dict) or not str(c.get("name", "")).strip():
            problems.append(f"creators[{i}] has no name")
        elif "," not in c["name"]:
            problems.append(f"creators[{i}].name {c['name']!r} should be 'Family name, Given names'")
    if meta.get("access_right") in ("open", "embargoed") and not meta.get("license"):
        problems.append("an open record needs a license")
    if PLACEHOLDER.search(json.dumps(meta)):
        problems.append("the metadata still holds a placeholder (TO COMPLETE, TODO, FIXME, CHANGEME)")
    return problems


def load_metadata(version: str, path: Path | None = None, today: str | None = None) -> dict:
    path = path or METADATA  # looked up when called, so that a test or a caller can point it elsewhere
    meta = json.loads(path.read_text())
    meta["version"] = version
    meta["publication_date"] = today or datetime.now(timezone.utc).strftime("%Y-%m-%d")
    problems = validate_metadata(meta)
    if problems:
        raise ReleaseError(f"{path.name}: " + "; ".join(problems))
    return meta


def check_token(token: str, where: str) -> str:
    """The token itself, when it can be an HTTP header value; the error never shows any part of it."""
    if not TOKEN_PATTERN.fullmatch(token):
        raise ReleaseError(f"the token from {where} holds white space, control or non-ASCII characters ({len(token)} characters; none is shown); "
                           "it must be one line of printable ASCII, copied without anything around it")
    return token


def load_token(sandbox: bool, environ: dict | None = None, home: Path | None = None) -> str:
    environ = os.environ if environ is None else environ
    var = "ZENODO_SANDBOX_TOKEN" if sandbox else "ZENODO_TOKEN"
    token = environ.get(var, "").strip()
    if token:
        return check_token(token, var)
    default = (home or Path.home()) / ".config" / "zenodo" / ("token.sandbox" if sandbox else "token")
    path = Path(environ.get("ZENODO_TOKEN_FILE") or default)
    if path.is_file():
        if path.stat().st_mode & 0o077:
            raise ReleaseError(f"{path} can be read by other users; run: chmod 600 {path}")
        token = path.read_text().strip()
        if token:
            return check_token(token, str(path))
    raise ReleaseError(f"no token: set {var} or put the token in {default} (chmod 600). Create one at {SANDBOX if sandbox else PRODUCTION}/account/settings/applications/ "
                       "with the scopes deposit:write and deposit:actions")


# ---------------------------------------------------------------------------------------------------------------------------------
# Zenodo client
# ---------------------------------------------------------------------------------------------------------------------------------
class ZenodoError(ReleaseError):
    """A request that failed. `retryable`: waiting and asking again can help. `ambiguous`: the server may have acted on the request."""

    def __init__(self, message: str, *, status: int | None = None, retryable: bool = False, ambiguous: bool = False, retry_after: float | None = None):
        super().__init__(message)
        self.status, self.retryable, self.ambiguous, self.retry_after = status, retryable, ambiguous, retry_after

    def delay(self, attempt: int) -> float:
        return min(self.retry_after, 120) if self.retry_after is not None else min(2 ** attempt, 30)


class _SameHostRedirects(urllib.request.HTTPRedirectHandler):
    """Follows a redirect only within the same scheme and host; the token travels in an unredirected header and is re-added there only."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        old, new = urlparse(req.full_url), urlparse(urljoin(req.full_url, newurl))
        if (new.scheme, new.netloc) != (old.scheme, old.netloc):
            raise ReleaseError(f"refusing a redirect (HTTP {code}) from {old.netloc} to {new.netloc}: the token is never sent to another host")
        follow = super().redirect_request(req, fp, code, msg, headers, newurl)
        if follow is not None and "Authorization" in req.unredirected_hdrs:
            follow.add_unredirected_header("Authorization", req.unredirected_hdrs["Authorization"])
        return follow


class Zenodo:
    """The few calls of the Zenodo deposit API that a release needs, over HTTPS, standard library only.

    GET, PUT and DELETE can be repeated without harm, so they are retried on rate limits (429), server errors and connection errors.
    A POST (create a deposition, start a new version, publish) is never repeated blindly, because a lost response would then duplicate the
    draft or turn a successful publish into an error: post() first asks Zenodo (a GET) whether the first attempt had an effect.
    """

    RETRY_CODES = (429, 500, 502, 503, 504)
    REPEATABLE = ("GET", "PUT", "DELETE")

    def __init__(self, base: str, token: str, *, retries: int = 5, sleep=time.sleep, timeout: float = 600):
        parts = urlparse(base)
        if parts.scheme != "https" and parts.hostname not in ("127.0.0.1", "localhost"):
            raise ReleaseError(f"refusing {base}: the Zenodo API must be used over HTTPS")
        self.base = base.rstrip("/")
        self._netloc = parts.netloc
        self._token = check_token(token, "the caller")
        self.retries, self._sleep, self.timeout = retries, sleep, timeout
        self._opener = urllib.request.build_opener(_SameHostRedirects)

    def request(self, method: str, url: str, *, json_body=None, file_path: Path | None = None, ok=(200, 201, 202, 204)):
        if url.startswith("/"):
            url = self.base + url
        if urlparse(url).netloc != self._netloc:
            raise ReleaseError("refusing to send the token to a host other than the Zenodo host in use")
        label = f"{method} {urlparse(url).path}"
        attempts = self.retries + 1 if method in self.REPEATABLE else 1
        for attempt in range(attempts):
            try:
                return self._send(method, url, json_body, file_path, ok, label)
            except ZenodoError as exc:
                if exc.retryable and attempt + 1 < attempts:
                    self._sleep(exc.delay(attempt))
                    continue
                raise
        raise AssertionError("unreachable")

    def _send(self, method, url, json_body, file_path, ok, label):
        headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
        data = None
        try:
            if json_body is not None:
                data = json.dumps(json_body).encode()
                headers["Content-Type"] = "application/json"
            fh = open(file_path, "rb") if file_path is not None else None
            try:
                if fh is not None:
                    data = fh
                    headers.update({"Content-Type": "application/octet-stream", "Content-Length": str(file_path.stat().st_size)})
                req = urllib.request.Request(url, data=data, method=method, headers=headers)
                req.add_unredirected_header("Authorization", f"Bearer {self._token}")  # never copied to the request that follows a redirect
                with self._opener.open(req, timeout=self.timeout) as resp:
                    body = resp.read()
                    if resp.status not in ok:
                        raise ZenodoError(f"{label} returned HTTP {resp.status}", status=resp.status, ambiguous=True)
            finally:
                if fh is not None:
                    fh.close()
        except urllib.error.HTTPError as exc:
            retryable = exc.code in self.RETRY_CODES
            raise ZenodoError(f"{label} failed with HTTP {exc.code}: {self._message(exc)}", status=exc.code, retryable=retryable,
                              ambiguous=retryable and exc.code != 429, retry_after=self._retry_after(exc)) from None
        except (urllib.error.URLError, ConnectionError, TimeoutError, http.client.HTTPException) as exc:
            raise ZenodoError(f"{label} failed: {getattr(exc, 'reason', None) or type(exc).__name__}", retryable=True, ambiguous=True) from None
        except ValueError:
            # http.client rejects a header or URL value and its message quotes the value, which can be the token: say only what happened
            raise ReleaseError(f"{label}: the HTTP library refused the request (an invalid character in a header or in the URL); nothing was sent") from None
        try:
            return json.loads(body) if body.strip() else None
        except ValueError:
            raise ZenodoError(f"{label} returned something that is not JSON", ambiguous=True) from None

    def post(self, url: str, *, json_body=None, reconcile=None):
        """POST that is repeated only when the first attempt is known to have had no effect.

        After a failure that may have been processed, `reconcile()` asks Zenodo with a GET whether it was: it returns the outcome (then
        that is the result) or None (then the POST is repeated). Without a `reconcile`, such a failure ends the command.
        """
        for attempt in range(self.retries + 1):
            try:
                return self.request("POST", url, json_body=json_body)
            except ZenodoError as exc:
                if not exc.retryable or attempt == self.retries:
                    raise
                if exc.ambiguous:
                    if reconcile is None:
                        raise ReleaseError(f"{exc}; Zenodo may have acted on it, so it is not repeated: look at the draft with the status command") from None
                    found = reconcile()
                    if found is not None:
                        return found
                self._sleep(exc.delay(attempt))
        raise AssertionError("unreachable")

    @staticmethod
    def _retry_after(exc) -> float | None:
        try:
            return float(exc.headers.get("Retry-After", ""))
        except (TypeError, ValueError, AttributeError):
            return None

    @staticmethod
    def _message(exc) -> str:
        try:
            body = json.loads(exc.read() or b"{}")
        except ValueError:
            return exc.reason or "no message"
        if not isinstance(body, dict):
            return exc.reason or "no message"
        text = str(body.get("message", exc.reason))
        errors = body.get("errors") or []
        return text + "".join(f"; {e.get('field', '')}: {e.get('message', '')}" for e in errors[:10] if isinstance(e, dict))

    # --- the actions that are POSTs, each with the question that tells whether a lost attempt took effect -----------------------------
    def drafts(self) -> list[dict]:
        listing = self.request("GET", "/api/deposit/depositions?size=100&sort=mostrecent") or []
        return [d for d in listing if is_draft(d)]

    def create_draft(self) -> dict:
        before = {d["id"] for d in self.drafts()}

        def reconcile():
            new = [d for d in self.drafts() if d["id"] not in before]
            if len(new) > 1:
                raise ReleaseError(f"{len(new)} new drafts appeared on Zenodo while one was being created ({sorted(d['id'] for d in new)}); delete the extra ones in the web interface and rerun")
            return self.request("GET", f"/api/deposit/depositions/{new[0]['id']}") if new else None

        return self.post("/api/deposit/depositions", json_body={}, reconcile=reconcile)

    def new_version(self, dep_id: int) -> dict:
        def latest():
            """The URL of a newer unpublished version of the record, if there is one (a link that points at the record itself is not one)."""
            link = ((self.request("GET", f"/api/deposit/depositions/{dep_id}") or {}).get("links") or {}).get("latest_draft")
            return link if link and link.rstrip("/").rsplit("/", 1)[-1] != str(dep_id) else None

        before = latest()
        if before:
            draft_id = before.rstrip("/").rsplit("/", 1)[-1]
            raise ReleaseError(f"deposition {dep_id} already has an unpublished new version (draft {draft_id}); upload into it with --deposition-id {draft_id}")

        def reconcile():
            return self.request("GET", f"/api/deposit/depositions/{dep_id}") if latest() else None

        out = self.post(f"/api/deposit/depositions/{dep_id}/actions/newversion", reconcile=reconcile)
        return self.request("GET", out["links"]["latest_draft"])

    def publish_draft(self, dep_id: int) -> dict:
        def reconcile():
            now = self.request("GET", f"/api/deposit/depositions/{dep_id}")
            return None if is_draft(now) else now

        return self.post(f"/api/deposit/depositions/{dep_id}/actions/publish", reconcile=reconcile)


def sync_files(z: Zenodo, dep: dict, files: list[Path]) -> dict:
    """Make the files of a draft equal to `files`: upload what is missing or changed, delete what is not wanted. Returns counts."""
    dep_id = dep["id"]
    remote = {f["filename"]: f for f in z.request("GET", f"/api/deposit/depositions/{dep_id}/files") or []}
    wanted = {p.name: p for p in files}
    done = {"uploaded": 0, "kept": 0, "deleted": 0}
    for name, f in remote.items():
        if name not in wanted or str(f.get("checksum", "")).removeprefix("md5:") != md5(wanted[name]):
            z.request("DELETE", f"/api/deposit/depositions/{dep_id}/files/{f['id']}")
            done["deleted"] += 1
    keep = {n for n, f in remote.items() if n in wanted and str(f.get("checksum", "")).removeprefix("md5:") == md5(wanted[n])}
    bucket = dep["links"]["bucket"]
    for name, path in wanted.items():
        if name in keep:
            done["kept"] += 1
            continue
        resp = z.request("PUT", f"{bucket}/{quote(name)}", file_path=path)
        got = str((resp or {}).get("checksum", "")).removeprefix("md5:")
        want = md5(path)
        if got != want:
            raise ReleaseError(f"{name}: Zenodo reports MD5 {got or 'none'} but the local file has {want}; the upload is corrupt, rerun upload")
        done["uploaded"] += 1
    return done


# ---------------------------------------------------------------------------------------------------------------------------------
# upload, status, publish
# ---------------------------------------------------------------------------------------------------------------------------------
def state_path(rel: Path, sandbox: bool) -> Path:
    return rel / STATE_NAMES[1 if sandbox else 0]


def load_state(rel: Path, sandbox: bool) -> dict:
    p = state_path(rel, sandbox)
    return json.loads(p.read_text()) if p.is_file() else {}


def save_state(rel: Path, sandbox: bool, state: dict) -> None:
    state_path(rel, sandbox).write_text(json.dumps(state, indent=1) + "\n")


def is_draft(dep: dict) -> bool:
    return not dep.get("submitted") and dep.get("state") != "done"


def release_doi(rel: Path) -> str | None:
    """The DOI that the README of the release names (build --doi), or None."""
    try:
        return (json.loads((rel / "provenance.json").read_text()).get("release") or {}).get("doi")
    except (OSError, ValueError):
        return None


def reserved_doi(dep: dict) -> str | None:
    """The DOI that Zenodo reserved for a draft, or None when the deposition does not say."""
    reserved = (dep.get("metadata") or {}).get("prereserve_doi")
    return reserved.get("doi") if isinstance(reserved, dict) else None


def confirm_doi(rel: Path, dep: dict, outcome: str) -> str | None:
    """Refuse unless the draft reserved the DOI that the README of the release names; a release that names none is not held to one.

    Returns the reserved DOI. Zenodo not reporting one counts as a failure to confirm when the README names a DOI.
    """
    named, reserved = release_doi(rel), reserved_doi(dep)
    if named and reserved != named:
        if reserved is None:
            raise ReleaseError(f"the README of the release names DOI {named}, but Zenodo does not report the DOI that deposition {dep['id']} reserved, so it cannot be "
                               f"confirmed; {outcome}")
        raise ReleaseError(f"the README of the release names DOI {named}, but deposition {dep['id']} reserved {reserved}; {outcome}. "
                           f"Rebuild with --doi {reserved} or use the right draft")
    return reserved


def upload(rel: Path, version: str, z: Zenodo, *, sandbox: bool, deposition_id: int | None = None, new_version_of: int | None = None,
           metadata_path: Path | None = None, cohort_list: Path | None = None, allow_no_cohort_list: bool = False) -> dict:
    validate_version(version)
    problems = check(rel, cohort_list=cohort_list, allow_no_cohort_list=allow_no_cohort_list)
    if problems:
        raise ReleaseError("the release failed its checks, nothing was uploaded:\n  " + "\n  ".join(problems))
    meta = load_metadata(version, metadata_path)
    z.request("GET", "/api/deposit/depositions?size=1")  # fails early and clearly when the token is wrong or lacks a scope
    state = load_state(rel, sandbox)
    named = release_doi(rel)
    if deposition_id:
        dep = z.request("GET", f"/api/deposit/depositions/{deposition_id}")
    elif new_version_of:
        if state.get("deposition_id"):
            known = z.request("GET", f"/api/deposit/depositions/{state['deposition_id']}")
            if not is_draft(known):
                raise ReleaseError(f"version {version} of this release is already published (deposition {known['id']}); build the next version first "
                                   f"(build --version X.Y.Z) and upload that one with --new-version-of {new_version_of}")
            if state.get("new_version_of") != new_version_of:
                raise ReleaseError(f"this release already has draft {known['id']} ({state_path(rel, sandbox).name}); upload into it with --deposition-id {known['id']}")
            dep = known  # the draft that an earlier run of this command made
        elif named:
            raise ReleaseError(f"this release names DOI {named}, but a new version gets a DOI of its own; rebuild without --doi, upload, then rebuild with the DOI that the draft reserves")
        else:
            dep = z.new_version(new_version_of)
    elif state.get("deposition_id"):
        dep = z.request("GET", f"/api/deposit/depositions/{state['deposition_id']}")
        if not is_draft(dep):
            raise ReleaseError(f"deposition {dep['id']} is already published as version {(dep.get('metadata') or {}).get('version')}; build the next version first "
                               f"(build --version X.Y.Z) and upload that one with --new-version-of {dep['id']}")
    elif named:
        # a draft created now would reserve another DOI than the one that the README of the record names
        raise ReleaseError(f"this release names DOI {named}; pass --deposition-id of the draft that reserved it (a new draft would get a different DOI), or rebuild without --doi")
    else:
        dep = z.create_draft()
    if not is_draft(dep):
        raise ReleaseError(f"deposition {dep['id']} is already published; build the next version first (build --version X.Y.Z) and upload that one with --new-version-of {dep['id']}")
    # the draft exists: remember it before anything else can fail, so that a rerun continues with it instead of creating a second one
    state = {"base": z.base, "deposition_id": dep["id"], "version": version, "draft_url": (dep.get("links") or {}).get("html"), "reserved_doi": reserved_doi(dep),
             "new_version_of": new_version_of or (state.get("new_version_of") if state.get("deposition_id") == dep["id"] else None), "files": {}, "published": False}
    save_state(rel, sandbox, state)
    confirm_doi(rel, dep, "nothing was uploaded")
    dep = z.request("PUT", f"/api/deposit/depositions/{dep['id']}", json_body={"metadata": meta})
    counts = sync_files(z, dep, release_files(rel))
    dep = z.request("GET", f"/api/deposit/depositions/{dep['id']}")
    state.update({"draft_url": dep["links"].get("html"), "reserved_doi": confirm_doi(rel, dep, "the draft must not be published"), "files": counts})
    save_state(rel, sandbox, state)
    return state


def remote_summary(dep: dict) -> list[str]:
    return [f"  {f['filename']}  {int(f.get('filesize', 0)):>13,} bytes  md5 {str(f.get('checksum', '')).removeprefix('md5:')}" for f in dep.get("files", [])]


def publish(rel: Path, version: str, z: Zenodo, *, sandbox: bool, cohort_list: Path | None = None, allow_no_cohort_list: bool = False) -> dict:
    validate_version(version)
    problems = check(rel, cohort_list=cohort_list, allow_no_cohort_list=allow_no_cohort_list)
    if problems:
        raise ReleaseError("the release failed its checks, nothing was published:\n  " + "\n  ".join(problems))
    state = load_state(rel, sandbox)
    if not state.get("deposition_id"):
        raise ReleaseError("no draft recorded for this release; run upload first")
    dep = z.request("GET", f"/api/deposit/depositions/{state['deposition_id']}")  # the deposition as it is now, not as the upload left it
    if not is_draft(dep):
        raise ReleaseError(f"deposition {dep['id']} is already published")
    confirm_doi(rel, dep, "nothing was published")
    remote = {f["filename"]: str(f.get("checksum", "")).removeprefix("md5:") for f in z.request("GET", f"/api/deposit/depositions/{dep['id']}/files") or []}
    local = {p.name: md5(p) for p in release_files(rel)}
    if remote != local:
        diff = sorted(set(remote) ^ set(local)) + sorted(n for n in set(remote) & set(local) if remote[n] != local[n])
        raise ReleaseError(f"the draft on Zenodo differs from the local release in {diff}; rerun upload before publishing")
    if (dep.get("metadata") or {}).get("version") != version:
        raise ReleaseError(f"the draft has version {(dep.get('metadata') or {}).get('version')!r}, not {version!r}; rerun upload")
    out = z.publish_draft(dep["id"])
    state.update({"published": True, "doi": out.get("doi"), "record_url": (out.get("links") or {}).get("record_html") or out.get("record_url")})
    named = release_doi(rel)
    if named and out.get("doi") and out.get("doi") != named:  # Zenodo registered another DOI than it reserved: too late to stop, so say so loudly
        state["readme_names_other_doi"] = named
    save_state(rel, sandbox, state)
    return state


# ---------------------------------------------------------------------------------------------------------------------------------
# command line
# ---------------------------------------------------------------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__.split("\n", 2)[2])
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p, remote=True, cohort=True):
        p.add_argument("--version", required=True, help="release version as MAJOR.MINOR.PATCH, for example 2.0.0 (directory release/<version>)")
        if remote:
            p.add_argument("--sandbox", action="store_true", help="use sandbox.zenodo.org (separate account, token and DOIs; for rehearsals)")
            p.add_argument("--base-url", help=argparse.SUPPRESS)
        if cohort:
            p.add_argument("--no-cohort-list", action="store_true",
                           help="run without the cohort list (data/controlled_derived/samples.txt): the short-id layer of the case-identifier guard stays inactive")

    b = sub.add_parser("build", help="assemble release/<version>/")
    common(b, remote=False)
    b.add_argument("--commit", default="HEAD", help="commit to archive (default HEAD)")
    b.add_argument("--include-manuscript", action="store_true", help="keep the submission/ directory (manuscript text, figures, supplemental tables, build scripts) in the source archive")
    b.add_argument("--doi", help="the DOI that the Zenodo draft reserved (10.5281/zenodo.NNNNNNNN); the README and provenance of the record then name it")
    b.add_argument("--allow-dirty", action="store_true", help="build although tracked files have uncommitted changes (the archive is still of the commit)")
    b.add_argument("--allow-panel-scope", action="store_true", help="accept tables exported with --scope panel (a rehearsal; the release covers the whole cohort, --scope all)")
    b.add_argument("--force", action="store_true", help="rebuild an existing release directory")
    c = sub.add_parser("check", help="scan and verify release/<version>/")
    common(c, remote=False)
    u = sub.add_parser("upload", help="create or update a draft and upload the files (never publishes)")
    common(u)
    which = u.add_mutually_exclusive_group()
    which.add_argument("--deposition-id", type=int, help="use this draft instead of the one in the state file")
    which.add_argument("--new-version-of", type=int, help="start a new version of this published deposition (for a release that is a new build)")
    s = sub.add_parser("status", help="show the draft or record")
    common(s, cohort=False)
    p = sub.add_parser("publish", help="publish the reviewed draft (irreversible)")
    common(p)
    p.add_argument("--yes", action="store_true", help="confirm that the draft was reviewed and may be published")
    args = ap.parse_args(argv)

    try:
        validate_version(args.version)
        rel = RELEASE_DIR / args.version
        if args.cmd == "build":
            out = build(args.version, args.commit, include_manuscript=args.include_manuscript, allow_dirty=args.allow_dirty, force=args.force, doi=args.doi,
                        allow_panel_scope=args.allow_panel_scope, allow_no_cohort_list=args.no_cohort_list)
            total = sum(f.stat().st_size for f in release_files(out))
            print(f"built {out} ({len(release_files(out))} files, {total / 1e6:.1f} MB); all checks passed")
            for f in release_files(out):
                print(f"  {f.name}  {f.stat().st_size:>13,} bytes")
            return 0
        if args.cmd == "check":
            problems = check(rel, allow_no_cohort_list=args.no_cohort_list)
            print("\n".join(["Refusing:", *[f"  {x}" for x in problems]]) if problems else f"{rel}: all checks passed")
            return 1 if problems else 0
        base = args.base_url or (SANDBOX if args.sandbox else PRODUCTION)
        z = Zenodo(base, load_token(args.sandbox))
        if args.cmd == "upload":
            st = upload(rel, args.version, z, sandbox=args.sandbox, deposition_id=args.deposition_id, new_version_of=args.new_version_of,
                        allow_no_cohort_list=args.no_cohort_list)
            print(f"draft {st['deposition_id']} on {base}: uploaded {st['files']['uploaded']}, kept {st['files']['kept']}, deleted {st['files']['deleted']} file(s)")
            if st.get("reserved_doi"):
                print(f"the draft reserved DOI {st['reserved_doi']}")
                if not release_doi(rel):
                    print(f"to name it in the README: build --version {args.version} --doi {st['reserved_doi']} --force, then upload --version {args.version} "
                          f"--deposition-id {st['deposition_id']}" + (" --sandbox" if args.sandbox else ""))
            print(f"review it at {st['draft_url']}")
            print("nothing is published; when the draft is right run: scripts/zenodo_release.py publish --version " + args.version + (" --sandbox" if args.sandbox else "") + " --yes")
            return 0
        state = load_state(rel, args.sandbox)
        if args.cmd == "status":
            if not state.get("deposition_id"):
                raise ReleaseError("no draft recorded for this release")
            dep = z.request("GET", f"/api/deposit/depositions/{state['deposition_id']}")
            print(f"deposition {dep['id']} state={dep.get('state')} submitted={dep.get('submitted')} doi={dep.get('doi') or reserved_doi(dep)}")
            print("\n".join(remote_summary(dep)))
            return 0
        if not args.yes:
            raise ReleaseError("publishing registers a DOI and cannot be undone: review the draft"
                               + (f" at {state['draft_url']}" if state.get("draft_url") else "") + ", then rerun with --yes")
        st = publish(rel, args.version, z, sandbox=args.sandbox, allow_no_cohort_list=args.no_cohort_list)
        print(f"published: DOI {st.get('doi')}  {st.get('record_url') or ''}")
        if st.get("readme_names_other_doi"):
            print(f"WARNING: the README inside the record names DOI {st['readme_names_other_doi']}, not {st.get('doi')}; publish a corrected new version", file=sys.stderr)
        return 0
    except ReleaseError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    except Exception as exc:  # noqa: BLE001 - the message of a library error can quote a request header, which holds the token
        if os.environ.get("ZENODO_RELEASE_DEBUG"):
            raise
        print(f"error: unexpected {type(exc).__name__}; its message is withheld because it might quote the token (set ZENODO_RELEASE_DEBUG=1 to see the traceback)", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
