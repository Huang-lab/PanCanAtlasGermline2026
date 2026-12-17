#!/usr/bin/env python3
"""A22: export the comprehensive variant-level reclassification tables for public release, without any case identifier.

The tracked catalogs (results/catalog, Data S1 to S3) hold the prioritized alleles only.
This export adds what is too large for git and is otherwise left on the controlled-access machine: every allele that the 2026
engine evaluated, with its full call.

  tcga_candidate_reclassification_2026.tsv.gz
      One row per candidate allele of the cohort that stage 5 evaluated (stage 4 candidates within the allele-length rule).
      --scope all (the release, see analysis/run_all.sh) keeps every one of them: the panel genes and the exome-wide loss-of-function
      and ClinVar P/LP candidates of the other genes; --scope panel keeps the 186 panel genes only. Columns: GRCh37 and GRCh38
      identifiers, gene and mechanism class, MANE consequence and HGVS, the ACMG/AMP engine call with its criteria, ClinVar, gnomAD v4.1
      frequency, REVEL, SpliceAI, ClinGen validity, the final tier and its basis, the 2018 class of the same allele, and the number of
      analysis-set carriers as a bin.
  gnomad_v4.1_panel_reclassification_2026.tsv.gz
      The gnomAD v4.1 exome variants of the panel windows, classified by the same engine (public data only), with allele counts
      by ancestry group.
  data_dictionary.tsv, provenance.json

Privacy follows results/catalog (A14) and README.md: no case, sample or patient identifier, no exact cohort allele count
(cohort_ac, cohort_ns, cohort_het and cohort_hom are dropped), the carrier count is a bin (0, 1-2, 3-4, 5+), and no per-allele
tumor flag is exported.
The script refuses to write a table that has a forbidden column, a bin outside the four labels, or a TCGA barcode anywhere.

Usage: python3 -I analysis/A22_export_comprehensive_reclassification.py [--scope all|panel] [--out release/data]
--scope all is the default because the release needs it; scripts/zenodo_release.py refuses tables exported with --scope panel unless it is told
that this is a rehearsal.
Output: release/data/ (gitignored; the files are uploaded by scripts/zenodo_release.py, never committed)
provenance.json records the checksums of the inputs and outputs, the counts at each filter, and how many candidate rows shared an allele
id (counts.duplicate_ids) and how many of those disagreed in an exported column (counts.duplicate_ids_disagreeing); of the rows of one allele
the one that is kept is chosen by DUPLICATE_ORDER, never by the order of the input file.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OFF_MECHANISM_TIER, PRIMARY_SET, TABLES, load_carriers, load_panel, off_mechanism, one_letter  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
CANDIDATES = ROOT / "data/controlled_derived/stage4/candidates.tsv.gz"
RECLASS_2018 = ROOT / "results/A2_reclassification_variants.tsv"
GNOMAD = TABLES / "gnomad_panel_variants.tsv.gz"
STAGE3_PROVENANCE = ROOT / "data/controlled_derived/stage3/annotate_provenance.txt"
DEFAULT_OUT = ROOT / "release/data"

TCGA_FILE = "tcga_candidate_reclassification_2026.tsv.gz"
GNOMAD_FILE = "gnomad_v4.1_panel_reclassification_2026.tsv.gz"

# Same allele-length rule as scripts/08_classify_carriers.py: IDs are 37:CHROM:POS:REF:ALT and longer ones are structural events
MAX_ID_LEN = 150
BIN_LABELS = ["0", "1-2", "3-4", "5+"]

# Columns of the controlled-access candidate table that must never reach a public file (exact counts of the cohort)
FORBIDDEN_COLUMNS = frozenset({"cohort_ac", "cohort_ns", "cohort_het", "cohort_hom", "n_carriers", "carriers", "patient", "sample",
                               "case", "case_id", "barcode", "bcr_patient_barcode", "aliquot", "participant", "donor", "submitter_id"})
BARCODE = re.compile(r"TCGA[-_][A-Z0-9]{2}[-_][A-Z0-9]{4}", re.IGNORECASE)

TCGA_COLUMNS = [
    "variant_id_grch37", "variant_id_grch38", "gene", "moi_class", "primary_dominant_set", "in_panel", "transcript", "mane_select",
    "consequence", "impact", "exon", "intron", "hgvsc", "hgvsp", "hgvsp_one_letter", "acmg", "acmg_criteria", "clinvar_sig",
    "clinvar_review", "gnomad_max_af", "gnomad_max_pop", "gnomad_ac", "gnomad_an", "revel", "spliceai_max", "phylop", "pli", "loeuf",
    "clingen", "reason", "tier", "tier_basis", "in_2018_catalog", "class_2018", "carriers_bin",
]

DICTIONARY = {
    TCGA_FILE: {
        "variant_id_grch37": "Allele in the coordinates of the 2018 call set, 37:CHROM:POS:REF:ALT after left alignment",
        "variant_id_grch38": "Same allele lifted to GRCh38 (Ensembl chain, UCSC chain inside the 17q12 gap), chrCHROM:POS:REF:ALT",
        "gene": "HGNC symbol of the gene of the reported consequence (MANE Select or MANE Plus Clinical transcript)",
        "moi_class": "Inheritance class of the gene in the 2026 panel (AD, AR, XL or Y); empty for genes outside the panel",
        "primary_dominant_set": "True when the gene is in the primary set of 89 dominant predisposition genes",
        "in_panel": "1 when the gene is in the 186-gene panel, 0 otherwise",
        "transcript": "Ensembl transcript of the consequence",
        "mane_select": "MANE Select or MANE Plus Clinical identifier of the transcript",
        "consequence": "Sequence Ontology consequence terms joined by &",
        "impact": "fastVEP impact class of the consequence",
        "exon": "Exon number of the variant as exon/total",
        "intron": "Intron number of the variant as intron/total",
        "hgvsc": "HGVS coding change on the transcript",
        "hgvsp": "HGVS protein change (three-letter amino acids)",
        "hgvsp_one_letter": "HGVS protein change with one-letter amino acids",
        "acmg": "Call of the fastVEP ACMG/AMP engine: P, LP, VUS, LB or B",
        "acmg_criteria": "Criteria that the engine applied, with their strengths",
        "clinvar_sig": "ClinVar clinical significance of 2026-11-22",
        "clinvar_review": "ClinVar review status of 2026-11-22, URL-encoded as in the ClinVar VCF (for example criteria_provided%2C_single_submitter)",
        "gnomad_max_af": "Highest allele frequency over the gnomAD v4.1 ancestry groups, excluding the remaining and other groups; empty when absent",
        "gnomad_max_pop": "Ancestry group that holds the highest frequency",
        "gnomad_ac": "gnomAD v4.1 allele count of that group",
        "gnomad_an": "gnomAD v4.1 allele number of that group",
        "revel": "REVEL score of the missense change",
        "spliceai_max": "Highest SpliceAI delta score over the four splice effects",
        "phylop": "PhyloP conservation score",
        "pli": "gnomAD pLI of the gene",
        "loeuf": "gnomAD LOEUF of the gene",
        "clingen": "ClinGen gene-disease validity entry of the gene (URL-encoded text)",
        "reason": "Why the allele was a candidate of stage 4 (comma-separated rules)",
        "tier": "Final tier: P/LP, P/LP_offmech (P/LP but outside the gene's predisposition mechanism), VUS_PRI, VUS or B/LB",
        "tier_basis": "Evidence behind the tier (clinvar, engine, clinvar+engine, engine_clinvar_1star, engine_clinvar_0star, ...)",
        "in_2018_catalog": "True when the same allele is in the 2018 catalog of 1,393 calls",
        "class_2018": "Class of the allele in the 2018 catalog (Pathogenic, Likely Pathogenic or Prioritized VUS); empty when not in it",
        "carriers_bin": "Cases of the analysis set that carry the allele and pass read-level QC, as a bin: 0, 1-2, 3-4 or 5+ (exact counts are withheld)",
    },
    GNOMAD_FILE: {
        "id": "gnomAD v4.1 allele, chrCHROM:POS:REF:ALT in GRCh38",
        "gene": "Panel gene of the reported consequence",
        "consequence": "Sequence Ontology consequence terms joined by &",
        "hgvsc": "HGVS coding change", "hgvsp": "HGVS protein change",
        "acmg": "Call of the same ACMG/AMP engine that classified the cohort", "acmg_criteria": "Criteria that the engine applied",
        "clinvar_sig": "ClinVar clinical significance of 2026-11-22", "clinvar_review": "ClinVar review status of 2026-11-22",
        "tier": "Tier by the same rule as the cohort", "tier_basis": "Evidence behind the tier",
        "AC": "gnomAD v4.1 exome allele count over all ancestry groups", "AN": "gnomAD v4.1 exome allele number over all groups",
        "AC_<group>, AN_<group>": "Allele count and number of the groups afr, amr, asj, eas, fin, mid, nfe, sas, remaining and non_ukb_nfe",
    },
}


GNOMAD_GROUPS = ["afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas", "remaining", "non_ukb_nfe"]  # as in scripts/07_gnomad_controls.py


def undocumented_gnomad_columns(columns) -> list[str]:
    """Columns of the gnomAD table that data_dictionary.tsv does not describe (a changed upstream table must not ship undocumented)."""
    documented = {c for c in DICTIONARY[GNOMAD_FILE] if "<" not in c} | {f"{k}_{g}" for g in GNOMAD_GROUPS for k in ("AC", "AN")}
    return [c for c in columns if c not in documented]


def bin_carriers(n: pd.Series) -> pd.Series:
    """Bin a carrier count: 0, 1-2, 3-4, 5+ (the bins of results/catalog and A10, plus 0 for an allele without an analysis-set carrier)."""
    n = pd.to_numeric(n, errors="coerce").fillna(0).astype("int64")
    out = pd.Series("5+", index=n.index, dtype="object")
    out[n <= 4] = "3-4"
    out[n <= 2] = "1-2"
    out[n <= 0] = "0"
    return out


def grch38_id(chrom: pd.Series, pos: pd.Series, ref: pd.Series, alt: pd.Series) -> pd.Series:
    """The GRCh38 identifier used by the catalogs (A14): chrCHROM:POS:REF:ALT."""
    return "chr" + chrom.astype(str) + ":" + pos.astype(str) + ":" + ref.astype(str) + ":" + alt.astype(str)


# The columns of a candidate row that reach the public table (build_tcga_table); rows of one allele id that differ in any of them disagree
EXPORTED_CANDIDATE_COLUMNS = [
    "id", "chrom", "pos", "ref", "alt", "gene", "in_panel", "transcript", "mane_select", "consequence", "impact", "exon", "intron", "hgvsc", "hgvsp",
    "acmg", "acmg_criteria", "clinvar_sig", "clinvar_review", "gnomad_max_af", "gnomad_max_pop", "gnomad_ac", "gnomad_an", "revel", "spliceai_max",
    "phylop", "pli", "loeuf", "clingen", "reason", "tier", "tier_basis",
]
# Which of several rows of one allele is kept: a panel gene before another gene, then by gene, transcript and every other exported column in
# text order. The order is total, so the same candidate rows give the same table whatever the order of the input file.
DUPLICATE_ORDER = ["id", "in_panel", "gene", "transcript"]


def dedupe_candidates(cand: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """One row per allele id, chosen by DUPLICATE_ORDER rather than by file order, and how often the rows of one allele disagreed.

    Returns the rows and {"duplicate_ids": ids with more than one row, "duplicate_ids_disagreeing": of those, the ids whose rows differ in
    an exported column (the kept row is then one of several different annotations of the same allele)}.
    """
    cand = cand.reset_index(drop=True)
    columns = [c for c in EXPORTED_CANDIDATE_COLUMNS if c in cand.columns]
    # compare and sort as text: the column types of the file must not decide the order (a mixed column sorts the same either way)
    text = cand[columns].astype("string").fillna("")
    order = [c for c in DUPLICATE_ORDER if c in columns]
    ascending = [c != "in_panel" for c in order] + [True] * (len(columns) - len(order))
    sort_keys = order + [c for c in columns if c not in order]
    ranked = text.sort_values(sort_keys, ascending=ascending, kind="mergesort")
    kept = cand.loc[ranked.drop_duplicates("id", keep="first").index]
    repeated = text[text.duplicated("id", keep=False)]
    disagreeing = repeated.drop_duplicates(columns).groupby("id").size().gt(1).sum() if len(repeated) else 0
    stats = {"duplicate_ids": int(repeated["id"].nunique()) if len(repeated) else 0, "duplicate_ids_disagreeing": int(disagreeing)}
    return kept.sort_index(), stats


def build_tcga_table(cand: pd.DataFrame, n_carriers: pd.Series, class_2018: pd.Series, panel: pd.DataFrame, scope: str = "all") -> tuple[pd.DataFrame, dict]:
    """The public candidate table from the stage 4 candidates, the analysis-set carrier counts per allele and the 2018 classes.

    `n_carriers` is indexed by allele id and counts the cases with a QC-pass genotype (the count behind carriers_bin of the catalog).
    Exact counts of the cohort in `cand` are not carried over.
    """
    counts = {"candidate_rows": int(len(cand))}
    cand, duplicates = dedupe_candidates(cand)
    cand = cand.copy()
    counts["candidate_alleles"] = int(len(cand))
    counts.update(duplicates)
    if duplicates["duplicate_ids_disagreeing"]:
        print(f"WARNING: {duplicates['duplicate_ids_disagreeing']} of {duplicates['duplicate_ids']} allele ids that occur in more than one candidate row "
              "have different annotations in those rows; the row kept is the first by DUPLICATE_ORDER (a panel gene first). "
              "The count is in provenance.json (counts.duplicate_ids_disagreeing)", file=sys.stderr)
    long_allele = cand["id"].str.len() > MAX_ID_LEN
    counts["dropped_long_alleles"] = int(long_allele.sum())
    cand = cand[~long_allele]
    if scope == "panel":
        cand = cand[cand["in_panel"].astype(int) == 1]
    counts["exported_alleles"] = int(len(cand))
    counts["exported_panel_alleles"] = int((cand["in_panel"].astype(int) == 1).sum())
    counts["exported_other_alleles"] = counts["exported_alleles"] - counts["exported_panel_alleles"]
    out = pd.DataFrame({"variant_id_grch37": cand["id"]})
    out["variant_id_grch38"] = grch38_id(cand["chrom"], cand["pos"], cand["ref"], cand["alt"])
    p = panel.set_index("gene")
    out["gene"] = cand["gene"].values
    out["moi_class"] = out["gene"].map(p["moi_class"])
    out["primary_dominant_set"] = out["gene"].map(p["primary"]).fillna(False).astype(bool)
    for col in ["in_panel", "transcript", "mane_select", "consequence", "impact", "exon", "intron", "hgvsc", "hgvsp"]:
        out[col] = cand[col].values
    out["hgvsp_one_letter"] = out["hgvsp"].map(one_letter)
    for col in ["acmg", "acmg_criteria", "clinvar_sig", "clinvar_review", "gnomad_max_af", "gnomad_max_pop", "gnomad_ac", "gnomad_an",
                "revel", "spliceai_max", "phylop", "pli", "loeuf", "clingen", "reason", "tier", "tier_basis"]:
        out[col] = cand[col].values
    # The allele rule of the primary set, applied as load_carriers() applies it, so that every row carries the tier the analyses use
    if PRIMARY_SET != "v1":
        off = (out["tier"] == "P/LP") & off_mechanism(out["gene"], out["consequence"], out["hgvsp"])
        out.loc[off, "tier"] = OFF_MECHANISM_TIER
    for col in ("gnomad_ac", "gnomad_an"):  # whole numbers, written without the .0 that empty cells would force on a float column
        out[col] = pd.to_numeric(out[col], errors="coerce").astype("Int64")
    out["in_2018_catalog"] = out["variant_id_grch37"].isin(set(class_2018.index))
    out["class_2018"] = out["variant_id_grch37"].map(class_2018)
    out["carriers_bin"] = bin_carriers(out["variant_id_grch37"].map(n_carriers)).values
    out = out[TCGA_COLUMNS].sort_values(["gene", "variant_id_grch37"], kind="mergesort").reset_index(drop=True)
    return out, counts


def assert_public_safe(df: pd.DataFrame, name: str) -> None:
    """Stop when a table that is about to be written could identify a case or an exact cohort count."""
    bad = sorted(FORBIDDEN_COLUMNS & {c.lower() for c in df.columns})
    if bad:
        raise SystemExit(f"{name}: forbidden column(s) {bad}")
    if "carriers_bin" in df.columns:
        wrong = sorted(set(df["carriers_bin"].astype(str)) - set(BIN_LABELS))
        if wrong:
            raise SystemExit(f"{name}: carriers_bin has values outside {BIN_LABELS}: {wrong}")
    for col in df.columns:
        # pandas 3 stores text as its own string dtype, not object, so test both
        if not (pd.api.types.is_object_dtype(df[col]) or pd.api.types.is_string_dtype(df[col])):
            continue
        s = df[col].dropna().astype(str)
        if s.str.contains(BARCODE).any():
            raise SystemExit(f"{name}: a TCGA barcode appears in column {col}")


def write_table(df: pd.DataFrame, path: Path) -> None:
    """Write a gzip TSV whose bytes depend on the table only: no file name and a zero timestamp in the gzip header, so that the same table
    always has the same checksum (the temporary name of the write must not end up in the header)."""
    assert_public_safe(df, path.name)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
        df.to_csv(text, sep="\t", index=False, lineterminator="\n")
    tmp.replace(path)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def git_state(root: Path = ROOT) -> dict:
    """The commit of the code that exports, and whether tracked files differ from it (untracked files, such as the data, do not count)."""
    def run(*args):
        return subprocess.run(["git", "-C", str(root), *args], capture_output=True, text=True).stdout.strip()
    return {"commit": run("rev-parse", "HEAD"), "dirty": bool(run("status", "--porcelain", "--untracked-files=no"))}


# Only these lines of stage3/annotate_provenance.txt are public; the others hold paths of the machine that ran the stage
PROVENANCE_KEYS = ("date", "fastvep", "fastvep repo commit", "max_ac")


def stage3_provenance(path: Path = STAGE3_PROVENANCE) -> dict | None:
    """The annotation provenance without local paths: date, fastVEP version and checksum, fastVEP commit, cohort allele-count ceiling."""
    if not path.exists():
        return None
    kept = {}
    for line in path.read_text().splitlines():
        key, _, value = line.partition(": ")
        if key.strip() in PROVENANCE_KEYS:
            kept[key.strip()] = value.strip()
    return kept


def write_dictionary(path: Path, files: list[str]) -> None:
    rows = [(f, c, d) for f in files for c, d in DICTIONARY[f].items()]
    pd.DataFrame(rows, columns=["file", "column", "description"]).to_csv(path, sep="\t", index=False)


def input_files() -> dict[str, Path]:
    """The inputs of the export by file name, the names under which provenance.json lists their checksums."""
    return {CANDIDATES.name: CANDIDATES, GNOMAD.name: GNOMAD}


def build_gnomad_table(gnomad: pd.DataFrame) -> pd.DataFrame:
    """Apply the same primary-set off-mechanism tier rule to gnomAD as build_tcga_table applies to the cohort."""
    out = gnomad.copy()
    if PRIMARY_SET != "v1" and {"tier", "gene", "consequence"} <= set(out.columns):
        hgvsp = out["hgvsp"] if "hgvsp" in out.columns else None
        off = (out["tier"] == "P/LP") & off_mechanism(out["gene"], out["consequence"], hgvsp)
        out.loc[off, "tier"] = OFF_MECHANISM_TIER
    return out


def write_release(out_dir: Path, cand: pd.DataFrame, n_carriers: pd.Series, class_2018: pd.Series, panel: pd.DataFrame, gnomad: pd.DataFrame, *,
                  scope: str, inputs: dict[str, Path], git: dict, annotation: dict | None) -> dict:
    """Write the two tables, data_dictionary.tsv and provenance.json to `out_dir` from tables in memory; returns the provenance."""
    tcga, counts = build_tcga_table(cand, n_carriers, class_2018, panel, scope)
    write_table(tcga, out_dir / TCGA_FILE)
    counts["scope"] = scope
    counts["carriers_bin"] = {k: int(v) for k, v in tcga["carriers_bin"].value_counts().items()}
    counts["tier"] = {k: int(v) for k, v in tcga["tier"].value_counts().items()}
    counts["acmg"] = {k: int(v) for k, v in tcga["acmg"].value_counts().items()}
    missing = undocumented_gnomad_columns(gnomad.columns)
    if missing:
        raise SystemExit(f"{GNOMAD.name} has columns that DICTIONARY does not describe: {missing}")
    gnomad_out = build_gnomad_table(gnomad)
    counts["gnomad_variants"] = int(len(gnomad_out))
    write_table(gnomad_out, out_dir / GNOMAD_FILE)
    files = [TCGA_FILE, GNOMAD_FILE]
    write_dictionary(out_dir / "data_dictionary.tsv", files)
    provenance = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "script": "analysis/A22_export_comprehensive_reclassification.py",
        "git": git,
        "primary_gene_set": PRIMARY_SET,
        "max_allele_id_length": MAX_ID_LEN,
        "stage3_annotation": annotation,
        "input_sha256": {name: sha256(p) for name, p in inputs.items() if p.exists()},
        "output_sha256": {f: sha256(out_dir / f) for f in files},
        "counts": counts,
    }
    (out_dir / "provenance.json").write_text(json.dumps(provenance, indent=1) + "\n")
    return provenance


def parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--scope", choices=["all", "panel"], default="all",
                    help="all: also the exome-wide loss-of-function and ClinVar candidates (default; the release needs it); panel: alleles in the 186 panel genes only")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    return ap


def main() -> int:
    args = parser().parse_args()

    cand = pd.read_csv(CANDIDATES, sep="\t", low_memory=False, dtype={"chrom": str})
    # carriers of the analysis set with a QC-pass genotype, counted per allele exactly as in A14; only the count leaves this block
    c = load_carriers()
    c = c[c["qc_pass"].astype(bool)]
    n_carriers = c.groupby("id")["patient"].nunique()
    del c
    old = pd.read_csv(RECLASS_2018, sep="\t", usecols=["id", "class_2018"]).dropna().drop_duplicates("id").set_index("id")["class_2018"]
    gn = pd.read_csv(GNOMAD, sep="\t", low_memory=False)
    provenance = write_release(args.out, cand, n_carriers, old, load_panel(), gn, scope=args.scope, inputs=input_files(), git=git_state(),
                               annotation=stage3_provenance())
    print(json.dumps(provenance["counts"], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
