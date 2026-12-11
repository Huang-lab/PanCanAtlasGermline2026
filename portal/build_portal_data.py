#!/usr/bin/env python3
"""Compile strictly de-identified aggregate JSON payloads for the PanCanGermline 2026 Web Atlas.

Reads ONLY aggregate/sanitized files from results/ and analysis/gene_panel/ (zero controlled-access files, zero per-case tables,
zero patient barcodes). Writes, all or nothing, the static assets of the zero-backend site:
  - portal/data/atlas_bundle.json          (panel gene table, variant catalog, WGD-LOH lookup, benchmarks, calculator constants)
  - portal/data/exome_loh_atlas.json.gz    (on-demand exome-wide background LOH reference, one cell per gene x cancer)
and rewrites the text of every element of portal/index.html that carries a data-stat-text="...{key}..." template, so that no number in the
static text can drift from the bundle (app.js renders the same templates at run time from meta.stats).

Contract with portal/app.js: app.js declares the bundle fields it reads in its "bundle-contract" block. This script ships exactly
those fields for the aggregate blocks (the gene table and the variant catalog keep every column because the TSV downloads write them)
and stops when a table lacks one. Nothing is defaulted: a missing column, an unmatched name, an empty merge, or a number that the
rounding would turn into zero ends the build with a message instead of a plausible wrong value.

Usage: .venv/bin/python -I portal/build_portal_data.py
"""
from __future__ import annotations

import gzip
import html as htmllib
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
PORTAL = ROOT / "portal"
OUT_DIR = PORTAL / "data"
OUT = OUT_DIR / "atlas_bundle.json"
EXOME_OUT = OUT_DIR / "exome_loh_atlas.json.gz"
INDEX_HTML = PORTAL / "index.html"
APP_JS = PORTAL / "app.js"

CANCER_NAMES = {
    "ACC": "Adrenocortical carcinoma",
    "BLCA": "Bladder urothelial carcinoma",
    "BRCA": "Breast invasive carcinoma",
    "CESC": "Cervical squamous cell carcinoma & endocervical adenocarcinoma",
    "CHOL": "Cholangiocarcinoma",
    "COAD": "Colon adenocarcinoma",
    "DLBC": "Diffuse large B-cell lymphoma",
    "ESCA": "Esophageal carcinoma",
    "GBM": "Glioblastoma",
    "HNSC": "Head & neck squamous cell carcinoma",
    "KICH": "Chromophobe renal cell carcinoma",
    "KIRC": "Clear cell renal cell carcinoma",
    "KIRP": "Papillary renal cell carcinoma",
    "LAML": "Acute myeloid leukemia",
    "LGG": "Lower-grade glioma",
    "LIHC": "Hepatocellular carcinoma",
    "LUAD": "Lung adenocarcinoma",
    "LUSC": "Lung squamous cell carcinoma",
    "MESO": "Mesothelioma",
    "OV": "Ovarian serous cystadenocarcinoma",
    "PAAD": "Pancreatic adenocarcinoma",
    "PCPG": "Pheochromocytoma & paraganglioma",
    "PRAD": "Prostate adenocarcinoma",
    "READ": "Rectal adenocarcinoma",
    "SARC": "Sarcoma",
    "SKCM": "Skin cutaneous melanoma",
    "STAD": "Stomach adenocarcinoma",
    "TGCT": "Testicular germ cell tumors",
    "THCA": "Thyroid carcinoma",
    "THYM": "Thymoma",
    "UCEC": "Uterine corpus endometrial carcinoma",
    "UCS": "Uterine carcinosarcoma",
    "UVM": "Uveal melanoma",
    "ALL": "All 33 cancer types",
}

BARCODE_RE = re.compile(r"TCGA[-_][A-Z0-9]{2}[-_][A-Z0-9]{4}", re.IGNORECASE)
CARRIER_BINS = ("1-2", "3-4", "5+")
BIN_LABELS = ["<10%", "10-20%", "20-40%", "40-60%", ">60%"]
BIN_TO_CODE = {label: code for code, label in enumerate(BIN_LABELS)}
# Rate bounds of the five background strata: the same cut points as analysis/A21 loh_prior_guidance (checked against every row below)
BIN_UPPER_BOUNDS = [0.10, 0.20, 0.40, 0.60]

# The four tracks of the engine benchmark chart (portal/app.js draws them for the missense class of all dominant genes and of the MaveDB genes)
CHART_TRACKS = ["T1_fastVEP_generic_v2", "T2_fastVEP_AlphaMissense_2025", "T4b_ZeroClinVar_VCEP_AM_MAVE", "T4_VCEP_AlphaMissense_MAVE"]
BENCH_REQUIRED_CLASSES = ("missense", "loss_of_function")

HR_CORE_GENES = ["BRCA1", "BRCA2", "PALB2", "RAD51C", "RAD51D", "BRIP1"]
MMR_GENES = ["MLH1", "MSH2", "MSH6", "PMS2"]
EPI_GENES = ["BRCA1", "RAD51C", "MLH1"]

# Tumor point scheme of analysis/A10c (np.clip(..., -2, 4) per variant) and the ACMG SVC v4.0 / Tavtigian likelihood-ratio cut points
# of lr_to_acmg_v4 (scripts/stats_lib.py, the rule A10c and A21 apply). tests/test_portal.py compares both with that code.
POINT_CAP = [-2, 4]
LR_THRESHOLDS = {"supporting": 2.08, "moderate": 4.33, "strong": 18.7}
# The project scheme gives no points for loss of the inherited variant copy (the pooled LR does not reach the benign cut)
LOSS_OF_VARIANT_COPY_PTS = 0

# Calling thresholds of the tumor findings, in SD of the within-cancer z-score unless noted (analysis/A10c). The positive ones are also part
# of the criterion names of the A10c table (the lookups below fail when a name changes); tests/test_portal.py compares all of them with A10c.
CALL = {"hr_sig_z": 1.5, "hrd_z": 1.0, "hrd_low_z": 0.5, "id6_low_z": 1.0, "mmr_z": 1.5, "mmr_hp": 10, "rppa_z": 1.5}
# analysis/A21 keeps a gene x cancer cell only when at least this many tumors have a segment at the gene midpoint (checked against the data below)
MIN_TUMORS = 5

# Columns whose small values are the point: kept to 3 significant digits instead of 4 decimals
SIGNIFICANT_COLUMN = re.compile(r"(^|_)(p|fdr)(_|$)|(^|_)af$")

# Allowed characters of a statistic that is written into HTML text (keeps the in-place rewrite of index.html safe)
STAT_TEXT = re.compile(r"[0-9A-Za-z .,%+&()/\-\u2212]*")
# An element whose whole content is the text of a template: <tag ... data-stat-text="{n_cases} cases" ...>text</tag>
STAT_ELEMENT = re.compile(r'(?P<open><(?P<tag>[a-z0-9]+)\b[^<>]*\sdata-stat-text="(?P<template>[^"]*)"[^<>]*>)(?P<text>[^<]*)(?P<close></(?P=tag)>)')
STAT_PLACEHOLDER = re.compile(r"\{([a-z0-9_]+)\}")
CONTRACT_BLOCK = re.compile(r"/\* bundle-contract:begin \*/(.*?)/\* bundle-contract:end \*/", re.S)

# Blocks that keep every column (the TSV downloads of app.js write the schema lists), all other blocks are trimmed to the contract
UNTRIMMED_BLOCKS = ("genes", "variants")


class BuildError(SystemExit):
    """A data problem that must stop the build; the message goes to stderr and the exit status is 1."""

    def __init__(self, message: str):
        super().__init__(f"portal build failed: {message}")


# ---------- generic helpers ----------
def shown(path: Path) -> str:
    """The path as the messages show it: relative to the repository when it is inside."""
    return str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)


def read_tsv(path: Path, required: list[str], **kwargs) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", **kwargs)
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise BuildError(f"{shown(path)} has no column(s) {missing}; it has {list(df.columns)}")
    if df.empty:
        raise BuildError(f"{shown(path)} is empty")
    return df


def read_json(path: Path, required: list[str]) -> dict:
    """A results JSON (strict JSON: an undefined number is null); every required key has to be present and not null."""
    data = json.loads(path.read_text(encoding="utf-8"))
    missing = [k for k in required if k not in data]
    if missing:
        raise BuildError(f"{shown(path)} has no key(s) {missing}; it has {sorted(data)}")
    undefined = [k for k in required if data[k] is None]
    if undefined:
        raise BuildError(f"{shown(path)} has null for {undefined}; the portal needs a defined value")
    return data


def unique_by(df: pd.DataFrame, key: str, what: str) -> pd.DataFrame:
    dup = df[df[key].duplicated(keep=False)][key].unique().tolist()
    if dup:
        raise BuildError(f"{what}: more than one row for {key} {dup[:5]}")
    return df


def clean_value(val):
    """JSON-safe Python scalar: NaN/NA become None; a value that is not a plain scalar is an error."""
    if val is None or val is pd.NA or val is pd.NaT:
        return None
    if isinstance(val, np.generic):
        val = val.item()
    if isinstance(val, bool):
        return val
    if isinstance(val, float):
        return val if math.isfinite(val) else None
    if isinstance(val, (int, str)):
        return val
    raise BuildError(f"unsupported value of type {type(val).__name__}: {val!r}")


def round_value(column: str, value: float) -> float:
    """3 significant digits for p-values, FDRs and allele frequencies, 4 decimals otherwise; never turns a non-zero value into 0."""
    if value == 0:
        return 0.0
    out = float(f"{value:.3g}") if SIGNIFICANT_COLUMN.search(column) else round(value, 4)
    if out == 0.0:
        raise BuildError(
            f"column {column!r}: the value {value!r} would be stored as 0 (rounding underflow); "
            "add the column to SIGNIFICANT_COLUMN in portal/build_portal_data.py"
        )
    return out


def df_to_records(df: pd.DataFrame, columns: list[str] | None = None, *, drop_empty: bool = False) -> list[dict]:
    """Rows as dicts with the given columns (all by default); optionally without null/empty keys to reduce the payload."""
    if columns is not None:
        missing = [c for c in columns if c not in df.columns]
        if missing:
            raise BuildError(f"table has no column(s) {missing}; it has {list(df.columns)}")
        df = df[columns]
    # A count column that holds a blank somewhere is read as float (43.0); a column whose present values are all whole numbers is written as integers
    whole = {
        c for c in df.columns
        if pd.api.types.is_float_dtype(df[c]) and df[c].notna().any() and bool((df[c].dropna() % 1 == 0).all())
    }
    out = []
    for row in df.to_dict("records"):
        rec = {}
        for key, val in row.items():
            cv = clean_value(val)
            if drop_empty and (cv is None or cv == ""):
                continue
            if isinstance(cv, float):
                cv = int(cv) if key in whole else round_value(str(key), cv)
            rec[key] = cv
        out.append(rec)
    return out


def merge_in(genes: pd.DataFrame, other: pd.DataFrame, columns: dict[str, str], what: str, *, outside_panel_ok: bool = False) -> pd.DataFrame:
    """Left-merge selected columns of a per-gene table into the panel table; the names must all match unless allowed."""
    unique_by(other, "gene", what)
    outside = sorted(set(other["gene"]) - set(genes["gene"]))
    if outside and not outside_panel_ok:
        raise BuildError(f"{what}: genes outside the panel table {outside[:8]}")
    sub = other[["gene", *columns]].rename(columns=columns)
    merged = genes.merge(sub, on="gene", how="left")
    matched = int(merged[list(columns.values())[0]].notna().sum())
    if matched == 0:
        raise BuildError(f"{what}: no panel gene matched")
    return merged


def fmt_int(n) -> str:
    return f"{int(round(float(n))):,}"


def fmt_dec(x, digits: int) -> str:
    return f"{float(x):.{digits}f}"


def bin_of(rate: float) -> str:
    for label, upper in zip(BIN_LABELS, BIN_UPPER_BOUNDS, strict=False):
        if rate < upper:
            return label
    return BIN_LABELS[-1]


def contract_from_app() -> dict:
    match = CONTRACT_BLOCK.search(APP_JS.read_text(encoding="utf-8"))
    if match is None:
        raise BuildError("portal/app.js has no bundle-contract block")
    return json.loads(match.group(1))


# ---------- exome-wide background LOH reference ----------
def build_exome_loh_bundle(ex: pd.DataFrame, cancers: list[str]) -> dict:
    """Columnar structure for every gene x cancer cell; rates are integers in units of 0.01% (basis points)."""
    if sorted(ex["cancer"].unique()) != cancers:
        raise BuildError("the exome atlas and the panel lookup do not cover the same cancer types")
    bad_bin = sorted(set(ex["loh_bg_bin"]) - set(BIN_TO_CODE))
    if bad_bin:
        raise BuildError(f"exome atlas has unknown background strata {bad_bin}")
    rate_cols = ("any_loh_rate", "del_loh_rate", "cn_loh_rate", "amp_loh_rate")
    # The stratum comes from the unrounded rate in analysis/A21; the stored (rounded) rate must fall in the same stratum so that
    # the portal never prints a rate on the wrong side of a stratum edge
    wrong = ex[ex["any_loh_rate"].map(bin_of) != ex["loh_bg_bin"]]
    if len(wrong):
        raise BuildError(f"{len(wrong)} exome cells have a rate outside their stratum, e.g. {wrong.iloc[0].to_dict()}")
    cancer_index = {c: i for i, c in enumerate(cancers)}
    codes = ex["loh_bg_bin"].map(BIN_TO_CODE).astype(int).tolist()
    cols = {
        "n": ex["n_tumors"].astype(int).tolist(),
        **{c: np.rint(ex[c].to_numpy(float) * 10000).astype(int).tolist() for c in rate_cols},
        "cn": np.rint(ex["mean_total_cn"].to_numpy(float) * 100).astype(int).tolist(),
        "bin": codes,
    }
    by_gene: dict[str, tuple[str, int, list]] = {}
    for i, (gene, chrom, pos, cancer) in enumerate(zip(ex["gene"], ex["chrom37"], ex["pos37_mid"], ex["cancer"])):
        entry = by_gene.get(gene)
        if entry is None:
            entry = (str(chrom), int(pos), [None] * len(cancers))
            by_gene[gene] = entry
        elif entry[0] != str(chrom) or entry[1] != int(pos):
            raise BuildError(f"exome atlas: gene {gene} has more than one locus")
        slot = cancer_index[cancer]
        if entry[2][slot] is not None:
            raise BuildError(f"exome atlas: duplicate row for {gene} / {cancer}")
        entry[2][slot] = [cols["n"][i], cols["any_loh_rate"][i], cols["del_loh_rate"][i], cols["cn_loh_rate"][i],
                          cols["amp_loh_rate"][i], cols["cn"][i], cols["bin"][i]]
    return {
        "cancers": cancers,
        "cell_fields": ["n_tumors", "any_loh_bp", "del_loh_bp", "cn_loh_bp", "amp_loh_bp", "mean_total_cn_x100", "bin_code"],
        "genes": [[g, ch, mid, cells] for g, (ch, mid, cells) in sorted(by_gene.items())],
    }


# ---------- panel LOH lookup ----------
LOOKUP_CELL_FIELDS = [
    "n_tumors", "any_loh_rate", "del_loh_rate", "cn_loh_rate", "amp_loh_rate", "loh_bg_bin",
    "acmg_v4_pts_segment_loh", "acmg_v4_pts_loss_of_wt", "mean_total_cn", "homdel_rate",
]


def build_loh_lookup(loh_lu: pd.DataFrame) -> tuple[dict, dict]:
    loci = loh_lu.groupby("gene")[["chrom37", "pos37_mid"]].nunique()
    if (loci > 1).any().any():
        raise BuildError("panel LOH lookup: a gene has more than one locus")
    wrong = loh_lu[loh_lu["any_loh_rate"].map(bin_of) != loh_lu["loh_bg_bin"]]
    if len(wrong):
        raise BuildError(f"{len(wrong)} panel LOH cells have a rate outside their stratum")
    index: dict[str, dict[str, dict[str, list]]] = {}
    gene_loci: dict[str, list] = {}
    for r in loh_lu.itertuples(index=False):
        gene_loci.setdefault(r.gene, [str(r.chrom37), int(r.pos37_mid)])
        by_cancer = index.setdefault(r.gene, {}).setdefault(r.cancer, {})
        if r.wgd_stratum in by_cancer:
            raise BuildError(f"panel LOH lookup: duplicate row {r.gene} / {r.cancer} / {r.wgd_stratum}")
        by_cancer[r.wgd_stratum] = [
            int(r.n_tumors), round_value("any_loh_rate", float(r.any_loh_rate)), round_value("del_loh_rate", float(r.del_loh_rate)),
            round_value("cn_loh_rate", float(r.cn_loh_rate)), round_value("amp_loh_rate", float(r.amp_loh_rate)), str(r.loh_bg_bin),
            int(r.acmg_v4_pts_segment_loh), int(r.acmg_v4_pts_loss_of_wt), round(float(r.mean_total_cn), 3),
            round_value("homdel_rate", float(r.homdel_rate)),
        ]
    return index, gene_loci


# ---------- calculator constants (points and likelihood ratios come from results/, never from the app) ----------
MSK_METRIC_PREFIX = {"seg": "Any LOH", "wt": "Allele-specific Loss_of_WT", "mut": "Allele-specific Loss_of_Mut"}
MSK_POOLED_STRATUM = "MH Stratified (exact Gene x Cancer)"
HR_SIG_CRITERION = "Core HR: locus LOH + sequence signature (ID6/SBS3)"
# Names of the A10c criteria; the calling thresholds in them are the ones of CALL, so a changed threshold fails the lookup of the row
CRITERIA = {
    "hr_loh_sig": HR_SIG_CRITERION,
    "hr_loh_hrd": f"Core HR: locus LOH + HRD >= {CALL['hrd_z']:.1f} SD",
    "mmr": f"MMR: MSI slippage (>={CALL['mmr_hp']} hp indels) or SBS_MMR >= {CALL['mmr_z']:.1f} SD",
    "rppa": f"RPPA tumor protein depletion (rank-INT z <= -{CALL['rppa_z']:.1f} SD)",
    "epi": "Somatic promoter methylation phenocopy (BRCA1/RAD51C/MLH1)",
}
HR_SIG_THRESHOLD_CRITERION = f"Core HR: sequence signature (ID6 or SBS3 >= {CALL['hr_sig_z']:.1f} SD)"
TCGA_SEG_CRITERIA = {"<10%": "LOH at rare-background locus (bg < 10%)", "10-20%": "LOH at low-background locus (bg 10-20%)"}


def _one_row(df: pd.DataFrame, mask: pd.Series, what: str) -> pd.Series:
    rows = df[mask]
    if len(rows) != 1:
        raise BuildError(f"{what}: expected exactly one row, found {len(rows)}")
    return rows.iloc[0]


def build_calculator(loh_lu: pd.DataFrame, ex: pd.DataFrame, a13b_lr: pd.DataFrame, a10c_lr: pd.DataFrame, a21_sum: dict) -> dict:
    seg_col, wt_col = "acmg_v4_pts_segment_loh", "acmg_v4_pts_loss_of_wt"
    # The points of a stratum are the ones A21 derived from the MSK-IMPACT likelihood ratios; every row of both catalogs has to agree
    declared = a21_sum["bin_points_segment_loss_of_wt"]
    if list(declared) != BIN_LABELS:
        raise BuildError(f"A21 bin_points_segment_loss_of_wt covers {list(declared)}, expected {BIN_LABELS}")
    points = {}
    for label in BIN_LABELS:
        if len(declared[label]) != 2:
            raise BuildError(f"A21 bin_points_segment_loss_of_wt[{label!r}] is {declared[label]}, expected [segment points, Loss_of_WT points]")
        seg, wt = (int(x) for x in declared[label])
        for source, frame in (("panel LOH lookup", loh_lu), ("exome-wide atlas", ex)):
            pairs = frame.loc[frame["loh_bg_bin"] == label, [seg_col, wt_col]].drop_duplicates()
            if pairs.empty:
                raise BuildError(f"{source} has no row in the stratum {label}")
            found = {(int(a), int(b)) for a, b in pairs.itertuples(index=False)}
            if found != {(seg, wt)}:
                raise BuildError(f"{source}, stratum {label}: rows carry the points {sorted(found)} but A21 reports {(seg, wt)}; rerun A21")
        points[label] = {"seg": seg, "wt": wt, "mut": LOSS_OF_VARIANT_COPY_PTS}

    lr: dict[str, dict] = {}
    for kind, prefix in MSK_METRIC_PREFIX.items():
        lr[kind] = {}
        for label in BIN_LABELS:
            row = _one_row(
                a13b_lr, a13b_lr["metric"].str.startswith(prefix) & (a13b_lr["stratum"] == f"bg LOH {label}"),
                f"A13b LR {prefix} / {label}",
            )
            lr[kind][label] = {
                "lr": round(float(row["lr"]), 4), "ci_lo": round(float(row["ci_lo"]), 4), "ci_hi": round(float(row["ci_hi"]), 4),
                "events": int(row["plp_events"]), "n": int(row["plp_n"]),
            }
    pooled = {}
    for kind, prefix in MSK_METRIC_PREFIX.items():
        row = _one_row(
            a13b_lr, a13b_lr["metric"].str.startswith(prefix) & (a13b_lr["stratum"] == MSK_POOLED_STRATUM),
            f"A13b pooled LR {prefix}",
        )
        pooled[kind] = {"lr": round(float(row["lr"]), 4), "ci_lo": round(float(row["ci_lo"]), 4), "ci_hi": round(float(row["ci_hi"]), 4)}

    tcga_seg = {}
    for label, criterion in TCGA_SEG_CRITERIA.items():
        row = _one_row(a10c_lr, (a10c_lr["criterion"] == criterion) & (a10c_lr["scope"] == "all_LoF_genes"), f"A10c {criterion}")
        tcga_seg[label] = {"lr": round(float(row["lr_pos"]), 4), "ci_lo": round(float(row["ci_lo"]), 4), "ci_hi": round(float(row["ci_hi"]), 4)}

    criteria: dict[str, dict] = {}
    for key, criterion in CRITERIA.items():
        criteria[key] = {}
        for scope_key, scope in (("all", "all_LoF_genes"), ("missense", "missense_only")):
            mask = (a10c_lr["criterion"] == criterion) & (a10c_lr["scope"] == scope)
            if key == "epi" and scope == "missense_only":
                if mask.any():
                    raise BuildError("A10c now calibrates the methylation phenocopy on missense variants; update the portal")
                continue
            row = _one_row(a10c_lr, mask, f"A10c {criterion} / {scope}")
            criteria[key][scope_key] = {
                "lr_pos": round(float(row["lr_pos"]), 4), "ci_lo": round(float(row["ci_lo"]), 4), "ci_hi": round(float(row["ci_hi"]), 4),
                "lr_neg": round(float(row["lr_neg"]), 4), "neg_ci_lo": round(float(row["neg_ci_lo"]), 4),
                "neg_ci_hi": round(float(row["neg_ci_hi"]), 4),
                "pts_present": int(row["pts_present"]), "pts_absent": int(row["pts_absent"]),
            }

    # Point weights of the project scheme, read from the calibrated criteria table
    pathway = {criteria[k][s]["pts_present"] for k in ("hr_loh_sig", "hr_loh_hrd", "mmr") for s in ("all", "missense")}
    protein = {criteria["rppa"][s]["pts_present"] for s in ("all", "missense")}
    if len(pathway) != 1 or len(protein) != 1:
        raise BuildError(f"A10c criteria table gives inconsistent points: pathway {pathway}, protein {protein}")
    _one_row(a10c_lr, (a10c_lr["criterion"] == HR_SIG_THRESHOLD_CRITERION) & (a10c_lr["scope"] == "all_LoF_genes"), "A10c HR signature threshold")
    return {
        "bins": BIN_LABELS,
        "bin_edges": BIN_UPPER_BOUNDS,
        "min_tumors": MIN_TUMORS,
        "points": points,
        "scheme": {
            "pathway_pts": pathway.pop(),
            "protein_pts": protein.pop(),
            "negative_hr_pts": criteria["hr_loh_sig"]["missense"]["pts_absent"],
            "cap": POINT_CAP,
        },
        "thresholds": LR_THRESHOLDS,
        "lr": lr,
        "lr_pooled": pooled,
        "lr_tcga_segment": tcga_seg,
        "criteria": criteria,
    }


# ---------- headline numbers and the text statistics ----------
def build_stats_and_kpis(ctx: dict) -> tuple[dict, dict[str, str]]:
    a1_freq, all_row = ctx["a1_freq"], ctx["all_row"]
    a0, a13b_sum, a21_sum = ctx["a0"], ctx["a13b_sum"], ctx["a21_sum"]
    bench, val = ctx["bench"], ctx["val"]
    subtiers, sym, mave = ctx["subtiers"], ctx["sym"], ctx["mave"]
    genes, cat, lookup, ex = ctx["genes"], ctx["cat"], ctx["lookup"], ctx["ex"]
    calc = ctx["calculator"]
    s1_cols, s2_cols, s3_rows = ctx["s1_cols"], ctx["s2_cols"], ctx["s3_rows"]
    scheme = calc["scheme"]

    def bench_row(consequence: str, track: str) -> pd.Series:
        return _one_row(bench, (bench["consequence"] == consequence) & (bench["track"] == track), f"A17b {consequence} / {track}")

    mave_keys = [c for c in bench["consequence"].unique() if re.fullmatch(r"missense_in_\d+_mave_genes", c)]
    if len(mave_keys) != 1:
        raise BuildError(f"A17b engine comparison has {len(mave_keys)} missense_in_<n>_mave_genes classes, expected one: {mave_keys}")
    mave_key = mave_keys[0]
    n_mave_primary = int(re.fullmatch(r"missense_in_(\d+)_mave_genes", mave_key).group(1))
    # the class name states how many dominant genes have a MaveDB assay: check it against the panel and the assay table
    primary_genes = set(genes.loc[genes["primary_v2"].astype(bool), "gene"])
    mave_primary = sorted(set(mave["gene"]) & primary_genes)
    if len(mave_primary) != n_mave_primary:
        raise BuildError(f"A17b names {n_mave_primary} MaveDB dominant genes ({mave_key}) but the assay table covers {len(mave_primary)}: {mave_primary}")
    missing_classes = [c for c in BENCH_REQUIRED_CLASSES if c not in set(bench["consequence"])]
    if missing_classes:
        raise BuildError(f"A17b engine comparison lacks the consequence class(es) {missing_classes}")
    for cons in ("missense", mave_key):
        for track in CHART_TRACKS:
            bench_row(cons, track)
    t1_all, t4_all = bench_row("missense", "T1_fastVEP_generic_v2"), bench_row("missense", "T4_VCEP_AlphaMissense_MAVE")
    t1_m16, t4_m16 = bench_row(mave_key, "T1_fastVEP_generic_v2"), bench_row(mave_key, "T4_VCEP_AlphaMissense_MAVE")
    oot = _one_row(val, val["benchmark"] == "Out-of-time ClinVar 2018->2026: Missense only", "A10c out-of-time missense benchmark")

    # Tumors with ABSOLUTE calls: the largest per-gene tumor count of a cancer type, summed over the cancer types (both catalogs have to agree)
    abs_exome = int(ex.groupby("cancer")["n_tumors"].max().sum())
    abs_panel = int(lookup[lookup["wgd_stratum"] == "all"].groupby("cancer")["n_tumors"].max().sum())
    if abs_exome != abs_panel:
        raise BuildError(f"the exome atlas ({abs_exome}) and the panel lookup ({abs_panel}) count different numbers of ABSOLUTE-profiled tumors")
    for name, frame in (("exome atlas", ex), ("panel lookup", lookup)):
        if int(frame["n_tumors"].min()) != MIN_TUMORS:
            raise BuildError(f"{name}: the smallest tumor count is {int(frame['n_tumors'].min())} but analysis/A21 keeps cells from {MIN_TUMORS} tumors")

    n_cases = int(all_row["n_cases"])
    n_pancan = int(a0["carrier_patients"])
    expected = float(all_row["expected_gnomad"])
    n_primary = int(genes["primary_v2"].sum())
    n_ar = int(((genes["moi_class_v2"] == "AR") & ~genes["primary_v2"]).sum())
    n_other = int(len(genes) - n_primary - n_ar)
    if n_primary + n_ar + n_other != len(genes) or (genes["primary_v2"] & (genes["moi_class_v2"] == "AR")).any():
        raise BuildError("panel gene groups are not disjoint")
    n_burden = int(genes["burden_fdr"].notna().sum())
    kpis = {
        "tcga_cases": n_cases,
        "tcga_pancan_cases": n_pancan,
        "tcga_carriers": int(all_row["n_carriers"]),
        "tcga_carrier_pct": round(float(all_row["freq"]) * 100, 4),
        "gnomad_expected_carriers": round(expected, 2),
        "gnomad_expected_pct": round(expected / n_cases * 100, 4),
        "excess_raw_per_100": round(float(all_row["excess_per_100"]), 4),
        "calibrated_excess_per_100": round(float(all_row["excess_calibrated_per_100"]), 4),
        "variant_atlas_count": int(len(cat)),
        "msk_patients": int(a13b_sum["msk_patients"]),
        "msk_germline_calls": int(a13b_sum["msk_total_germline_observations"]),
        "baseline_missense_recall_pct": round(float(t1_all["sensitivity"]) * 100, 4),
        "updated_missense_recall_pct": round(float(t4_all["sensitivity"]) * 100, 4),
        "mave16_baseline_recall_pct": round(float(t1_m16["sensitivity"]) * 100, 4),
        "mave16_baseline_tp": int(t1_m16["tp"]),
        "mave16_plp": int(t1_m16["clinvar_plp"]),
        "mave16_missense_recall_pct": round(float(t4_m16["sensitivity"]) * 100, 4),
        "mave16_benign_fp": int(t4_m16["fp_blb"]),
        "mave16_benign_total": int(t4_m16["clinvar_blb"]),
        "oot_missense_mh_lr": round(float(oot["mh_gene_lr_ge2pts"]), 4),
    }

    stats: dict[str, str] = {}

    def put(key: str, text: str) -> None:
        if key in stats:
            raise BuildError(f"duplicate statistic {key}")
        if not STAT_TEXT.fullmatch(text):
            raise BuildError(f"statistic {key} has characters that are not allowed in static text: {text!r}")
        stats[key] = text

    cancer_rows = a1_freq[a1_freq["cancer"] != "ALL"].sort_values("excess_per_100", ascending=False)
    top = [CANCER_NAMES[c] for c in cancer_rows["cancer"].head(2)]
    top_text = " and ".join(f"{name[0].lower()}{name[1:]}" for name in top)

    # Subtier counts and the share of unique VUS that the updated track downgrades to likely benign / benign
    n_vus = int(subtiers["unique_variants"].sum())
    down = subtiers[subtiers["svc_v4_subtier"].str.startswith("Downgraded")]
    if len(down) != 2:
        raise BuildError(f"expected two Downgraded sub-tiers, found {down['svc_v4_subtier'].tolist()}")
    pct_down = float(down["unique_variants"].sum()) / n_vus * 100

    # Within-gene validation summary
    n_val = len(val)
    n_mod = int((val["mh_gene_lr_ge2pts"] >= LR_THRESHOLDS["moderate"]).sum())
    n_sup_lo = int((val["mh2_lo"] >= LR_THRESHOLDS["supporting"]).sum())

    # Exome atlas coverage
    n_exome_genes = int(a21_sum["exome_genes_covered"])
    chrx = ex[ex["chrom37"] == "X"]
    chrx_cancers = sorted(chrx["cancer"].unique())
    per_gene_cancers = ex.groupby("gene")["cancer"].nunique()

    tp53_ov = _one_row(lookup, (lookup["gene"] == "TP53") & (lookup["cancer"] == "OV") & (lookup["wgd_stratum"] == "all"), "panel lookup TP53 / OV")
    brca1_ov = _one_row(lookup, (lookup["gene"] == "BRCA1") & (lookup["cancer"] == "OV") & (lookup["wgd_stratum"] == "all"), "panel lookup BRCA1 / OV")

    chrx_tumors = chrx["n_tumors"]
    put("n_cases", fmt_int(n_cases))
    put("n_pancan_cases", fmt_int(n_pancan))
    put("n_excluded_cases", fmt_int(n_pancan - n_cases))
    put("n_cancers", fmt_int(len(ctx["cancers"])))
    put("n_carriers", fmt_int(kpis["tcga_carriers"]))
    put("carrier_pct", fmt_dec(kpis["tcga_carrier_pct"], 1))
    put("expected_carriers", fmt_int(expected))
    put("expected_pct", fmt_dec(kpis["gnomad_expected_pct"], 1))
    put("excess_raw_per_100", fmt_dec(kpis["excess_raw_per_100"], 1))
    put("excess_cal_per_100", fmt_dec(kpis["calibrated_excess_per_100"], 1))
    put("top_excess_cancers", top_text)
    put("n_panel_genes", fmt_int(len(genes)))
    put("n_primary_genes", fmt_int(n_primary))
    put("n_ar_genes", fmt_int(n_ar))
    put("n_other_genes", fmt_int(n_other))
    put("n_burden_genes", fmt_int(n_burden))
    put("n_panel_loh_genes", fmt_int(a21_sum["panel_genes_covered"]))
    put("n_variants", fmt_int(len(cat)))
    put("n_s1_columns", fmt_int(len(s1_cols)))
    put("n_s2_columns", fmt_int(len(s2_cols)))
    put("n_s2_extra_columns", fmt_int(len(s2_cols) - len(s1_cols)))
    put("n_s3_rows", fmt_int(s3_rows))
    put("n_vus_unique", fmt_int(n_vus))
    put("pct_vus_downgraded", fmt_dec(pct_down, 1))
    put("n_exome_genes", fmt_int(n_exome_genes))
    put("n_exome_pairs", fmt_int(a21_sum["exome_gene_cancer_rows"]))
    put("n_absolute_tumors", fmt_int(abs_exome))
    put("min_tumors", fmt_int(MIN_TUMORS))
    put("n_chrx_genes", fmt_int(chrx["gene"].nunique()))
    put("chrx_tumors_min", fmt_int(chrx_tumors.min()))
    put("chrx_tumors_max", fmt_int(chrx_tumors.max()))
    put("chrx_cancers", ", ".join(chrx_cancers))
    put("n_chrx_cancers", fmt_int(len(chrx_cancers)))
    put("n_genes_partial_coverage", fmt_int(int((per_gene_cancers < len(ctx["cancers"])).sum())))
    put("n_msk_patients", fmt_int(kpis["msk_patients"]))
    put("n_msk_calls", fmt_int(kpis["msk_germline_calls"]))
    put("n_mave_assays", fmt_int(len(mave)))
    put("n_mave_genes", fmt_int(mave["gene"].nunique()))
    put("n_mave_primary_genes", fmt_int(n_mave_primary))
    put("recall_t1_all", fmt_dec(kpis["baseline_missense_recall_pct"], 1))
    put("recall_t4_all", fmt_dec(kpis["updated_missense_recall_pct"], 1))
    put("fold_t4_vs_t1_all", fmt_dec(kpis["updated_missense_recall_pct"] / kpis["baseline_missense_recall_pct"], 1))
    put("recall_t1_mave16", fmt_dec(kpis["mave16_baseline_recall_pct"], 1))
    put("recall_t4_mave16", fmt_dec(kpis["mave16_missense_recall_pct"], 1))
    put("tp_t1_mave16", fmt_int(kpis["mave16_baseline_tp"]))
    put("plp_mave16", fmt_int(kpis["mave16_plp"]))
    put("fp_mave16", fmt_int(kpis["mave16_benign_fp"]))
    put("blb_mave16", fmt_int(kpis["mave16_benign_total"]))
    put("n_tracks", fmt_int(len(sym)))
    put("n_val_benchmarks", fmt_int(n_val))
    put("n_val_moderate", fmt_int(n_mod))
    put("n_val_supporting_lo", fmt_int(n_sup_lo))
    put("lr_supporting", fmt_dec(LR_THRESHOLDS["supporting"], 2))
    put("lr_moderate", fmt_dec(LR_THRESHOLDS["moderate"], 2))
    put("lr_pooled_wt", fmt_dec(calc["lr_pooled"]["wt"]["lr"], 2))
    put("lr_pooled_seg", fmt_dec(calc["lr_pooled"]["seg"]["lr"], 2))
    put("lr_pooled_mut", fmt_dec(calc["lr_pooled"]["mut"]["lr"], 2))
    put("lr_wt_gt60", fmt_dec(calc["lr"]["wt"][">60%"]["lr"], 2))
    put("lr_rppa_missense", fmt_dec(calc["criteria"]["rppa"]["missense"]["lr_pos"], 2))
    put("tp53_ov_loh_pct", fmt_dec(float(tp53_ov["any_loh_rate"]) * 100, 0))
    put("brca1_ov_loh_pct", fmt_dec(float(brca1_ov["any_loh_rate"]) * 100, 0))
    # Point weights of the tumor scheme, calling thresholds and the gene sets it applies to
    put("pts_pathway", f"+{scheme['pathway_pts']}")
    put("pts_protein", f"+{scheme['protein_pts']}")
    put("pts_negative", f"\u2212{abs(scheme['negative_hr_pts'])}")
    put("pts_cap_lo", f"\u2212{abs(scheme['cap'][0])}")
    put("pts_cap_hi", f"+{scheme['cap'][1]}")
    for name, value in CALL.items():
        put(f"call_{name}", fmt_int(value) if name == "mmr_hp" else fmt_dec(value, 1))
    put("hr_core_genes_list", ", ".join(HR_CORE_GENES))
    put("mmr_genes_list", ", ".join(MMR_GENES))
    put("epi_genes_list", ", ".join(EPI_GENES))
    return kpis, stats


# ---------- privacy checks on the finished payloads ----------
def check_privacy(bundle: dict, payload: str, exome_json: str) -> None:
    for name, text in (("atlas_bundle.json", payload), ("exome_loh_atlas.json.gz", exome_json)):
        if BARCODE_RE.search(text):
            raise BuildError(f"{name} contains a string shaped like a TCGA barcode")
    private_key = re.compile(r"carrier|patient|case|sample|barcode|aliquot", re.IGNORECASE)
    withheld = ("E_freq", "E_loh", "E_expr", "E_som", "n_evidence")
    for v in bundle["variants"]:
        if v["carriers_bin"] not in CARRIER_BINS:
            raise BuildError(f"variant {v['variant_id_grch38']} has the carrier bin {v['carriers_bin']!r}")
        extra = [k for k in v if private_key.search(k) and k != "carriers_bin"]
        if extra:
            raise BuildError(f"variant {v['variant_id_grch38']} has the per-case field(s) {extra}")
        if v["carriers_bin"] == "1-2" and any(k in v for k in withheld):
            raise BuildError(f"variant {v['variant_id_grch38']} (1-2 carriers) has tumor evidence flags")


# ---------- orchestration ----------
def build() -> tuple[dict, dict, dict[str, str]]:
    contract = contract_from_app()
    panel = read_tsv(
        ROOT / "analysis/gene_panel/primary_set_v2.tsv",
        ["gene", "primary_v2", "moi_class_v2", "mechanism_v2", "allele_rule", "basis_v2", "clingen_cancer_dominant",
         "clingen_cancer_recessive", "in_acmg_sf", "in_2018_panel"],
    )
    unique_by(panel, "gene", "panel table")
    gene_ex = read_tsv(RESULTS / "A1_gene_excess_main.tsv", ["gene", "carriers", "expected_gnomad", "fold", "fdr_excess"])
    a1_freq = read_tsv(RESULTS / "A1_carrier_frequency_main.tsv", [
        "cancer", "n_cases", "n_carriers", "freq", "ci_lo", "ci_hi", "expected_gnomad", "excess_per_100", "excess_calibrated_per_100"])
    a4c_g = read_tsv(RESULTS / "A4c_gene_second_hits_main.tsv", [
        "gene", "carriers_seg", "loh_obs", "loh_fold", "loh_fdr", "loh_wgd_fold", "del_loh", "cn_loh", "amp_loh", "carriers_dual",
        "biallelic_obs", "biallelic_fold", "biallelic_fdr"])
    a5b_g = read_tsv(RESULTS / "A5b_gene_expression_main.tsv", ["gene", "consequence_class", "carriers_cn", "beta_cn_int", "fdr_cn_int"])
    a5b_rppa = read_tsv(RESULTS / "A5b_rppa_gene_main.tsv", [
        "gene", "relation", "is_primary_ab", "consequence_class", "carriers_cn", "beta_cn_int", "fdr_cn_int"])
    a5d_ms = read_tsv(RESULTS / "A5d_cptac_ms_cis_main.tsv", ["scope", "gene", "n_assayed", "mean_ms_z", "fdr"])
    msk_g = read_tsv(RESULTS / "A13b_msk_gene_loh_replication.tsv", ["gene", "msk_carriers", "msk_loss_wt_fold", "msk_loss_wt_fdr"])

    # 1. Gene table: burden, second hits, RNA, RPPA, CPTAC MS, MSK-IMPACT replication
    genes = panel[["gene", "primary_v2", "moi_class_v2", "mechanism_v2", "allele_rule", "basis_v2", "clingen_cancer_dominant",
                   "clingen_cancer_recessive", "in_acmg_sf", "in_2018_panel"]].copy()
    genes = merge_in(genes, gene_ex, {"carriers": "tcga_carriers", "expected_gnomad": "gnomad_exp", "fold": "burden_rr",
                                      "fdr_excess": "burden_fdr"}, "A1 gene excess")
    genes = merge_in(genes, a4c_g, {
        "carriers_seg": "tcga_loh_n", "loh_obs": "loh_obs", "loh_fold": "loh_fold", "loh_fdr": "loh_fdr", "loh_wgd_fold": "loh_wgd_fold",
        "del_loh": "del_loh_n", "cn_loh": "cn_loh_n", "amp_loh": "amp_loh_n", "carriers_dual": "carriers_dual",
        "biallelic_obs": "biallelic_obs", "biallelic_fold": "biallelic_fold", "biallelic_fdr": "biallelic_fdr"}, "A4c gene second hits")
    rna = a5b_g[a5b_g["consequence_class"] == "all"]
    genes = merge_in(genes, rna, {"carriers_cn": "rna_carriers", "beta_cn_int": "rna_cn_adj_sd", "fdr_cn_int": "rna_fdr"}, "A5b RNA (all)")
    rppa = a5b_rppa[(a5b_rppa["relation"] == "cis") & a5b_rppa["is_primary_ab"].astype(bool) & (a5b_rppa["consequence_class"] == "all")]
    genes = merge_in(genes, rppa, {"carriers_cn": "rppa_carriers", "beta_cn_int": "rppa_cn_adj_sd", "fdr_cn_int": "rppa_fdr"}, "A5b RPPA (cis, primary antibody, all)")
    # A blank carriers_cn means that the copy-number-adjusted model was not fitted (fewer than 3 carriers): its estimate is blank as well.
    # The FDR may be blank for a fitted model that was not part of the FDR family; an FDR without an estimate is an error.
    for prefix in ("rna", "rppa"):
        carriers, beta, fdr = genes[f"{prefix}_carriers"], genes[f"{prefix}_cn_adj_sd"], genes[f"{prefix}_fdr"]
        if (carriers.isna() != beta.isna()).any():
            bad = genes.loc[carriers.isna() != beta.isna(), "gene"].tolist()
            raise BuildError(f"A5b {prefix}: carriers_cn and beta_cn_int are not blank together for {bad[:8]}")
        if (fdr.notna() & beta.isna()).any():
            raise BuildError(f"A5b {prefix}: an FDR without a copy-number-adjusted estimate for {genes.loc[fdr.notna() & beta.isna(), 'gene'].tolist()[:8]}")
    ms = a5d_ms[a5d_ms["scope"] == "gene"]
    genes = merge_in(genes, ms, {"n_assayed": "cptac_n", "mean_ms_z": "cptac_ms_z", "fdr": "cptac_fdr"}, "A5d CPTAC mass spectrometry")
    genes = merge_in(genes, msk_g, {"msk_carriers": "msk_carriers", "msk_loss_wt_fold": "msk_loss_wt_fold",
                                    "msk_loss_wt_fdr": "msk_loss_wt_fdr"}, "A13b MSK-IMPACT replication", outside_panel_ok=True)

    # 2. Gene x cancer cells with carriers (matrix, gene drawer)
    a19 = read_tsv(RESULTS / "A19_gene_cancer_counts.tsv", [
        "gene", "cancer", "n_cases", "carriers", "expected_gnomad", "carrier_freq", "fdr_tcga", "fdr_gnomad"])
    a4c_gc = read_tsv(RESULTS / "A4c_gene_cancer_second_hits_main.tsv", [
        "gene", "cancer", "carriers_dual", "biallelic_obs", "biallelic_fold", "biallelic_fdr", "biallelic_p"])
    nonzero = a19[a19["carriers"] > 0][["gene", "cancer", "n_cases", "carriers", "expected_gnomad", "carrier_freq", "fdr_tcga", "fdr_gnomad"]]
    pairs = a4c_gc.merge(nonzero[["gene", "cancer"]], on=["gene", "cancer"], how="left", indicator=True)
    if (pairs["_merge"] != "both").any():
        raise BuildError("A4c gene x cancer rows with no carriers in A19: " + str(pairs[pairs["_merge"] != "both"][["gene", "cancer"]].values.tolist()[:5]))
    gc_cells = nonzero.merge(
        a4c_gc[["gene", "cancer", "carriers_dual", "biallelic_obs", "biallelic_fold", "biallelic_fdr"]], on=["gene", "cancer"], how="left")

    # 3. WGD-stratified panel LOH lookup, exome-wide reference
    loh_lu = read_tsv(RESULTS / "catalog/tcga_panel_loh_wgd_lookup_2026.tsv", [
        "gene", "chrom37", "pos37_mid", "cancer", "wgd_stratum", "n_tumors", "any_loh_rate", "del_loh_rate", "cn_loh_rate",
        "amp_loh_rate", "homdel_rate", "mean_total_cn", "loh_bg_bin", "acmg_v4_pts_segment_loh", "acmg_v4_pts_loss_of_wt"])
    ex = read_tsv(RESULTS / "catalog/tcga_exomewide_loh_background_atlas_2026.tsv.gz", [
        "gene", "chrom37", "pos37_mid", "cancer", "n_tumors", "any_loh_rate", "del_loh_rate", "cn_loh_rate", "amp_loh_rate",
        "mean_total_cn", "loh_bg_bin", "acmg_v4_pts_segment_loh", "acmg_v4_pts_loss_of_wt"], dtype={"chrom37": str})
    cancers = sorted(loh_lu["cancer"].unique().tolist())
    loh_index, gene_loci = build_loh_lookup(loh_lu)

    # 4. Variant atlas (Data S2 is a strict superset of Data S1)
    cat = read_tsv(RESULTS / "catalog/germline_variant_atlas_2026_enriched.tsv", ["gene", "carriers_bin"], low_memory=False)
    s1_cols = list(read_tsv(RESULTS / "catalog/germline_plp_catalog_2026.tsv", ["gene"]).columns)
    s2_cols = list(cat.columns)
    if s2_cols[: len(s1_cols)] != s1_cols:
        raise BuildError("Data S2 does not start with the Data S1 columns")

    # 5. Benchmarks, VUS sub-tiers, calibrations
    bench_all = read_tsv(RESULTS / "A17b_engine_comparison_clinvar.tsv", [
        "reference", "consequence", "track", "clinvar_plp", "tp", "sensitivity", "clinvar_blb", "fp_blb", "fpr_blb", "precision_vs_blb"])
    bench = bench_all[bench_all["reference"] == "ClinVar >=2*"]
    subtiers = read_tsv(RESULTS / "A17b_vus_subtiers_svc_v4.tsv", ["svc_v4_subtier", "unique_variants", "median_am_score", "loh_fold"])
    sym = read_tsv(RESULTS / "A17b_symmetric_tcga_excess.tsv", [
        "track", "primary_carriers_obs", "primary_carriers_exp", "calibrated_excess_per_100", "loh_fold"])
    a10c_lr = read_tsv(RESULTS / "A10c_tumor_criteria_lr_table_main.tsv", [
        "criterion", "scope", "lr_pos", "ci_lo", "ci_hi", "lr_neg", "neg_ci_lo", "neg_ci_hi", "acmg_v4_if_present", "acmg_v4_if_absent",
        "pts_present", "pts_absent"])
    val = read_tsv(RESULTS / "A10c_bayesian_model_validation_main.tsv", [
        "benchmark", "n_pos", "n_neg", "lr_ge2pts", "mh_gene_lr_ge2pts", "mh2_lo", "mh2_hi", "auc"])
    a13b_lr = read_tsv(RESULTS / "A13b_msk_baseline_stratified_lr.tsv", [
        "metric", "stratum", "plp_events", "plp_n", "plp_rate", "ctrl_rate", "lr", "ci_lo", "ci_hi"])
    a13b_lin = read_tsv(RESULTS / "A13b_msk_lineage_replication.tsv", [
        "discovery", "msk_carriers", "loss_wt_n", "loss_wt_rate", "loss_wt_fold", "p_loss_wt"])
    a6c_rec = read_tsv(RESULTS / "A6c_recessive_mechanism_signatures_main.tsv", [
        "test", "signature", "carriers", "mean_raw", "beta_z", "fdr_mwu"])
    mave = read_tsv(RESULTS / "A16b_mave_assay_oddspath.tsv", [
        "gene", "role", "n_assay_variants", "oddspath_pathogenic", "ps3_points", "bs3_points"])
    a21_sum = read_json(RESULTS / "A21_summary.json", [
        "exome_genes_covered", "exome_gene_cancer_rows", "panel_genes_covered", "bin_points_segment_loss_of_wt"])
    a13b_sum = read_json(RESULTS / "A13b_summary.json", ["msk_patients", "msk_total_germline_observations"])
    a0 = read_json(RESULTS / "A0_pipeline_counts.json", ["carrier_patients"])

    all_row = _one_row(a1_freq, a1_freq["cancer"] == "ALL", "A1 carrier frequency (ALL)")
    calculator = build_calculator(loh_lu, ex, a13b_lr, a10c_lr, a21_sum)
    ctx = {
        "a1_freq": a1_freq, "all_row": all_row, "a0": a0, "a13b_sum": a13b_sum, "a21_sum": a21_sum, "bench": bench, "val": val,
        "subtiers": subtiers, "sym": sym, "mave": mave, "genes": genes, "cat": cat, "lookup": loh_lu, "ex": ex,
        "calculator": calculator, "s1_cols": s1_cols, "s2_cols": s2_cols, "s3_rows": len(loh_lu), "cancers": cancers,
    }
    kpis, stats = build_stats_and_kpis(ctx)

    unnamed = sorted(set(a1_freq["cancer"]) - set(CANCER_NAMES))
    if unnamed:
        raise BuildError(f"no cancer name for {unnamed}")
    # (table, drop null/empty keys); the blocks other than UNTRIMMED_BLOCKS are cut to the fields that app.js reads before any value is rounded
    sources = {
        "cancer_burden": (a1_freq.assign(cancer_name=a1_freq["cancer"].map(CANCER_NAMES)), False),
        "genes": (genes, True),
        "gene_cancer_cells": (gc_cells, True),
        "lineage_second_hits_fdr10": (a4c_gc[a4c_gc["biallelic_fdr"] <= 0.10], True),
        "variants": (cat, True),
        "vus_subtiers": (subtiers, False),
        "symmetric_tracks": (sym, False),
        "engine_benchmark": (bench, False),
        "acmg_v4_criteria": (a10c_lr, False),
        "acmg_v4_validation": (val, False),
        "msk_lr_replication": (a13b_lr, False),
        "msk_lineage_replication": (a13b_lin, False),
        "signature_mechanisms": (a6c_rec, True),
        "mave_assays": (mave, True),
    }
    if set(sources) != set(contract["blocks"]):
        raise BuildError(f"blocks of the bundle {sorted(sources)} differ from the blocks in the app.js contract {sorted(contract['blocks'])}")
    blocks = {}
    for name, fields in contract["blocks"].items():
        frame, drop_empty = sources[name]
        blocks[name] = df_to_records(frame, None if name in UNTRIMMED_BLOCKS else fields, drop_empty=drop_empty)
        present = {k for rec in blocks[name] for k in rec}
        missing = [f for f in fields if f not in present]
        if missing:
            raise BuildError(f"block {name}: app.js reads {missing}, which no record carries")

    schemas = {
        "data_s1_columns": s1_cols,
        "data_s2_columns": s2_cols,
        "data_s3_columns": list(loh_lu.columns),
        "gene_columns": list(genes.columns),
        "loh_lookup_cell": LOOKUP_CELL_FIELDS,
    }
    for schema, block in (("data_s2_columns", "variants"), ("gene_columns", "genes")):
        present = {k for rec in blocks[block] for k in rec}
        empty = [c for c in schemas[schema] if c not in present]
        if empty:
            raise BuildError(f"{block}: the download column(s) {empty} are empty in every row")

    bundle = {
        "meta": {
            "title": "PanCanGermline 2026 Atlas",
            "kpis": kpis,
            "stats": stats,
            "calculator": calculator,
            "exome_loh_atlas": a21_sum,
            "cancers": cancers,
            "cancer_names": CANCER_NAMES,
            "hr_core_genes": HR_CORE_GENES,
            "mmr_genes": MMR_GENES,
            "epi_genes": EPI_GENES,
            "schemas": schemas,
        },
        **blocks,
        "gene_loci": gene_loci,
        "loh_wgd_lookup": loh_index,
    }
    for key in contract["meta"]:
        if key not in bundle["meta"]:
            raise BuildError(f"app.js reads meta.{key}, which the bundle does not carry")
    unknown = [g for g in HR_CORE_GENES + MMR_GENES + EPI_GENES if g not in gene_loci]
    if unknown:
        raise BuildError(f"calculator gene sets name genes without a LOH lookup: {unknown}")
    exome = build_exome_loh_bundle(ex, cancers)
    return bundle, exome, stats


def render_static_stats(html_text: str, stats: dict[str, str], app_text: str) -> tuple[str, int]:
    """Write the current statistics into every element of index.html that carries a data-stat-text template.

    Stops when a template names an unknown statistic, when an element with a template has child elements, when app.js reads a statistic
    that the bundle lacks, or when a statistic is displayed nowhere (dead data). Returns the page and the number of templates.
    """
    rendered = 0
    used: set[str] = set()

    def repl(match: re.Match) -> str:
        nonlocal rendered
        template = htmllib.unescape(match.group("template"))
        keys = STAT_PLACEHOLDER.findall(template)
        unknown = [k for k in keys if k not in stats]
        if unknown:
            raise BuildError(f"portal/index.html uses the statistic(s) {unknown}, which the build does not define")
        used.update(keys)
        text = STAT_PLACEHOLDER.sub(lambda m: stats[m.group(1)], template)
        rendered += 1
        return f"{match.group('open')}{htmllib.escape(text, quote=False)}{match.group('close')}"

    out = STAT_ELEMENT.sub(repl, html_text)
    declared = out.count(' data-stat-text="')
    if declared != rendered:
        raise BuildError(f"portal/index.html has {declared} data-stat-text attributes but {rendered} plain-text elements; an element with a template must hold only text")
    if not rendered:
        raise BuildError("portal/index.html has no data-stat-text elements")

    # statistics that portal/app.js reads: S("key") calls and {key} placeholders of its templates
    used.update(re.findall(r'\bS\("([a-z0-9_]+)"\)', app_text))
    used.update(re.findall(r"(?<!\$)\{([a-z][a-z0-9_]*)\}", app_text))
    unknown = sorted(used - set(stats))
    if unknown:
        raise BuildError(f"portal/app.js and index.html read the statistic(s) {unknown}, which the build does not define")
    unused = sorted(set(stats) - used)
    if unused:
        raise BuildError(f"the statistic(s) {unused} are shown nowhere; remove them from build_stats_and_kpis")
    return out, rendered


def write_all(files: dict[Path, bytes]) -> None:
    """Write every file to a temporary name first, then replace the finals, so a crash cannot leave a mismatched set."""
    tmps: dict[Path, Path] = {}
    try:
        for path, data in files.items():
            tmp = path.with_name(path.name + ".tmp")
            tmp.write_bytes(data)
            tmps[path] = tmp
        for path, tmp in tmps.items():
            os.replace(tmp, path)
    finally:
        for tmp in tmps.values():
            if tmp.exists():
                tmp.unlink()


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    bundle, exome, stats = build()
    payload = json.dumps(bundle, separators=(",", ":"), allow_nan=False)
    exome_json = json.dumps(exome, separators=(",", ":"), allow_nan=False)
    check_privacy(bundle, payload, exome_json)
    index_html, n_templates = render_static_stats(INDEX_HTML.read_text(encoding="utf-8"), stats, APP_JS.read_text(encoding="utf-8"))
    write_all({
        OUT: payload.encode("utf-8"),
        EXOME_OUT: gzip.compress(exome_json.encode("utf-8"), compresslevel=9, mtime=0),
        INDEX_HTML: index_html.encode("utf-8"),
    })
    print(
        "Built portal bundles:\n"
        f"  - {OUT.relative_to(ROOT)} ({OUT.stat().st_size / 1e6:.2f} MB; {len(bundle['genes'])} genes, {len(bundle['variants']):,} variants)\n"
        f"  - {EXOME_OUT.relative_to(ROOT)} ({EXOME_OUT.stat().st_size / 1e6:.2f} MB; {len(exome['genes']):,} exome genes)\n"
        f"  - {INDEX_HTML.relative_to(ROOT)} (static statistics refreshed: {n_templates} text elements)"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
