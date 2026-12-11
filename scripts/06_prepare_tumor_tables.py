#!/usr/bin/env python3
"""Reduce the large open PanCanAtlas tumor files to compact tables used by the second-hit and expression analyses.

Outputs (analysis/tables/, parquet):
  mc3_somatic.parquet   somatic mutations of the 187 panel genes (MC3 v0.2.8 PUBLIC, FILTER in PASS/wga/native_wga_mix)
  abs_segments.parquet  ABSOLUTE allele-specific copy-number segments, hg19, one row per sample segment
  expr_panel.parquet    EB++ batch-corrected RNA-seq, log2(x + 1), panel genes only, one row per case (tumor sample)
  rppa_panel.parquet    RPPA, all antibodies, one row per case

Every table is keyed by the 12-character patient barcode and holds one tumor sample type per patient, the same in every table
(scripts/tumor_sample.py: primary tumor 01, else blood-derived primary 03 or 09, else metastasis 06, ...).

Run: python3 -I scripts/06_prepare_tumor_tables.py [mc3|abs|expr|rppa ...]
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tumor_sample import sample_type, tumor_sample_types, types_for_file  # noqa: E402

PUB = ROOT / "data/public/pancanatlas"
OUT = ROOT / "analysis/tables"
OUT.mkdir(parents=True, exist_ok=True)
GOOD_FILTERS = {"PASS", "wga", "native_wga_mix"}


# Symbols that changed after the 2016 EB++ and MC3 files were made. Keys are current HGNC symbols (as used for the panel),
# values the symbol the open files carry. FAN1 (formerly KIAA1018) is absent from EB++.
OLD_SYMBOL = {"RAD51D": "RAD51L3", "RAD51B": "RAD51L1", "DROSHA": "RNASEN", "SLX4": "BTBD12", "MRE11": "MRE11A",
              "SPRTN": "C1orf124", "EFL1": "EFTUD1", "GBA1": "GBA"}
NEW_SYMBOL = {v: k for k, v in OLD_SYMBOL.items()}


def panel_genes() -> set[str]:
    genes = set((ROOT / "analysis/gene_panel/gene_panel_2026.genes.txt").read_text().split())
    return genes | {"GBA1", "FAS"} | set(OLD_SYMBOL.values())


def prepare_mc3() -> None:
    cols = ["Hugo_Symbol", "Chromosome", "Start_Position", "End_Position", "Variant_Classification", "Variant_Type",
            "Reference_Allele", "Tumor_Seq_Allele2", "Tumor_Sample_Barcode", "HGVSp_Short", "t_depth", "t_ref_count",
            "t_alt_count", "FILTER", "IMPACT", "NCBI_Build"]
    genes = panel_genes()
    parts = []
    reader = pd.read_csv(PUB / "mc3.v0.2.8.PUBLIC.maf.gz", sep="\t", usecols=cols, chunksize=500_000, low_memory=False,
                         dtype=str)
    n = 0
    sequenced = set()  # every tumor sample of MC3, with or without a mutation in a panel gene
    for chunk in reader:
        n += len(chunk)
        sequenced.update(chunk["Tumor_Sample_Barcode"].unique())
        chunk = chunk[chunk["FILTER"].isin(GOOD_FILTERS) & chunk["Hugo_Symbol"].isin(genes)]
        parts.append(chunk)
    mc3 = pd.concat(parts, ignore_index=True)
    mc3["Hugo_Symbol"] = mc3["Hugo_Symbol"].replace(NEW_SYMBOL)
    mc3["patient"] = mc3["Tumor_Sample_Barcode"].str.slice(0, 12)
    mc3["sample_type"] = mc3["Tumor_Sample_Barcode"].str.slice(13, 15)
    # the tumor sample of the other tables; for a patient that MC3 holds only under another sample type, the best type that MC3 has
    chosen = tumor_sample_types()
    types = types_for_file(chosen, sorted(sequenced))
    n_fallback = sum(1 for p, t in types.items() if p in chosen and chosen[p] != t)
    n_all = len(mc3)
    mc3 = mc3[mc3["sample_type"] == mc3["patient"].map(types)].reset_index(drop=True)
    print(f"mc3: kept {len(mc3)} of {n_all} panel-gene calls of the chosen tumor sample type; {n_fallback} patients have no MC3 sample of it and use another type")
    for c in ("Start_Position", "End_Position", "t_depth", "t_ref_count", "t_alt_count"):
        mc3[c] = pd.to_numeric(mc3[c], errors="coerce")
    mc3["t_vaf"] = mc3["t_alt_count"] / mc3["t_depth"]
    tmp = OUT / "mc3_somatic.parquet.tmp"
    mc3.to_parquet(tmp, index=False)
    tmp.replace(OUT / "mc3_somatic.parquet")
    print(f"mc3: {n} rows read, {len(mc3)} panel-gene PASS mutations in {mc3['patient'].nunique()} patients")


def prepare_abs() -> None:
    seg = pd.read_csv(PUB / "TCGA_mastercalls.abs_segtabs.fixed.txt", sep="\t")
    seg = seg.dropna(subset=["Chromosome", "Start", "End"])
    types = tumor_sample_types()
    seg["patient"] = seg["Sample"].str.slice(0, 12)
    seg = seg[seg["Sample"].map(sample_type) == seg["patient"].map(types)].copy()
    seg["Chromosome"] = seg["Chromosome"].astype(int).astype(str).replace({"23": "X", "24": "Y"})
    keep = ["patient", "Chromosome", "Start", "End", "Modal_HSCN_1", "Modal_HSCN_2", "Modal_Total_CN", "LOH",
            "Homozygous_deletion", "Cancer_cell_frac_a1", "Cancer_cell_frac_a2"]
    seg = seg[keep].rename(columns={"Chromosome": "chrom", "Start": "start", "End": "end", "Modal_HSCN_1": "hscn1",
                                    "Modal_HSCN_2": "hscn2", "Modal_Total_CN": "total_cn", "LOH": "loh",
                                    "Homozygous_deletion": "homdel", "Cancer_cell_frac_a1": "ccf1",
                                    "Cancer_cell_frac_a2": "ccf2"})
    seg["start"] = seg["start"].astype("int64")
    seg["end"] = seg["end"].astype("int64")
    seg = seg.sort_values(["patient", "chrom", "start"])
    tmp = OUT / "abs_segments.parquet.tmp"
    seg.to_parquet(tmp, index=False)
    tmp.replace(OUT / "abs_segments.parquet")
    print(f"abs: {len(seg)} segments in {seg['patient'].nunique()} patients")


def prepare_expr() -> None:
    path = PUB / "EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv"
    genes = panel_genes()
    with path.open() as fh:
        header = [h.strip('"') for h in fh.readline().rstrip("\n").split("\t")]
    samples = header[1:]
    types = tumor_sample_types()
    keep_cols = [0] + [i + 1 for i, s in enumerate(samples) if sample_type(s) == types.get(s[:12])]
    rows = []
    for chunk in pd.read_csv(path, sep="\t", usecols=keep_cols, chunksize=2000, low_memory=False):
        first = chunk.columns[0]
        sym = chunk[first].astype(str).str.split("|").str[0]
        sel = chunk[sym.isin(genes)].copy()
        sel[first] = sym[sel.index].replace(NEW_SYMBOL)
        rows.append(sel)
    mat = pd.concat(rows).set_index(rows[0].columns[0])
    mat = mat[~mat.index.duplicated(keep="first")]
    mat.columns = [c[:12] for c in mat.columns]
    mat = mat.loc[:, ~mat.columns.duplicated()]
    mat = np.log2(mat.astype(float).clip(lower=0.0) + 1)
    tmp = OUT / "expr_panel.parquet.tmp"
    mat.T.to_parquet(tmp)
    tmp.replace(OUT / "expr_panel.parquet")
    print(f"expr: {mat.shape[0]} genes x {mat.shape[1]} cases")


def prepare_rppa() -> None:
    path = PUB / "TCGA-RPPA-pancan-clean.txt"
    df = pd.read_csv(path, sep="\t", index_col=0).drop(columns=["TumorType"])
    types = tumor_sample_types()
    df = df[[sample_type(i) == types.get(str(i)[:12]) for i in df.index]]
    df.index = [i[:12] for i in df.index]
    df = df[~df.index.duplicated(keep="first")]
    tmp = OUT / "rppa_panel.parquet.tmp"
    df.to_parquet(tmp)
    tmp.replace(OUT / "rppa_panel.parquet")
    print(f"rppa: {df.shape[1]} antibodies x {df.shape[0]} cases")


def main() -> int:
    steps = sys.argv[1:] or ["mc3", "abs", "expr", "rppa"]
    for s in steps:
        {"mc3": prepare_mc3, "abs": prepare_abs, "expr": prepare_expr, "rppa": prepare_rppa}[s]()
    return 0


if __name__ == "__main__":
    sys.exit(main())
