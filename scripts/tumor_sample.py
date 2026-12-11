"""One tumor sample type per patient for every tumor table.

The tumor tables (ABSOLUTE copy number, HRD, aneuploidy, RNA-seq, RPPA, MC3 somatic calls) hold several samples for some patients and
cancer types: primary solid tumor (01), primary blood-derived cancer (03, 09, leukemia), metastasis (06, melanoma) and others.
Keeping only the primary tumor (01) removes whole cancer types (most melanoma cases have a metastasis and no 01 sample); mixing sample
types between tables would pair the copy number of one tumor with the expression or somatic calls of another.

Rule: the sample type of a patient is the first of PRIORITY that any of the sample lists of the open tumor files has for the patient,
and every tumor table keeps only samples of that type.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
PUB = ROOT / "data/public/pancanatlas"
ANC = ROOT / "data/public/pancanatlas_ancillary"

# TCGA sample-type codes of tumors: primary solid (01), primary blood-derived peripheral blood (03) and bone marrow (09),
# metastatic (06), recurrent (02, 04), additional primary (05) and metastatic (07), tumor cells (08).
PRIORITY = ("01", "03", "09", "06", "02", "05", "04", "07", "08")


def sample_type(barcode) -> str:
    """The two-digit sample type of a TCGA sample or aliquot barcode (characters 14 and 15)."""
    return str(barcode)[13:15]


def choose_types(barcodes) -> dict[str, str]:
    """Patient barcode -> chosen tumor sample type, from any collection of sample or aliquot barcodes."""
    rank = {t: i for i, t in enumerate(PRIORITY)}
    best: dict[str, str] = {}
    for b in barcodes:
        b = str(b)
        t = sample_type(b)
        if t not in rank:
            continue
        p = b[:12]
        if p not in best or rank[t] < rank[best[p]]:
            best[p] = t
    return best


def types_for_file(chosen: dict[str, str], barcodes) -> dict[str, str]:
    """Per patient of a file that has its own sample list: the chosen tumor sample type when the file has a sample of that type,
    otherwise the best type the file has for the patient. For MC3, where a patient may have been sequenced as a metastasis only."""
    available = choose_types(barcodes)
    have = {(str(b)[:12], sample_type(b)) for b in barcodes}
    return {p: (chosen[p] if p in chosen and (p, chosen[p]) in have else t) for p, t in available.items()}


def _expression_samples() -> list[str]:
    with (PUB / "EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv").open() as fh:
        return [h.strip('"') for h in fh.readline().rstrip("\n").split("\t")[1:]]


@lru_cache(maxsize=1)
def tumor_sample_types() -> dict[str, str]:
    """Chosen tumor sample type of every patient found in the sample lists of the open tumor files."""
    barcodes: list[str] = []
    barcodes += pd.read_csv(PUB / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t", usecols=["array"])["array"].astype(str).tolist()
    barcodes += pd.read_csv(ANC / "TCGA.HRD_withSampleID.txt", sep="\t", usecols=["sampleID"])["sampleID"].astype(str).tolist()
    barcodes += pd.read_csv(ANC / "PANCAN_ArmCallsAndAneuploidyScore_092817.txt", sep="\t", usecols=["Sample"])["Sample"].astype(str).tolist()
    barcodes += _expression_samples()
    barcodes += pd.read_csv(PUB / "TCGA-RPPA-pancan-clean.txt", sep="\t", usecols=[0]).iloc[:, 0].astype(str).tolist()
    return choose_types(barcodes)
