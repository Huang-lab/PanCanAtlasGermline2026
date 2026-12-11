#!/usr/bin/env python3
"""Build the expanded cancer-predisposition gene panel used by the 2026 re-analysis.

Sources, merged by HGNC symbol:
  1. The 152 genes of the 2018 study (Table S1A of Huang et al., Cell 2018), with their gene class and mode of inheritance.
  2. ClinGen Gene-Disease Validity (2026-10-11 release): Definitive, Strong or Moderate assertions from the
     Hereditary Cancer, Breast/Ovarian Cancer, Colon Cancer and Childhood/Adolescent/Young Adult Cancer
     Predisposition expert panels.
  3. ACMG secondary-findings list, cancer-related genes.
  4. A short list of additional hereditary cancer genes with established adult or pan-cancer relevance
     that neither of the above carries (documented inline).

Output: analysis/gene_panel/gene_panel_2026.tsv

Run: python3 -I scripts/00_build_gene_panel.py   (uses the project .venv for pandas and openpyxl)
"""
from __future__ import annotations

import io
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
S1A = ROOT / "data/supplementary_tables/mmc1.xlsx"
CLINGEN = ROOT / "data/public/reference/clingen/clingen_gene_validity_2026-11-26.csv"
OUT = ROOT / "analysis/gene_panel/gene_panel_2026.tsv"

CANCER_GCEPS = (
    "Hereditary Cancer Gene Curation Expert Panel",
    "Breast/Ovarian Cancer Gene Curation Expert Panel",
    "Colon Cancer Gene Curation Expert Panel",
    "Childhood, Adolescent and Young Adult Cancer Predisposition Gene Curation Expert Panel",
)
STRONG = ("Definitive", "Strong", "Moderate")

# Cancer-related genes on the ACMG secondary-findings list (v3.x).
ACMG_SF_CANCER = {
    "APC", "BMPR1A", "BRCA1", "BRCA2", "MAX", "MEN1", "MLH1", "MSH2", "MSH6", "MUTYH", "NF2", "PMS2",
    "PTEN", "RB1", "RET", "SDHAF2", "SDHB", "SDHC", "SDHD", "SMAD4", "STK11", "TMEM127", "TP53", "TSC1",
    "TSC2", "VHL", "WT1", "PALB2",
}

# Additional genes with established germline cancer predisposition that the sources above can miss.
# Each is a published hereditary cancer gene: moderate-risk breast/prostate/ovarian (HOXB13, NBN, RAD51B,
# XRCC2, MRE11, RECQL), recessive polyposis and DNA-repair syndromes (MBD4, NTHL1, MSH3, MLH3, BLM, WRN,
# RECQL4, XPA, XPC), familial melanoma and telomere biology (MITF, ACD, TERF2IP, POT1), familial leukemia
# and myeloid predisposition (GATA2, ETV6, DDX41, SAMD9, SAMD9L, RUNX1, CEBPA), rhabdoid and schwannomatosis
# genes (SMARCB1, SMARCA4, SMARCE1, LZTR1), Wilms and pleuropulmonary blastoma (DIS3L2, DICER1, DROSHA),
# plus FLCN, PRKAR1A, CTR9, GPC3, PHOX2B, AIP, CDKN1C, PTCH2, SPRED1, TRIP13, BUB1B, PMS1, EXO1, FAN1, UBE2T.
EXTRA = {
    "HOXB13", "NBN", "RAD51B", "XRCC2", "MRE11", "RECQL", "MBD4", "NTHL1", "MSH3", "MLH3", "BLM", "WRN",
    "RECQL4", "XPA", "XPC", "MITF", "ACD", "TERF2IP", "POT1", "GATA2", "ETV6", "DDX41", "SAMD9", "SAMD9L",
    "RUNX1", "CEBPA", "SMARCB1", "SMARCA4", "SMARCE1", "LZTR1", "DIS3L2", "DICER1", "DROSHA", "FLCN",
    "PRKAR1A", "CTR9", "GPC3", "PHOX2B", "AIP", "CDKN1C", "PTCH2", "SPRED1", "TRIP13", "BUB1B", "PMS1",
    "EXO1", "FAN1", "UBE2T", "EGFR", "KIT", "PDGFRA", "ALK", "CDK4", "CDKN1B",
}

# Genes whose established cancer predisposition is recessive only (biallelic carriers are affected).
# Monoallelic MUTYH carriers have at most a small colorectal risk, so MUTYH is treated as recessive here.
AR_EXTRA = {"MBD4", "NTHL1", "MSH3", "MLH3", "BLM", "WRN", "RECQL4", "XPA", "XPC", "TRIP13", "FAN1", "UBE2T", "DIS3L2", "MUTYH"}

# Oncogene-like genes in which pathogenic germline alleles act by gain of function.
GAIN_OF_FUNCTION = {"RET", "MET", "KIT", "PDGFRA", "ALK", "EGFR", "CDK4", "PTPN11", "CBL", "AR", "MAP2K2", "STAT3", "TERT"}


def moi_class(row: pd.Series) -> str:
    """AD when a dominant or mixed mode is documented (2018 table or ClinGen), AR when recessive only, XL for X-linked."""
    old = re.sub(r"\s+", " ", str(row["moi_2018"]).lower()) if pd.notna(row["moi_2018"]) else ""
    cg = str(row["clingen_moi"]) if pd.notna(row["clingen_moi"]) else ""
    if row["gene"] in AR_EXTRA:
        return "AR"
    if "dominant" in old:
        return "AD"
    if "x-linked" in old:
        return "XL"
    if "recessive" in old:
        return "AR"
    if old.startswith("y-linked"):
        return "Y"
    if "AD" in cg or "SD" in cg:
        return "AD"
    if "XL" in cg:
        return "XL"
    if "AR" in cg:
        return "AR"
    return "AD"


def read_clingen() -> pd.DataFrame:
    lines = CLINGEN.read_text(encoding="utf8").splitlines()
    header = next(i for i, ln in enumerate(lines) if ln.startswith('"GENE SYMBOL"'))
    df = pd.read_csv(io.StringIO("\n".join(lines[header:])), dtype=str)
    return df[~df["GENE SYMBOL"].str.startswith("+")]


def main() -> None:
    s1a = pd.read_excel(S1A, sheet_name="S1A.Cancer_predisposition_genes")
    # The sheet's first header is "Gene  Symbol" (two spaces); match it whatever the spacing.
    s1a.columns = [re.sub(r"\s+", " ", str(c)).strip() for c in s1a.columns]
    s1a = s1a.rename(columns={"Gene Symbol": "gene"})
    s2018 = s1a[["gene", "Gene_Classification", "Mode of inheritance", "Major associated tumor types"]].copy()
    s2018["gene"] = s2018["gene"].astype(str).str.strip()
    s2018.columns = ["gene", "class_2018", "moi_2018", "tumor_types_2018"]

    cg = read_clingen()
    cg = cg[cg["GCEP"].isin(CANCER_GCEPS) & cg["CLASSIFICATION"].isin(STRONG)]
    rank = {"Definitive": 3, "Strong": 2, "Moderate": 1}
    cg = cg.assign(r=cg["CLASSIFICATION"].map(rank)).sort_values("r", ascending=False)
    best = cg.groupby("GENE SYMBOL").agg(
        clingen_class=("CLASSIFICATION", "first"),
        clingen_disease=("DISEASE LABEL", lambda s: "; ".join(sorted(set(s))[:3])),
        clingen_moi=("MOI", lambda s: "/".join(sorted(set(s)))),
    )

    genes = sorted(set(s2018["gene"]) | set(best.index) | ACMG_SF_CANCER | EXTRA)
    panel = pd.DataFrame({"gene": genes})
    panel = panel.merge(s2018, on="gene", how="left").merge(best, left_on="gene", right_index=True, how="left")
    panel["in_2018_panel"] = panel["class_2018"].notna() | panel["moi_2018"].notna()
    panel["in_clingen_cancer"] = panel["clingen_class"].notna()
    panel["in_acmg_sf"] = panel["gene"].isin(ACMG_SF_CANCER)
    panel["in_extra"] = panel["gene"].isin(EXTRA)
    panel["mechanism"] = panel.apply(
        lambda r: "GoF" if r["gene"] in GAIN_OF_FUNCTION or str(r["class_2018"]).lower() == "oncogene" else "LoF", axis=1
    )
    panel["moi_class"] = panel.apply(moi_class, axis=1)
    panel["n_sources"] = panel[["in_2018_panel", "in_clingen_cancer", "in_acmg_sf", "in_extra"]].sum(axis=1)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    panel.to_csv(OUT, sep="\t", index=False)
    (OUT.parent / "gene_panel_2026.genes.txt").write_text("\n".join(panel["gene"]) + "\n")
    print(f"{len(panel)} genes written to {OUT}")
    print(panel[["in_2018_panel", "in_clingen_cancer", "in_acmg_sf", "in_extra"]].sum().to_string())
    print("only in new sources:", int((~panel["in_2018_panel"]).sum()))


if __name__ == "__main__":
    main()
