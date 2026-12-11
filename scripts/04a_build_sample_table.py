#!/usr/bin/env python3
"""Assemble one row per case (10,389) with clinical, ancestry and tumor-genome covariates.

Everything joins on the 12-character TCGA patient barcode.
Inputs are all open-access PanCanAtlas resources downloaded by scripts/download_open_pancanatlas.py
(set "main" into data/public/pancanatlas/ and set "ancillary" into data/public/pancanatlas_ancillary/; this script needs both),
plus the sample list read from the germline VCF header (data/controlled_derived/samples.txt).

Output: analysis/tables/sample_table.tsv
"""
from __future__ import annotations

import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tumor_sample import sample_type, tumor_sample_types, types_for_file  # noqa: E402
PUB = ROOT / "data/public/pancanatlas"
ANC = ROOT / "data/public/pancanatlas_ancillary"
OUT = ROOT / "analysis/tables/sample_table.tsv"
GOOD_MC3_FILTERS = {"PASS", "wga", "native_wga_mix"}
SILENT_VC = {"Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "IGR", "RNA"}


def patient(series: pd.Series) -> pd.Series:
    return series.astype(str).str.slice(0, 12)


def mc3_patient_counts(chosen_types: dict[str, str]) -> pd.DataFrame:
    """Scan MC3 once for every tumor sample's presence and PASS/WGA nonsilent mutation count on the chosen tumor sample type."""
    all_bc: set[str] = set()
    nonsil_by_bc: dict[str, int] = defaultdict(int)
    with gzip.open(PUB / "mc3.v0.2.8.PUBLIC.maf.gz", "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        bi, ci, fi = hdr.index("Tumor_Sample_Barcode"), hdr.index("Variant_Classification"), hdr.index("FILTER")
        for line in fh:
            parts = line.split("\t")
            bc = parts[bi]
            all_bc.add(bc)
            if parts[fi] in GOOD_MC3_FILTERS and parts[ci] not in SILENT_VC:
                nonsil_by_bc[bc] += 1
    mc3_types = types_for_file(chosen_types, sorted(all_bc))
    rows: dict[str, int] = {}
    for bc in sorted(all_bc):
        pat = bc[:12]
        if sample_type(bc) == mc3_types.get(pat) and pat not in rows:
            rows[pat] = nonsil_by_bc.get(bc, 0)
    return pd.DataFrame({"patient": list(rows.keys()), "mc3_in_maf": True, "mc3_nonsilent": list(rows.values())})


def main() -> None:
    types = tumor_sample_types()  # one tumor sample type per patient (01, else 03, 09, 06, ...), the same in every tumor table

    def chosen(barcodes: pd.Series) -> pd.Series:
        return pd.Series([sample_type(b) == types.get(str(b)[:12]) for b in barcodes], index=barcodes.index)

    samples = pd.read_csv(ROOT / "data/controlled_derived/samples.txt", header=None, names=["normal_barcode"])
    samples["patient"] = patient(samples["normal_barcode"])
    samples["normal_sample_type"] = samples["normal_barcode"].str.slice(13, 15)
    samples["normal_analyte"] = samples["normal_barcode"].str.split("-").str[4].str[-1]
    assert samples["patient"].is_unique

    # TCGA-CDR: clinical annotation and curated survival endpoints (Liu et al., Cell 2018)
    cdr = pd.read_excel(PUB / "TCGA-CDR-SupplementalTableS1.xlsx", sheet_name="TCGA-CDR")
    cdr = cdr.rename(columns={"bcr_patient_barcode": "patient", "type": "cancer"}).drop(columns=["Unnamed: 0"])
    for col in ("age_at_initial_pathologic_diagnosis", "OS", "OS.time", "PFI", "PFI.time", "DSS", "DSS.time", "DFI", "DFI.time"):
        cdr[col] = pd.to_numeric(cdr[col], errors="coerce")
    keep = ["patient", "cancer", "age_at_initial_pathologic_diagnosis", "gender", "race", "ajcc_pathologic_tumor_stage",
            "histological_type", "initial_pathologic_dx_year", "vital_status", "OS", "OS.time", "PFI", "PFI.time",
            "DSS", "DSS.time", "DFI", "DFI.time"]
    tbl = samples.merge(cdr[keep], on="patient", how="left")
    tbl["tumor_sample_type"] = tbl["patient"].map(types)

    # Genetic ancestry (Carrot-Zhang et al., Cancer Cell 2020): admixture proportions and WES principal components
    adm = pd.read_csv(ANC / "Admixture_by_sample.txt", sep="\t")
    adm["patient"] = patient(adm["PARTICIPANT"])
    adm = adm.drop_duplicates("patient")[["patient", "EUR", "AFR", "EAS", "AMR", "SAS"]]
    adm.columns = ["patient", "frac_EUR", "frac_AFR", "frac_EAS", "frac_AMR", "frac_SAS"]
    tbl = tbl.merge(adm, on="patient", how="left")
    frac = tbl[["frac_EUR", "frac_AFR", "frac_EAS", "frac_AMR", "frac_SAS"]]
    top = frac.max(axis=1)
    label = frac.fillna(-1).idxmax(axis=1).str.replace("frac_", "", regex=False)
    tbl["ancestry"] = np.where(top.isna(), "unknown", np.where(top >= 0.8, label, "admixed"))

    tbl["ancestry_source"] = np.where(tbl["ancestry"] == "unknown", "none", "admixture_fractions")

    pcs = pd.read_csv(ANC / "WashU_PCA_ethnicity_assigned.tsv", sep="\t", low_memory=False)
    pcs["patient"] = pcs["Sample"].astype(str).str.extract(r"(TCGA-\w\w-\w{4})", expand=False)
    pcs = pcs.dropna(subset=["patient"]).drop_duplicates("patient")
    pc_cols = [f"PC{i}" for i in range(1, 21)]
    pcs = pcs[["patient", *pc_cols, "washu_assigned_ethnicity"]]
    tbl = tbl.merge(pcs, on="patient", how="left")

    # Fallbacks for cases without admixture fractions: exome-based ethnicity inference (Trento/Cornell), then the WashU PCA
    # assignment, then self-reported race. Each step only fills cases that are still unknown.
    wes = pd.read_csv(ANC / "WES_ethnicity_calls_Trento_Cornell_20170526.txt", sep="\t", low_memory=False)
    wes = wes.drop_duplicates("Patient").set_index("Patient")["Inferred_ethnicity"]
    wes_map = {"EUR": "EUR", "AFR": "AFR", "EAS": "EAS", "AMR": "AMR", "SAS": "SAS"}
    washu_map = {"caucasian": "EUR", "african or african american": "AFR", "asian": "EAS"}
    race_map = {"WHITE": "EUR", "BLACK OR AFRICAN AMERICAN": "AFR", "ASIAN": "EAS"}
    for source, series in (("wes_inference", tbl["patient"].map(wes).map(wes_map)),
                           ("washu_pca", tbl["washu_assigned_ethnicity"].map(washu_map)),
                           ("self_reported_race", tbl["race"].map(race_map))):
        fill = (tbl["ancestry"] == "unknown") & series.notna()
        tbl.loc[fill, "ancestry"] = series[fill]
        tbl.loc[fill, "ancestry_source"] = source

    # Tumor genome features
    hrd = pd.read_csv(ANC / "TCGA.HRD_withSampleID.txt", sep="\t")
    hrd["patient"] = patient(hrd["sampleID"])
    hrd = hrd[chosen(hrd["sampleID"])].drop_duplicates("patient")
    hrd = hrd.rename(columns={"ai1": "hrd_tai", "lst1": "hrd_lst", "hrd-loh": "hrd_loh", "HRD": "hrd_score"})
    tbl = tbl.merge(hrd[["patient", "hrd_tai", "hrd_lst", "hrd_loh", "hrd_score"]], on="patient", how="left")

    tmb = pd.read_csv(ANC / "mutation-load_updated.txt", sep="\t")
    tmb["patient"] = tmb["Patient_ID"]
    # the mutation load of the tumor sample type chosen for the patient (as in the other tumor tables) when the table holds it, else its first row
    tmb["is_chosen"] = chosen(tmb["Tumor_Sample_ID"])
    tmb = tmb.sort_values("is_chosen", ascending=False, kind="mergesort").drop_duplicates("patient").rename(columns={"Non-silent per Mb": "tmb_nonsilent_per_mb", "Silent per Mb": "tmb_silent_per_mb"})
    tbl = tbl.merge(tmb[["patient", "tmb_nonsilent_per_mb", "tmb_silent_per_mb"]], on="patient", how="left")

    mc3_df = mc3_patient_counts(types)
    tbl = tbl.merge(mc3_df, on="patient", how="left")
    tbl["mc3_sequenced"] = tbl["mc3_in_maf"].fillna(False).astype(bool) | tbl["tmb_nonsilent_per_mb"].notna()
    tbl.loc[tbl["mc3_sequenced"] & tbl["mc3_nonsilent"].isna(), "mc3_nonsilent"] = 0.0
    tbl = tbl.drop(columns=["mc3_in_maf"])

    ab = pd.read_csv(PUB / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t")
    ab["patient"] = patient(ab["array"])
    ab = ab[chosen(ab["array"])].drop_duplicates("patient")
    ab = ab.rename(columns={"purity": "abs_purity", "ploidy": "abs_ploidy", "Genome doublings": "abs_wgd", "call status": "abs_call"})
    tbl = tbl.merge(ab[["patient", "abs_purity", "abs_ploidy", "abs_wgd", "abs_call"]], on="patient", how="left")

    aneu = pd.read_csv(ANC / "PANCAN_ArmCallsAndAneuploidyScore_092817.txt", sep="\t", usecols=["Sample", "Aneuploidy Score"])
    aneu["patient"] = patient(aneu["Sample"])
    aneu = aneu[chosen(aneu["Sample"])].drop_duplicates("patient").rename(columns={"Aneuploidy Score": "aneuploidy_score"})
    tbl = tbl.merge(aneu[["patient", "aneuploidy_score"]], on="patient", how="left")

    sub = pd.read_csv(ANC / "TCGASubtype.20170308.tsv", sep="\t")
    sub["patient"] = patient(sub["pan.samplesID"])
    sub["is_chosen"] = chosen(sub["pan.samplesID"])
    sub = sub.sort_values("is_chosen", ascending=False, kind="mergesort").drop_duplicates("patient").rename(columns={"Subtype_Selected": "molecular_subtype"})
    tbl = tbl.merge(sub[["patient", "molecular_subtype"]], on="patient", how="left")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    tmp = OUT.with_name(OUT.name + ".tmp")
    tbl.to_csv(tmp, sep="\t", index=False)
    tmp.replace(OUT)
    print(f"{len(tbl)} cases -> {OUT}")
    print("cases without a cancer type:", int(tbl["cancer"].isna().sum()))
    print(tbl["ancestry"].value_counts().to_string())
    print(tbl["normal_sample_type"].value_counts().to_string())
    for col in ("hrd_score", "tmb_nonsilent_per_mb", "mc3_nonsilent", "abs_purity", "aneuploidy_score", "molecular_subtype", "PC1", "OS"):
        print(f"{col}: {int(tbl[col].notna().sum())} cases")
    print(f"mc3_sequenced: {int(tbl['mc3_sequenced'].sum())} cases")


if __name__ == "__main__":
    main()
