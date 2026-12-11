#!/usr/bin/env python3
"""Fetch CPTAC mass-spectrometry proteomics for matched TCGA tumors (BRCA, OV, COADREAD) from cBioPortal REST API.

Downloads mass-spectrometry protein abundance across all 186 hereditary cancer panel genes plus key
stoichiometric multiprotein complex partners (BARD1, RAD51, MRE11, RAD50, NBN, MSH2, MSH6, MLH1, PMS2,
SDHA/B/C/D, SMARCA4, SMARCB1, ARID1A, TSC1/2, ELOB, ELOC, CUL2, VHL, Fanconi complex) for the exact
TCGA patients profiled by CPTAC Phase 1 (brca_tcga_pan_can_atlas_2018, ov_tcga_pan_can_atlas_2018,
coadread_tcga_pan_can_atlas_2018), keyed by 12-char TCGA patient ID.

Where a pan_can_atlas_2018 study and its legacy study (brca_tcga, ov_tcga, coadread_tcga) both hold a value for the same patient and
protein, the pan_can_atlas_2018 value is kept and the legacy study only fills what is missing (the order of STUDIES).

Output (gitignored per-case table): analysis/tables/cptac_proteomics_panel.parquet
An existing output is kept and not fetched again; --force fetches and overwrites it.
Usage: python3 -I scripts/12_fetch_cptac_tcga_ms.py [--force]
"""
from __future__ import annotations

import json
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES = ROOT / "analysis/tables"
OUT = TABLES / "cptac_proteomics_panel.parquet"
API = "https://www.cbioportal.org/api"

# The order is the priority: the merge in main() keeps the value of the earlier study (combine_first), so each pan_can_atlas_2018
# study stands before its legacy study (tests/test_scripts_consistency.py checks this).
STUDIES = [
    ("BRCA", "brca_tcga_pan_can_atlas_2018", "brca_tcga_pan_can_atlas_2018_protein_quantification"),
    ("BRCA_legacy", "brca_tcga", "brca_tcga_protein_quantification"),
    ("OV", "ov_tcga_pan_can_atlas_2018", "ov_tcga_pan_can_atlas_2018_protein_quantification"),
    ("OV_legacy", "ov_tcga", "ov_tcga_protein_quantification"),
    ("COADREAD", "coadread_tcga_pan_can_atlas_2018", "coadread_tcga_pan_can_atlas_2018_protein_quantification"),
    ("COADREAD_legacy", "coadread_tcga", "coadread_tcga_protein_quantification"),
]

COMPLEX_PARTNERS = {
    "BARD1", "RAD51", "MRE11", "MRE11A", "RAD50", "NBN", "MSH2", "MSH6", "MSH3", "MLH1", "PMS2",
    "SDHA", "SDHB", "SDHC", "SDHD", "SMARCA4", "SMARCB1", "ARID1A", "TSC1", "TSC2", "ELOB", "ELOC",
    "TCEB1", "TCEB2", "CUL2", "VHL", "ATR", "ATRIP", "CHEK1", "CHEK2", "ATM", "PALB2", "BRCA1", "BRCA2",
}
OLD_TO_NEW = {"MRE11A": "MRE11", "RAD51L3": "RAD51D", "RAD51L1": "RAD51B", "BTBD12": "SLX4", "TCEB1": "ELOC", "TCEB2": "ELOB", "GBA": "GBA1"}


def api_req(path: str, payload: object | None = None) -> object:
    data = json.dumps(payload).encode() if payload is not None else None
    headers = {"User-Agent": "Mozilla/5.0", "Accept": "application/json"}
    if data is not None:
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(f"{API}{path}", data=data, headers=headers)
    return json.loads(urllib.request.urlopen(req, timeout=90).read())


def main() -> int:
    force = "--force" in sys.argv[1:]
    if not force and OUT.exists() and OUT.stat().st_size > 10_000:
        df = pd.read_parquet(OUT)
        print(f"OK cached: {OUT} ({df.shape[0]} cases x {df.shape[1]} proteins)", flush=True)
        return 0
    panel = set((ROOT / "analysis/gene_panel/gene_panel_2026.genes.txt").read_text().split()) | {"GBA1", "FAS"}
    target_genes = sorted(panel | COMPLEX_PARTNERS)

    # Fetch Entrez gene IDs for all target genes in batch
    gene_objs = api_req("/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", target_genes)
    entrez_to_hugo = {int(g["entrezGeneId"]): OLD_TO_NEW.get(g["hugoGeneSymbol"], g["hugoGeneSymbol"]) for g in gene_objs}
    entrez_ids = sorted(entrez_to_hugo.keys())
    print(f"Resolved {len(entrez_ids)} Entrez IDs for {len(target_genes)} target panel/complex genes", flush=True)

    frames = []
    for cancer_tag, study_id, prof_id in STUDIES:
        sample_lists = api_req(f"/studies/{study_id}/sample-lists")
        # Pick the proteomics sample list or all samples
        slist_id = next((sl["sampleListId"] for sl in sample_lists if "protein" in sl["sampleListId"].lower() and "rppa" not in sl["sampleListId"].lower()), f"{study_id}_all")
        slist = api_req(f"/sample-lists/{slist_id}")
        sids = slist.get("sampleIds", [])
        if not sids:
            print(f"WARN {study_id}: sample list {slist_id} is empty", flush=True)
            continue
        rows = api_req(
            f"/molecular-profiles/{prof_id}/molecular-data/fetch",
            {"sampleIds": sids, "entrezGeneIds": entrez_ids},
        )
        if not rows:
            print(f"WARN {study_id}/{prof_id}: 0 rows returned", flush=True)
            continue
        df = pd.DataFrame([
            {"patient": str(r["patientId"])[:12], "sample": str(r["sampleId"]),
             "gene": entrez_to_hugo.get(int(r["entrezGeneId"]), str(r["entrezGeneId"])),
             "value": float(r["value"]) if r.get("value") is not None else np.nan}
            for r in rows
        ])
        df = df.dropna(subset=["value"])
        # Prefer primary tumor (-01) when multiple samples exist
        df["prio"] = np.where(df["sample"].str.slice(13, 15) == "01", 0, 1)
        df = df.sort_values("prio").drop_duplicates(["patient", "gene"])
        piv = df.pivot(index="patient", columns="gene", values="value")
        print(f"FETCHED {cancer_tag} ({prof_id}): {piv.shape[0]} TCGA patients x {piv.shape[1]} panel/complex proteins", flush=True)
        frames.append(piv)

    # Merge per-study matrices in the order of STUDIES: combine_first keeps the earlier value, so pan_can_atlas_2018 wins over
    # legacy when both have the same patient+gene and the legacy study only fills what is missing
    full = frames[0]
    for nxt in frames[1:]:
        full = full.combine_first(nxt)
    full.index.name = "patient"
    tmp = OUT.with_suffix(".parquet.tmp")
    full.to_parquet(tmp)
    tmp.replace(OUT)
    print(f"DONE: {full.shape[0]} TCGA patients x {full.shape[1]} MS proteins -> {OUT}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
