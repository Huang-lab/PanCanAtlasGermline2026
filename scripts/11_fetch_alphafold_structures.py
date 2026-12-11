#!/usr/bin/env python3
"""Fetch AlphaFold DB PDB structures (the model version of the day, v6 in the files of August 2025) for 30 core hereditary cancer predisposition proteins (28 AlphaFold models, 2 experimental).

Computes per-residue 3D structural features directly from AlphaFold atomic coordinates:
  - pLDDT (B-factor column in AlphaFold PDBs; ordered domain >= 70 vs disordered < 50)
  - cb_contacts_8A and cb_contacts_10A (C-beta / C-alpha-for-Gly neighbor contact density; tightly tracks RSA and folding ddG)
  - burial_class (buried_core: contacts_10A >= 18 & pLDDT >= 70; intermediate; surface; disordered: pLDDT < 50)

Saves compact cached per-residue structural feature table to data/public/reference/structures/alphafold_residue_features.parquet
(and caches raw PDB files under data/public/reference/structures/pdb/; a PDB is written to a temporary file and renamed, so an
interrupted download is never taken for a finished one).

A gene whose structure cannot be fetched or parsed is reported at the end and the exit code is 1; the feature table is then not written,
so a failed run never leaves a table that silently lacks genes. Structures that were already fetched are not fetched again.

Usage: python3 -I scripts/11_fetch_alphafold_structures.py
"""
from __future__ import annotations

import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "data/public/reference/structures"
PDB_DIR = OUT_DIR / "pdb"
FEAT_OUT = OUT_DIR / "alphafold_residue_features.parquet"

# Canonical reviewed human UniProt accessions (verified against MANE Select isoforms)
GENE_UNIPROT = {
    "ATM": "Q13315",
    "CHEK2": "O96017",
    "MSH2": "P43246",
    "MSH6": "P52701",
    "MLH1": "P40692",
    "PMS2": "P54278",
    "BRCA1": "P38398",
    "BRCA2": "P51587",
    "PALB2": "Q86YC2",
    "TP53": "P04637",
    "PTEN": "P60484",
    "VHL": "P40337",
    "FH": "P07954",
    "SDHB": "P21912",
    "SDHD": "O14521",
    "NF1": "P21359",
    "BAP1": "Q92560",
    "CDKN2A": "P42771",  # p16INK4a MANE Select
    "RET": "P07949",
    "MET": "P08581",
    "RAD51C": "O43502",
    "RAD51D": "O75771",
    "NBN": "O60934",
    "STK11": "Q15831",
    "BARD1": "Q99728",
    "TSC2": "P49815",
    "SMARCB1": "Q12824",
    "RAD50": "Q92878",
    "MRE11": "P49959",
    "SDHA": "P31040",
}


# Experimental cryo-EM/X-ray fallback for >2700aa proteins absent from AlphaFold single-model API (ATM 7NI4 chain A, BRCA2 1MIU chain A)
EXP_FALLBACK = {"ATM": ("7NI4", "A"), "BRCA2": ("1MIU", "A")}


def fetch_json(url: str) -> object:
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    return json.loads(urllib.request.urlopen(req, timeout=45).read())


def parse_pdb_features(pdb_path: Path, gene: str, uniprot: str, chain_filter: str | None = None, is_experimental: bool = False) -> pd.DataFrame:
    """Extract per-residue CA/CB coords and pLDDT (or 90.0 ordered proxy for experimental cryo-EM/X-ray PDB), then 8A/10A contacts."""
    ca_coords: dict[int, tuple[str, np.ndarray, float]] = {}
    cb_coords: dict[int, np.ndarray] = {}
    with pdb_path.open("r", encoding="utf8", errors="ignore") as fh:
        for line in fh:
            if not line.startswith("ATOM  "):
                continue
            if chain_filter is not None and line[21] != chain_filter:
                continue
            atom = line[12:16].strip()
            if atom not in ("CA", "CB"):
                continue
            resname = line[17:20].strip()
            resseq = int(line[22:26])
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            bfac = 90.0 if is_experimental else float(line[60:66])
            if atom == "CA" and resseq not in ca_coords:
                ca_coords[resseq] = (resname, np.array([x, y, z], dtype=np.float32), bfac)
            elif atom == "CB" and resseq not in cb_coords:
                cb_coords[resseq] = np.array([x, y, z], dtype=np.float32)
    if not ca_coords:
        return pd.DataFrame()
    resseqs = sorted(ca_coords.keys())
    pts = np.vstack([cb_coords.get(r, ca_coords[r][1]) for r in resseqs])  # (N, 3)
    plddts = np.array([ca_coords[r][2] for r in resseqs], dtype=np.float32)
    resnames = [ca_coords[r][0] for r in resseqs]
    n = len(resseqs)
    c8 = np.zeros(n, dtype=np.int32)
    c10 = np.zeros(n, dtype=np.int32)
    chunk = 512
    for i in range(0, n, chunk):
        sub = pts[i : i + chunk]
        d2 = np.sum((sub[:, None, :] - pts[None, :, :]) ** 2, axis=2)
        c8[i : i + chunk] = (d2 <= 64.0).sum(axis=1) - 1
        c10[i : i + chunk] = (d2 <= 100.0).sum(axis=1) - 1
    burial = np.where(
        plddts < 50.0,
        "disordered",
        np.where((c10 >= 18) & (plddts >= 70.0), "buried_core", np.where(c10 >= 11, "intermediate", "surface")),
    )
    return pd.DataFrame({
        "gene": gene,
        "uniprot": uniprot,
        "aa_pos": resseqs,
        "resname": resnames,
        "plddt": plddts,
        "cb_contacts_8A": c8,
        "cb_contacts_10A": c10,
        "burial_class": burial,
    })


def have_pdb(path: Path) -> bool:
    return path.exists() and path.stat().st_size > 1000


def write_atomic(path: Path, data: bytes) -> None:
    """Write through a temporary file and rename, so that an interrupted download is never mistaken for a finished one."""
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_bytes(data)
    tmp.replace(path)


def fetch_canonical(gene: str, acc: str, pdb_path: Path) -> str | None:
    """Download the canonical AlphaFold model of one UniProt accession (4 attempts); None on success, else the last error."""
    last = ""
    for attempt in range(4):
        try:
            entries = fetch_json(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
            # Strictly select the canonical isoform (entryId == AF-{acc}-F1, not alternative isoforms)
            canon = [e for e in entries if e.get("uniprotAccession") == acc and str(e.get("entryId", "")).endswith("-F1")]
            if not canon:
                canon = [e for e in entries if e.get("uniprotAccession") == acc] or entries[:1]
            pdb_url = canon[0].get("pdbUrl")
            raw = urllib.request.urlopen(urllib.request.Request(pdb_url, headers={"User-Agent": "Mozilla/5.0"}), timeout=60).read()
            write_atomic(pdb_path, raw)
            print(f"FETCHED canonical {gene} ({acc}): {len(raw):,} bytes", flush=True)
            return None
        except Exception as exc:
            last = str(exc)
            print(f"WARN {gene} attempt {attempt+1}: {exc}", flush=True)
            time.sleep(2.5 * (attempt + 1))
    return last


def main() -> int:
    PDB_DIR.mkdir(parents=True, exist_ok=True)
    frames = []
    failed: list[tuple[str, str]] = []  # (gene, reason): reported at the end, never skipped silently
    for gene, acc in sorted(GENE_UNIPROT.items()):
        if gene in EXP_FALLBACK:
            pdb_id, ch = EXP_FALLBACK[gene]
            pdb_path = PDB_DIR / f"{gene}_{pdb_id}.pdb"
            if not have_pdb(pdb_path):
                try:
                    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
                    raw = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"}), timeout=60).read()
                    write_atomic(pdb_path, raw)
                except Exception as exc:
                    failed.append((gene, f"RCSB {pdb_id}: {exc}"))
                    continue
                print(f"FETCHED RCSB {gene} ({pdb_id} chain {ch}): {len(raw):,} bytes", flush=True)
            df = parse_pdb_features(pdb_path, gene, acc, chain_filter=ch, is_experimental=True)
            if df.empty:
                failed.append((gene, f"no residues of chain {ch} in {pdb_path.name}"))
            else:
                frames.append(df)
            continue
        pdb_path = PDB_DIR / f"{gene}_{acc}_canonical.pdb"
        if not have_pdb(pdb_path):
            error = fetch_canonical(gene, acc, pdb_path)
            time.sleep(0.4)
            if error is not None:
                failed.append((gene, f"AlphaFold {acc}: {error}"))
                continue
        df = parse_pdb_features(pdb_path, gene, acc)
        if df.empty:
            failed.append((gene, f"no residues in {pdb_path.name}"))
        else:
            frames.append(df)
    if failed:
        print(f"FAILED: {len(failed)} of {len(GENE_UNIPROT)} genes have no structure features; {FEAT_OUT.name} was not written:", file=sys.stderr, flush=True)
        for gene, why in failed:
            print(f"  {gene}: {why}", file=sys.stderr, flush=True)
        return 1
    out = pd.concat(frames, ignore_index=True)
    tmp = FEAT_OUT.with_suffix(".parquet.tmp")
    out.to_parquet(tmp, index=False)
    tmp.replace(FEAT_OUT)
    print(f"DONE: {len(out):,} residues across {out['gene'].nunique()} proteins -> {FEAT_OUT}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
