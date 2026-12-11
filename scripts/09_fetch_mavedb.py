#!/usr/bin/env python3
"""Fetch the MaveDB score sets of the functional validation (analysis/A16, A16b, A5c) from the public MaveDB API.

22 score sets of 17 genes; MaveDB lists 164,277 variants over the 22 sets, counted once per set (a gene with several sets is counted
several times, and the variant counts in the comments below are those of MaveDB):
  - the first 10 sets, 9 genes: MSH2, TP53, PTEN, CHEK2, RAD51C, BRCA1, PALB2, BRCA2, VHL (PTEN has two sets)
  - 12 sets published in 2024-2026, 8 more genes: BAP1, BARD1, RAD51D, XRCC2, MLH1, TSC2, STK11, SMARCB1, and further sets of
    BRCA2 (exons 15-26), TP53 (ClinVar-free), PALB2 (site-saturation missense) and MLH1 (PMS2 interaction)

Output in data/public/functional_assays/: <urn>.csv (variant scores) and index_v2.json (title, genes, number of variants and an abstract
excerpt per score set). index.json in that directory belongs to an earlier 10-set release of this script and is no longer written.
A set that cannot be fetched is reported at the end and the exit code is 1; sets that are already present are not fetched again.

Usage: python3 -I scripts/09_fetch_mavedb.py
"""
from __future__ import annotations

import json
import sys
import time
import urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "data/public/functional_assays"
API = "https://api.mavedb.org/api/v1"
INDEX = OUT / "index_v2.json"

URNS = [
    # First 10 sets, 9 genes
    "urn:mavedb:00000050-a-1",  # MSH2 HAP1 LOF (17,746)
    "urn:mavedb:00001236-0-1",  # TP53 ClinVar-trained NB (7,893; kept for comparison)
    "urn:mavedb:00000054-a-1",  # PTEN lipid phosphatase (8,681)
    "urn:mavedb:00000102-0-1",  # PTEN VAMP-seq protein abundance (5,477)
    "urn:mavedb:00001203-a-1",  # CHEK2 yeast complementation (4,885)
    "urn:mavedb:00000673-0-1",  # RAD51C SGE (9,188; Olvera-Leon 2024)
    "urn:mavedb:00000097-0-2",  # BRCA1 SGE (3,893; Findlay 2018)
    "urn:mavedb:00001259-a-2",  # PALB2 SGE (12,851)
    "urn:mavedb:00001263-a-2",  # BRCA2 SGE exon 13 (871)
    "urn:mavedb:00000675-a-1",  # VHL complete SGE (2,268; Buckley 2024)
    # 2024-2026 additions: 12 sets, 8 more genes, 90,524 variants
    "urn:mavedb:00000662-0-1",  # BAP1 SGE (18,108; Waters 2024)
    "urn:mavedb:00001279-a-1",  # BRCA2 exons 15-26 SGE (6,959; Huang/Sahu 2025)
    "urn:mavedb:00001250-a-3",  # BARD1 SGE (10,899)
    "urn:mavedb:00001260-a-2",  # RAD51D SGE (5,410)
    "urn:mavedb:00001264-a-2",  # XRCC2 SGE (3,733)
    "urn:mavedb:00001218-a-1",  # MLH1 cellular abundance (5,056)
    "urn:mavedb:00001218-a-2",  # MLH1 PMS2 interaction (5,056)
    "urn:mavedb:00001267-0-3",  # TSC2 updated combined (9,496)
    "urn:mavedb:00001246-a-1",  # STK11 comprehensive missense (9,072)
    "urn:mavedb:00000068-a-1",  # TP53 Giacomelli experimental nutlin-3 (8,274; ClinVar-free)
    "urn:mavedb:00001278-a-1",  # PALB2 site-saturation missense (7,100)
    "urn:mavedb:00001056-a-1",  # SMARCB1 domainome 1.0 (1,361)
]


def get(url: str, attempts: int = 5) -> bytes:
    last: Exception | None = None
    for k in range(attempts):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return urllib.request.urlopen(req, timeout=180).read()
        except Exception as exc:
            last = exc
            time.sleep(3 * (k + 1))
    raise RuntimeError(f"{url}: {last}")


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    index = json.loads(INDEX.read_text()) if INDEX.exists() else {}
    failed: list[tuple[str, str]] = []
    for urn in URNS:
        csv_path = OUT / f"{urn.replace(':', '_')}.csv"
        if csv_path.exists() and csv_path.stat().st_size > 1000 and urn in index:
            print(f"OK cached: {urn} ({csv_path.stat().st_size:,} bytes)", flush=True)
            continue
        try:
            meta = json.loads(get(f"{API}/score-sets/{urn}"))
            if not (csv_path.exists() and csv_path.stat().st_size > 1000):
                raw = get(f"{API}/score-sets/{urn}/scores")
                tmp = csv_path.with_suffix(".csv.tmp")
                tmp.write_bytes(raw)
                tmp.replace(csv_path)
            index[urn] = {
                "title": meta.get("title"),
                "genes": [t.get("name") for t in (meta.get("targetGenes") or [])],
                "numVariants": meta.get("numVariants"),
                "abstract": (meta.get("abstractText") or "")[:400],
            }
            print(f"FETCHED: {urn} | {meta.get('title')} | {csv_path.stat().st_size:,} bytes", flush=True)
        except Exception as exc:
            failed.append((urn, str(exc)))
            print(f"FAILED: {urn}: {exc}", flush=True)
    tmp_idx = INDEX.with_suffix(".json.tmp")
    tmp_idx.write_text(json.dumps(index, indent=2))
    tmp_idx.replace(INDEX)
    print(f"Total MaveDB score sets indexed: {len(index)} of {len(URNS)}", flush=True)
    if failed:
        print(f"{len(failed)} of {len(URNS)} score sets could not be fetched:", file=sys.stderr)
        for urn, why in failed:
            print(f"  {urn}: {why}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
