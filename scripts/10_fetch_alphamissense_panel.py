#!/usr/bin/env python3
"""Stream AlphaMissense GRCh38 scores from Google Cloud Storage, keeping only the panel gene spans.

Instead of storing the full 642 MB genome-wide TSV, this streams the gzipped file directly over HTTPS,
matches each row's (chrom, pos) against +/- 50 kb padded spans of the hereditary cancer panel genes
derived from analysis/gene_panel/ensembl115_protein_coding_genes.tsv, and writes a compact ~12 MB
TSV.gz into data/public/reference/alphamissense/alphamissense_panel_hg38.tsv.gz.
The panel has 186 distinct genes (FAS and TNFRSF6 of the list are one gene); 185 have a span in that table. A gene without a span
(today RMRP, a non-coding RNA gene) is not scanned, and the run prints which.

Usage: python3 -I scripts/10_fetch_alphamissense_panel.py
"""
from __future__ import annotations

import bisect
import gzip
import hashlib
import sys
import urllib.request
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
from annot_lib import PANEL_RENAMES  # noqa: E402

URL = "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz"
OUT_DIR = ROOT / "data/public/reference/alphamissense"
OUT = OUT_DIR / "alphamissense_panel_hg38.tsv.gz"
PAD = 50_000


def load_panel_intervals() -> dict[str, tuple[list[int], list[int]]]:
    # the gene list still carries the 2018 symbols of two genes (PANEL_RENAMES); the Ensembl 115 table has the current ones
    panel = set((ROOT / "analysis/gene_panel/gene_panel_2026.genes.txt").read_text().split()) | set(PANEL_RENAMES.values())
    ens = pd.read_csv(ROOT / "analysis/gene_panel/ensembl115_protein_coding_genes.tsv", sep="\t",
                      header=None, names=["chrom", "start", "end", "strand", "gene"], dtype={"chrom": str})
    sub = ens[ens["gene"].isin(panel)].copy()
    # a gene of the list without a protein-coding span is not scanned: say which (today only RMRP, a non-coding RNA gene)
    known = set(ens["gene"])
    dropped = sorted(g for g in panel if g not in known and PANEL_RENAMES.get(g) not in known)
    if dropped:
        print(f"panel genes without a span in ensembl115_protein_coding_genes.tsv, not scanned: {', '.join(dropped)}", flush=True)
    by_chr: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for r in sub.itertuples():
        c = str(r.chrom)
        if not c.startswith("chr"):
            c = f"chr{c}"
        by_chr[c].append((max(1, int(r.start) - PAD), int(r.end) + PAD))
    # Merge overlapping intervals per chromosome for O(log k) binary search
    merged: dict[str, tuple[list[int], list[int]]] = {}
    for c, ivs in by_chr.items():
        ivs.sort()
        out = [ivs[0]]
        for s, e in ivs[1:]:
            if s <= out[-1][1]:
                out[-1] = (out[-1][0], max(out[-1][1], e))
            else:
                out.append((s, e))
        merged[c] = ([x[0] for x in out], [x[1] for x in out])
    return merged


def in_intervals(pos: int, starts: list[int], ends: list[int]) -> bool:
    idx = bisect.bisect_right(starts, pos) - 1
    return idx >= 0 and pos <= ends[idx]


def main() -> int:
    if OUT.exists() and OUT.stat().st_size > 1_000_000:
        print(f"OK already present: {OUT} ({OUT.stat().st_size:,} bytes)", flush=True)
        return 0
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    intervals = load_panel_intervals()
    print(f"Loaded padded intervals on {len(intervals)} chromosomes; streaming {URL} ...", flush=True)
    req = urllib.request.Request(URL, headers={"User-Agent": "Mozilla/5.0"})
    tmp = OUT.with_suffix(".tsv.gz.tmp")
    kept = 0
    total = 0
    with urllib.request.urlopen(req, timeout=300) as resp, gzip.open(resp, "rt", encoding="utf8") as fin, gzip.open(tmp, "wt", encoding="utf8") as fout:
        for line in fin:
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    fout.write(line.lstrip("#"))
                continue
            total += 1
            t1 = line.find("\t")
            chrom = line[:t1]
            iv = intervals.get(chrom)
            if iv is None:
                continue
            t2 = line.find("\t", t1 + 1)
            pos = int(line[t1 + 1 : t2])
            if in_intervals(pos, iv[0], iv[1]):
                fout.write(line)
                kept += 1
            if total % 10_000_000 == 0:
                print(f"  scanned {total:,} rows, kept {kept:,} panel rows...", flush=True)
    tmp.replace(OUT)
    h = hashlib.sha256(OUT.read_bytes()).hexdigest()
    (OUT_DIR / "SHA256SUMS").write_text(f"{h}  {OUT.name}\n")
    print(f"DONE: scanned {total:,} AlphaMissense rows -> kept {kept:,} panel rows ({OUT.stat().st_size:,} bytes)", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
