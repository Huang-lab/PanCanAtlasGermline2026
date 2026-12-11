#!/usr/bin/env python3
"""Extract CDS exon boundaries and canonical NMD-escape cutoffs for MANE transcripts of panel genes.

Reads the Ensembl release 115 GRCh38 GFF3 and records, for every MANE_Select or MANE_Plus_Clinical transcript
of a panel gene (falling back to Ensembl_canonical when no MANE tag exists), the number of coding exons,
total CDS length (bp), 5'-to-3' CDS coordinate of the final exon-exon junction, and the 3' NMD-escape
threshold (50 bp upstream of the final CDS exon-exon junction, per Lindeboom et al. 2016 / Abou Tayoun et al. 2018).

Output: analysis/gene_panel/mane_cds_nmd_rules.tsv (public Ensembl reference metadata; no case data).
Usage: python3 -I scripts/00c_mane_cds_nmd_rules.py [GFF3]
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
GFF3 = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.home() / "Projects/fastVEP/test_data/organisms/human/Homo_sapiens.GRCh38.115.gff3"
OUT = ROOT / "analysis/gene_panel/mane_cds_nmd_rules.tsv"

sys.path.insert(0, str(ROOT / "analysis"))
from common import load_panel  # noqa: E402


def main() -> int:
    panel = load_panel()
    panel_genes = set(panel["gene"])

    tx_meta: dict[str, dict] = {}
    canonical_fallback: dict[str, tuple[str, str]] = {}
    with open(GFF3) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9 or cols[2] not in ("mRNA", "transcript"):
                continue
            attrs = cols[8]
            m_name = re.search(r"Name=([^;]+?)-\d+(?:;|$)", attrs)
            m_id = re.search(r"ID=transcript:(ENST\d+)", attrs)
            if not (m_name and m_id):
                continue
            gene, tx = m_name.group(1), m_id.group(1)
            if gene not in panel_genes:
                continue
            m_tag = re.search(r"tag=([^;\n]+)", attrs)
            tags = set(m_tag.group(1).split(",")) if m_tag else set()
            if "MANE_Select" in tags or "MANE_Plus_Clinical" in tags:
                kind = "MANE_Select" if "MANE_Select" in tags else "MANE_Plus_Clinical"
                tx_meta[tx] = {"gene": gene, "transcript": tx, "strand": cols[6], "mane_tag": kind}
            elif "Ensembl_canonical" in tags:
                canonical_fallback[gene] = (tx, cols[6])

    covered_genes = {v["gene"] for v in tx_meta.values()}
    for gene, (tx, strand) in canonical_fallback.items():
        if gene not in covered_genes:
            tx_meta[tx] = {"gene": gene, "transcript": tx, "strand": strand, "mane_tag": "Ensembl_canonical"}

    cds_by_tx: dict[str, list[tuple[int, int]]] = {}
    exons_by_tx: dict[str, list[tuple[int, int]]] = {}
    with open(GFF3) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            if "\tCDS\t" not in line and "\texon\t" not in line:
                continue
            cols = line.split("\t")
            m = re.search(r"Parent=transcript:(ENST\d+)", cols[8])
            if not m or m.group(1) not in tx_meta:
                continue
            tx = m.group(1)
            if cols[2] == "CDS":
                cds_by_tx.setdefault(tx, []).append((int(cols[3]), int(cols[4])))
            elif cols[2] == "exon":
                exons_by_tx.setdefault(tx, []).append((int(cols[3]), int(cols[4])))

    rows = []
    for tx, meta in sorted(tx_meta.items(), key=lambda kv: (kv[1]["gene"], kv[0])):
        cds = cds_by_tx.get(tx, [])
        if not cds:
            continue
        rev = meta["strand"] == "-"
        cds = sorted(cds, key=lambda e: e[0], reverse=rev)
        mrna_exons = sorted(exons_by_tx.get(tx, cds), key=lambda e: e[0], reverse=rev)
        cds_lens = [e[1] - e[0] + 1 for e in cds]
        n_cds_ex = len(cds_lens)
        n_mrna_ex = len(mrna_exons)
        total_cds = sum(cds_lens)
        # Measure distance along spliced mRNA from ATG to the FINAL mRNA exon-exon junction (properly accounting for 3' UTR introns)
        if n_mrna_ex <= 1:
            last_junc = 0
        else:
            started = False
            acc = 0
            juncs: list[int] = []
            for i, (ea, eb) in enumerate(mrna_exons):
                if not started:
                    if ea <= cds[0][0] and eb >= cds[0][1]:
                        started = True
                        acc = (eb - cds[0][0] + 1) if not rev else (cds[0][1] - ea + 1)
                else:
                    acc += eb - ea + 1
                if started and i < n_mrna_ex - 1:
                    juncs.append(acc)
            last_junc = juncs[-1] if juncs else (sum(cds_lens[:-1]) if n_cds_ex > 1 else 0)
        has_3utr_intron = last_junc > total_cds
        rows.append({
            "gene": meta["gene"],
            "transcript": tx,
            "mane_tag": meta["mane_tag"],
            "strand": meta["strand"],
            "n_mrna_exons": n_mrna_ex,
            "n_cds_exons": n_cds_ex,
            "has_3utr_intron": has_3utr_intron,
            "total_cds_bp": total_cds,
            "last_junction_bp": last_junc,
            "nmd_3p_cutoff_bp": max(0, last_junc - 50) if n_mrna_ex > 1 else 0,
        })
    df = pd.DataFrame(rows)
    df.to_csv(OUT, sep="\t", index=False)
    print(f"wrote {len(df)} transcripts covering {df['gene'].nunique()}/{len(panel_genes)} panel genes -> {OUT}")
    missing = sorted(panel_genes - set(df["gene"]))
    if missing:
        print("missing panel genes:", missing)
    return 0


if __name__ == "__main__":
    sys.exit(main())
