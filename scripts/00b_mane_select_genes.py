#!/usr/bin/env python3
"""List the gene symbols that have a MANE Select transcript in the Ensembl GFF3 that fastVEP annotates with.

Output: analysis/gene_panel/mane_select_genes.txt (one symbol per line).

Why: the 2026 rule is to read a variant's consequence on the MANE Select transcript of the gene. fastVEP reports one entry per gene
(--pick-allele-gene), and when the MANE Select transcript does not overlap the variant (for example an exon that only an alternative
isoform has) the entry of a non-MANE isoform is reported instead. annot_lib.choose_entry drops such entries for the genes that have a
MANE Select transcript, so that the annotation does not depend on isoforms that the rule excludes.

Usage: python3 -I scripts/00b_mane_select_genes.py [GFF3]
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
GFF3 = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.home() / "Projects/fastVEP/test_data/organisms/human/Homo_sapiens.GRCh38.115.gff3"
OUT = ROOT / "analysis/gene_panel/mane_select_genes.txt"

genes = set()
with open(GFF3) as fh:
    for line in fh:
        if "MANE_Select" not in line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 9 or cols[2] not in ("mRNA", "transcript", "lnc_RNA", "ncRNA", "snRNA", "snoRNA"):
            continue
        m = re.search(r"Name=([^;]+?)-\d+(?:;|$)", cols[8])  # transcript name SYMBOL-201
        if m and "tag=" in cols[8] and "MANE_Select" in cols[8].split("tag=")[1].split(";")[0]:
            genes.add(m.group(1))
OUT.write_text("\n".join(sorted(genes)) + "\n")
print(f"{len(genes)} genes with a MANE Select transcript -> {OUT}")
