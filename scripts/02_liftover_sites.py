#!/usr/bin/env python3
"""Lift the stage-1 site table from GRCh37 to GRCh38 with a vectorised chain-file lookup.

The germline VCF was called on GRCh37-lite, while the current annotation resources
(gnomAD v4.1, ClinVar, REVEL, SpliceAI, Ensembl 115) are GRCh38.
A site is lifted only when its whole REF span falls inside one ungapped, forward-strand chain block,
which is the rule CrossMap and UCSC liftOver apply to VCF records.
REF alleles are not checked here: `bcftools norm -f GRCh38.fa -c x` does that afterwards, and it also left-aligns indels.
That norm step runs without -m, because the records written here are already split: one biallelic record per ALT allele.

Input : stage-1 sites TSV (CHROM POS REF ALT AC NS AC_Het AC_Hom SF QUAL), GRCh37, bare chromosome names
Output: a sites-only VCF in GRCh38 coordinates, one biallelic record per ALT allele with
        ID = 37:CHROM:POS:REF:ALT of the source record, plus a TSV of the sites that could not be lifted.
        The ##contig lines come from the .fai index of the GRCh38 FASTA that 02_run_liftover.sh gives to bcftools norm; both steps
        read it from the one variable GRCH38_FASTA (the index is GRCH38_FASTA + ".fai").

A second chain can be given as a fallback (the UCSC hg19ToHg38 chain): it is used only for sites that the first chain does not lift
and only inside FALLBACK_REGIONS. The Ensembl chain has no block at all for hg19 chr17:33,998,439-36,998,008 (17q12, about 50 protein-coding genes),
which the UCSC chain covers. Elsewhere the Ensembl chain leaves sequence unaligned on purpose (pericentromeric, repetitive and duplicated
regions), where a position lifted by the UCSC chain would pass the reference check by chance and be wrong; there the sites stay unlifted.
The records lifted by the fallback carry the INFO flag LIFTFB.
The fallback chain is de-overlapped (UCSC chains overlap where a region has several alignments), so that a lookup is never ambiguous,
and only its chains of score FALLBACK_MIN_SCORE or more are used: those are the primary alignments that span a chromosome (for
example chain 18 of chr17, score 7.4e9). Low-score chains align repeats, pericentromeric and heterochromatic sequence, where a
position lifted by chance would still pass the REF check about a quarter of the time.

Usage: python3 scripts/02_liftover_sites.py CHAIN.gz SITES.tsv OUT.vcf UNLIFTED.tsv [FALLBACK_CHAIN.gz]
"""
from __future__ import annotations

import gzip
import os
import sys
from pathlib import Path

import numpy as np

CHROMS = [str(i) for i in range(1, 23)] + ["X", "Y"]
FALLBACK_MIN_SCORE = 1_000_000_000
# hg19 regions (1-based, inclusive) where the fallback chain is used: gaps of the Ensembl chain inside a chromosome-spanning alignment
FALLBACK_REGIONS = {"17": [(33_998_439, 36_998_008)]}
# The same default as scripts/02_run_liftover.sh (a sibling fastVEP checkout, see scripts/README.md)
DEFAULT_GRCH38_FASTA = Path.home() / "Projects/fastVEP/test_data/organisms/human/Homo_sapiens.GRCh38.dna.primary_assembly.fa"


def fasta_index_path() -> Path:
    """The .fai index of the GRCh38 FASTA named by GRCH38_FASTA: one variable for both the contig lines here and `bcftools norm -f`."""
    fasta = Path(os.environ.get("GRCH38_FASTA", DEFAULT_GRCH38_FASTA))
    return fasta.with_name(fasta.name + ".fai")


def load_chain(path: str, strip_chr: bool = False, deoverlap: bool = False, min_score: int = 0):
    """Return, per source chromosome, sorted arrays of ungapped blocks.

    In the Ensembl GRCh37_to_GRCh38 chain the 't' sequence is the old assembly (GRCh37) and 'q' the new one.
    strip_chr reads the UCSC names (chr1) as bare names (1). deoverlap drops a block that starts inside the previous kept block of the
    same chromosome, in file order of the chains (highest score first), so that overlapping alignments cannot make a lookup ambiguous.
    min_score drops the chains of lower score.
    """
    blocks = {c: [] for c in CHROMS}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        header = None
        t_pos = q_pos = 0
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            if parts[0] == "chain":
                header = parts
                t_name, t_start = parts[2], int(parts[5])
                q_name, q_strand, q_start = parts[7], parts[9], int(parts[10])
                if strip_chr:
                    t_name, q_name = t_name.removeprefix("chr"), q_name.removeprefix("chr")
                t_pos, q_pos = t_start, q_start
                keep = t_name in blocks and q_name in set(CHROMS) and q_strand == "+" and int(parts[1]) >= min_score
                continue
            if header is None:
                continue
            size = int(parts[0])
            if keep and size > 0:
                blocks[t_name].append((t_pos, q_pos, size, q_name))
            t_pos += size
            q_pos += size
            if len(parts) == 3:
                t_pos += int(parts[1])
                q_pos += int(parts[2])
    out = {}
    for c, rows in blocks.items():
        if deoverlap:
            kept, taken = [], []  # earlier chains win: a block is kept only if it overlaps no kept block
            for r in rows:
                if not any(r[0] < e and s < r[0] + r[2] for s, e in taken):
                    kept.append(r)
                    taken.append((r[0], r[0] + r[2]))
            rows = kept
        rows.sort()
        out[c] = (
            np.array([r[0] for r in rows], dtype=np.int64),
            np.array([r[1] for r in rows], dtype=np.int64),
            np.array([r[2] for r in rows], dtype=np.int64),
            np.array([r[3] for r in rows], dtype=object),
        )
    return out


def lift_positions(blocks, chrom: str, start0: np.ndarray, end0: np.ndarray):
    """Map 0-based inclusive [start0, end0] spans; returns (ok, new_start0, new_chrom)."""
    t_start, q_start, size, q_name = blocks[chrom]
    n = len(start0)
    if len(t_start) == 0 or n == 0:
        return np.zeros(n, dtype=bool), np.zeros(n, dtype=np.int64), np.full(n, "", dtype=object)
    i = np.searchsorted(t_start, start0, side="right") - 1
    j = np.searchsorted(t_start, end0, side="right") - 1
    valid = (i >= 0) & (j >= 0)
    i = np.where(valid, i, 0)
    j = np.where(valid, j, 0)
    in_i = valid & (start0 < t_start[i] + size[i])
    in_j = valid & (end0 < t_start[j] + size[j])
    ok = in_i & in_j & (i == j)
    new_start0 = q_start[i] + (start0 - t_start[i])
    return ok, new_start0, q_name[i]


def main() -> int:
    chain_path, sites_path, out_vcf, unlifted_path = sys.argv[1:5]
    blocks = load_chain(chain_path)
    fallback = load_chain(sys.argv[5], strip_chr=True, deoverlap=True, min_score=FALLBACK_MIN_SCORE) if len(sys.argv) > 5 else None
    n_in = n_ok = n_fallback = 0
    with open(sites_path) as fh, open(out_vcf, "w") as out, open(unlifted_path, "w") as bad:
        out.write("##fileformat=VCFv4.2\n")
        out.write("##source=02_liftover_sites.py (GRCh37 to GRCh38, Ensembl chain; UCSC chain as fallback in FALLBACK_REGIONS)\n")
        for ln in fasta_index_path().read_text().splitlines():
            name, length = ln.split("\t")[:2]
            if name in CHROMS:
                out.write(f"##contig=<ID={name},length={length}>\n")
        out.write('##INFO=<ID=AC,Number=A,Type=Integer,Description="Cohort alt allele count from genotypes">\n')
        out.write('##INFO=<ID=NS,Number=1,Type=Integer,Description="Carrier samples">\n')
        out.write('##INFO=<ID=AC_Het,Number=A,Type=Integer,Description="Het alt alleles">\n')
        out.write('##INFO=<ID=AC_Hom,Number=A,Type=Integer,Description="Hom alt alleles">\n')
        out.write('##INFO=<ID=SF,Number=1,Type=Integer,Description="Source file code in the VCF">\n')
        out.write('##INFO=<ID=LIFTFB,Number=0,Type=Flag,Description="Lifted by the fallback chain (UCSC hg19ToHg38)">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        rows = [ln.rstrip("\n").split("\t") for ln in fh]
        if not rows:
            return 0
        chrom = rows[0][0]
        if any(r[0] != chrom for r in rows):
            raise SystemExit(f"{sites_path}: expected a single chromosome per site file")
        pos = np.array([int(r[1]) for r in rows], dtype=np.int64)
        ref_len = np.array([len(r[2]) for r in rows], dtype=np.int64)
        ok, new_start0, new_chrom = lift_positions(blocks, chrom, pos - 1, pos - 1 + ref_len - 1)
        via_fallback = np.zeros(len(rows), dtype=bool)
        if fallback is not None:
            ok2, start2, chrom2 = lift_positions(fallback, chrom, pos - 1, pos - 1 + ref_len - 1)
            in_region = np.zeros(len(rows), dtype=bool)
            for lo, hi in FALLBACK_REGIONS.get(chrom, []):
                in_region |= (pos >= lo) & (pos + ref_len - 1 <= hi)
            via_fallback = ~ok & ok2 & in_region
            new_start0 = np.where(via_fallback, start2, new_start0)
            new_chrom = np.where(via_fallback, chrom2, new_chrom)
            ok = ok | via_fallback
        for k, r in enumerate(rows):
            _, p, ref, alts, acs, ns, hets, homs, sf, qual = r
            alt_list, ac_list = alts.split(","), acs.split(",")
            het_list, hom_list = hets.split(","), homs.split(",")
            for a, alt in enumerate(alt_list):
                n_in += 1
                if not ok[k] or alt == "*":
                    bad.write("\t".join(r) + f"\t{alt}\n")
                    continue
                n_ok += 1
                n_fallback += int(via_fallback[k])
                vid = f"37:{chrom}:{p}:{ref}:{alt}"
                info = f"AC={ac_list[a]};NS={ns};AC_Het={het_list[a]};AC_Hom={hom_list[a]};SF={sf}" + (";LIFTFB" if via_fallback[k] else "")
                out.write(f"{new_chrom[k]}\t{new_start0[k] + 1}\t{vid}\t{ref}\t{alt}\t{qual}\t.\t{info}\n")
    print(f"{Path(sites_path).name}: {n_ok}/{n_in} lifted ({100 * n_ok / max(n_in, 1):.2f}%), {n_fallback} by the fallback chain")
    return 0


if __name__ == "__main__":
    sys.exit(main())
