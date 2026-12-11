#!/usr/bin/env python3
"""Stage 4b: extract the carrier genotypes of the candidate sites from the GRCh37 germline VCF.

The candidate sites come from 04_select_candidates.py and are identified by ID = 37:CHROM:POS:REF:ALT of the source VCF.
For each chromosome the VCF is read at the candidate positions only, carriers are the samples with a called genotype,
and every ALT allele present in a genotype is assigned to its candidate ID.

Output: <out_dir>/carriers.tsv.gz with one row per carrier and allele:
  id sample patient gt zygosity ref_reads alt_reads depth gq vaf

Controlled-access data: the output stays under data/controlled_derived.

Each chromosome is one bcftools pass over the 28 GB VCF in its own process; JOBS (default 2) sets how many run at once.
The per-chromosome files are merged into carriers.tsv.gz and deleted only after the merged file is in place.

Usage: python3 -I scripts/05_extract_carriers.py CANDIDATES.tsv.gz OUT_DIR [JOBS]
"""
from __future__ import annotations

import gzip
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VCF = ROOT / "data/controlled_access/PCA.r1.TCGAbarcode.merge.tnSwapCorrected.10389.vcf.gz"
CHROMS = [str(i) for i in range(1, 23)] + ["X", "Y"]


def read_counts(ads: list[str], k: int, rd: str) -> tuple[int, int]:
    """Reference and alternate read counts of allele k from the AD (and, for VarScan, RD) fields of one genotype; (-1, -1) when unreadable.

    The union VCF mixes three layouts of AD:
      GATK, Pindel            ref, alt1, alt2, ...  (AD holds an entry for allele k)
      merged multi-allelic    the AD of one source record only, ref and one alt, whichever allele index the genotype names; the genotype
                              indices of such records are not reliable (data/README.md), so the pair is used as the evidence for the site
      VarScan                 AD is the alternate count alone and RD the reference count
    """
    try:
        if len(ads) > k:
            return int(ads[0]), int(ads[k])
        if len(ads) == 2:
            return int(ads[0]), int(ads[1])
        if len(ads) == 1:
            return int(rd), int(ads[0])
    except (ValueError, TypeError):
        pass
    return -1, -1


def read_ids(path: Path) -> dict[str, set[str]]:
    by_chrom: dict[str, set[str]] = {c: set() for c in CHROMS}
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i = header.index("id")
        for line in fh:
            vid = line.split("\t", i + 1)[i]
            by_chrom[vid.split(":")[1]].add(vid)
    return by_chrom


def one_chrom(args: tuple[str, set[str], str]) -> tuple[str, int, int]:
    chrom, ids, out_dir = args
    if not ids:
        # no candidate here: a file that an interrupted earlier run left behind must not reach the merge
        (Path(out_dir) / f"carriers.{chrom}.tsv.gz").unlink(missing_ok=True)
        return chrom, 0, 0
    regions = Path(out_dir) / f"regions.{chrom}.tsv"
    spans = sorted({(int(v.split(":")[2]), len(v.split(":")[3])) for v in ids})
    regions.write_text("".join(f"{chrom}\t{p}\t{p + n - 1}\n" for p, n in spans))
    err_path = Path(out_dir) / f"bcftools.{chrom}.err"
    err = open(err_path, "w")  # the messages of bcftools are kept, and its exit codes are checked below
    view = subprocess.Popen(["bcftools", "view", "-R", str(regions), "-e", 'ALT~"<"', "-Ou", str(VCF)],
                            stdout=subprocess.PIPE, stderr=err)
    query = subprocess.Popen(
        ["bcftools", "query", "-i", 'GT!="mis"', "-f", "[%CHROM\t%POS\t%REF\t%ALT\t%SAMPLE\t%GT\t%AD\t%RD\t%DP\t%GQ\n]"],
        stdin=view.stdout, stdout=subprocess.PIPE, stderr=err, text=True, bufsize=1 << 20)
    view.stdout.close()
    n_rows = n_hit = 0
    final = Path(out_dir) / f"carriers.{chrom}.tsv.gz"
    tmp_out = final.with_name(final.name + ".tmp")
    with gzip.open(tmp_out, "wt") as out:
        out.write("id\tsample\tpatient\tgt\tzygosity\tref_reads\talt_reads\tdepth\tgq\tvaf\n")
        for line in query.stdout:
            n_rows += 1
            c, pos, ref, alts, sample, gt, ad, rd, dp, gq = line.rstrip("\n").split("\t")
            alt_list = alts.split(",")
            alleles = gt.replace("|", "/").split("/")
            present = sorted({int(a) for a in alleles if a not in (".", "0")})
            ads = ad.split(",") if ad not in (".", "") else []
            for k in present:
                vid = f"37:{c}:{pos}:{ref}:{alt_list[k - 1]}"
                if vid not in ids:
                    continue
                n_hit += 1
                zyg = "hom" if all(a == str(k) for a in alleles) else ("het" if len(present) == 1 else "multi")
                r, a = read_counts(ads, k, rd)
                vaf = f"{a / (r + a):.3f}" if r >= 0 and r + a > 0 else ""
                out.write(f"{vid}\t{sample}\t{sample[:12]}\t{gt}\t{zyg}\t{r}\t{a}\t{dp}\t{gq}\t{vaf}\n")
    codes = (view.wait(), query.wait())
    err.close()
    if any(codes):
        tmp_out.unlink(missing_ok=True)
        raise RuntimeError(f"bcftools failed for chromosome {chrom} (exit codes {codes}); see {err_path}")
    tmp_out.replace(final)  # a failed or killed run leaves no file that looks finished
    err_path.unlink()
    regions.unlink()
    return chrom, n_rows, n_hit


def merge_chromosome_files(out_dir: Path) -> Path:
    """Concatenate the per-chromosome carrier files (one header) into carriers.tsv.gz and return its path.

    The per-chromosome files are deleted only after the merged file has been renamed into place, so an interrupted merge
    (the disk may be nearly full) loses no finished chromosome.
    """
    merged = out_dir / "carriers.tsv.gz"
    merged_tmp = out_dir / "carriers.tsv.gz.tmp"
    parts = [f for f in (out_dir / f"carriers.{c}.tsv.gz" for c in CHROMS) if f.exists()]
    with gzip.open(merged_tmp, "wt") as out:
        first = True
        for f in parts:
            with gzip.open(f, "rt") as fh:
                head = fh.readline()
                if first:
                    out.write(head)
                    first = False
                for line in fh:
                    out.write(line)
    merged_tmp.replace(merged)
    for f in parts:
        f.unlink()
    return merged


def main() -> int:
    cand, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
    jobs = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    out_dir.mkdir(parents=True, exist_ok=True)
    by_chrom = read_ids(cand)
    todo = sorted(((c, ids, str(out_dir)) for c, ids in by_chrom.items()), key=lambda t: -len(t[1]))
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for chrom, n_rows, n_hit in pool.map(one_chrom, todo):
            print(f"chr{chrom}: {len(by_chrom[chrom])} candidate alleles, {n_rows} genotype rows read, {n_hit} carrier rows kept", flush=True)
    merged = merge_chromosome_files(out_dir)
    print(f"wrote {merged}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
