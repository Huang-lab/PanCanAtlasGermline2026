#!/usr/bin/env python3
"""A0b: does the germline call file give back the variants that the 2018 study prioritized?

For each of the 1,393 variants of the 2018 table (one allele in one case) the genotype of the same case at the same position and allele is
read from the call file (data/controlled_derived/dev/recovery_carriers.tsv: every record of the VCF within the 2018 variant regions,
extracted with bcftools; columns chrom, pos, ref, alt, sample, genotype, allele depths, depth, genotype quality). A variant is recovered when
the same sample carries a non-reference genotype at the same position (within one base for indels), and with the same allele when both
alleles are trimmed to their minimal representation (the 2018 table writes an insertion with reference '-' and the VCF anchors it on the
preceding base). Where the site is found but the allele is not, the record is mostly multi-allelic, and the genotype indices of
multi-allelic records are not reliable in this file (data/README.md). The allele fraction of the call is compared with the allele
fraction that the 2018 table recorded from the read counts of the normal sample.

The numbers were quoted in the manuscript from the first analysis and had no script; this one regenerates them. The output holds counts and
a correlation only.

Usage: python3 -I analysis/A0b_recovery_2018.py
Output: results/A0b_recovery_2018.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
from common import write_json  # noqa: E402

RESULTS = ROOT / "results"
TABLE_2018 = ROOT / "data/controlled_access/PCA_pathVar_integrated_filtered_adjusted.tsv"
RECOVERY = ROOT / "data/controlled_derived/dev/recovery_carriers.tsv"


def trim(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Minimal representation: remove the common suffix and then the common prefix (moving the position with the prefix)."""
    while len(ref) > 0 and len(alt) > 0 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 0 and len(alt) > 0 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def main() -> int:
    t = pd.read_csv(TABLE_2018, sep="\t", low_memory=False, usecols=["Sample", "Chromosome", "Start", "Reference", "Alternate", "normalAltCnt", "normalDepth"])
    r = pd.read_csv(RECOVERY, sep="\t", header=None, names=["chrom", "pos", "ref", "alt", "sample", "gt", "ad", "dp", "gq"], dtype={"chrom": str})
    allele_fraction, site_multi, site_hit = {}, {}, set()
    for chrom, pos, ref, alt, sample, gt, ad, dp in zip(r["chrom"], r["pos"], r["ref"], r["alt"], r["sample"], r["gt"], r["ad"], r["dp"]):
        alts = str(alt).split(",")
        depths = [int(x) for x in str(ad).split(",") if x.isdigit()]
        dp_val = int(dp) if str(dp).isdigit() else -1
        carried = {int(x) for x in str(gt).replace("|", "/").split("/") if x.isdigit() and int(x) > 0}
        if not carried:
            continue
        is_multi = len(alts) > 1
        sk = (str(chrom), str(sample), int(pos))
        site_hit.add(sk)
        site_multi[sk] = site_multi.get(sk, False) or is_multi
        for i in carried:
            if i - 1 < len(alts):
                p, rf, al = trim(int(pos), str(ref), alts[i - 1])
                vaf = np.nan
                if len(depths) >= i + 1 and sum(depths) > 0:
                    vaf = depths[i] / sum(depths)
                elif len(depths) == 2 and sum(depths) > 0:
                    # Merged multi-allelic record holding the two-value AD (ref, alt) of one source record
                    vaf = depths[1] / sum(depths)
                elif len(depths) == 1 and dp_val > 0 and dp_val >= depths[0]:
                    # VarScan layout: AD holds the alternate count alone; total depth is in DP
                    vaf = depths[0] / dp_val
                key = (str(chrom), str(sample), p, rf, al)
                if key not in allele_fraction or pd.isna(allele_fraction[key]):
                    allele_fraction[key] = vaf
    n_site = n_allele = n_site_multi = 0
    vaf_new, vaf_old = [], []
    for chrom, sample, start, ref, alt, n_alt, n_dp in zip(t["Chromosome"], t["Sample"], t["Start"], t["Reference"], t["Alternate"], t["normalAltCnt"], t["normalDepth"]):
        ref = "" if ref == "-" else str(ref)
        alt = "" if alt == "-" else str(alt)
        hit = None
        # the 2018 table and the VCF place an indel one base apart; a substitution is at the same position in both
        is_indel = len(ref) != len(alt)
        window = (-1, 0, 1) if is_indel else (0,)
        for d in window:
            p, rf, al = trim(start + d, ref, alt) if (ref and alt) else (start + d, ref, alt)
            if (str(chrom), str(sample), p, rf, al) in allele_fraction:
                hit = (str(chrom), str(sample), p, rf, al)
                break
        if hit is None and not ref:
            for p in (start, start + 1):
                if (str(chrom), str(sample), p, "", alt) in allele_fraction:
                    hit = (str(chrom), str(sample), p, "", alt)
                    break
        sites = [(str(chrom), str(sample), int(start) + d) for d in window]
        if hit is not None:
            n_allele += 1
            if pd.notna(n_alt) and pd.notna(n_dp) and n_dp > 0 and pd.notna(allele_fraction[hit]):
                vaf_new.append(allele_fraction[hit])
                vaf_old.append(n_alt / n_dp)
        if hit is not None or any(sk in site_hit for sk in sites):
            n_site += 1
            if hit is None and any(site_multi.get(sk, False) for sk in sites):
                n_site_multi += 1
    corr = float(np.corrcoef(vaf_new, vaf_old)[0, 1]) if len(vaf_new) > 2 else float("nan")
    out = {"variants_2018": int(len(t)), "found_same_case_and_site": int(n_site), "found_same_case_site_and_allele": int(n_allele),
           "site_found_allele_differs_at_multiallelic_record": int(n_site_multi),
           "allele_fraction_pairs": int(len(vaf_new)), "allele_fraction_pearson_r": corr}
    write_json(RESULTS / "A0b_recovery_2018.json", out)
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
