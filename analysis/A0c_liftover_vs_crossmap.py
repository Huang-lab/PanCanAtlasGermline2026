#!/usr/bin/env python3
"""A0c: do the lifted coordinates of stage 2 agree with CrossMap on the same chain file?

A random sample of single-nucleotide sites of the cohort (stage 1, a fixed seed) is lifted with CrossMap and the Ensembl chain file that
stage 2 uses, and compared with the GRCh38 position that stage 2 gave the same allele. Stage 2 also checks the reference allele against
GRCh38 and so lifts fewer sites than CrossMap does; the question here is whether the coordinates agree where both lift, and whether any
site that stage 2 lifts is unlifted by CrossMap. The sample holds positions of alleles of the cohort without any case information.

Usage: python3 -I analysis/A0c_liftover_vs_crossmap.py [--n 30000]
Output: results/A0c_liftover_vs_crossmap.json
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
from common import write_json  # noqa: E402

SITES1 = ROOT / "data/controlled_derived/stage1/sites"
SITES2 = ROOT / "data/controlled_derived/stage2/sites_grch38.vcf.gz"
CHAIN = ROOT / "data/public/reference/liftover/GRCh37_to_GRCh38.chain.gz"
CROSSMAP = ROOT / ".venv/bin/CrossMap"
CHROMS = [str(i) for i in range(1, 23)] + ["X"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=30000)
    args = ap.parse_args()
    rng = np.random.default_rng(20261126)
    parts = []
    for c in CHROMS:
        t = pd.read_csv(SITES1 / f"{c}.tsv", sep="\t", header=None, usecols=[0, 1, 2, 3], names=["chrom", "pos", "ref", "alt"], dtype={"chrom": str})
        parts.append(t[(t["ref"].str.len() == 1) & (t["alt"].str.len() == 1)])
    allsnv = pd.concat(parts, ignore_index=True)
    sample = allsnv.iloc[np.sort(rng.choice(len(allsnv), size=min(args.n, len(allsnv)), replace=False))].copy()
    sample["id"] = "37:" + sample["chrom"] + ":" + sample["pos"].astype(str) + ":" + sample["ref"] + ":" + sample["alt"]
    with tempfile.TemporaryDirectory() as tmp:
        bed, out = Path(tmp) / "in.bed", Path(tmp) / "out.bed"
        bed.write_text("".join(f"{c}\t{p - 1}\t{p}\t{i}\n" for c, p, i in zip(sample["chrom"], sample["pos"], sample["id"])))
        subprocess.run([sys.executable, str(CROSSMAP), "bed", str(CHAIN), str(bed), str(out)], check=True, capture_output=True)
        cm = pd.read_csv(out, sep="\t", header=None, names=["chrom", "start", "end", "id"], dtype={"chrom": str})
    cm["pos38_crossmap"] = cm["start"] + 1
    cm = cm.drop_duplicates("id").set_index("id")
    ids = set(sample["id"])
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as fh:
        fh.write("\n".join(sorted(ids)) + "\n")
        fh.flush()
        q = subprocess.run(["bcftools", "query", "-i", f"ID=@{fh.name}", "-f", "%ID\t%CHROM\t%POS\n", str(SITES2)], capture_output=True, text=True, check=True).stdout
    ours = pd.DataFrame([row.split("\t") for row in q.splitlines()], columns=["id", "chrom38", "pos38"]).drop_duplicates("id").set_index("id")
    ours["pos38"] = ours["pos38"].astype(int)
    both = ours.join(cm, how="inner")
    same = (both["pos38"] == both["pos38_crossmap"]) & (both["chrom38"].str.replace("chr", "") == both["chrom"].str.replace("chr", ""))
    res = {"sites_tested": int(len(sample)), "lifted_by_crossmap": int(len(cm)), "lifted_by_stage2": int(len(ours)),
           "lifted_by_both": int(len(both)), "identical_coordinates": int(same.sum()), "different_coordinates": int((~same).sum()),
           "stage2_lifted_crossmap_not": int(len(ours.index.difference(cm.index))),
           "crossmap_lifted_stage2_not": int(len(cm.index.difference(ours.index)))}
    write_json(ROOT / "results/A0c_liftover_vs_crossmap.json", res)
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
