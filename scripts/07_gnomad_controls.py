#!/usr/bin/env python3
"""Classify every gnomAD v4.1 exome variant in the panel genes with the same engine used for the TCGA cases, and
aggregate pathogenic and likely pathogenic alleles per gene and ancestry group.

Same rules on both sides is the point: the controls are classified by the engine and ClinVar evidence track exactly as the
cases are (analysis/PLAN.md, test 2).

Inputs : data/public/reference/gnomad_v4.1_panel/vcf/*.vcf.gz  (05_fetch_gnomad_panel.sh)
Outputs: analysis/tables/gnomad_panel_variants.tsv.gz   one row per classified variant
         analysis/tables/gnomad_gene_plp.tsv            per gene and ancestry: P/LP allele count, mean allele number, AAF

Usage: python3 -I scripts/07_gnomad_controls.py
"""
from __future__ import annotations

import gzip
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(ROOT / "analysis"))
from annot_lib import choose_entry, clinvar_parts, csq_entries, csq_fields, final_tier, load_mane_genes  # noqa: E402
from common import RARE_AF, gnomad_plp_alleles  # noqa: E402

GN = ROOT / "data/public/reference/gnomad_v4.1_panel"
OUT = ROOT / "analysis/tables"
FASTVEP = Path(os.environ.get("FASTVEP", Path.home() / "Projects/fastVEP/target/release/fastvep"))
HUMAN = Path(os.environ.get("FASTVEP_HUMAN", Path.home() / "Projects/fastVEP/test_data/organisms/human"))
STACK = ROOT / "data/public/reference/fastvep_stack"
GROUPS = ["afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas", "remaining", "non_ukb_nfe"]


def build_input() -> Path:
    merged = GN / "gnomad_panel.pass.vcf.gz"
    if merged.exists():
        return merged
    files = sorted((GN / "vcf").glob("gnomad.exomes.v4.1.panel.chr*.vcf.gz"))
    cmd = (f"set -o pipefail; bcftools concat -a -Ou {' '.join(map(str, files))} | bcftools view -f PASS -Ou | bcftools norm -d exact -Ou | "
           f"bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' -Oz -o {merged}.tmp && mv {merged}.tmp {merged}")
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")
    subprocess.run(["tabix", "-f", "-p", "vcf", str(merged)], check=True)
    return merged


def annotate(inp: Path) -> Path:
    out = GN / "gnomad_panel.annotated.vcf.gz"
    if out.exists():
        return out
    tmp = out.with_name(out.name + ".tmp")
    # one consequence per variant and gene (--pick-allele-gene); the entry that stands for the variant is chosen below, so that a
    # neighbouring gene's upstream or downstream entry does not hide a change in a panel gene (see annot_lib.choose_entry)
    with open(GN / "annotate.stderr.log", "w") as err, open(tmp, "wb") as fh:
        fa = subprocess.Popen([str(FASTVEP), "annotate", "-i", str(inp), "--gff3", str(HUMAN / "Homo_sapiens.GRCh38.115.gff3"),
                               "--fasta", str(HUMAN / "Homo_sapiens.GRCh38.dna.primary_assembly.fa"), "--sa-dir", str(STACK),
                               "--acmg", "--pick-allele-gene", "--hgvs", "--output-format", "vcf"], stdout=subprocess.PIPE, stderr=err)
        bg = subprocess.Popen(["bgzip", "-c"], stdin=fa.stdout, stdout=fh)
        fa.stdout.close()
        bg_code, fa_code = bg.wait(), fa.wait()
    if fa_code != 0 or bg_code != 0:
        tmp.unlink(missing_ok=True)
        raise SystemExit(f"annotation failed (fastvep exit {fa_code}, bgzip exit {bg_code}); see {GN / 'annotate.stderr.log'}")
    tmp.replace(out)  # a failed run leaves no truncated file that a rerun would reuse
    subprocess.run(["tabix", "-f", "-p", "vcf", str(out)], check=True)
    return out


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    ann = annotate(build_input())
    fields = csq_fields(str(ann))
    idx = {n: i for i, n in enumerate(fields)}
    info = ["AC", "AN"] + [f"{k}_{g}" for g in GROUPS for k in ("AC", "AN")]
    fmt = "%ID\t%CHROM\t%POS\t%REF\t%ALT\t" + "\t".join(f"%INFO/{i}" for i in info) + "\t%INFO/CSQ\t%INFO/FV_CLINVAR\n"
    proc = subprocess.Popen(["bcftools", "query", "-f", fmt, str(ann)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    panel = set((ROOT / "analysis/gene_panel/gene_panel_2026.genes.txt").read_text().split()) | {"GBA1", "FAS"}
    mane_genes = load_mane_genes()

    variants_final = OUT / "gnomad_panel_variants.tsv.gz"
    variants_tmp = variants_final.with_name(variants_final.name + ".tmp")
    with gzip.open(variants_tmp, "wt") as out:
        out.write("\t".join(["id", "gene", "consequence", "hgvsc", "hgvsp", "acmg", "acmg_criteria", "clinvar_sig",
                             "clinvar_review", "tier", "tier_basis", "AC", "AN"] +
                            [f"{k}_{g}" for g in GROUPS for k in ("AC", "AN")]) + "\n")
        for line in proc.stdout:
            f = line.rstrip("\n").split("\t")
            csq = choose_entry(csq_entries(f[-2], len(fields)), idx, panel, mane_genes=mane_genes)  # the panel gene's MANE entry, else the most severe
            if csq is None:
                continue
            cv_sig, cv_review = clinvar_parts(f[-1])
            tier, basis = final_tier(csq[idx["ACMG"]], csq[idx["ACMG_CRITERIA"]], cv_sig, cv_review)
            gene = csq[idx["SYMBOL"]]
            counts = f[5:5 + len(info)]
            out.write("\t".join([f[0], gene, csq[idx["Consequence"]], csq[idx["HGVSc"]], csq[idx["HGVSp"]], csq[idx["ACMG"]],
                                 csq[idx["ACMG_CRITERIA"]], cv_sig, cv_review, tier, basis, *counts]) + "\n")
    if proc.wait() != 0:
        variants_tmp.unlink(missing_ok=True)  # a failed run leaves no truncated table that the analyses would read
        raise SystemExit(f"bcftools query failed with exit code {proc.returncode}")
    variants_tmp.replace(variants_final)

    # Aggregate gnomad_gene_plp.tsv through the exact same genic, off-mechanism and rare-AF filter as common.gnomad_aaf()
    gene_tmp = OUT / "gnomad_gene_plp.tsv.tmp"
    with open(gene_tmp, "w") as out:
        out.write("gene\tgroup\ttrack\tn_variants\tplp_alleles\tmean_an\taaf\n")
        for track in ("any", "engine", "clinvar"):
            v = gnomad_plp_alleles(track, RARE_AF)
            for g in ["all"] + GROUPS:
                ac_col, an_col = ("AC", "AN") if g == "all" else (f"AC_{g}", f"AN_{g}")
                sub = v[["gene", ac_col, an_col]].dropna()
                sub = sub[sub[an_col] > 0]
                for gene, grp in sub.groupby("gene"):
                    n_var = len(grp)
                    ac_sum = float(grp[ac_col].sum())
                    mean_an = float(grp[an_col].mean())
                    aaf = float((grp[ac_col] / grp[an_col]).sum())
                    out.write(f"{gene}\t{g}\t{track}\t{n_var}\t{ac_sum:.0f}\t{mean_an:.0f}\t{aaf:.3e}\n")
    gene_tmp.replace(OUT / "gnomad_gene_plp.tsv")
    print(f"wrote {OUT / 'gnomad_panel_variants.tsv.gz'} and gnomad_gene_plp.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
