#!/usr/bin/env python3
"""Stage 4a: parse the fastVEP-annotated cohort sites and select the candidate variants whose carriers are extracted.

Reads the annotated VCF through `bcftools query`, parses the CSQ and supplementary fields, writes
  - candidates.tsv.gz  every selected site with its annotation and ACMG call
  - annotated_summary.json  counts at each filter, for the methods section

Candidate rules (decided before looking at carriers, see analysis/PLAN.md), as coded in site_reasons().
They are applied to the one annotation entry that annot_lib.choose_entry picks for the variant: MANE-eligible entries only, and among
them an entry that qualifies first, then a panel gene's entry, then the most severe consequence.
AF is the gnomAD maximum-population allele frequency (afr, amr, asj, eas, fin, mid, nfe, sas; remaining and oth do not count);
a variant that gnomAD does not hold passes every AF ceiling.
A "genic" entry has a consequence other than upstream, downstream, intergenic or regulatory region variant.
The panel is analysis/gene_panel/gene_panel_2026.genes.txt plus GBA1 and FAS.
  panel genes
    panel_protein_altering  AF <= 0.005 (the ceiling of common.RARE_AF, matching ClinGen BS1 for dominant cancer genes) and a consequence in
                            annot_lib.PROTEIN_ALTERING: loss of function, missense, in-frame, stop lost, splice region, splice donor 5th base or
                            region, splice polypyrimidine tract, start retained, incomplete terminal codon, protein_altering_variant
    panel_spliceai          AF <= 0.005, a genic entry of any consequence, and a SpliceAI maximum delta score >= 0.20
    panel_clinvar_plp       a genic entry with a ClinVar P or LP assertion (any review status) at AF <= 0.05
  all other genes
    other_lof               AF <= 0.001 and a loss-of-function consequence: frameshift, stop gained, splice donor or acceptor, start lost,
                            transcript ablation
    other_clinvar_plp       a genic entry with a ClinVar P or LP assertion at AF <= 0.001
The rules are not exclusive: a candidate carries every reason it meets, comma-joined in the column "reason".

Usage: python3 -I scripts/04_select_candidates.py ANNOTATED.vcf.gz OUT_DIR
"""
from __future__ import annotations

import gzip
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

sys.path.insert(0, str(Path(__file__).resolve().parent))
from annot_lib import (LOF, NON_GENIC, PROTEIN_ALTERING, choose_entry, clinvar_class, clinvar_parts, csq_entries,  # noqa: E402
                       csq_fields, final_tier, first, gene_entry, load_mane_genes, max_af, spliceai_max)


def site_reasons(in_panel: bool, cons_set: set, af, ss: float, cv_path: bool) -> list[str]:
    """Why a site is a candidate for the gene of one annotation entry (empty when it is not)."""
    rare_panel = af is None or af <= 0.005
    rare_other = af is None or af <= 0.001
    reasons = []
    if in_panel:
        # SpliceAI and ClinVar belong to the variant, not to the gene of this entry; an entry that is only upstream or downstream of a
        # panel gene must not stand for a variant that is a loss-of-function change in a neighbouring gene
        genic = bool(cons_set - NON_GENIC)
        if rare_panel and cons_set & PROTEIN_ALTERING:
            reasons.append("panel_protein_altering")
        if genic and rare_panel and ss >= 0.20:
            reasons.append("panel_spliceai")
        if genic and cv_path and (af is None or af <= 0.05):
            reasons.append("panel_clinvar_plp")
    else:
        genic = bool(cons_set - NON_GENIC)
        if rare_other and cons_set & LOF:
            reasons.append("other_lof")
        if genic and cv_path and rare_other:
            reasons.append("other_clinvar_plp")
    return reasons


def main() -> int:
    vcf, out_dir = sys.argv[1], Path(sys.argv[2])
    out_dir.mkdir(parents=True, exist_ok=True)
    fields = csq_fields(vcf)
    idx = {name: i for i, name in enumerate(fields)}
    panel = set((ROOT / "analysis/gene_panel/gene_panel_2026.genes.txt").read_text().split())
    panel |= {"GBA1", "FAS"}
    mane_genes = load_mane_genes()

    fmt = ("%ID\t%CHROM\t%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/NS\t%INFO/AC_Het\t%INFO/AC_Hom\t%INFO/CSQ\t%INFO/FV_CLINVAR\t"
           "%INFO/FV_GNOMAD\t%INFO/FV_REVEL\t%INFO/SpliceAI\t%INFO/FV_PHYLOP\t%INFO/FV_GNOMAD_GENE\t%INFO/FV_OMIM\n")
    proc = subprocess.Popen(["bcftools", "query", "-f", fmt, vcf], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)

    counts: Counter = Counter()
    header = ["id", "chrom", "pos", "ref", "alt", "cohort_ac", "cohort_ns", "cohort_het", "cohort_hom", "gene", "transcript",
              "consequence", "impact", "hgvsc", "hgvsp", "exon", "intron", "mane_select", "acmg", "acmg_criteria",
              "clinvar_sig", "clinvar_review", "gnomad_max_af", "gnomad_max_pop", "gnomad_ac", "gnomad_an", "revel",
              "spliceai_max", "phylop", "pli", "loeuf", "clingen", "in_panel", "reason", "tier", "tier_basis"]
    tmp = out_dir / "candidates.tsv.gz.tmp"
    with gzip.open(tmp, "wt") as out:
        out.write("\t".join(header) + "\n")
        for line in proc.stdout:
            f = line.rstrip("\n").split("\t")
            counts["annotated_sites"] += 1
            entries = csq_entries(f[9], len(fields))
            if not entries:
                counts["csq_unparsed"] += 1
                continue
            cv_sig, cv_review = clinvar_parts(f[10])
            cv_path = clinvar_class(cv_sig) in ("P", "LP")
            af, pop = max_af(f[11])
            ss = spliceai_max(f[13])

            def qualifies(e, af=af, ss=ss, cv_path=cv_path) -> bool:
                return bool(site_reasons(e[idx["SYMBOL"]] in panel, set(e[idx["Consequence"]].split("&")), af, ss, cv_path))

            # one entry per gene: the entry that makes the site a candidate (a panel gene first), else the panel gene's entry
            csq = choose_entry(entries, idx, panel, qualifies=qualifies, mane_genes=mane_genes)
            if csq is None:
                counts["no_mane_eligible_entry"] += 1  # only entries of alternative isoforms of genes that have a MANE Select transcript
                continue
            gene = csq[idx["SYMBOL"]]
            cons = csq[idx["Consequence"]].split("&")
            cons_set = set(cons)
            in_panel = gene in panel
            if in_panel:
                counts["panel_gene_sites"] += 1
            reasons = site_reasons(in_panel, cons_set, af, ss, cv_path)
            if not reasons:
                continue
            counts["candidates"] += 1
            for r in reasons:
                counts[f"reason:{r}"] += 1
            gn = first(f[11]).split("|")
            ac = gn[2] if len(gn) > 2 else ""
            an = gn[3] if len(gn) > 3 else ""
            pg = gene_entry(f[15], gene).split("|")  # constraint of the chosen gene, not of whichever gene comes first
            row = [f[0], f[1], f[2], f[3], f[4], f[5], f[6], f[7], f[8], gene, csq[idx["Feature"]], "&".join(cons),
                   csq[idx["IMPACT"]], csq[idx["HGVSc"]], csq[idx["HGVSp"]], csq[idx["EXON"]], csq[idx["INTRON"]],
                   csq[idx["MANE_SELECT"]], csq[idx["ACMG"]], csq[idx["ACMG_CRITERIA"]], cv_sig, cv_review,
                   "" if af is None else f"{af:.6g}", pop, ac, an, (first(f[12]).split("|") + [""])[1], f"{ss:.2f}",
                   (first(f[14]).split("|") + [""])[1], pg[1] if len(pg) > 1 else "", pg[2] if len(pg) > 2 else "",
                   gene_entry(f[16], gene).replace("\t", " "), "1" if in_panel else "0", ",".join(reasons),
                   *final_tier(csq[idx["ACMG"]], csq[idx["ACMG_CRITERIA"]], cv_sig, cv_review)]
            out.write("\t".join(row) + "\n")
    if proc.wait() != 0:
        tmp.unlink(missing_ok=True)
        raise SystemExit(f"bcftools query failed with exit code {proc.returncode}")
    tmp.replace(out_dir / "candidates.tsv.gz")  # renamed only when the whole annotated file was read
    (out_dir / "annotated_summary.json").write_text(json.dumps(dict(counts), indent=2))
    print(json.dumps(dict(counts), indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
