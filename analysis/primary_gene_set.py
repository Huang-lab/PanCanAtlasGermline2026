#!/usr/bin/env python3
"""Primary gene set, version 2: dominant cancer-predisposition genes defined by rule, with an allele rule per gene.

The first analysis took a gene as "established dominant" when the 2018 table called it a tumor suppressor or an oncogene, or
when any of the newer sources listed it, and read its inheritance from the 2018 table first. That let in genes that are not
dominant predisposition genes (FANCM and COL7A1, recessive by ClinGen; MPL and TSHR, in which the pathogenic alleles found are
carrier alleles of recessive non-cancer disease) and counted loss-of-function alleles in genes that predispose through
activating or domain-specific missense alleles (ALK, POLE). Version 2 replaces that by three rules, all applied in the same way
to the TCGA cases and to the gnomAD controls:

  Gene rule.   A gene is in the primary set when
               (a) a ClinGen cancer gene curation expert panel classifies a gene-disease relationship as Definitive, Strong or
                   Moderate with autosomal dominant or semidominant inheritance, or
               (b) it is a cancer gene of the ACMG secondary-findings list that is returned for heterozygotes (not MUTYH), or
               (c) it is one of the documented exceptions below: a tumor-predisposition syndrome that ClinGen classifies as
                   Definitive and dominant under a panel other than the four cancer panels.
               X- and Y-linked genes are never in the set.
  Inheritance. A gene of the first analysis' dominant class whose only Definitive, Strong or Moderate cancer-panel curation is
               recessive joins the recessive class (the negative control).
  Allele rule. In genes that predispose through gain of function (activating or toxic missense alleles, or a regulatory duplication),
               predicted loss-of-function alleles do not count. No small EPCAM variant counts (Lynch syndrome through EPCAM needs a
               3' deletion).
               In POLE and POLD1 only missense or in-frame alleles inside the exonuclease domain count (Mur et al., Genet Med 2020:
               POLE residues 268 to 471, POLD1 residues 304 to 533; loss-of-function and outside-domain alleles are not pathogenic
               for the polymerase proofreading syndrome).

Output: analysis/gene_panel/primary_set_v2.tsv, one row per panel gene with the evidence and the reason for every change.
Edit EXCEPTIONS, ACTIVATING or EXO_DOMAIN in analysis/common.py and here, rerun this script and analysis/run_all.sh to change the set.

Usage: python3 -I analysis/primary_gene_set.py
"""
from __future__ import annotations

import io
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
from common import ACTIVATING, DOMAIN_RESTRICTED, STRUCTURAL_ONLY, load_panel  # noqa: E402

CLINGEN = ROOT / "data/public/reference/clingen/clingen_gene_validity_2026-11-26.csv"
OUT = ROOT / "analysis/gene_panel/primary_set_v2.tsv"

CANCER_GCEPS = (
    "Hereditary Cancer Gene Curation Expert Panel",
    "Breast/Ovarian Cancer Gene Curation Expert Panel",
    "Colon Cancer Gene Curation Expert Panel",
    "Childhood, Adolescent and Young Adult Cancer Predisposition Gene Curation Expert Panel",
)
STRONG = ("Definitive", "Strong", "Moderate")
ACMG_NOT_HETEROZYGOUS = {"MUTYH"}
# Tumor-predisposition syndromes curated as Definitive and dominant by a ClinGen panel other than the four cancer panels.
# The script checks each against the ClinGen export and stops if the curation is not there.
EXCEPTIONS = {
    "NF1": "neurofibromatosis type 1",
    "ETV6": "thrombocytopenia 5",  # thrombocytopenia with predisposition to hematologic malignancy
}


def read_clingen() -> pd.DataFrame:
    lines = CLINGEN.read_text(encoding="utf8").splitlines()
    header = next(i for i, ln in enumerate(lines) if ln.startswith('"GENE SYMBOL"'))
    df = pd.read_csv(io.StringIO("\n".join(lines[header:])), dtype=str)
    return df[~df["GENE SYMBOL"].str.startswith("+")]


def describe(rows: pd.DataFrame) -> str:
    short = rows["GCEP"].str.replace(" Gene Curation Expert Panel", "", regex=False)
    return "; ".join(f"{d} ({c}, {m}, {g})" for d, c, m, g in zip(rows["DISEASE LABEL"], rows["CLASSIFICATION"], rows["MOI"], short))


def main() -> int:
    panel = load_panel("v1")
    cg = read_clingen()
    cg = cg[cg["GENE SYMBOL"].isin(panel["gene"]) & cg["CLASSIFICATION"].isin(STRONG)]
    cancer = cg[cg["GCEP"].isin(CANCER_GCEPS)]
    dom = cancer[cancer["MOI"].isin(["AD", "SD"])]
    rec = cancer[cancer["MOI"] == "AR"]
    for gene, disease in EXCEPTIONS.items():
        hit = cg[(cg["GENE SYMBOL"] == gene) & (cg["DISEASE LABEL"] == disease) & (cg["CLASSIFICATION"] == "Definitive") & (cg["MOI"] == "AD")]
        if hit.empty:
            raise SystemExit(f"exception {gene}: no Definitive dominant ClinGen curation for '{disease}' in {CLINGEN.name}")
    rows = []
    for r in panel.itertuples():
        g = r.gene
        d, a = dom[dom["GENE SYMBOL"] == g], rec[rec["GENE SYMBOL"] == g]
        acmg = bool(r.in_acmg_sf) and g not in ACMG_NOT_HETEROZYGOUS
        exc = g in EXCEPTIONS
        sex_linked = r.moi_class in ("XL", "Y")
        primary = (len(d) > 0 or acmg or exc) and not sex_linked
        basis = [b for b, on in (("ClinGen cancer panel, dominant", len(d) > 0), ("ACMG secondary findings", acmg),
                                 ("exception: ClinGen Definitive dominant under another panel", exc)) if on]
        any_cg = cg[cg["GENE SYMBOL"] == g]
        if primary:
            moi = "AD"
        elif r.moi_class == "AD" and len(a) > 0:
            moi = "AR"
        elif r.moi_class == "AR" and len(a) == 0 and len(any_cg) > 0 and set(any_cg["MOI"]) == {"AD"}:
            # Non-cancer-panel gene mislabelled AR in 2018 whose only ClinGen Definitive/Strong/Moderate curation is AD (e.g. HNF1A MODY3)
            moi = "AD"
        else:
            moi = r.moi_class
        if g in STRUCTURAL_ONLY:
            mech = "GoF" if g == "GREM1" else "LoF"
            rule = ("no small variant counts (predisposition through upstream regulatory duplication only, which this call set does not hold)"
                    if g == "GREM1" else
                    "no small variant counts (predisposition through 3' deletions only, which this call set does not hold)")
        elif g in DOMAIN_RESTRICTED:
            lo, hi = DOMAIN_RESTRICTED[g]
            dom_name = "tyrosine kinase domain" if g == "EGFR" else "exonuclease domain"
            mech, rule = "GoF", f"missense or in-frame inside the {dom_name} only (residues {lo} to {hi})"
        elif g in ACTIVATING:
            mech, rule = "GoF", "missense or in-frame only (gain-of-function mechanism); predicted loss of function does not count"
        elif primary:
            mech, rule = "LoF", "any pathogenic or likely pathogenic allele"
        else:
            mech, rule = r.mechanism, ""
        if primary and not r.primary:
            change, reason = "added", "ClinGen cancer panel classifies a dominant or semidominant relationship; the first analysis read it as recessive"
        elif r.primary and not primary:
            change = "removed"
            if len(a) > 0:
                reason = "the only Definitive, Strong or Moderate ClinGen cancer-panel curation is recessive; moved to the recessive class"
            elif r.in_extra:
                reason = "curated addition without a Definitive, Strong or Moderate dominant ClinGen cancer-panel curation"
            else:
                reason = "in the first set through its 2018 tumor suppressor or oncogene label only; no dominant ClinGen cancer-panel curation"
        elif primary and (mech != r.mechanism):
            change, reason = "mechanism", "mechanism label corrected: " + ("gain of function or domain-specific missense" if mech == "GoF" else "loss of function, not gain of function")
        elif primary and g in STRUCTURAL_ONLY:
            change, reason = "allele rule", "small variants do not cause the dominant syndrome"
        elif moi != r.moi_class:
            change, reason = "inheritance", "reclassified from recessive to dominant non-primary per ClinGen non-cancer curation"
        else:
            change, reason = "", ""
        rows.append({"gene": g, "primary_v1": bool(r.primary), "primary_v2": bool(primary), "moi_class_v1": r.moi_class, "moi_class_v2": moi,
                     "mechanism_v1": r.mechanism, "mechanism_v2": mech, "allele_rule": rule, "basis_v2": "; ".join(basis),
                     "clingen_cancer_dominant": describe(d), "clingen_cancer_recessive": describe(a),
                     "clingen_other_panels": describe(any_cg[~any_cg["GCEP"].isin(CANCER_GCEPS)]),
                     "in_2018_panel": bool(r.in_2018_panel), "class_2018": r.class_2018, "in_acmg_sf": bool(r.in_acmg_sf),
                     "in_curated_additions": bool(r.in_extra), "change": change, "reason": reason})
    out = pd.DataFrame(rows).sort_values("gene")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT, sep="\t", index=False)
    print(f"{len(out)} panel genes; primary set v1 {int(out.primary_v1.sum())}, v2 {int(out.primary_v2.sum())}")
    print("removed:", ", ".join(out[out.change == "removed"]["gene"]))
    print("added:", ", ".join(out[out.change == "added"]["gene"]))
    print("mechanism relabelled:", ", ".join(out[out.change == "mechanism"]["gene"]))
    print("recessive class v1", int((out.moi_class_v1 == "AR").sum()), "v2", int((out.moi_class_v2 == "AR").sum()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
