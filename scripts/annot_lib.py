"""Shared helpers for parsing fastVEP-annotated VCFs and for the final pathogenicity tier.

The tier definition is the one fixed in analysis/PLAN.md:
  P/LP     the ACMG engine calls the variant P or LP, or ClinVar holds a P/LP assertion with at least two review stars and
           no conflicting interpretation; a ClinVar B/LB assertion with at least two stars overrides an engine P/LP call
  VUS_PRI  an engine VUS with at least one pathogenic item of moderate or higher strength, or a one-star ClinVar P/LP assertion
  other    everything else
"""
from __future__ import annotations

import re
import subprocess
from pathlib import Path

LOF = {"frameshift_variant", "stop_gained", "splice_donor_variant", "splice_acceptor_variant", "start_lost",
       "transcript_ablation"}
PROTEIN_ALTERING = LOF | {"missense_variant", "inframe_insertion", "inframe_deletion", "stop_lost",
                          "protein_altering_variant", "splice_region_variant", "splice_donor_5th_base_variant",
                          "splice_donor_region_variant", "splice_polypyrimidine_tract_variant",
                          "incomplete_terminal_codon_variant", "start_retained_variant"}

# HGNC symbols that the 2018 gene list still uses and the symbol they have now: the Ensembl 115 annotation and fastVEP use the new ones.
# analysis/common.PANEL_RENAMES is the same map (analysis/ cannot be imported from scripts/; tests/test_scripts_consistency.py compares them).
PANEL_RENAMES = {"GBA": "GBA1", "TNFRSF6": "FAS"}

POP_ORDER = ["afr", "amr", "asj", "eas", "fin", "mid", "nfe", "oth", "remaining", "sas"]
# Populations used for the rare-variant maximum-AF ceiling (matching common.gnomad_plp_alleles symmetrically: exclude remaining/oth).
POP_MAX_EXCLUDE = frozenset({"remaining", "oth"})


def csq_fields(vcf: str) -> list[str]:
    header = subprocess.run(["bcftools", "view", "-h", vcf], capture_output=True, text=True, check=True).stdout
    line = next(ln for ln in header.splitlines() if ln.startswith("##INFO=<ID=CSQ"))
    return line.split("Format: ")[1].rstrip('">').split("|")


# Sequence Ontology order of severity (most severe first), as in Ensembl VEP.
CONSEQUENCE_ORDER = [
    "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant", "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
    "transcript_amplification", "feature_elongation", "feature_truncation", "inframe_insertion", "inframe_deletion", "missense_variant",
    "protein_altering_variant", "splice_donor_5th_base_variant", "splice_region_variant", "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant", "incomplete_terminal_codon_variant", "start_retained_variant", "stop_retained_variant",
    "synonymous_variant", "coding_sequence_variant", "mature_miRNA_variant", "5_prime_UTR_variant", "3_prime_UTR_variant",
    "non_coding_transcript_exon_variant", "intron_variant", "NMD_transcript_variant", "non_coding_transcript_variant",
    "coding_transcript_variant", "upstream_gene_variant", "downstream_gene_variant", "TFBS_ablation", "TFBS_amplification",
    "TF_binding_site_variant", "regulatory_region_ablation", "regulatory_region_amplification", "regulatory_region_variant",
    "intergenic_variant", "sequence_variant"]
_SEVERITY = {term: i for i, term in enumerate(CONSEQUENCE_ORDER)}


def severity(consequence: str) -> int:
    """Rank of the most severe term of a '&'-joined consequence (lower is more severe); unknown terms rank last."""
    return min((_SEVERITY.get(t, len(CONSEQUENCE_ORDER)) for t in consequence.split("&") if t), default=len(CONSEQUENCE_ORDER))


# Consequences that say nothing about the gene's own product: a variant that only lies upstream or downstream of a gene.
NON_GENIC = {"upstream_gene_variant", "downstream_gene_variant", "intergenic_variant", "regulatory_region_variant"}


def gene_entry(value: str, gene: str) -> str:
    """The entry of `gene` in a gene-level field (FV_GNOMAD_GENE, FV_OMIM: SYMBOL|...). With one consequence per gene these fields hold
    one comma-separated entry per gene, in alphabetical order and not in the order of the CSQ entries, so the first entry is not
    necessarily the gene of the chosen consequence."""
    for entry in first(value).split(","):
        if entry.split("|")[0] == gene:
            return entry
    return ""


def csq_entries(value: str, n_fields: int) -> list[list[str]]:
    """The CSQ entries of one record as lists of fields; entries that do not have the declared number of fields are dropped."""
    value = first(value)
    return [e for e in (x.split("|") for x in value.split(",") if x) if len(e) == n_fields]


def load_mane_genes() -> set[str]:
    """Symbols of the genes that have a MANE Select transcript (analysis/gene_panel/mane_select_genes.txt, scripts/00b_mane_select_genes.py)."""
    path = Path(__file__).resolve().parent.parent / "analysis/gene_panel/mane_select_genes.txt"
    return set(path.read_text().split())


def mane_eligible(entry: list[str], idx: dict[str, int], mane_genes: set[str]) -> bool:
    """An entry counts when it is on a MANE Select or MANE Plus Clinical transcript, or when its gene has no MANE Select transcript.
    The 2026 rule reads the consequence of a variant on the MANE Select transcript; with one entry per gene, the entry of an alternative
    isoform is reported when the MANE transcript does not overlap the variant (an exon that only that isoform has), and it must not count."""
    if entry[idx["MANE_SELECT"]] or entry[idx["MANE_PLUS_CLINICAL"]]:
        return True
    return entry[idx["SYMBOL"]] not in mane_genes


def choose_entry(entries: list[list[str]], idx: dict[str, int], panel: set[str], preferred_gene: str | None = None, qualifies=None,
                 mane_genes: set[str] | None = None):
    """Pick the entry that describes a variant for the gene set under study.

    fastVEP is run with --pick-allele-gene, so a variant gets one entry per gene. Keeping a single entry per variant (--pick) let a
    neighbouring gene's upstream, downstream or intronic entry hide a frameshift, stop or splice change in a panel gene.
    Order of preference: the entry of the preferred gene (for example the 2018 gene of a call); an entry that qualifies under
    `qualifies(entry)`; an entry of a panel gene; the most severe consequence; the original order. When `mane_genes` is given, entries that
    are not MANE-eligible (see mane_eligible) are dropped first. Returns None when no entry is left.
    """
    if mane_genes is not None:
        entries = [e for e in entries if mane_eligible(e, idx, mane_genes)]
    if not entries:
        return None

    def key(item):
        i, e = item
        gene = e[idx["SYMBOL"]]
        return (0 if (preferred_gene and gene == preferred_gene) else 1, 0 if (qualifies is None or qualifies(e)) else 1,
                0 if gene in panel else 1, severity(e[idx["Consequence"]]), i)

    return min(enumerate(entries), key=key)[1]


def first(value: str) -> str:
    return "" if value in (".", "") else value


def max_af(gnomad: str) -> tuple[float | None, str]:
    """FV_GNOMAD = ALLELE|ALL_AF|ALL_AC|ALL_AN|ALL_HC|AFR|AMR|ASJ|EAS|FIN|MID|NFE|OTH|REMAINING|SAS."""
    gnomad = first(gnomad)
    if not gnomad:
        return None, ""
    parts = gnomad.split("|")
    vals = {}
    for name, v in zip(POP_ORDER, parts[5:15]):
        if name in POP_MAX_EXCLUDE:
            continue
        try:
            vals[name] = float(v)
        except ValueError:
            pass
    if not vals:
        return None, ""
    top = max(vals, key=vals.get)
    return vals[top], top


def spliceai_max(spliceai: str) -> float:
    spliceai = first(spliceai)
    if not spliceai:
        return 0.0
    best = 0.0
    for entry in spliceai.split(","):
        parts = entry.split("|")
        for x in parts[2:6]:
            try:
                v = float(x)
                if v > best:
                    best = v
            except ValueError:
                pass
    return best


def clinvar_parts(clinvar: str) -> tuple[str, str]:
    """FV_CLINVAR = ALLELE|SIGNIFICANCE|REVIEW_STATUS|PHENOTYPES; returns (significance, review status)."""
    clinvar = first(clinvar)
    if not clinvar:
        return "", ""
    parts = clinvar.split("|")
    return (parts[1] if len(parts) > 1 else ""), (parts[2] if len(parts) > 2 else "")


# Terms that ClinVar adds to a significance string next to the germline classification; they do not change it.
_CLINVAR_MODIFIERS = {"risk_factor", "association", "affects", "other", "drug_response", "protective", "confers_sensitivity",
                      "association_not_found", "likely_risk_allele", "established_risk_allele", "uncertain_risk_allele"}


def clinvar_class(sig: str) -> str:
    """Collapse ClinVar's significance string to P, LP, VUS, LB, B, conflicting, or other.

    Strings such as "Pathogenic/Likely_pathogenic/Pathogenic%2C_low_penetrance" or "Pathogenic&risk_factor" are read as their
    pathogenicity terms: ", low penetrance" and the modifiers risk_factor, association, drug_response, other, affects and the like
    are dropped before the terms are tested.
    """
    # the 2026 release writes "%2C_low_penetrance"; the 2018 release separates modifiers with ",_" ("Pathogenic,_risk_factor")
    s = sig.lower().replace("%2c", ",").replace(",_low_penetrance", "").replace(",_", "&")
    if not s:
        return ""
    tokens = {tok for tok in re.split(r"[&|/,]", s) if tok}
    core = tokens - _CLINVAR_MODIFIERS
    if not core:
        return "other"
    if any(tok.startswith("conflicting") for tok in core):
        return "conflicting"
    if core <= {"pathogenic", "likely_pathogenic"}:
        return "P" if "pathogenic" in core else "LP"
    if core <= {"benign", "likely_benign"}:
        return "B" if "benign" in core else "LB"
    if any(tok.startswith("uncertain_significance") or tok.startswith("vus") for tok in core):
        return "VUS"
    return "other"


def review_stars(review: str) -> int:
    r = review.lower().replace("%2c", ",")
    if r in ("practice_guideline",):
        return 4
    if r == "reviewed_by_expert_panel":
        return 3
    if r == "criteria_provided,_multiple_submitters,_no_conflicts":
        return 2
    if r in ("criteria_provided,_single_submitter", "criteria_provided,_conflicting_classifications",
             "criteria_provided,_conflicting_interpretations"):
        return 1
    return 0


_DEFAULT_STRENGTH = {"PVS": "VeryStrong", "PS": "Strong", "PM": "Moderate", "PP": "Supporting"}


def has_moderate_or_stronger(criteria: str) -> bool:
    """True when a pathogenic criterion of moderate or higher strength fired (suffix overrides the code's default)."""
    for code in (c for c in criteria.split("&") if c):
        base, _, suffix = code.partition("_")
        if base.startswith("B"):
            continue
        strength = suffix.replace("_", "") or _DEFAULT_STRENGTH.get(base[:3] if base.startswith("PVS") else base[:2], "Supporting")
        if strength in ("VeryStrong", "Strong", "Moderate"):
            return True
    return False


def final_tier(acmg: str, acmg_criteria: str, cv_sig: str, cv_review: str) -> tuple[str, str]:
    """Return (tier, basis) with tier in P/LP, VUS_PRI, VUS, B/LB; basis names the evidence track."""
    cls = clinvar_class(cv_sig)
    stars = review_stars(cv_review)
    engine = acmg in ("P", "LP")
    if cls in ("B", "LB") and stars >= 2:
        return ("B/LB", "clinvar_benign")
    if cls in ("P", "LP") and stars >= 2:
        return ("P/LP", "clinvar+engine" if engine else "clinvar")
    if engine:
        if cls in ("P", "LP") and stars == 1:
            return ("P/LP", "engine_clinvar_1star")
        if cls in ("P", "LP") and stars == 0:
            return ("P/LP", "engine_clinvar_0star")
        return ("P/LP", "engine")
    if cls in ("P", "LP") and stars == 1:
        return ("VUS_PRI", "clinvar_1star")
    if acmg not in ("B", "LB") and has_moderate_or_stronger(acmg_criteria):
        return ("VUS_PRI", "engine_vus_strong_item")
    return ("VUS", "")
