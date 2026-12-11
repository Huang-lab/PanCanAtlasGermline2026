"""Shared loaders for the analysis scripts.

Carrier definition used throughout (analysis/PLAN.md):
  a case is a carrier of gene G when it has at least one QC-pass allele of final tier P/LP in G, at a biallelic site or at a
  multi-allelic site whose alleles all share the tier ("multiallelic_consistent").
Controlled-access carrier tables live under data/controlled_derived and never leave the machine.
"""
from __future__ import annotations

import json
import os
import re
from pathlib import Path
from urllib.parse import unquote

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES = ROOT / "analysis/tables"
RESULTS = ROOT / "results"
CARRIERS_FINAL = ROOT / "data/controlled_derived/stage5/carriers_classified.tsv.gz"

# HGNC symbols that the 2018 gene list still uses and the symbol they have now (TNFRSF6 is FAS, GBA is GBA1)
PANEL_RENAMES = {"GBA": "GBA1", "TNFRSF6": "FAS"}

# Ancestry group of a case to the gnomAD v4.1 group used as its control
GNOMAD_GROUP = {"EUR": "nfe", "AFR": "afr", "EAS": "eas", "SAS": "sas", "AMR": "amr", "admixed": "all", "unknown": "all"}
# Strata for the within-TCGA exact tests
STRATUM = {"EUR": "EUR", "AFR": "AFR", "EAS": "EAS", "SAS": "other", "AMR": "other", "admixed": "other", "unknown": "other"}


# Primary gene set. "v2" (default) is the rule-based set of analysis/primary_gene_set.py with its allele rule; "v1" reproduces the
# first analysis (2018 gene labels and inheritance, no allele rule) and is kept as a sensitivity analysis.
PRIMARY_SET = os.environ.get("PCA_PRIMARY_SET", "v2")
PRIMARY_V2 = ROOT / "analysis/gene_panel/primary_set_v2.tsv"
# Genes that predispose through gain of function (activating or toxic missense alleles): a predicted loss-of-function allele is not
# a predisposition allele. Kinases and CDK4 (activating missense); PRSS1 (trypsinogen gain of function in hereditary pancreatitis);
# RHBDF2 (tylosis); SAMD9 and SAMD9L (gain-of-function missense); ELANE (misfolding, not haploinsufficiency).
ACTIVATING = frozenset({"ALK", "CDK4", "EGFR", "KIT", "MET", "PDGFRA", "RET", "PRSS1", "RHBDF2", "SAMD9", "SAMD9L", "ELANE"})
# Genes whose dominant cancer predisposition is caused only by structural variants that this short-variant call set does not hold:
# EPCAM (3' deletions silencing MSH2; small EPCAM variants cause recessive congenital tufting enteropathy) and GREM1 (upstream 40-kb
# regulatory duplication causing hereditary mixed polyposis; small coding variants do not cause HMPS).
STRUCTURAL_ONLY = frozenset({"EPCAM", "GREM1"})
# Domain-restricted missense/in-frame predisposition genes:
# - POLE / POLD1: exonuclease domain only (Mur et al., Genet Med 2020: POLE 268-471, POLD1 304-533).
# - EGFR: germline lung-cancer predisposition is restricted to activating tyrosine kinase domain alleles (residues 712-979,
#   e.g. T790M, V843I, R776H); extracellular missense LoF alleles (e.g. p.G428D) cause recessive neonatal inflammatory skin/bowel disease.
EXO_DOMAIN = {"POLE": (268, 471), "POLD1": (304, 533)}
DOMAIN_RESTRICTED = {**EXO_DOMAIN, "EGFR": (712, 979)}
LOF_PATTERN = "frameshift_variant|stop_gained|splice_donor_variant|splice_acceptor_variant|start_lost|transcript_ablation"  # whole terms: splice_donor_region_variant is not loss of function
OFF_MECHANISM_TIER = "P/LP_offmech"  # P/LP by the tier rule, but not through the mechanism by which the gene predisposes


AMINO = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L",
         "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Sec": "U", "Ter": "*"}


def one_letter(hgvsp) -> str:
    """HGVSp with one-letter amino acids, for example p.Gln1756ProfsTer74 -> p.Q1756Pfs*74 and p.Tyr28%3D -> p.Y28=; p.? when none is annotated.

    A transcript prefix (ENSP00000497931.2:) is dropped.
    """
    if not isinstance(hgvsp, str) or not hgvsp.strip():
        return "p.?"
    s = unquote(hgvsp.split(":", 1)[-1])
    return re.sub("|".join(AMINO), lambda m: AMINO[m.group(0)], s)


def short_hgvs(s) -> str:
    """Drop a transcript/protein prefix (e.g. ENST...:c.123A>G -> c.123A>G)."""
    if not isinstance(s, str) or not s.strip():
        return ""
    return unquote(s.split(":", 1)[1] if ":" in s else s)


def strip_prefix(s: pd.Series) -> pd.Series:
    """The variant notation after its last colon, for example NM_007294.4:c.5266dup -> c.5266dup (a series of HGVS strings)."""
    return s.astype(str).str.split(":").str[-1]


def residual_z(samples: pd.DataFrame, series: pd.Series) -> pd.Series:
    """Within-cancer z-score of a per-case measurement, after removing its linear dependence on ABSOLUTE tumor purity."""
    z = series.groupby(samples["cancer"]).transform(
        lambda s: (s - s.mean()) / (s.std(ddof=0) if s.std(ddof=0) > 0 else np.nan)
    )
    ok = z.notna() & samples["abs_purity"].notna()
    out = pd.Series(np.nan, index=samples.index)
    for _, idx in samples[ok].groupby("cancer").groups.items():
        x, y = samples.loc[idx, "abs_purity"].to_numpy(float), z.loc[idx].to_numpy(float)
        if len(idx) < 10 or np.std(x) == 0:
            out.loc[idx] = y - y.mean()
            continue
        b = np.polyfit(x, y, 1)
        out.loc[idx] = y - np.polyval(b, x)
    return out


NMD_RULES_PATH = ROOT / "analysis/gene_panel/mane_cds_nmd_rules.tsv"


def load_nmd_rules(path: Path | None = None) -> pd.DataFrame:
    """CDS exon counts and canonical 3' NMD-escape boundaries for panel MANE transcripts."""
    p = path or NMD_RULES_PATH
    return pd.read_csv(p, sep="\t").set_index("transcript")


def classify_nmd_ptc(transcript, consequence, hgvsp, hgvsc, nmd_rules: pd.DataFrame, start_proximal_bp: int = 150) -> str:
    """Classify a truncating variant (stop_gained / frameshift_variant) by canonical NMD rules.

    Uses the premature termination codon (PTC) CDS coordinate rather than the mutation site for frameshifts
    (e.g. BRCA1 c.5266dup p.Q1756Pfs*74 terminates at codon 1829 in the final exon -> terminal_50nt_escape).
    Returns one of: single_exon_escape, start_proximal_escape, terminal_50nt_escape, canonical_NMD,
    canonical_splice_or_start, non_truncating, or unknown.
    """
    cons = "" if pd.isna(consequence) else str(consequence)
    if not re.search(LOF_PATTERN, cons):
        return "non_truncating"
    if not re.search("stop_gained|frameshift_variant", cons):
        return "canonical_splice_or_start"
    tx = "" if pd.isna(transcript) else str(transcript).split(".", 1)[0]
    if tx not in nmd_rules.index:
        return "unknown"
    info = nmd_rules.loc[tx]
    n_ex = int(info["n_mrna_exons"])
    if n_ex == 1 or int(info["last_junction_bp"]) == 0:
        return "single_exon_escape"
    hp = one_letter(hgvsp)
    m_fs = re.search(r"p\.[A-Z](\d+)[A-Z]fs\*(\d+)", hp)
    m_stop = re.search(r"p\.[A-Z](\d+)\*", hp)
    m_delins = re.search(r"p\.[A-Z](\d+)(?:_[A-Z]\d+)?(?:del)?ins([A-Z]*)\*", hp)
    if m_fs:
        ptc_bp = (int(m_fs.group(1)) + int(m_fs.group(2)) - 1) * 3
    elif m_stop:
        ptc_bp = int(m_stop.group(1)) * 3
    elif m_delins:
        ptc_bp = (int(m_delins.group(1)) + len(m_delins.group(2))) * 3
    else:
        m_c = re.search(r"c\.(\d+)", short_hgvs(hgvsc))
        if not m_c:
            return "unknown"
        ptc_bp = int(m_c.group(1))
    if ptc_bp <= start_proximal_bp:
        return "start_proximal_escape"
    if ptc_bp >= int(info["nmd_3p_cutoff_bp"]):
        return "terminal_50nt_escape"
    return "canonical_NMD"


PRIMARY_TUMOR_NORMAL = 1  # TCGA sample-type code 01: the "normal" aliquot of 9 cases is a primary tumor, so its calls are not germline


def load_samples() -> pd.DataFrame:
    """One row per analysed case. The cases whose "normal" is a primary tumor are excluded here and in load_carriers."""
    s = pd.read_csv(TABLES / "sample_table.tsv", sep="\t", low_memory=False)
    s = s[pd.to_numeric(s["normal_sample_type"], errors="coerce") != PRIMARY_TUMOR_NORMAL].copy()
    s["gnomad_group"] = s["ancestry"].map(GNOMAD_GROUP).fillna("all")
    s["stratum"] = s["ancestry"].map(STRATUM).fillna("other")
    # Sequencing centre (last field of the normal aliquot barcode): 08 Broad, 09 WashU, 10 Baylor. Cancer type is almost completely
    # confounded with centre, so the within-TCGA tests stratify by centre as well as ancestry.
    s["center"] = s["normal_barcode"].str.split("-").str[-1]
    s["center_group"] = s["center"].where(s["center"].isin(["08", "09", "10"]), "other")
    s["stratum2"] = s["center_group"] + "|" + s["stratum"]
    return s


def load_panel(version: str | None = None) -> pd.DataFrame:
    """Gene panel with the primary dominant set in the column `primary`.

    In every version `(moi_class == "AD") & established` selects the primary set, which is how the analyses select it.
    """
    version = version or PRIMARY_SET
    p = pd.read_csv(ROOT / "analysis/gene_panel/gene_panel_2026.tsv", sep="\t")
    p["gene"] = p["gene"].replace(PANEL_RENAMES)
    # a renamed symbol can duplicate a gene (TNFRSF6 and FAS): merge the rows, keeping every source flag and non-null metadata
    flags = ["in_2018_panel", "in_clingen_cancer", "in_acmg_sf", "in_extra"]
    p = p.sort_values("n_sources", ascending=False, kind="mergesort")
    merged = p.groupby("gene", sort=False).first()
    merged[flags] = p.groupby("gene")[flags].max()
    merged["n_sources"] = merged[flags].sum(axis=1)
    p = merged.reset_index().sort_values("gene").reset_index(drop=True)
    # Established cancer-predisposition genes: ClinGen cancer expert panels, ACMG secondary findings, the curated additions, or a
    # tumor suppressor or oncogene of the 2018 table. The rest of the 2018 list (for example GJB2, COL7A1) are not cancer genes.
    p["established"] = (p["in_clingen_cancer"] | p["in_acmg_sf"] | p["in_extra"] |
                        p["class_2018"].isin(["TSG", "Oncogene", "Tumor Suppressor Gene"]))
    p["primary"] = p["established"] & (p["moi_class"] == "AD")
    if version == "v1":
        return p
    # Version 2 (analysis/primary_gene_set.py): inheritance and mechanism follow ClinGen, and a dominant-class gene counts as
    # established only when it is in the rule-based primary set. Recessive and X-linked genes keep their flag.
    v2 = pd.read_csv(PRIMARY_V2, sep="\t").set_index("gene")
    missing = sorted(set(p["gene"]) - set(v2.index))
    if missing:
        raise ValueError(f"{PRIMARY_V2.name} lacks panel genes {missing}; rerun analysis/primary_gene_set.py")
    p["moi_class"] = p["gene"].map(v2["moi_class_v2"])
    p["mechanism"] = p["gene"].map(v2["mechanism_v2"])
    p["primary"] = p["gene"].map(v2["primary_v2"]).astype(bool)
    p["established"] = np.where(p["moi_class"] == "AD", p["primary"], p["established"])
    return p


def off_mechanism(gene: pd.Series, consequence: pd.Series, hgvsp: pd.Series | None = None) -> pd.Series:
    """True for alleles that cannot act through the mechanism by which their gene predisposes to cancer.

    Gain-of-function genes: predicted loss-of-function alleles. POLE, POLD1 and EGFR: everything except missense or in-frame alleles
    inside the predisposition domain (exonuclease domain for POLE/POLD1; tyrosine kinase domain for EGFR). EPCAM and GREM1: every
    small variant (structural deletion/duplication only). The same function is applied to the TCGA carriers and to the gnomAD controls.
    """
    gene = gene.astype(object).where(gene.notna(), "").astype(str)
    cons = consequence.astype(object).where(consequence.notna(), "").astype(str)
    lof = cons.str.contains(LOF_PATTERN)
    out = (gene.isin(ACTIVATING) & lof) | gene.isin(STRUCTURAL_ONLY)
    if hgvsp is None:
        pos = pd.Series(np.nan, index=gene.index)
    else:
        text = hgvsp.astype(object).where(hgvsp.notna(), "").astype(str)
        pos = pd.to_numeric(text.str.extract(r"p\.[A-Za-z]{3}(\d+)", expand=False), errors="coerce")
    protein_altering_in_frame = cons.str.contains("missense|inframe") & ~lof
    for g, (lo, hi) in DOMAIN_RESTRICTED.items():
        out |= (gene == g) & ~(protein_altering_in_frame & pos.between(lo, hi))
    return out


# Consequences that say nothing about the gene's own product. A variant whose only consequence is upstream or downstream of a
# gene is labelled with the neighbouring gene (for example NTHL1 variants appear as upstream_gene_variant of TSC2) and is dropped.
NON_GENIC = {"upstream_gene_variant", "downstream_gene_variant", "intergenic_variant", "regulatory_region_variant"}


def is_genic(consequence: pd.Series) -> pd.Series:
    return consequence.fillna("").map(lambda s: bool(set(s.split("&")) - NON_GENIC) if s else False)


def load_carriers(path: Path | None = None) -> pd.DataFrame:
    """Carrier rows ready for analysis: one row per allele and case, biallelic or allele-consistent sites, a genic consequence, and no 'normal' that is a primary tumor."""
    if path is None:
        # no fallback to any other table: pass the path to read a different one on purpose
        if not CARRIERS_FINAL.exists():
            raise FileNotFoundError(f"{CARRIERS_FINAL} does not exist; run scripts/run_stage3_to_5.sh")
        path = CARRIERS_FINAL
    df = pd.read_csv(path, sep="\t", low_memory=False, dtype={"chrom37": str})
    # provenance relative to the project, so that result files do not carry the path of the machine that made them
    df.attrs["source"] = str(Path(path).resolve().relative_to(ROOT)) if Path(path).resolve().is_relative_to(ROOT) else Path(path).name
    if "consequence" in df.columns:
        df = df[is_genic(df["consequence"])]
    if "normal_type" in df.columns:
        # read_csv turns the sample-type code "01" into the integer 1, so compare numerically
        df = df[pd.to_numeric(df["normal_type"], errors="coerce") != PRIMARY_TUMOR_NORMAL]
    # The source VCF is a union of callers, so one allele can appear in two records and give two rows for the same carrier;
    # keep one row per allele and case, preferring the row that passes QC and has the most alternate reads.
    df = (df.sort_values(["qc_pass", "alt_reads"], ascending=[False, False], kind="mergesort")
            .drop_duplicates(["id", "patient"]).sort_index())
    if "chrom37" not in df.columns:
        parts = df["id"].str.split(":", expand=True)
        df["chrom37"], df["pos37"] = parts[1], parts[2].astype("int64")
    df = df[df["allele_status"].isin(["biallelic", "multiallelic_consistent"])]
    if PRIMARY_SET != "v1" and {"gene", "tier", "consequence"} <= set(df.columns):
        # Allele rule of the primary set: an allele that is P/LP by the tier rule but cannot act through the gene's predisposition
        # mechanism gets its own tier, so no analysis counts it as P/LP or as a VUS.
        df = df.copy()
        off = (df["tier"] == "P/LP") & off_mechanism(df["gene"], df["consequence"], df["hgvsp"] if "hgvsp" in df.columns else None)
        df.loc[off, "tier"] = OFF_MECHANISM_TIER
    return df


RARE_AF = 0.005  # same ceiling as the gnomAD control side (gnomad_aaf), so cases and controls are counted alike
MIN_PUBLIC_COUNT = 3  # an exact count of the cases that carry one allele or share one variant is released from this size; 1 and 2 are binned


def load_variant_evidence(tag: str = "main") -> pd.DataFrame:
    """The per-variant tumor evidence of A10 with exact carrier counts. It lives in analysis/tables and is never released: the copy in
    results/ has blanked counts and flags, and a script that fell back to it would give other numbers without saying so."""
    path = TABLES / f"A10_variant_evidence_{tag}.tsv"
    if not path.exists():
        raise FileNotFoundError(f"{path} is missing: run analysis/A10_vus_nomination.py --tag {tag} first")
    return pd.read_csv(path, sep="\t")


def json_safe(x):
    """A copy of x that strict JSON can hold: numpy numbers become Python numbers, NaN and infinite numbers become None."""
    if isinstance(x, dict):
        return {k if isinstance(k, (str, int)) else str(k): json_safe(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [json_safe(v) for v in x]
    if isinstance(x, np.ndarray):
        return [json_safe(v) for v in x.tolist()]
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return float(x) if np.isfinite(x) else None
    return x


def write_json(path: Path, obj, indent: int = 2) -> None:
    """Write obj as strict JSON. A number that is undefined or infinite (a p value of an empty test, an odds ratio with a zero cell)
    is written as null, because NaN and Infinity are not JSON and JavaScript, jq and R refuse a file that holds them."""
    Path(path).write_text(json.dumps(json_safe(obj), indent=indent, allow_nan=False))


def public_count(n: int) -> int | str:
    """A count of carriers as released: exact for 0 and from MIN_PUBLIC_COUNT, the bin "1-2" for the counts in between."""
    return int(n) if n == 0 or n >= MIN_PUBLIC_COUNT else "1-2"


def carrier_matrix(carriers: pd.DataFrame, genes: list[str], qc: str = "qc_pass") -> pd.DataFrame:
    """Patients (rows) by genes (columns), True when the case carries a qualifying rare P/LP allele."""
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    c = carriers[(carriers["tier"] == "P/LP") & carriers[qc].astype(bool) & carriers["gene"].isin(genes) & rare]
    m = pd.crosstab(c["patient"], c["gene"]).clip(upper=1).astype(bool)
    return m.reindex(columns=genes, fill_value=False)


def gnomad_plp_alleles(group_track: str = "any", rare_af: float = RARE_AF) -> pd.DataFrame:
    """The gnomAD v4.1 P/LP alleles that count as controls: genic, the allele rule applied, max-population AF <= rare_af, and the evidence track.

    One row per allele with the counts of every gnomAD group (AC, AN, AC_<group>, AN_<group>). The expectation of the headline and the
    per-allele expectation of A18 both start from this table, so that the control side is defined in one place.
    """
    v = pd.read_csv(TABLES / "gnomad_panel_variants.tsv.gz", sep="\t", low_memory=False)
    v = v[(v["tier"] == "P/LP") & is_genic(v["consequence"])].copy()
    if PRIMARY_SET != "v1":  # the same allele rule as for the cases
        v = v[~off_mechanism(v["gene"], v["consequence"], v["hgvsp"])].copy()
    groups = [c[3:] for c in v.columns if c.startswith("AC_")] + ["all"]
    pops = [g for g in groups if g not in ("all", "remaining", "non_ukb_nfe")]
    af = pd.concat([(v[f"AC_{g}"] / v[f"AN_{g}"]).rename(g) for g in pops], axis=1)
    v = v[(af.max(axis=1) <= rare_af) | af.max(axis=1).isna()]
    if group_track == "engine":
        v = v[v["tier_basis"].isin(["engine", "engine_clinvar_1star", "engine_clinvar_0star", "clinvar+engine"])]
    elif group_track == "clinvar":
        v = v[v["tier_basis"].isin(["clinvar", "clinvar+engine"])]
    return v


def gnomad_aaf(group_track: str = "any", rare_af: float = RARE_AF, alleles: pd.DataFrame | None = None) -> pd.DataFrame:
    """Gene-by-group probability that a gnomAD v4.1 individual carries a P/LP allele (rare variants, max-population AF <= rare_af).

    `alleles` is the table of gnomad_plp_alleles for the same arguments, when the caller holds it already.
    """
    v = gnomad_plp_alleles(group_track, rare_af) if alleles is None else alleles
    groups = [c[3:] for c in v.columns if c.startswith("AC_")] + ["all"]
    rows = {}
    for g in groups:
        ac_col, an_col = ("AC", "AN") if g == "all" else (f"AC_{g}", f"AN_{g}")
        sub = v[["gene", ac_col, an_col]].dropna()
        sub = sub[sub[an_col] > 0]
        rows[g] = (sub[ac_col] / sub[an_col]).groupby(sub["gene"]).sum()
    q = pd.DataFrame(rows).fillna(0.0)
    # q is an allele frequency (sum of AC/AN); the probability that a person carries an allele is 1 - (1 - q)^2, about 2q
    return 1.0 - (1.0 - q.clip(upper=1.0)) ** 2
