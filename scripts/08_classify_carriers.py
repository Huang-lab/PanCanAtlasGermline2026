#!/usr/bin/env python3
"""Stage 5: join carriers with the candidate annotation, apply read-level and site-level QC, and resolve multi-allelic sites.

Inputs : candidates.tsv.gz  (04_select_candidates.py)      annotation, ACMG call and final tier per candidate allele
         carriers.tsv.gz    (05_extract_carriers.py)       one row per carrier and allele
         stage1/sites/*.tsv                                 cohort sites, to tell which candidate sites are multi-allelic
Output : <out_dir>/carriers_classified.tsv.gz

Read-level QC (per carrier genotype)
  qc_reads    alt reads >= 5 and ref+alt reads >= 10
  qc_vaf      het: allele fraction in [0.30, 0.70], or (for ref+alt >= 10) allele fraction in (0.70, 0.80] with a two-sided
              binomial test against 0.5 having p >= 1e-4; hom: allele fraction >= 0.80. Below 0.30 is flagged "low_vaf".
  qc_pass     qc_reads and qc_vaf and not site_vaf_artifact (qc_pass_genotype omits the site criterion)
  qc_lenient  the 2018 criteria: alt reads >= 5 and allele fraction >= 0.20
Site-level QC (per allele, from deduplicated non-primary-tumor carriers)
  site_vaf_artifact  at least 5 carriers and a median het allele fraction outside [0.38, 0.62]
Long alleles
  Pindel calls whose REF or ALT string exceeds about 100 bp are structural events, not sequence variants, and are excluded.
Multi-allelic resolution
  The source VCF did not remap genotype indices at multi-allelic records (see project notes), so a carrier's allele is only
  trusted at such a site when every ALT allele of the site's multi-allelic record(s) shares the same tier, mechanism
  eligibility and rare-AF status; otherwise status is "ambiguous". Alleles that appear only in biallelic records at the same
  position are classified as "biallelic".

Usage: python3 -I scripts/08_classify_carriers.py CANDIDATES.tsv.gz CARRIERS.tsv.gz OUT_DIR
"""
from __future__ import annotations

import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
from common import RARE_AF, off_mechanism  # noqa: E402

SITES = ROOT / "data/controlled_derived/stage1/sites"


MAX_ID_LEN = 150  # IDs are 37:CHROM:POS:REF:ALT; this keeps sequence alleles up to roughly 100 bp (larger Pindel calls are structural events)


def read_filtered(path: Path, **kw) -> tuple[pd.DataFrame, int]:
    """Read a table in chunks, dropping rows whose allele ID is longer than MAX_ID_LEN, and return the number dropped."""
    parts, dropped = [], 0
    for chunk in pd.read_csv(path, sep="\t", chunksize=250_000, low_memory=False, **kw):
        keep = chunk["id"].str.len() <= MAX_ID_LEN
        dropped += int((~keep).sum())
        parts.append(chunk[keep])
    return pd.concat(parts, ignore_index=True), dropped


def multiallelic_sites(keys: set[str], sites_dir: Path | None = None) -> dict[tuple[str, str], set[str]]:
    """Map (site_key, alt) to the union of all ALT alleles co-occurring with `alt` in multi-allelic stage-1 records.

    Keying by (site_key, alt) prevents a separate biallelic record at the same (chrom, pos, ref) from colliding with a
    multi-allelic record, and unioning prevents a later multi-allelic record from overwriting an earlier one.
    """
    sdir = SITES if sites_dir is None else sites_dir
    out: dict[tuple[str, str], set[str]] = defaultdict(set)
    chroms = [str(i) for i in range(1, 23)] + ["X", "Y"]
    missing = [c for c in chroms if not (sdir / f"{c}.tsv").exists()]
    if missing:
        # a missing file would make every multi-allelic site of that chromosome look biallelic and let its carriers through
        raise SystemExit(f"stage-1 site files are missing for chromosomes {missing} in {sdir}; run scripts/01_extract_sites.sh")
    for chrom in chroms:
        path = sdir / f"{chrom}.tsv"
        with open(path) as fh:
            for line in fh:
                c, pos, ref, alt = line.split("\t", 4)[:4]
                if "," not in alt:
                    continue
                key = f"37:{c}:{pos}:{ref}"
                if key in keys:
                    alts = alt.split(",")
                    for a in alts:
                        out[(key, a)].update(alts)
    return dict(out)


def binom_two_sided(alt: np.ndarray, n: np.ndarray) -> np.ndarray:
    return np.array([stats.binomtest(int(a), int(m), 0.5).pvalue if m > 0 else 1.0 for a, m in zip(alt, n)])


def compute_het_vaf_ok(vaf: pd.Series, n_reads: pd.Series, p_bin: np.ndarray) -> pd.Series:
    """Monotonic heterozygous VAF filter: [0.30, 0.70], or (0.70, 0.80] when ref+alt >= 10 and binomial p >= 1e-4."""
    window = (vaf >= 0.30) & (vaf <= 0.70)
    rescue = (n_reads >= 10) & (vaf > 0.70) & (vaf <= 0.80) & pd.Series(p_bin >= 1e-4, index=vaf.index)
    return window | rescue


def classify_allele_status(vids: pd.Series, multi: dict[tuple[str, str], set[str]], cand: pd.DataFrame) -> pd.Series:
    """Classify each variant ID as biallelic, multiallelic_consistent, or ambiguous."""
    c = cand.copy()
    is_off = off_mechanism(c["gene"], c["consequence"], c["hgvsp"] if "hgvsp" in c.columns else None) if {"gene", "consequence"} <= set(c.columns) else pd.Series(False, index=c.index)
    is_rare = (c["gnomad_max_af"].isna() | (pd.to_numeric(c["gnomad_max_af"], errors="coerce") <= RARE_AF)) if "gnomad_max_af" in c.columns else pd.Series(True, index=c.index)
    sig_map = {vid: (str(t), bool(om), bool(ra)) for vid, t, om, ra in zip(c["id"], c["tier"], is_off, is_rare)}

    def status(vid: str) -> str:
        key, alt = vid.rsplit(":", 1)
        sibs = multi.get((key, alt))
        if not sibs:
            return "biallelic"
        sigs = {sig_map.get(f"{key}:{a}", ("other", False, False)) for a in sibs}
        return "multiallelic_consistent" if len(sigs) == 1 else "ambiguous"

    return vids.map(status)


def main() -> int:
    cand_path, carr_path, out_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    out_dir.mkdir(parents=True, exist_ok=True)
    cand, dropped_c = read_filtered(cand_path, dtype={"chrom": str})
    carr, dropped_r = read_filtered(carr_path, dtype={"vaf": float})
    # Deduplicate candidate rows from union-VCF duplicate records so merging does not multiply carrier rows
    n_cand_raw = len(cand)
    cand = cand.sort_values("cohort_ac", ascending=False, kind="mergesort").drop_duplicates("id").reset_index(drop=True)
    print(f"{len(cand)} unique candidate alleles ({n_cand_raw - len(cand)} duplicates removed), {len(carr)} carrier rows; "
          f"dropped {dropped_c} long-allele candidates and {dropped_r} carrier rows")
    dropped_tmp = out_dir / "dropped_long_alleles.json.tmp"
    dropped_tmp.write_text(f'{{"candidates": {dropped_c}, "carrier_rows": {dropped_r}, "max_id_len": {MAX_ID_LEN}}}\n')
    dropped_tmp.replace(out_dir / "dropped_long_alleles.json")

    cand["site_key"] = cand["id"].str.rsplit(":", n=1).str[0]
    carr["site_key"] = carr["id"].str.rsplit(":", n=1).str[0]
    multi = multiallelic_sites(set(carr["site_key"]))
    carr["allele_status"] = classify_allele_status(carr["id"], multi, cand)

    n_reads = carr["ref_reads"] + carr["alt_reads"]
    carr["total_reads"] = n_reads
    het = carr["zygosity"].eq("het")
    multi_gt = carr["zygosity"].eq("multi")
    vaf = carr["vaf"]
    # Two-sided binomial test against 0.5 for every het genotype with usable depth (>= 10 reads); NaN elsewhere
    p_bin = np.full(len(carr), np.nan)
    sel = (het & (n_reads >= 10) & (carr["ref_reads"] >= 0) & (carr["alt_reads"] >= 0)).to_numpy()
    p_bin[sel] = binom_two_sided(carr.loc[sel, "alt_reads"].to_numpy(), n_reads[sel].to_numpy())
    carr["vaf_binom_p"] = p_bin
    carr["qc_reads"] = (carr["alt_reads"] >= 5) & (n_reads >= 10)
    het_ok = compute_het_vaf_ok(vaf, n_reads, p_bin)
    # a genotype with two different alternate alleles (1/2) has no single allele fraction to test; the read-count rule applies
    carr["qc_vaf"] = np.where(het, het_ok, np.where(multi_gt, True, vaf >= 0.80))
    carr["low_vaf"] = het & (vaf < 0.30)
    carr["qc_lenient"] = (carr["alt_reads"] >= 5) & (vaf >= 0.20)

    sample_type = carr["sample"].str.slice(13, 15)
    carr["normal_type"] = sample_type
    # Compute site-level VAF artifact on deduplicated (id, patient) non-primary-tumor carriers so duplicate caller rows
    # and the 9 primary-tumor "normals" (code 01) cannot contaminate the site median or carrier count.
    clean_het = carr[het & carr["qc_reads"] & (pd.to_numeric(sample_type, errors="coerce") != 1)]
    clean_het = clean_het.sort_values("alt_reads", ascending=False, kind="mergesort").drop_duplicates(["id", "patient"])
    site_med = clean_het.groupby("id")["vaf"].agg(["median", "size"])
    bad = site_med[(site_med["size"] >= 5) & ((site_med["median"] < 0.38) | (site_med["median"] > 0.62))].index
    carr["site_vaf_artifact"] = carr["id"].isin(bad)
    carr["qc_pass_genotype"] = carr["qc_reads"] & carr["qc_vaf"]
    # the primary criterion also removes alleles whose carriers collectively look like a mapping artifact
    carr["qc_pass"] = carr["qc_pass_genotype"] & ~carr["site_vaf_artifact"]

    keep = ["id", "gene", "transcript", "consequence", "impact", "hgvsc", "hgvsp", "acmg", "acmg_criteria", "clinvar_sig",
            "clinvar_review", "gnomad_max_af", "gnomad_ac", "gnomad_an", "revel", "spliceai_max", "pli", "loeuf", "in_panel",
            "tier", "tier_basis", "cohort_ac"]
    out = carr.merge(cand[keep], on="id", how="left")
    out_path = out_dir / "carriers_classified.tsv.gz"
    out_tmp = out_dir / "carriers_classified.tsv.gz.tmp"
    out.to_csv(out_tmp, sep="\t", index=False, compression="gzip")
    out_tmp.replace(out_path)
    plp = out[out["tier"] == "P/LP"]
    print(f"carrier rows: {len(out)}; P/LP rows: {len(plp)}; P/LP and QC-pass: {int(plp['qc_pass'].sum())}")
    print(plp["allele_status"].value_counts().to_string())
    print(f"wrote {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
