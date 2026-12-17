#!/usr/bin/env python3
"""A18: the excess by variant. Recurrent P/LP alleles of the primary set, observed carriers against the gnomAD expectation.

A3 shows the excess by gene. This step shows it by allele (or by site for multiallelic_consistent records, where genotype allele
indices in the union VCF are not reliable and sibling P/LP alleles are therefore pooled at the site), for primary-set P/LP loci
reaching at least `--min-carriers` carriers:

  observed  = number of cases that carry the allele (or any P/LP sibling allele at a multiallelic_consistent site)
  expected  = sum over cases of 1 - (1 - q)^2, where q is the allele frequency (AC/AN) in the ancestry-matched gnomAD v4.1 exome
              group; for alleles absent from the PASS gnomAD table that carry gnomAD counts under a non-PASS filter (e.g. CHEK2
              c.1263del under AS_VQSR), the ancestry-matched counts are read from the panel gnomAD VCF and flagged `non_pass`
              rather than treated as absent
  p         = exact one-sided Poisson probability given the expectation (or CONTROL_FLOOR * n_cases when truly absent from gnomAD)
  fdr       = Benjamini-Hochberg q-value over the full pre-specified family of all gnomAD primary P/LP alleles plus observed novel
              primary P/LP alleles (not only the subset selected for recurring)

Choosing the alleles that recur selects alleles with high counts, so the null comparison (`null_alleles_recurrent`,
`null_carriers_at_recurrent`) sums the truncated Poisson expectation across all primary-set P/LP alleles in gnomAD.

Usage: python3 -I analysis/A18_variant_excess.py [--min-carriers 3]
Outputs: results/A18_variant_excess.tsv, results/A18_variant_excess.json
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
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
from common import (  # noqa: E402
    LOF_PATTERN, RARE_AF, RESULTS, ROOT, TABLES, gnomad_plp_alleles, load_carriers, load_panel, load_samples, one_letter, short_hgvs, write_json,
)
from stats_lib import CONTROL_FLOOR, bh_fdr  # noqa: E402

SITES38 = ROOT / "data/controlled_derived/stage2/sites_grch38.vcf.gz"
GN_VCF_DIR = ROOT / "data/public/reference/gnomad_v4.1_panel/vcf"
GN_GROUPS = ["afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas"]


def grch38_alleles(ids: list[str]) -> dict[str, str]:
    """Map GRCh37 allele ids (37:chrom:pos:ref:alt) to the gnomAD table ids (chrN:pos:ref:alt) with bcftools."""
    if not ids:
        return {}
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as fh:
        fh.write("\n".join(ids) + "\n")
        fh.flush()
        out = subprocess.run(["bcftools", "query", "-i", f"ID=@{fh.name}", "-f", "%ID\t%CHROM\t%POS\t%REF\t%ALT\n", str(SITES38)],
                             capture_output=True, text=True, check=True).stdout
    mapping = {}
    for line in out.splitlines():
        i, c, pos, ref, alt = line.split("\t")
        mapping[i] = f"{c if c.startswith('chr') else 'chr' + c}:{pos}:{ref}:{alt}"
    return mapping


def lookup_gnomad_raw(g38_id: str) -> pd.Series | None:
    """Query a single GRCh38 allele from the unfiltered gnomAD panel VCF (e.g. AS_VQSR sites omitted from PASS table)."""
    chrom, pos, ref, alt = g38_id.split(":")
    vcf = GN_VCF_DIR / f"gnomad.exomes.v4.1.panel.{chrom}.vcf.gz"
    if not vcf.exists():
        return None
    fields = ["AC", "AN"] + [f"{k}_{g}" for g in GN_GROUPS for k in ("AC", "AN")]
    fmt = "%CHROM:%POS:%REF:%ALT\t%FILTER\t" + "\t".join(f"%INFO/{f}" for f in fields) + "\n"
    out = subprocess.run(["bcftools", "query", "-r", f"{chrom}:{pos}-{pos}", "-f", fmt, str(vcf)],
                         capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        parts = line.split("\t")
        if parts[0] != g38_id:
            continue
        vals = {"FILTER": parts[1]}
        for k, raw in zip(fields, parts[2:]):
            try:
                vals[k] = float(raw)
            except ValueError:
                vals[k] = np.nan
        return pd.Series(vals)
    return None


def expected_carriers(row: pd.Series, groups: pd.Series) -> float:
    """Sum over cases of 1 - (1 - q)^2 with q the allele frequency in the gnomAD group of the case; groups = cases per gnomAD group."""
    total = 0.0
    for grp, n in groups.items():
        ac, an = (row["AC"], row["AN"]) if grp == "all" else (row.get(f"AC_{grp}", np.nan), row.get(f"AN_{grp}", np.nan))
        if not (an and an > 0) or np.isnan(ac):
            ac, an = row["AC"], row["AN"]
        q = float(ac) / float(an) if an and an > 0 else 0.0
        total += n * (1.0 - (1.0 - min(q, 1.0)) ** 2)
    return total


def format_variant_labels(hgvsc_raw, hgvsp_raw, is_multi: bool, alt_tag: str = "multiallelic site") -> tuple[str, str, str]:
    """Format short coding HGVS, 3-letter protein HGVS, and 1-letter protein HGVS without appending spurious stop-codon '*'."""
    hc = short_hgvs(hgvsc_raw)
    hp = short_hgvs(hgvsp_raw)
    if is_multi:
        hgvsc_s = f"{hc} [multi-allelic]" if hc else "[multi-allelic]"
        hgvsp_s = f"{hp or alt_tag} [multi-allelic]"
        hgvsp_1 = one_letter(hp) if hp else "p.?"
    else:
        hgvsc_s = hc
        hgvsp_s = hp
        hgvsp_1 = one_letter(hp)
    return hgvsc_s, hgvsp_s, hgvsp_1


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-carriers", type=int, default=3)
    args = ap.parse_args()
    if args.min_carriers < 1:
        ap.error("--min-carriers must be at least 1")

    samples = load_samples().set_index("patient")
    panel = load_panel().set_index("gene")
    primary = set(panel.index[panel["primary"]])
    c = load_carriers()
    c = c[c["qc_pass"].astype(bool) & (c["tier"] == "P/LP") & c["gene"].isin(primary) & c["patient"].isin(samples.index)]
    c = c[c["gnomad_max_af"].isna() | (c["gnomad_max_af"] <= RARE_AF)].copy()
    # Pool multiallelic_consistent rows at the site level (37:chrom:pos:ref) because genotype allele indices are unreliable at
    # multi-allelic records in the union VCF; keep biallelic rows keyed by their exact allele ID.
    c["site_key"] = c["id"].str.rsplit(":", n=1).str[0]
    c["unit_key"] = np.where(c["allele_status"] == "multiallelic_consistent", "SITE|" + c["site_key"], c["id"])

    obs = c.groupby("unit_key")["patient"].nunique().rename("carriers")
    keep_units = obs[obs >= args.min_carriers].index
    all_ids = sorted(c["id"].unique())
    ids38 = grch38_alleles(all_ids)
    groups = samples["gnomad_group"].value_counts()

    gn = pd.read_csv(TABLES / "gnomad_panel_variants.tsv.gz", sep="\t", low_memory=False).drop_duplicates("id").set_index("id")
    gn_all = gnomad_plp_alleles("any")
    gn_all = gn_all[gn_all["gene"].isin(primary)].drop_duplicates("id")
    gn_all_idx = gn_all.set_index("id")
    # Build GRCh38 site -> sibling P/LP rows in gnomAD so pooled multiallelic sites sum expectations across all sibling P/LP alleles
    gn_site_parts = gn_all["id"].str.rsplit(":", n=1).str[0]
    gn_by_site = gn_all.assign(site38=gn_site_parts).groupby("site38")

    old = pd.read_csv(RESULTS / "A2_reclassification_variants.tsv", sep="\t", usecols=["id", "class_2018", "HGVSp_short"]).dropna(subset=["id"])
    old_parts = old["id"].str.split(":", expand=True)
    old["site_key"] = "37:" + old_parts[1].astype(str) + ":" + old_parts[2].astype(str) + ":" + old_parts[3].astype(str)
    old_class = old.drop_duplicates("id").set_index("id")["class_2018"]
    old_site_class = old.drop_duplicates("site_key").set_index("site_key")["class_2018"]

    # Count truly novel observed primary alleles (absent from gn_all_idx) to form the full pre-specified BH family size
    obs_g38 = {ids38.get(vid) for vid in c["id"].unique()}
    n_novel_observed = sum(1 for g in obs_g38 if g is None or g not in gn_all_idx.index)
    m_family = int(len(gn_all)) + int(n_novel_observed)

    rows = []
    for ukey in keep_units:
        sub = c[c["unit_key"] == ukey]
        k = int(sub["patient"].nunique())
        is_multi = ukey.startswith("SITE|")
        r = sub.iloc[0]
        if is_multi:
            skey = ukey.split("|", 1)[1]
            # Find the GRCh38 site key from any observed sibling allele at this site
            g38_first = next((ids38.get(v) for v in sub["id"].unique() if ids38.get(v)), None)
            site38 = g38_first.rsplit(":", 1)[0] if g38_first else None
            if site38 and site38 in gn_by_site.groups:
                sibs = gn_by_site.get_group(site38)
                e = float(sum(expected_carriers(row, groups) for _, row in sibs.iterrows()))
                g_ac = float(sibs["AC"].sum())
                in_gn, gn_filt = True, "PASS"
            else:
                e, g_ac, in_gn, gn_filt = 0.0, 0.0, False, "absent"
            in_2018 = skey in old_site_class.index
            c2018 = old_site_class.get(skey, "")
            # Annotate pooled multi-allelic site cleanly (listing distinct sibling alleles present in gnomAD/TCGA)
            alt_tag = f"multiallelic site ({len(sibs)} P/LP alleles)" if (site38 and site38 in gn_by_site.groups) else "multiallelic site"
            hgvsc_s, hgvsp_s, hgvsp_1 = format_variant_labels(r["hgvsc"], r["hgvsp"], is_multi=True, alt_tag=alt_tag)
            status_out = "multiallelic_site_pooled"
        else:
            vid = ukey
            g38 = ids38.get(vid)
            in_gn = bool(g38 and g38 in gn.index)
            gn_filt = "PASS" if in_gn else "absent"
            if in_gn:
                e = expected_carriers(gn.loc[g38], groups)
                g_ac = float(gn.loc[g38, "AC"])
            elif g38 and pd.notna(r["gnomad_ac"]) and float(r["gnomad_ac"]) > 0:
                raw_row = lookup_gnomad_raw(g38)
                if raw_row is not None and pd.notna(raw_row.get("AC")) and raw_row["AC"] > 0:
                    e = expected_carriers(raw_row, groups)
                    g_ac = float(raw_row["AC"])
                    gn_filt = str(raw_row["FILTER"])
                else:
                    e, g_ac = 0.0, 0.0
            else:
                e, g_ac = 0.0, 0.0
            in_2018 = vid in old_class.index
            c2018 = old_class.get(vid, "")
            hgvsc_s, hgvsp_s, hgvsp_1 = format_variant_labels(r["hgvsc"], r["hgvsp"], is_multi=False)
            status_out = "biallelic"

        rows.append({"gene": r["gene"], "hgvsc": hgvsc_s, "hgvsp": hgvsp_s, "hgvsp_one_letter": hgvsp_1,
                     "consequence": str(r["consequence"]).split("&")[0], "allele_status": status_out,
                     "carriers": k, "expected_gnomad": e, "fold": k / e if e > 0 else np.inf,
                     "p_excess": float(stats.poisson.sf(k - 1, max(e, CONTROL_FLOOR * len(samples)))),
                     "gnomad_ac": g_ac, "in_gnomad_table": in_gn, "gnomad_filter": gn_filt,
                     "in_2018_table": in_2018, "class_2018": c2018, "tier_basis": r["tier_basis"]})

    out = pd.DataFrame(rows).sort_values(["carriers", "fold"], ascending=False)
    # Full pre-specified BH family: all gnomAD primary P/LP alleles + observed novel alleles (eliminating selection bias from m = len(out))
    out["fdr_excess"] = bh_fdr(out["p_excess"].to_numpy(), m=m_family)
    out.to_csv(RESULTS / "A18_variant_excess.tsv", sep="\t", index=False)

    # All alleles of the primary set that gnomAD holds: the null for 'how many alleles recur'
    lam = np.array([expected_carriers(row, groups) for _, row in gn_all.iterrows()])
    m = args.min_carriers
    null_alleles = float(stats.poisson.sf(m - 1, lam).sum())
    null_carriers = float((lam * stats.poisson.sf(m - 2, lam)).sum())  # E[X 1(X >= m)] = lambda P(X >= m - 1)
    n_in_gnomad = out[out["in_gnomad_table"]]
    n_absent_all = out[out["gnomad_filter"] == "absent"]
    s = {"min_carriers": args.min_carriers, "primary_alleles_with_a_carrier": int(len(obs)),
         "alleles_recurrent": int(len(out)),
         "multiallelic_sites_pooled": int((out["allele_status"] == "multiallelic_site_pooled").sum()),
         "carriers_at_recurrent_alleles": int(out["carriers"].sum()),
         "expected_at_recurrent_alleles": float(out["expected_gnomad"].sum()),
         "alleles_recurrent_added_vs_2018": int((~out["in_2018_table"]).sum()),
         "carriers_at_recurrent_added": int(out.loc[~out["in_2018_table"], "carriers"].sum()),
         "expected_at_recurrent_added": float(out.loc[~out["in_2018_table"], "expected_gnomad"].sum()),
         "alleles_not_in_gnomad_pass_table": int((~out["in_gnomad_table"]).sum()),
         "alleles_truly_absent_from_gnomad": int(len(n_absent_all)),
         "gnomad_alleles_in_null": int(len(gn_all)), "bh_family_size": m_family,
         "null_expected_total_carriers": float(lam.sum()),
         "null_alleles_recurrent": null_alleles, "null_carriers_at_recurrent": null_carriers,
         "alleles_recurrent_in_gnomad": int(len(n_in_gnomad)), "carriers_at_recurrent_in_gnomad": int(n_in_gnomad["carriers"].sum()),
         "alleles_fdr_lt_0.05": int((out["fdr_excess"] < 0.05).sum()),
         "alleles_lof": int(out["consequence"].str.contains(LOF_PATTERN).sum()),
         "top_by_carriers": [f"{g} {h}" for g, h in zip(out["gene"].head(5), out["hgvsc"].head(5))]}
    write_json(RESULTS / "A18_variant_excess.json", s)
    print(out.to_string(index=False, float_format=lambda x: f"{x:.2f}"))
    print(json.dumps(s, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
