#!/usr/bin/env python3
"""A21: Exome-wide gene x cancer type x WGD background LOH and copy-number reference atlas.

Provides an empirical somatic-LOH denominator for clinical genetics laboratories, ClinGen VCEPs,
and molecular tumor boards evaluating tumor LOH in any human protein-coding gene across 33 adult cancer types.

Derives GRCh37 (hg19) gene midpoints and spans from MC3 v0.2.8 PUBLIC (coordinate-matched to the ABSOLUTE hg19 segments),
for the Ensembl 115 protein-coding genes and the cancer panel genes that MC3 holds, and computes segment-level
background rates across all TCGA tumors with ABSOLUTE calls:
  - n_tumors, any_loh_rate, del_loh_rate, cn_loh_rate, amp_loh_rate, homdel_rate, mean_total_cn
  - Stratified overall (all WGD) AND WGD=0 vs WGD>=1 for every panel gene x cancer type
  - Assigns the LOH background stratum (<10%, 10-20%, 20-40%, 40-60%, >60%) and the ACMG SVC v4.0 points of segment-only LOH and of
    allele-specific Loss_of_WT in that stratum. The points are not typed in: they are the points of the MSK-IMPACT likelihood
    ratios of the stratum (A13b, the independent cohort) under the rule that scores the TCGA criteria (stats_lib.lr_to_acmg_v4,
    A10c), so A13b has to run before this script.

Usage: python3 -I analysis/A21_exomewide_loh_atlas.py
Outputs (strictly aggregate background rates, zero case identifiers):
  results/catalog/tcga_exomewide_loh_background_atlas_2026.tsv.gz
  results/catalog/tcga_panel_loh_wgd_lookup_2026.tsv
  results/A21_summary.json
"""
from __future__ import annotations

import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from common import RESULTS, load_panel, load_samples, write_json  # noqa: E402
from seg_lib import load_segments  # noqa: E402
from stats_lib import lr_to_acmg_v4  # noqa: E402

MC3_PATH = ROOT / "data/public/pancanatlas/mc3.v0.2.8.PUBLIC.maf.gz"
ENS_GENES = ROOT / "analysis/gene_panel/ensembl115_protein_coding_genes.tsv"
CAT_DIR = RESULTS / "catalog"
EXOME_OUT = CAT_DIR / "tcga_exomewide_loh_background_atlas_2026.tsv.gz"
PANEL_OUT = CAT_DIR / "tcga_panel_loh_wgd_lookup_2026.tsv"

OLD_TO_NEW = {
    "MRE11A": "MRE11", "RAD51L3": "RAD51D", "RAD51L1": "RAD51B", "BTBD12": "SLX4",
    "C1orf124": "SPRTN", "EFTUD1": "EFL1", "RNASEN": "DROSHA", "GBA": "GBA1",
}


def extract_hg19_gene_loci(valid_genes: set[str]) -> pd.DataFrame:
    """Derive exact hg19 (chrom, start, end, midpoint) per protein-coding gene from MC3 v0.2.8."""
    mins: dict[str, int] = {}
    maxs: dict[str, int] = {}
    chrom_counts: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    with gzip.open(MC3_PATH, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        hi, ci, si, ei = hdr.index("Hugo_Symbol"), hdr.index("Chromosome"), hdr.index("Start_Position"), hdr.index("End_Position")
        for line in fh:
            p = line.split("\t", max(hi, ci, si, ei) + 2)
            g = OLD_TO_NEW.get(p[hi], p[hi])
            if g not in valid_genes:
                continue
            ch = p[ci]
            if ch not in {str(i) for i in range(1, 23)} | {"X", "Y"}:
                continue
            st, en = int(p[si]), int(p[ei])
            chrom_counts[g][ch] += 1
            if g not in mins or st < mins[g]:
                mins[g] = st
            if g not in maxs or en > maxs[g]:
                maxs[g] = en
    rows = []
    for g in sorted(mins):
        ch = max(chrom_counts[g].items(), key=lambda kv: kv[1])[0]
        rows.append({"gene": g, "chrom37": ch, "start37": mins[g], "end37": maxs[g], "mid37": (mins[g] + maxs[g]) // 2})
    return pd.DataFrame(rows)


BG_EDGES = (0.10, 0.20, 0.40, 0.60)  # the background-LOH strata of A13b: [0, 10%), [10, 20%), [20, 40%), [40, 60%), [60%, 100%]
BG_LABELS = ("<10%", "10-20%", "20-40%", "40-60%", ">60%")
LR_TABLE = RESULTS / "A13b_msk_baseline_stratified_lr.tsv"
LR_METRICS = {"segment": "Any LOH (matches TCGA segment-level LOH)", "wt": "Allele-specific Loss_of_WT (mutant retained!)"}


def load_bin_points(lr_table: pd.DataFrame | None = None) -> dict[str, tuple[int, int]]:
    """SVC v4.0 points of each background-LOH stratum: (segment-level LOH, confirmed loss of the wild-type allele).

    Read from the MSK-IMPACT stratum likelihood ratios and confidence intervals of A13b through the likelihood-ratio rule of A10c.
    """
    if lr_table is None:
        if not LR_TABLE.exists():
            raise FileNotFoundError(f"{LR_TABLE.name} is missing: run analysis/A13b_external_replication.py before A21")
        lr_table = pd.read_csv(LR_TABLE, sep="\t")
    points = {}
    for label in BG_LABELS:
        pts = []
        for metric in (LR_METRICS["segment"], LR_METRICS["wt"]):
            row = lr_table[(lr_table["metric"] == metric) & (lr_table["stratum"] == f"bg LOH {label}")]
            if len(row) != 1:
                raise ValueError(f"{LR_TABLE.name} holds {len(row)} rows for {metric!r} in stratum {label!r}, expected 1")
            r = row.iloc[0]
            pts.append(lr_to_acmg_v4(float(r["lr"]), float(r["ci_lo"]), float(r["ci_hi"]))[1])
        points[label] = (pts[0], pts[1])
    return points


def loh_prior_guidance(rate: float, points: dict[str, tuple[int, int]]) -> tuple[str, int, int]:
    """Background-LOH stratum of a locus rate and the SVC v4.0 points of segment-only LOH and of Loss_of_WT in it."""
    if not np.isfinite(rate):
        return ("unknown", 0, 0)
    label = BG_LABELS[int(np.searchsorted(BG_EDGES, rate, side="right"))]
    return (label, *points[label])


def compute_atlas(loci: pd.DataFrame, seg: pd.DataFrame, samples: pd.DataFrame, points: dict[str, tuple[int, int]], by_wgd: bool = False) -> pd.DataFrame:
    """Interval sweep over the genes of each chromosome across all TCGA tumors with ABSOLUTE calls."""
    # Map patient -> cancer_id & wgd_bin
    cancers = sorted(samples["cancer"].dropna().unique())
    can_to_i = {c: i for i, c in enumerate(cancers)}
    n_can = len(cancers)

    s_valid = samples[samples["cancer"].notna()].copy()
    pat_can = s_valid["cancer"].map(can_to_i).to_dict()
    pat_wgd = (s_valid["abs_wgd"].fillna(0) >= 1).astype(int).to_dict()
    pat_idx = {p: i for i, p in enumerate(s_valid.index)}

    # Keep segments belonging to analyzed cohort with valid allele-specific state
    seg_v = seg[seg["patient"].isin(pat_can) & seg["is_loh"].notna()].copy()
    seg_v["pi"] = seg_v["patient"].map(pat_idx).astype(np.int32)
    seg_v["ci"] = seg_v["patient"].map(pat_can).astype(np.int32)
    seg_v["wgd"] = seg_v["patient"].map(pat_wgd).astype(np.int8)
    # Encode state: 0=none, 1=del_loh, 2=cn_loh, 3=amp_loh, 4=homdel
    lt = seg_v["loh_type"].astype(str)
    seg_v["st_code"] = np.select(
        [lt == "deletion", lt == "copy_neutral", lt == "amplified", lt == "homdel"],
        [1, 2, 3, 4],
        default=0,
    ).astype(np.int8)

    # Number of groups: either n_can (all WGD) or 3 * n_can (all, WGD=0, WGD>=1)
    rows = []
    for chrom, gloc in loci.groupby("chrom37"):
        sc = seg_v[seg_v["chrom"] == chrom]
        if sc.empty:
            continue
        # Sort segments by start; use numpy arrays for vectorized midpoint containment per gene
        starts = sc["start"].to_numpy(np.int64)
        ends = sc["end"].to_numpy(np.int64)
        pis = sc["pi"].to_numpy(np.int32)
        cis = sc["ci"].to_numpy(np.int32)
        wgds = sc["wgd"].to_numpy(np.int8)
        codes = sc["st_code"].to_numpy(np.int8)
        tcn = sc["total_cn"].to_numpy(np.float32)

        order = np.argsort(starts, kind="mergesort")
        starts, ends, pis, cis, wgds, codes, tcn = (
            starts[order], ends[order], pis[order], cis[order], wgds[order], codes[order], tcn[order]
        )
        spans = ends - starts
        # Prefix max of ends allows bounding search cleanly
        for r in gloc.itertuples():
            pos = int(r.mid37)
            # Segments with start <= pos are indices [:hi]
            hi = int(np.searchsorted(starts, pos, side="right"))
            if hi == 0:
                continue
            hit = ends[:hi] >= pos
            if not hit.any():
                continue
            h_pi = pis[:hi][hit]
            h_ci = cis[:hi][hit]
            h_co = codes[:hi][hit]
            h_cn = tcn[:hi][hit]
            h_w = wgds[:hi][hit]
            # Deduplicate overlapping segments per patient identically to seg_lib (longest covering segment, then earliest start)
            if len(np.unique(h_pi)) < len(h_pi):
                h_start = starts[:hi][hit]
                h_span = spans[:hi][hit]
                tie_order = np.lexsort((h_start, -h_span))
                _, first_idx = np.unique(h_pi[tie_order], return_index=True)
                keep = tie_order[first_idx]
                h_ci, h_co, h_cn, h_w = h_ci[keep], h_co[keep], h_cn[keep], h_w[keep]

            if not by_wgd:
                n_t = np.bincount(h_ci, minlength=n_can)
                n_del = np.bincount(h_ci, weights=(h_co == 1), minlength=n_can)
                n_cn = np.bincount(h_ci, weights=(h_co == 2), minlength=n_can)
                n_amp = np.bincount(h_ci, weights=(h_co == 3), minlength=n_can)
                n_hd = np.bincount(h_ci, weights=(h_co == 4), minlength=n_can)
                s_tcn = np.bincount(h_ci, weights=np.nan_to_num(h_cn, nan=0.0), minlength=n_can)
                for ci in range(n_can):
                    nt = int(n_t[ci])
                    if nt < 5:
                        continue
                    any_r = float((n_del[ci] + n_cn[ci] + n_amp[ci]) / nt)
                    sbin, p_seg, p_wt = loh_prior_guidance(any_r, points)
                    rows.append((
                        r.gene, chrom, pos, cancers[ci], nt,
                        round(any_r, 4), round(float(n_del[ci] / nt), 4), round(float(n_cn[ci] / nt), 4),
                        round(float(n_amp[ci] / nt), 4), round(float(n_hd[ci] / nt), 4),
                        round(float(s_tcn[ci] / nt), 3), sbin, p_seg, p_wt,
                    ))
            else:
                for w_lbl, w_mask in (("all", np.ones(len(h_ci), dtype=bool)), ("WGD_0", h_w == 0), ("WGD_ge1", h_w == 1)):
                    sub_ci = h_ci[w_mask]
                    if len(sub_ci) == 0:
                        continue
                    sub_co = h_co[w_mask]
                    sub_cn = h_cn[w_mask]
                    n_t = np.bincount(sub_ci, minlength=n_can)
                    n_del = np.bincount(sub_ci, weights=(sub_co == 1), minlength=n_can)
                    n_cn = np.bincount(sub_ci, weights=(sub_co == 2), minlength=n_can)
                    n_amp = np.bincount(sub_ci, weights=(sub_co == 3), minlength=n_can)
                    n_hd = np.bincount(sub_ci, weights=(sub_co == 4), minlength=n_can)
                    s_tcn = np.bincount(sub_ci, weights=np.nan_to_num(sub_cn, nan=0.0), minlength=n_can)
                    for ci in range(n_can):
                        nt = int(n_t[ci])
                        if nt < 5:
                            continue
                        any_r = float((n_del[ci] + n_cn[ci] + n_amp[ci]) / nt)
                        sbin, p_seg, p_wt = loh_prior_guidance(any_r, points)
                        rows.append((
                            r.gene, chrom, pos, cancers[ci], w_lbl, nt,
                            round(any_r, 4), round(float(n_del[ci] / nt), 4), round(float(n_cn[ci] / nt), 4),
                            round(float(n_amp[ci] / nt), 4), round(float(n_hd[ci] / nt), 4),
                            round(float(s_tcn[ci] / nt), 3), sbin, p_seg, p_wt,
                        ))

    if not by_wgd:
        cols = ["gene", "chrom37", "pos37_mid", "cancer", "n_tumors", "any_loh_rate", "del_loh_rate",
                "cn_loh_rate", "amp_loh_rate", "homdel_rate", "mean_total_cn", "loh_bg_bin",
                "acmg_v4_pts_segment_loh", "acmg_v4_pts_loss_of_wt"]
    else:
        cols = ["gene", "chrom37", "pos37_mid", "cancer", "wgd_stratum", "n_tumors", "any_loh_rate", "del_loh_rate",
                "cn_loh_rate", "amp_loh_rate", "homdel_rate", "mean_total_cn", "loh_bg_bin",
                "acmg_v4_pts_segment_loh", "acmg_v4_pts_loss_of_wt"]
    return pd.DataFrame(rows, columns=cols)


def main() -> int:
    CAT_DIR.mkdir(parents=True, exist_ok=True)
    samples = load_samples().set_index("patient")
    panel = load_panel()
    panel_genes = set(panel["gene"])
    ens = pd.read_csv(ENS_GENES, sep="\t", header=None, names=["chrom", "start", "end", "strand", "gene"], dtype={"chrom": str})
    valid_genes = set(ens["gene"]) | panel_genes

    print("Extracting hg19 protein-coding gene midpoints from MC3...", flush=True)
    loci = extract_hg19_gene_loci(valid_genes)
    print(f"Located {len(loci):,} hg19 genes ({int(loci['gene'].isin(panel_genes).sum())}/{len(panel_genes)} panel genes)", flush=True)

    seg = load_segments()
    points = load_bin_points()
    print("Computing the exome-wide gene x cancer type background LOH atlas...", flush=True)
    exome_df = compute_atlas(loci, seg, samples, points, by_wgd=False)
    tmp_gz = EXOME_OUT.with_suffix(".gz.tmp")
    exome_df.to_csv(tmp_gz, sep="\t", index=False, compression="gzip")
    tmp_gz.replace(EXOME_OUT)

    print("Computing the WGD-stratified panel gene x cancer type clinical lookup table...", flush=True)
    panel_loci = loci[loci["gene"].isin(panel_genes)].copy()
    panel_df = compute_atlas(panel_loci, seg, samples, points, by_wgd=True)
    panel_df.to_csv(PANEL_OUT, sep="\t", index=False)

    # Summary statistics of informative (positive points) vs uninformative gene-cancer combinations
    bin_dist = exome_df["loh_bg_bin"].value_counts().to_dict()
    panel_all = panel_df[panel_df["wgd_stratum"] == "all"]
    panel_bin_dist = panel_all["loh_bg_bin"].value_counts().to_dict()
    informative = {k: [label for label in BG_LABELS if points[label][i] >= 1] for i, k in enumerate(("segment", "wt"))}
    assert informative == {"segment": ["<10%", "10-20%"], "wt": ["<10%", "10-20%", "20-40%", "40-60%"]}, (
        f"the strata with positive points changed ({informative}): rename the lt20 / lt60 / ge60 keys of the summary")
    summary = {
        "exome_genes_covered": int(exome_df["gene"].nunique()),
        "cancers_covered": int(exome_df["cancer"].nunique()),
        "exome_gene_cancer_rows": int(len(exome_df)),
        "panel_genes_covered": int(panel_all["gene"].nunique()),
        "panel_wgd_rows": int(len(panel_df)),
        "exome_loh_bin_distribution": bin_dist,
        "panel_loh_bin_distribution": panel_bin_dist,
        "panel_frac_bg_lt20_segment_informative": float((panel_all["acmg_v4_pts_segment_loh"] >= 1).mean()),
        "panel_frac_bg_lt60_loss_of_wt_informative": float((panel_all["acmg_v4_pts_loss_of_wt"] >= 1).mean()),
        "panel_frac_bg_ge60_uninformative_even_with_loss_of_wt": float((panel_all["acmg_v4_pts_loss_of_wt"] < 1).mean()),
        "bin_points_segment_loss_of_wt": {label: list(pts) for label, pts in points.items()},
    }
    write_json(RESULTS / "A21_summary.json", summary)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
