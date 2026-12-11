#!/usr/bin/env python3
"""A6c: Sequence-level COSMIC v3.4 SBS mutational signatures, microhomology indels (ID6), MSI slippage (ID1/ID2), and DDR footprints.

Constructs per-tumor 96-channel SBS spectra and sequence-level indel features directly from MC3 v0.2.8 PUBLIC
(using MC3's 11-bp+ CONTEXT column, completely independent of ABSOLUTE copy-number segments), refits canonical
COSMIC v3.4 GRCh37 SBS signatures via constrained NNLS, caches per-case signatures to gitignored
analysis/tables/tumor_signatures.parquet, and tests:

  1. LOH-independent sequence-level HRD proof (ID6 microhomology deletions >=5bp with >=2bp MH & COSMIC SBS3)
     comparing core HR carriers WITH locus LOH vs WITHOUT locus LOH against LOH-matched non-carriers (and HR_other
     genes including NBN c.657_661del amplified-LOH carriers).
  2. Resolving the MMR non-LOH paradox: testing MSI slippage indels (1-bp homopolymer >=5bp, ID1/ID2-like) and
     MMR SBS signatures (SBS6+15+20+21+26+44) in MMR carriers stratified by LOH, somatic second hit, and MLH1 methylation.
  3. Mechanism & monoallelic controversy tests directly in human tumor genomes:
     - POLE / POLD1 exonuclease-domain vs off-mechanism LoF/outside-domain (SBS10a+10b+14+20)
     - MUTYH monoallelic (with vs without 1p34 LOH) on COSMIC SBS36 (G:C>T:A BER signature)
     - NTHL1 monoallelic (with vs without 16p13 LOH) on COSMIC SBS30
     - MBD4 monoallelic (with vs without 3q21 LOH) on CpG>TpG (SBS1) hypermutation
     - CDKN2A in SKCM on UV SBS7a-d; TP53 on tp53_score & genome instability.

Usage: python3 -I analysis/A6c_mutational_signatures.py [--tag main] [--rebuild-cache]
Outputs (aggregate only, no case identifiers):
  results/A6c_signature_effects_<tag>.tsv
  results/A6c_loh_matched_signatures_<tag>.tsv
  results/A6c_recessive_mechanism_signatures_<tag>.tsv
  results/A6c_summary_<tag>.json
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import optimize, stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from common import OFF_MECHANISM_TIER, RARE_AF, RESULTS, TABLES, carrier_matrix, load_carriers, load_panel, load_samples, residual_z, write_json  # noqa: E402
from seg_lib import load_segments  # noqa: E402
from stats_lib import bh_fdr  # noqa: E402
from tumor_sample import sample_type, tumor_sample_types, types_for_file  # noqa: E402

MC3_PATH = ROOT / "data/public/pancanatlas/mc3.v0.2.8.PUBLIC.maf.gz"
COSMIC_SBS = ROOT / "data/public/reference/cosmic/COSMIC_v3.4_SBS_GRCh37.txt"
SIG_CACHE = TABLES / "tumor_signatures.parquet"
GOOD_FILTERS = {"PASS", "wga", "native_wga_mix"}

COMP = str.maketrans("ACGT", "TGCA")
# Core canonical somatic signatures active across TCGA adult cancers (prevents overfitting tiny WES counts across all 86 SBS)
ACTIVE_SBS = [
    "SBS1", "SBS2", "SBS3", "SBS4", "SBS5", "SBS6", "SBS7a", "SBS7b", "SBS7c", "SBS7d",
    "SBS8", "SBS10a", "SBS10b", "SBS13", "SBS14", "SBS15", "SBS17a", "SBS17b", "SBS18",
    "SBS20", "SBS21", "SBS22a", "SBS26", "SBS28", "SBS30", "SBS36", "SBS40a", "SBS44",
]


def _revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def _sbs96_channel(ref: str, alt: str, ctx: str) -> str | None:
    if len(ref) != 1 or len(alt) != 1 or len(ctx) < 11:
        return None
    tri = ctx[4:7].upper()
    if len(tri) != 3 or any(b not in "ACGT" for b in tri) or ref not in "ACGT" or alt not in "ACGT":
        return None
    if tri[1] != ref:
        return None
    if ref in ("A", "G"):
        tri = _revcomp(tri)
        ref = _revcomp(ref)
        alt = _revcomp(alt)
    return f"{tri[0]}[{ref}>{alt}]{tri[2]}"


def _classify_indel(vt: str, ref: str, alt: str, ctx: str) -> str:
    """Classify MC3 indel into 1-bp homopolymer slippage (MSI ID1/2), >=5bp microhomology deletion (HRD ID6), or other."""
    ctx = ctx.upper()
    if vt == "DEL":
        dlen = len(ref)
        # MC3 DEL context has 5bp upstream? Check exact offset: ref sits inside ctx around index 5 or 6
        # Verified empirically: MC3 puts 5bp or 6bp upstream + ref + 5bp downstream (len(ctx) == len(ref) + 11 or 10)
        up_len = len(ctx) - dlen - 5
        if up_len < 0 or ctx[up_len : up_len + dlen] != ref.upper():
            idx = ctx.find(ref.upper(), 3)
            if idx < 0:
                return "other_indel"
            up_len = idx
        up = ctx[:up_len]
        dn = ctx[up_len + dlen :]
        if dlen == 1:
            base = ref.upper()
            # Count consecutive copies of base immediately flanking (homopolymer length = 1 + left_run + right_run)
            lrun = 0
            for ch in reversed(up):
                if ch == base:
                    lrun += 1
                else:
                    break
            rrun = 0
            for ch in dn:
                if ch == base:
                    rrun += 1
                else:
                    break
            if 1 + lrun + rrun >= 5:
                return "del_1bp_hp"
            return "other_indel"
        if dlen >= 5:
            # Microhomology between start of deleted sequence and 3' flank, OR end of deleted sequence and 5' flank
            rseq = ref.upper()
            mh_r = 0
            for a, b in zip(rseq, dn):
                if a == b:
                    mh_r += 1
                else:
                    break
            mh_l = 0
            for a, b in zip(reversed(rseq), reversed(up)):
                if a == b:
                    mh_l += 1
                else:
                    break
            if max(mh_r, mh_l) >= 2:
                return "del_mh_ge5"
        return "other_indel"
    if vt == "INS":
        ilen = len(alt)
        if ilen == 1 and len(ctx) >= 11:
            base = alt.upper()
            # MC3 INS context has 6bp upstream (0:6) + 5bp downstream (6:11)
            up, dn = ctx[:6], ctx[6:]
            lrun = 0
            for ch in reversed(up):
                if ch == base:
                    lrun += 1
                else:
                    break
            rrun = 0
            for ch in dn:
                if ch == base:
                    rrun += 1
                else:
                    break
            if lrun + rrun >= 5:
                return "ins_1bp_hp"
    return "other_indel"


# Composite signature groups, defined once. SBS20 (POLD1 with MMR) is left out of the POLE/POLD1 exonuclease sum so that it is not
# counted twice with MMR.
COMPOSITES = {
    "SBS_MMR": ("SBS6", "SBS15", "SBS20", "SBS21", "SBS26", "SBS44"),
    "SBS_POLE": ("SBS10a", "SBS10b", "SBS14"),
    "SBS_UV": ("SBS7a", "SBS7b", "SBS7c", "SBS7d"),
    "SBS_APOBEC": ("SBS2", "SBS13"),
}


def _column_sum(df: pd.DataFrame, names: list[str]) -> pd.Series:
    """Row-wise sum of columns with Python's own sum (compensated for floats; NaN propagates), the arithmetic of the definition."""
    return pd.Series([sum(vals) for vals in zip(*(df[n].tolist() for n in names))], index=df.index, dtype=float)


def add_composites(df: pd.DataFrame) -> pd.DataFrame:
    """Derive the composite and log columns from the per-signature exposure columns (NaN stays NaN).

    This runs on every load as well as on every build, so a cache written under an older definition of a composite cannot be used.
    """
    out = df.copy()
    for name, members in COMPOSITES.items():
        out[f"{name}_frac"] = _column_sum(out, [f"{s}_frac" for s in members])
    for name in ("SBS_MMR", "SBS_POLE"):
        out[f"{name}_log"] = np.log10(_column_sum(out, [f"{s}_count" for s in COMPOSITES[name]]) + 1.0)
    for sname in ("SBS3", "SBS36", "SBS30"):
        out[f"{sname}_log"] = np.log10(out[f"{sname}_count"] + 1.0)
    return out


def build_or_load_signatures(rebuild: bool = False) -> pd.DataFrame:
    if not rebuild and SIG_CACHE.exists():
        return add_composites(pd.read_parquet(SIG_CACHE))

    cosmic = pd.read_csv(COSMIC_SBS, sep="\t").set_index("Type")
    channels = list(cosmic.index)
    ch_idx = {c: i for i, c in enumerate(channels)}
    sig_names = [s for s in ACTIVE_SBS if s in cosmic.columns]
    W = cosmic[sig_names].to_numpy(dtype=float)  # (96, K)

    chosen = tumor_sample_types()
    # Pass 1: discover all barcodes in MC3 so types_for_file picks exact matched tumor sample per patient
    all_bc: set[str] = set()
    with gzip.open(MC3_PATH, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        bi = hdr.index("Tumor_Sample_Barcode")
        for line in fh:
            all_bc.add(line.split("\t", bi + 2)[bi])
    mc3_types = types_for_file(chosen, sorted(all_bc))
    keep_bc: dict[str, str] = {}
    for bc in sorted(all_bc):
        pat = bc[:12]
        if sample_type(bc) == mc3_types.get(pat) and pat not in keep_bc:
            keep_bc[pat] = bc
    valid_bcs = set(keep_bc.values())

    sbs_counts: dict[str, np.ndarray] = defaultdict(lambda: np.zeros(96, dtype=np.int32))
    indel_counts: dict[str, np.ndarray] = defaultdict(lambda: np.zeros(4, dtype=np.int32))
    # indel_counts cols: 0=total_indels, 1=del_mh_ge5 (ID6), 2=indel_1bp_hp (MSI ID1/2), 3=total_dels_ge5
    with gzip.open(MC3_PATH, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        bi = hdr.index("Tumor_Sample_Barcode")
        fi = hdr.index("FILTER")
        ti = hdr.index("Variant_Type")
        ri = hdr.index("Reference_Allele")
        ai = hdr.index("Tumor_Seq_Allele2")
        ci = hdr.index("CONTEXT")
        for line in fh:
            p = line.split("\t")
            bc = p[bi]
            if bc not in valid_bcs or p[fi] not in GOOD_FILTERS:
                continue
            pat = bc[:12]
            vt = p[ti]
            if vt == "SNP":
                ch = _sbs96_channel(p[ri], p[ai], p[ci])
                if ch is not None:
                    sbs_counts[pat][ch_idx[ch]] += 1
            elif vt in ("DEL", "INS"):
                ic = indel_counts[pat]
                ic[0] += 1
                cls = _classify_indel(vt, p[ri], p[ai], p[ci])
                if cls == "del_mh_ge5":
                    ic[1] += 1
                    ic[3] += 1
                elif cls in ("del_1bp_hp", "ins_1bp_hp"):
                    ic[2] += 1
                elif vt == "DEL" and len(p[ri]) >= 5:
                    ic[3] += 1

    # Fit NNLS COSMIC v3.4 exposures per patient
    cpg_idx = [ch_idx[c] for c in channels if "[C>T]G" in c]
    mutyh_idx = [ch_idx[c] for c in ("C[C>A]A", "G[C>A]A", "T[C>A]A", "C[C>A]T", "G[C>A]T", "T[C>A]T")]
    pole_idx = [ch_idx[c] for c in ("T[C>A]T", "T[C>T]G")]
    records = []
    all_pats = sorted(keep_bc.keys())
    for pat in all_pats:
        vec = sbs_counts.get(pat, np.zeros(96, dtype=np.int32))
        tot_sbs = int(vec.sum())
        ic = indel_counts.get(pat, np.zeros(4, dtype=np.int32))
        row = {
            "patient": pat,
            "sbs_total": tot_sbs,
            "indel_total": int(ic[0]),
            "del_mh_ge5_count": int(ic[1]),
            "indel_1bp_hp_count": int(ic[2]),
            "del_ge5_count": int(ic[3]),
            "id6_mh_frac": float(ic[1] / ic[0]) if ic[0] >= 3 else np.nan,
            "id6_mh_rate_per_sbs": float(ic[1] / max(tot_sbs, 1)) if tot_sbs >= 10 else np.nan,
            "msi_indel_frac": float(ic[2] / ic[0]) if ic[0] >= 5 else np.nan,
            "msi_indel_log_count": float(np.log10(ic[2] + 1.0)),
            "id6_log_count": float(np.log10(ic[1] + 1.0)),
            "cpg_ct_frac": float(vec[cpg_idx].sum() / tot_sbs) if tot_sbs >= 15 else np.nan,
            "cpg_ct_log_count": float(np.log10(vec[cpg_idx].sum() + 1.0)),
            "mutyh_ca_frac": float(vec[mutyh_idx].sum() / tot_sbs) if tot_sbs >= 15 else np.nan,
            "pole_channel_frac": float(vec[pole_idx].sum() / tot_sbs) if tot_sbs >= 15 else np.nan,
        }
        if tot_sbs >= 15:
            exp, _ = optimize.nnls(W, vec.astype(float))
            frac = exp / max(exp.sum(), 1e-12)
            # Cosine similarity of reconstruction
            recon = W @ exp
            denom = float(np.linalg.norm(vec) * np.linalg.norm(recon))
            row["sbs_cosine"] = float(np.dot(vec, recon) / denom) if denom > 0 else np.nan
            for sname, e_val, f_val in zip(sig_names, exp, frac):
                row[f"{sname}_count"] = float(e_val)
                row[f"{sname}_frac"] = float(f_val)
        else:
            row["sbs_cosine"] = np.nan
            for sname in sig_names:
                row[f"{sname}_count"] = np.nan
                row[f"{sname}_frac"] = np.nan
        records.append(row)

    df = add_composites(pd.DataFrame(records).set_index("patient"))
    tmp = SIG_CACHE.with_suffix(".parquet.tmp")
    df.to_parquet(tmp)
    tmp.replace(SIG_CACHE)
    return df


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="main")
    ap.add_argument("--rebuild-cache", action="store_true")
    args = ap.parse_args()

    samples = load_samples().set_index("patient")
    sigs = build_or_load_signatures(rebuild=args.rebuild_cache).reindex(samples.index)
    fp = pd.read_parquet(TABLES / "ddr_footprints.parquet").reindex(samples.index) if (TABLES / "ddr_footprints.parquet").exists() else pd.DataFrame(index=samples.index)
    epi = pd.read_parquet(TABLES / "ddr_epigenetic.parquet").reindex(samples.index) if (TABLES / "ddr_epigenetic.parquet").exists() else pd.DataFrame(index=samples.index)
    sh = pd.read_csv(RESULTS / f"A4_second_hits_{args.tag}.tsv", sep="\t")
    sh_plp = sh[sh["tier"] == "P/LP"].drop_duplicates(["patient", "gene"])

    carriers = load_carriers()
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    c_plp = carriers[(carriers["tier"] == "P/LP") & carriers["qc_pass"].astype(bool) & rare & carriers["patient"].isin(samples.index)].copy()
    c_plp["chrom"], c_plp["pos"] = c_plp["chrom37"].astype(str), c_plp["pos37"].astype("int64")
    c_off = carriers[(carriers["tier"] == OFF_MECHANISM_TIER) & carriers["qc_pass"].astype(bool) & rare & carriers["patient"].isin(samples.index)].copy()

    # Combine features
    feat = pd.DataFrame(index=samples.index)
    for col in ("SBS3_frac", "SBS3_log", "id6_log_count", "id6_mh_frac", "msi_indel_log_count", "msi_indel_frac",
                "SBS_MMR_frac", "SBS_MMR_log", "SBS_POLE_frac", "SBS_POLE_log", "SBS36_frac", "SBS36_log",
                "mutyh_ca_frac", "SBS30_frac", "SBS30_log", "cpg_ct_frac", "cpg_ct_log_count", "SBS1_frac",
                "SBS_UV_frac", "SBS_APOBEC_frac"):
        feat[col] = sigs[col]
    for col in ("PARPi7", "RPS", "tp53_score", "rppa_ddr_score"):
        if col in fp.columns:
            feat[col] = fp[col]

    # 1. LOH-matched sequence-level signature tests (ZERO copy-number circularity!)
    seg = load_segments()
    by_chrom = {c: g for c, g in seg.groupby("chrom")}
    cancer_s = samples["cancer"]
    hr_core = ["BRCA1", "BRCA2", "PALB2", "RAD51C", "RAD51D", "BRIP1"]
    hr_other = ["ATM", "CHEK2", "NBN", "FANCA", "FANCM"]
    mmr_genes = ["MLH1", "MSH2", "MSH6", "PMS2"]
    hr_core_pats = set(c_plp[c_plp["gene"].isin(hr_core)]["patient"])

    loh_match_specs = [
        ("HR_strong", hr_core, "id6_log_count", "ID6 microhomology deletions (log count)"),
        ("HR_strong", hr_core, "SBS3_frac", "COSMIC SBS3 (HRD) fraction"),
        ("HR_strong", hr_core, "SBS3_log", "COSMIC SBS3 (log mutations)"),
        ("HR_other", hr_other, "id6_log_count", "ID6 microhomology deletions (log count)"),
        ("HR_other", hr_other, "SBS3_frac", "COSMIC SBS3 (HRD) fraction"),
        ("MMR", mmr_genes, "msi_indel_log_count", "MSI 1-bp homopolymer indels (ID1/2 log count)"),
        ("MMR", mmr_genes, "SBS_MMR_frac", "COSMIC MMR SBS6/15/20/21/26/44 fraction"),
        ("MMR", mmr_genes, "SBS_MMR_log", "COSMIC MMR SBS (log mutations)"),
    ]
    lm_rows = []
    for set_name, genes, col, label in loh_match_specs:
        y = residual_z(samples, feat[col])
        c = c_plp[c_plp["gene"].isin(genes)].drop_duplicates(["patient", "gene"])
        if set_name == "HR_other":
            c = c[~c["patient"].isin(hr_core_pats)]
        excl_pool = set(c["patient"]) | (hr_core_pats if set_name == "HR_other" else set())
        rec = []
        for (chrom, pos), g in c.groupby(["chrom", "pos"]):
            sc = by_chrom.get(chrom)
            if sc is None:
                continue
            hit = sc[(sc["start"] <= pos) & (sc["end"] >= pos)]
            loh = hit.set_index("patient")["is_loh"]
            loh = loh[~loh.index.duplicated()].astype(bool)
            for pat in g["patient"]:
                if pat not in loh.index or pd.isna(y.get(pat)):
                    continue
                others = [p for p in cancer_s.index[cancer_s == cancer_s[pat]] if p not in excl_pool and p in loh.index and pd.notna(y[p])]
                lo = loh.reindex(others)
                same = y[lo.index[lo == loh[pat]]]
                if len(same) < 5:
                    continue
                rec.append({"patient": pat, "loh": bool(loh[pat]), "y": float(y[pat]), "ref_same": float(same.mean())})
        rdf = pd.DataFrame(rec).sort_values("loh", ascending=False).drop_duplicates("patient")
        for state, grp in rdf.groupby("loh"):
            exc = grp["y"] - grp["ref_same"]
            t = stats.ttest_1samp(exc, 0.0)
            lm_rows.append({
                "gene_set": set_name,
                "signature": col,
                "label": label,
                "carrier_group": "LOH at locus" if state else "no LOH at locus",
                "carriers": int(len(grp)),
                "mean_z_carriers": float(grp["y"].mean()),
                "mean_z_noncarriers_same_loh": float(grp["ref_same"].mean()),
                "matched_excess": float(exc.mean()),
                "se": float(exc.std(ddof=1) / np.sqrt(len(grp))),
                "p": float(t.pvalue),
            })
    lm_df = pd.DataFrame(lm_rows)
    if len(lm_df):
        lm_df["fdr"] = bh_fdr(lm_df["p"].to_numpy())
    lm_df.to_csv(RESULTS / f"A6c_loh_matched_signatures_{args.tag}.tsv", sep="\t", index=False)

    # 2. Pathway & DDR footprint regression across key gene groups (adjusted for cancer & purity)
    eff_specs = [
        ("HR_strong (all)", hr_core, ["SBS3_frac", "SBS3_log", "id6_log_count", "PARPi7", "RPS"]),
        ("HR_other (all)", hr_other, ["SBS3_frac", "id6_log_count", "PARPi7", "RPS"]),
        ("MMR (all)", mmr_genes, ["msi_indel_log_count", "msi_indel_frac", "SBS_MMR_frac", "SBS_MMR_log"]),
        ("TP53", ["TP53"], ["tp53_score", "rppa_ddr_score", "SBS3_frac", "id6_log_count"]),
        ("CDKN2A", ["CDKN2A"], ["SBS_UV_frac"]),
        ("ATM", ["ATM"], ["SBS3_frac", "id6_log_count", "PARPi7", "RPS"]),
        ("CHEK2", ["CHEK2"], ["SBS3_frac", "id6_log_count", "PARPi7", "RPS"]),
    ]
    mat = carrier_matrix(c_plp, sorted(load_panel()["gene"])).reindex(samples.index, fill_value=False)
    eff_rows = []
    for label, genes, cols in eff_specs:
        present = [g for g in genes if g in mat.columns]
        is_c = mat[present].any(axis=1)
        if label.startswith("HR_other"):
            is_c = is_c & ~samples.index.isin(hr_core_pats)
        for col in cols:
            if col not in feat.columns:
                continue
            y = feat[col].groupby(cancer_s).transform(lambda s: (s - s.mean()) / (s.std(ddof=0) if s.std(ddof=0) > 0 else np.nan))
            m = y.notna() & samples["abs_purity"].notna()
            if label.startswith("HR_other"):
                m = m & ~samples.index.isin(hr_core_pats)
            if is_c[m].sum() < 4:
                continue
            X = pd.DataFrame({"carrier": is_c[m].astype(float), "purity": samples.loc[m, "abs_purity"]})
            X = pd.concat([X, pd.get_dummies(samples.loc[m, "cancer"], drop_first=True).astype(float)], axis=1)
            fit = sm.OLS(y[m], sm.add_constant(X)).fit(cov_type="HC3")
            eff_rows.append({
                "gene_set": label,
                "signature": col,
                "carriers": int(is_c[m].sum()),
                "beta_z": float(fit.params["carrier"]),
                "se": float(fit.bse["carrier"]),
                "p": float(fit.pvalues["carrier"]),
            })
    eff_df = pd.DataFrame(eff_rows)
    if len(eff_df):
        eff_df["fdr"] = bh_fdr(eff_df["p"].to_numpy())
    eff_df.to_csv(RESULTS / f"A6c_signature_effects_{args.tag}.tsv", sep="\t", index=False)

    # 3. Targeted Mechanism & Monoallelic Controversy Diagnostics:
    #    MMR non-LOH decomposition, POLE/POLD1 domain vs off-mechanism, MUTYH SBS36, NTHL1 SBS30, MBD4 CpG>T, NBN 657del5 ID6/SBS3
    rec_rows = []

    def test_group(name: str, pats: set[str], col: str, bg_excl: set[str] | None = None,
                   cancers_only: list[str] | None = None, min_sbs: int = 0) -> None:
        if col not in feat.columns:
            return
        y = feat[col].groupby(cancer_s).transform(lambda s: (s - s.mean()) / (s.std(ddof=0) if s.std(ddof=0) > 0 else np.nan))
        m = y.notna() & samples["abs_purity"].notna()
        if min_sbs > 0:
            m = m & (sigs["sbs_total"].fillna(0) >= min_sbs)
        if cancers_only:
            m = m & cancer_s.isin(cancers_only)
        if bg_excl:
            m = m & (~samples.index.isin(bg_excl - pats))
        is_c = samples.index.isin(pats)
        n_c = int(is_c[m].sum())
        if n_c < 2:
            rec_rows.append({"test": name, "signature": col, "carriers": n_c,
                             "mean_raw": float(feat.loc[m & is_c, col].mean()) if n_c else np.nan,
                             "median_raw": float(feat.loc[m & is_c, col].median()) if n_c else np.nan,
                             "mean_noncarrier_raw": float(feat.loc[m & ~is_c, col].mean()),
                             "beta_z": np.nan, "se": np.nan, "p": np.nan, "p_mwu": np.nan, "p_perm": np.nan})
            return
        cancers_with = samples.loc[m & is_c, "cancer"].unique()
        m2 = m & samples["cancer"].isin(cancers_with)
        X = pd.DataFrame({"carrier": is_c[m2].astype(float), "purity": samples.loc[m2, "abs_purity"]})
        if len(cancers_with) > 1:
            X = pd.concat([X, pd.get_dummies(samples.loc[m2, "cancer"], drop_first=True).astype(float)], axis=1)
        fit = sm.OLS(y[m2], sm.add_constant(X)).fit(cov_type="HC3")
        # Non-parametric cancer-standardized Mann-Whitney U + exact within-cancer permutation test (2,000 draws; valid at small N & heavy skew!)
        yc = y[m2 & is_c].to_numpy(float)
        yn = y[m2 & ~is_c].to_numpy(float)
        p_mwu = float(stats.mannwhitneyu(yc, yn, alternative="two-sided").pvalue)
        rng = np.random.default_rng(20261202)
        obs_stat = float(yc.mean() - yn.mean())
        can_m2 = samples.loc[m2, "cancer"].to_numpy()
        y_m2 = y[m2].to_numpy(float)
        c_m2 = is_c[m2]
        perm_ge = 0
        n_perm = 2000
        strata_idx = [(np.where(can_m2 == c_)[0], int(c_m2[can_m2 == c_].sum())) for c_ in cancers_with]
        n_tot = len(y_m2)
        for _ in range(n_perm):
            sel = np.zeros(n_tot, dtype=bool)
            for idx_s, k_s in strata_idx:
                if k_s > 0:
                    sel[rng.choice(idx_s, size=k_s, replace=False)] = True
            diff = float(y_m2[sel].mean() - y_m2[~sel].mean())
            if abs(diff) >= abs(obs_stat) - 1e-12:
                perm_ge += 1
        p_perm = float((perm_ge + 1) / (n_perm + 1))
        rec_rows.append({
            "test": name,
            "signature": col,
            "carriers": n_c,
            "mean_raw": float(feat.loc[m2 & is_c, col].mean()),
            "median_raw": float(feat.loc[m2 & is_c, col].median()),
            "mean_noncarrier_raw": float(feat.loc[m2 & ~is_c, col].mean()),
            "beta_z": float(fit.params["carrier"]),
            "se": float(fit.bse["carrier"]),
            "p": float(fit.pvalues["carrier"]),
            "p_mwu": p_mwu,
            "p_perm": p_perm,
        })

    # MMR non-LOH decomposition: split MMR P/LP into LOH, somatic-hit-only (no LOH), MLH1-methylated-only, and no-detected-2nd-hit
    sh_mmr = sh_plp[sh_plp["gene"].isin(mmr_genes)].copy()
    sh_mmr["mlh1_epi"] = pd.array([bool(epi.at[p, "MLH1"] >= 0.5) if (p in epi.index and "MLH1" in epi.columns and pd.notna(epi.at[p, "MLH1"])) else pd.NA
                                   for p in sh_mmr["patient"]], dtype="boolean")
    # LOH, the somatic hit and MLH1 methylation are three-valued (True / False / unknown when the tumor has no copy-number segment, no MC3
    # callset or no methylation value). A "no LOH", "no somatic hit" or "not methylated" group needs the assay to have been informative:
    # unknown belongs to no group, but those carriers are still carriers and stay out of the non-carrier background.
    loh_yes, loh_no = sh_mmr["loh"].eq(True), sh_mmr["loh"].eq(False)
    som_yes, som_no = sh_mmr["somatic_hit"].eq(True), sh_mmr["somatic_hit"].eq(False)
    mmr_loh = set(sh_mmr[loh_yes]["patient"])
    mmr_som_noloh = set(sh_mmr[loh_no & som_yes]["patient"])
    epi_yes, epi_no = sh_mmr["mlh1_epi"].eq(True), sh_mmr["mlh1_epi"].eq(False)
    mmr_epi_noloh = set(sh_mmr[loh_no & som_no & epi_yes]["patient"])
    mmr_none = set(sh_mmr[loh_no & som_no & epi_no]["patient"])
    mmr_all = set(sh_mmr["patient"])
    for lbl, pset in [("MMR: with LOH", mmr_loh), ("MMR: no LOH, with somatic 2nd hit", mmr_som_noloh),
                      ("MMR: no LOH/SNV, MLH1 methylated", mmr_epi_noloh), ("MMR: no detected 2nd hit", mmr_none)]:
        for col in ("msi_indel_log_count", "SBS_MMR_frac"):
            test_group(lbl, pset, col, bg_excl=mmr_all)

    # POLE / POLD1 on-mechanism (exonuclease) vs off-mechanism (LoF / outside domain)
    pole_on = set(c_plp[c_plp["gene"].isin(["POLE", "POLD1"])]["patient"])
    pole_off = set(c_off[c_off["gene"].isin(["POLE", "POLD1"])]["patient"])
    for lbl, pset in [("POLE/POLD1 exonuclease (on-mechanism)", pole_on), ("POLE/POLD1 LoF/outside-domain (off-mechanism)", pole_off)]:
        test_group(lbl, pset, "SBS_POLE_frac", bg_excl=pole_on | pole_off)
        test_group(lbl, pset, "SBS_POLE_log", bg_excl=pole_on | pole_off)

    # MUTYH monoallelic (all, with LOH, without LOH) -> SBS36 & mutyh_ca_frac
    sh_mutyh = sh_plp[sh_plp["gene"] == "MUTYH"]
    mutyh_all = set(c_plp[c_plp["gene"] == "MUTYH"]["patient"])
    mutyh_loh = set(sh_mutyh[sh_mutyh["loh"].eq(True)]["patient"])
    mutyh_noloh = set(sh_mutyh[sh_mutyh["loh"].eq(False)]["patient"])  # known absence only: unknown LOH is in neither group
    for lbl, pset in [("MUTYH monoallelic (all)", mutyh_all), ("MUTYH with 1p34 LOH", mutyh_loh), ("MUTYH without LOH", mutyh_noloh)]:
        test_group(lbl, pset, "SBS36_frac", bg_excl=mutyh_all)
        test_group(lbl, pset, "mutyh_ca_frac", bg_excl=mutyh_all)
    # High-mutation-count sensitivity (>=50 SNVs) guarding against NNLS signature bleeding
    test_group("MUTYH with 1p34 LOH (>=50 SNVs)", mutyh_loh, "SBS36_frac", bg_excl=mutyh_all, min_sbs=50)
    test_group("MUTYH with 1p34 LOH (>=50 SNVs)", mutyh_loh, "mutyh_ca_frac", bg_excl=mutyh_all, min_sbs=50)

    # NTHL1 monoallelic (all, with LOH) -> SBS30
    sh_nthl1 = sh_plp[sh_plp["gene"] == "NTHL1"]
    nthl1_all = set(c_plp[c_plp["gene"] == "NTHL1"]["patient"])
    nthl1_loh = set(sh_nthl1[sh_nthl1["loh"].eq(True)]["patient"])
    for lbl, pset in [("NTHL1 monoallelic (all)", nthl1_all), ("NTHL1 with 16p13 LOH", nthl1_loh)]:
        test_group(lbl, pset, "SBS30_frac", bg_excl=nthl1_all)

    # MBD4 (all, with LOH) -> CpG>TpG (SBS1 & cpg_ct_frac)
    sh_mbd4 = sh_plp[sh_plp["gene"] == "MBD4"]
    mbd4_all = set(c_plp[c_plp["gene"] == "MBD4"]["patient"])
    mbd4_loh = set(sh_mbd4[sh_mbd4["loh"].eq(True)]["patient"])
    for lbl, pset in [("MBD4 P/LP (all)", mbd4_all), ("MBD4 with 3q21 LOH", mbd4_loh)]:
        test_group(lbl, pset, "cpg_ct_frac", bg_excl=mbd4_all)
        test_group(lbl, pset, "SBS1_frac", bg_excl=mbd4_all)

    # NBN c.657_661del amplified-LOH vs other NBN on ID6 & SBS3 & HRD
    nbn_657 = set(c_plp[(c_plp["gene"] == "NBN") & c_plp["hgvsc"].fillna("").str.contains("c.657_661del")]["patient"])
    sh_nbn = sh_plp[sh_plp["gene"] == "NBN"]
    nbn_657_loh = nbn_657 & set(sh_nbn[sh_nbn["loh"].eq(True)]["patient"])
    for lbl, pset in [("NBN c.657_661del (all)", nbn_657), ("NBN c.657_661del with 8q21 LOH", nbn_657_loh)]:
        for col in ("id6_log_count", "SBS3_frac"):
            test_group(lbl, pset, col, bg_excl=hr_core_pats | nbn_657)

    rec_df = pd.DataFrame(rec_rows)
    if len(rec_df):
        for pcol, fcol in (("p_perm", "fdr_perm"), ("p_mwu", "fdr_mwu")):
            ok = rec_df[pcol].notna()
            rec_df[fcol] = np.nan
            if ok.any():
                rec_df.loc[ok, fcol] = bh_fdr(rec_df.loc[ok, pcol].to_numpy())
    rec_df.to_csv(RESULTS / f"A6c_recessive_mechanism_signatures_{args.tag}.tsv", sep="\t", index=False)

    # MMR per-gene LOH vs somatic breakdown
    mmr_decomp = {
        "n_mmr_loh": int(len(mmr_loh)),
        "n_mmr_somatic_hit_only_noloh": int(len(mmr_som_noloh)),
        "n_mmr_mlh1_epi_only_noloh": int(len(mmr_epi_noloh)),
        "n_mmr_no_detected_2nd_hit": int(len(mmr_none)),
        "n_mmr_unclassified_unknown_assay": int(len(mmr_all - mmr_loh - mmr_som_noloh - mmr_epi_noloh - mmr_none)),
        "msi_high_gt10_hp_indels_by_group": {
            "loh": int((sigs.loc[list(mmr_loh), "indel_1bp_hp_count"] >= 10).sum()),
            "somatic_hit_only": int((sigs.loc[list(mmr_som_noloh), "indel_1bp_hp_count"] >= 10).sum()),
            "mlh1_epi_only": int((sigs.loc[list(mmr_epi_noloh), "indel_1bp_hp_count"] >= 10).sum()),
            "no_detected_2nd_hit": int((sigs.loc[list(mmr_none), "indel_1bp_hp_count"] >= 10).sum()),
        },
        "msi_high_rate_noncarriers": float((sigs.loc[~samples.index.isin(mmr_all), "indel_1bp_hp_count"] >= 10).mean()),
    }
    summary = {
        "cases_with_mc3_signatures": int(sigs["sbs_total"].notna().sum()),
        "cases_with_ge15_sbs_for_nnls": int(sigs["SBS3_frac"].notna().sum()),
        "median_sbs_cosine": float(sigs["sbs_cosine"].median()),
        "mmr_non_loh_decomposition": mmr_decomp,
        "loh_matched_signatures": lm_rows,
        "recessive_and_mechanism_tests": rec_rows,
    }
    write_json(RESULTS / f"A6c_summary_{args.tag}.json", summary)
    print("=== A6c LOH-Matched Sequence Signatures (ID6, SBS3, MSI, SBS_MMR) ===")
    print(lm_df.round(4).to_string(index=False))
    print("\n=== A6c Recessive & Mechanism Signatures ===")
    print(rec_df.round(4).to_string(index=False))
    print("\n=== MMR Non-LOH Decomposition ===")
    print(json.dumps(mmr_decomp, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
