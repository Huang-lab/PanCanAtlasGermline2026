#!/usr/bin/env python3
"""A4d: Epigenetic promoter silencing, three-mechanism Knudson inactivation, and phenocopy-cleaned HRD/DDR footprints.

Parses the PanCanAtlas DDR Data Resource (Knijnenburg et al., Cell Reports 2018; already in data/public/pancanatlas_ancillary/)
matching each patient's chosen tumor sample type (scripts/tumor_sample.py), caches per-case tables into gitignored
analysis/tables/ddr_epigenetic.parquet, ddr_deep_deletions.parquet and ddr_footprints.parquet (rebuilt when the panel genes or the
workbook change, keyed by analysis/tables/ddr_cache.key), and evaluates:

  1. Mutual exclusivity between germline P/LP variants and somatic promoter hypermethylation across the 57 assayed
     panel DDR genes (primary dominant genes, recessive genes, the methylation-active genes BRCA1/RAD51C/MLH1, gene by gene, the
     canonical gene-cancer pairs, and VUS and benign negative controls).
  2. Three-mechanism somatic inactivation (LOH OR somatic SNV/indel OR somatic deep deletion/epigenetic silencing) for the primary
     dominant set, the core HR genes, the MMR genes, each MMR gene, and BRCA1 in OV and BRCA, RAD51C in OV.
  3. Phenocopy-cleaned LOH-matched HRD, PARPi7, and RPS shifts (excluding somatically BRCA1/RAD51C-methylated or
     somatically HR-mutated/deleted tumors from the non-carrier reference pool).

Usage: python3 -I analysis/A4d_epigenetic_three_hit.py [--tag main]
Outputs (aggregate only, no case identifiers):
  results/A4d_epigenetic_exclusivity_<tag>.tsv
  results/A4d_three_hit_summary_<tag>.tsv
  results/A4d_phenocopy_clean_hrd_<tag>.tsv
  results/A4d_summary_<tag>.json
"""
from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))
from common import MIN_PUBLIC_COUNT, RARE_AF, RESULTS, TABLES, load_carriers, load_panel, load_samples, residual_z, write_json  # noqa: E402
from seg_lib import load_segments  # noqa: E402
from stats_lib import bh_fdr, poisson_binomial_sf  # noqa: E402
from tumor_sample import sample_type, tumor_sample_types, types_for_file  # noqa: E402

DDR_XLSX = ROOT / "data/public/pancanatlas_ancillary/TCGA_DDR_Data_Resources.xlsx"
EPI_CACHE = TABLES / "ddr_epigenetic.parquet"
DEL_CACHE = TABLES / "ddr_deep_deletions.parquet"
FP_CACHE = TABLES / "ddr_footprints.parquet"
CACHE_KEY = TABLES / "ddr_cache.key"
CACHE_FORMAT = "1"  # bump when the parsing of the workbook changes
MIN_COUNT = MIN_PUBLIC_COUNT  # a group with fewer carriers than this is dropped from the public tables

OLD_TO_NEW = {
    "MRE11A": "MRE11",
    "RAD51L3": "RAD51D",
    "RAD51L1": "RAD51B",
    "BTBD12": "SLX4",
    "C1orf124": "SPRTN",
    "EFTUD1": "EFL1",
    "RNASEN": "DROSHA",
}


def _parse_ddr_matrix(wb: openpyxl.Workbook, sheet: str, chosen_types: dict[str, str], panel_genes: set[str]) -> pd.DataFrame:
    """Parse a binary gene x sample matrix sheet from TCGA_DDR_Data_Resources.xlsx aligned to chosen tumor sample type."""
    ws = wb[sheet]
    rows = ws.iter_rows(values_only=True)
    header = next(rows)
    _cancer_row = next(rows)
    barcodes = [str(b) for b in header[2:]]
    file_types = types_for_file(chosen_types, sorted(barcodes))
    keep_idx: list[int] = []
    keep_pats: list[str] = []
    seen: set[str] = set()
    for i, bc in enumerate(barcodes):
        pat = bc[:12]
        if sample_type(bc) == file_types.get(pat) and pat not in seen:
            seen.add(pat)
            keep_idx.append(i + 2)
            keep_pats.append(pat)

    data: dict[str, np.ndarray] = {}
    for row in rows:
        sym = row[1]
        if not sym:
            continue
        gene = OLD_TO_NEW.get(str(sym).strip(), str(sym).strip())
        if gene not in panel_genes:
            continue
        vals = np.array([np.nan if row[j] is None or row[j] == "" or str(row[j]).upper() == "NA" else float(row[j]) for j in keep_idx], dtype=float)
        data[gene] = vals
    df = pd.DataFrame(data, index=keep_pats)
    df.index.name = "patient"
    return df


def _parse_ddr_footprints(wb: openpyxl.Workbook, chosen_types: dict[str, str]) -> pd.DataFrame:
    """Parse the DDR footprints sheet (PARPi7, RPS, tp53_score, rppa_ddr_score, mutSig1-21, etc.)."""
    ws = wb["DDR footprints"]
    rows = ws.iter_rows(values_only=True)
    hdr0 = next(rows)
    _desc = next(rows)
    _dtype = next(rows)
    hdr3 = next(rows)
    cols = [str(h3 if h3 is not None else h0).strip() for h0, h3 in zip(hdr0, hdr3)]
    recs = []
    for r in rows:
        if r[0] is None or r[1] is None:
            continue
        recs.append(r[: len(cols)])
    df = pd.DataFrame(recs, columns=cols)
    bc_col = "TCGA sample barcode"
    df["patient"] = df[bc_col].astype(str).str.slice(0, 12)
    file_types = types_for_file(chosen_types, sorted(df[bc_col].astype(str).unique()))
    df["is_chosen"] = [sample_type(b) == file_types.get(str(b)[:12]) for b in df[bc_col].astype(str)]
    df = df[df["is_chosen"]].drop_duplicates("patient").drop(columns=["is_chosen"]).set_index("patient")
    num_cols = [c for c in df.columns if c not in ("patient_barcode", bc_col, "disease", "subtype")]
    for c in num_cols:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def _cache_key(panel_genes: set[str]) -> str:
    """What the caches are built from: the panel genes they are restricted to, the workbook they parse and the parsing code."""
    h = hashlib.sha256()
    h.update(CACHE_FORMAT.encode())
    h.update("\n".join(sorted(panel_genes)).encode())
    h.update(str(DDR_XLSX.stat().st_size).encode())
    return h.hexdigest()


def load_or_build_ddr_tables(panel_genes: set[str], rebuild: bool = False) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """The DDR tables of the panel genes, from the caches when they were built from the same panel, workbook and parsing code."""
    key = _cache_key(panel_genes)
    caches = (EPI_CACHE, DEL_CACHE, FP_CACHE)
    if not rebuild and all(c.exists() for c in caches) and CACHE_KEY.exists() and CACHE_KEY.read_text().strip() == key:
        return pd.read_parquet(EPI_CACHE), pd.read_parquet(DEL_CACHE), pd.read_parquet(FP_CACHE)
    chosen = tumor_sample_types()
    wb = openpyxl.load_workbook(DDR_XLSX, read_only=True)
    epi = _parse_ddr_matrix(wb, "DDR epigenetic silencing", chosen, panel_genes)
    dels = _parse_ddr_matrix(wb, "DDR deep deletions", chosen, panel_genes)
    fp = _parse_ddr_footprints(wb, chosen)
    wb.close()
    for df, path in ((epi, EPI_CACHE), (dels, DEL_CACHE), (fp, FP_CACHE)):
        tmp = path.with_suffix(".parquet.tmp")
        df.to_parquet(tmp)
        tmp.replace(path)
    CACHE_KEY.write_text(key + "\n")
    return epi, dels, fp


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="main")
    ap.add_argument("--rebuild-cache", action="store_true")
    args = ap.parse_args()

    samples = load_samples().set_index("patient")
    panel = load_panel().set_index("gene")
    panel_genes = set(panel.index)
    epi, dels, fp = load_or_build_ddr_tables(panel_genes, rebuild=args.rebuild_cache)
    assert epi.shape[1] == 57, f"the group labels say 57 DDR genes, the tables hold {epi.shape[1]}"
    epi = epi.reindex(samples.index)
    dels = dels.reindex(samples.index)
    fp = fp.reindex(samples.index)

    carriers = load_carriers()
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    c_qc = carriers[carriers["qc_pass"].astype(bool) & rare & carriers["patient"].isin(samples.index) & carriers["gene"].isin(epi.columns)].copy()
    c_qc["primary"] = c_qc["gene"].map(panel["primary"]).fillna(False).astype(bool)
    c_qc["moi_class"] = c_qc["gene"].map(panel["moi_class"])

    # Precompute non-carrier cancer-specific epigenetic silencing rate per gene (excluding P/LP carriers of that gene)
    plp_by_gene = c_qc[c_qc["tier"] == "P/LP"].groupby("gene")["patient"].apply(set).to_dict()
    cancer_s = samples["cancer"]

    def epi_test(sub: pd.DataFrame, label: str, scope: str) -> dict | None:
        sub = sub.drop_duplicates(["patient", "gene"])
        obs_vals = []
        exp_probs = []
        for r in sub.itertuples():
            g, pat = r.gene, r.patient
            val = epi.at[pat, g] if g in epi.columns else np.nan
            if pd.isna(val):
                continue
            can = cancer_s.at[pat]
            excl = plp_by_gene.get(g, set())
            nonc_mask = (cancer_s == can) & (~samples.index.isin(excl))
            bg = epi.loc[nonc_mask, g].dropna()
            if len(bg) < 10:
                continue
            obs_vals.append(int(val >= 0.5))
            exp_probs.append(float((bg >= 0.5).mean()))
        if len(obs_vals) < MIN_COUNT:
            return None
        obs = int(sum(obs_vals))
        exp = float(sum(exp_probs))
        n = len(obs_vals)
        # Depletion (mutual exclusivity) one-sided p-value: P(X <= obs) via exact Poisson-binomial
        p_depl = 1.0 - poisson_binomial_sf(obs + 1, np.array(exp_probs)) if obs < n else 1.0
        # Enrichment one-sided p-value: P(X >= obs)
        p_enr = poisson_binomial_sf(obs, np.array(exp_probs)) if obs > 0 else 1.0
        return {
            "scope": scope,
            "group": label,
            "carriers_assayed": n,
            "observed_methylated": obs,
            "expected_methylated": exp,
            "obs_rate": obs / n,
            "exp_rate": exp / n,
            "obs_over_exp": (obs / exp) if exp > 0 else np.nan,
            "p_mutual_exclusivity": float(min(max(p_depl, 0.0), 1.0)),
            "p_enrichment": float(min(max(p_enr, 0.0), 1.0)),
        }

    excl_rows = []
    # 1. Class-level comparisons across 57 DDR panel genes
    for tier_lbl, mask in [
        ("Primary AD P/LP (all 57 DDR)", c_qc["primary"] & (c_qc["tier"] == "P/LP")),
        ("Primary AD P/LP (methylation-active: BRCA1, RAD51C, MLH1)", c_qc["gene"].isin(["BRCA1", "RAD51C", "MLH1"]) & (c_qc["tier"] == "P/LP")),
        ("Primary AD VUS_PRI (methylation-active: BRCA1, RAD51C, MLH1)", c_qc["gene"].isin(["BRCA1", "RAD51C", "MLH1"]) & (c_qc["tier"] == "VUS_PRI")),
        ("Primary AD VUS (methylation-active: BRCA1, RAD51C, MLH1)", c_qc["gene"].isin(["BRCA1", "RAD51C", "MLH1"]) & (c_qc["tier"] == "VUS")),
        ("Primary AD Benign 2* (methylation-active: BRCA1, RAD51C, MLH1)", c_qc["gene"].isin(["BRCA1", "RAD51C", "MLH1"]) & (c_qc["tier"] == "B/LB")),
        ("Primary AD VUS (all 57 DDR)", c_qc["primary"] & (c_qc["tier"] == "VUS")),
        ("Primary AD Benign 2* (all 57 DDR)", c_qc["primary"] & (c_qc["tier"] == "B/LB")),
        ("Recessive AR P/LP (all 57 DDR)", (c_qc["moi_class"] == "AR") & (c_qc["tier"] == "P/LP")),
    ]:
        res = epi_test(c_qc[mask], tier_lbl, "class")
        if res:
            excl_rows.append(res)

    # 2. Gene-level across genes with expected methylated >= 0.25 in P/LP
    gene_rows = []
    for g in sorted(epi.columns):
        sub = c_qc[(c_qc["gene"] == g) & (c_qc["tier"] == "P/LP")]
        if len(sub) < MIN_COUNT:
            continue
        res = epi_test(sub, g, "gene")
        if res and res["expected_methylated"] >= 0.25:
            gene_rows.append(res)
    if gene_rows:
        g_df = pd.DataFrame(gene_rows)
        g_df["fdr_mutual_exclusivity"] = bh_fdr(g_df["p_mutual_exclusivity"].to_numpy())
        excl_rows.extend(g_df.to_dict("records"))

    # 3. Specific canonical methylated gene-cancer pairs (BRCA1-OV, BRCA1-BRCA, RAD51C-OV, MLH1-UCEC, MLH1-COAD, MLH1-STAD)
    c_qc_can = c_qc.assign(cancer=c_qc["patient"].map(cancer_s))
    for g, can in [("BRCA1", "OV"), ("BRCA1", "BRCA"), ("RAD51C", "OV"), ("MLH1", "UCEC"), ("MLH1", "COAD"), ("MLH1", "STAD"), ("MLH1", "READ")]:
        for tier in ("P/LP", "VUS"):
            sub = c_qc_can[(c_qc_can["gene"] == g) & (c_qc_can["cancer"] == can) & (c_qc_can["tier"] == tier)]
            if len(sub) >= MIN_COUNT:
                res = epi_test(sub, f"{g}:{can}:{tier}", "gene_cancer")
                if res:
                    excl_rows.append(res)

    excl_df = pd.DataFrame(excl_rows)
    excl_df.to_csv(RESULTS / f"A4d_epigenetic_exclusivity_{args.tag}.tsv", sep="\t", index=False)

    # 4. Three-mechanism somatic inactivation (LOH, somatic SNV, somatic deep deletion, somatic epigenetic silencing)
    sh = pd.read_csv(RESULTS / f"A4_second_hits_{args.tag}.tsv", sep="\t")
    sh = sh[(sh["tier"] == "P/LP") & sh["gene"].isin(epi.columns) & sh["patient"].isin(samples.index)].copy()
    sh = sh.sort_values(["loh", "somatic_hit"], ascending=False, na_position="last", kind="mergesort").drop_duplicates(["patient", "gene"])
    sh["epi_silenced"] = [epi.at[p, g] if (p in epi.index and g in epi.columns) else np.nan for p, g in zip(sh["patient"], sh["gene"])]
    sh["deep_del"] = [dels.at[p, g] if (p in dels.index and g in dels.columns) else np.nan for p, g in zip(sh["patient"], sh["gene"])]
    sh["primary"] = sh["gene"].map(panel["primary"]).fillna(False).astype(bool)

    th_rows = []
    specs = [
        ("Primary AD DDR P/LP (pan-cancer)", sh["primary"]),
        ("Core HR (BRCA1/2, PALB2, RAD51C/D, BRIP1)", sh["gene"].isin(["BRCA1", "BRCA2", "PALB2", "RAD51C", "RAD51D", "BRIP1"])),
        ("MMR (MLH1, MSH2, MSH6, PMS2)", sh["gene"].isin(["MLH1", "MSH2", "MSH6", "PMS2"])),
        ("BRCA1 in OV", (sh["gene"] == "BRCA1") & (sh["cancer"] == "OV")),
        ("BRCA1 in BRCA", (sh["gene"] == "BRCA1") & (sh["cancer"] == "BRCA")),
        ("RAD51C in OV", (sh["gene"] == "RAD51C") & (sh["cancer"] == "OV")),
        ("MLH1 (all cancers)", sh["gene"] == "MLH1"),
        ("MSH2 (all cancers)", sh["gene"] == "MSH2"),
        ("MSH6 (all cancers)", sh["gene"] == "MSH6"),
        ("PMS2 (all cancers)", sh["gene"] == "PMS2"),
    ]
    for label, m in specs:
        sub = sh[m]
        assayed = sub[sub["has_seg"].astype(bool) & sub["mc3_sequenced"].astype(bool) & sub["epi_silenced"].notna()]
        if len(assayed) < MIN_COUNT:
            continue
        loh_n = int(assayed["loh"].fillna(False).astype(bool).sum())
        som_n = int(assayed["somatic_hit"].fillna(False).astype(bool).sum())
        epi_n = int((assayed["epi_silenced"] >= 0.5).sum())
        del_n = int((assayed["deep_del"].fillna(0) >= 0.5).sum())
        bi_2 = (assayed["loh"].fillna(False).astype(bool) | assayed["somatic_hit"].fillna(False).astype(bool))
        bi_3 = bi_2 | (assayed["epi_silenced"] >= 0.5) | (assayed["deep_del"].fillna(0) >= 0.5)
        th_rows.append({
            "group": label,
            "n_tri_assayed": int(len(assayed)),
            "loh_n": loh_n,
            "somatic_snv_n": som_n,
            "epigenetic_silencing_n": epi_n,
            "deep_deletion_n": del_n,
            "biallelic_2hit_n": int(bi_2.sum()),
            "biallelic_2hit_rate": float(bi_2.mean()),
            "biallelic_3mech_n": int(bi_3.sum()),
            "biallelic_3mech_rate": float(bi_3.mean()),
            "additional_by_epi_or_del": int((bi_3 & ~bi_2).sum()),
        })
    th_df = pd.DataFrame(th_rows)
    th_df.to_csv(RESULTS / f"A4d_three_hit_summary_{args.tag}.tsv", sep="\t", index=False)

    # 5. Phenocopy-cleaned LOH-matched HRD, PARPi7, and RPS
    # Restrict somatic HR mutation phenocopies strictly to somatic truncating/LoF mutations (excluding passenger
    # missense mutations in hypermutated MSI/POLE tumors), alongside BRCA1/RAD51C hypermethylation and deep deletions.
    mc3_som = pd.read_parquet(TABLES / "mc3_somatic.parquet")
    hr_core = ["BRCA1", "BRCA2", "PALB2", "RAD51C", "RAD51D", "BRIP1"]
    lof_vc = {"Frame_Shift_Del", "Frame_Shift_Ins", "Nonsense_Mutation", "Splice_Site", "Translation_Start_Site", "Nonstop_Mutation"}
    som_hr_lof_pats = set(mc3_som[mc3_som["Hugo_Symbol"].isin(hr_core) & mc3_som["Variant_Classification"].isin(lof_vc)]["patient"])
    epi_hr_pats = set(epi.index[(epi[["BRCA1", "RAD51C"]].fillna(0) >= 0.5).any(axis=1)])
    del_hr_pats = set(dels.index[(dels[[g for g in hr_core if g in dels.columns]].fillna(0) >= 0.5).any(axis=1)])
    hr_phenocopies = som_hr_lof_pats | epi_hr_pats | del_hr_pats

    seg = load_segments()
    by_chrom = {c: g for c, g in seg.groupby("chrom")}
    plp_rare = carriers[(carriers["tier"] == "P/LP") & carriers["qc_pass"].astype(bool) & rare & carriers["patient"].isin(samples.index)].copy()
    plp_rare["chrom"], plp_rare["pos"] = plp_rare["chrom37"].astype(str), plp_rare["pos37"].astype("int64")
    hr_strong_pats = set(plp_rare[plp_rare["gene"].isin(hr_core)]["patient"])

    outcomes = [
        ("hrd_score", "HRD score", samples["hrd_score"]),
        ("PARPi7", "PARPi-7 transcriptional signature", fp["PARPi7"]),
        ("RPS", "Repair Proficiency Score (negative = deficient)", fp["RPS"]),
        ("LOH_frac_altered", "Genome fraction LOH", fp["LOH_frac_altered"]),
    ]
    ph_rows = []
    c_hr = plp_rare[plp_rare["gene"].isin(hr_core)].drop_duplicates(["patient", "gene"])
    for out_key, out_lbl, raw_s in outcomes:
        y = residual_z(samples, raw_s)
        for clean_mode, excl_extra in [("all_noncarriers", set()), ("phenocopy_cleaned_noncarriers", hr_phenocopies)]:
            rec = []
            excl_pool = hr_strong_pats | excl_extra
            for (chrom, pos), g in c_hr.groupby(["chrom", "pos"]):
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
                ph_rows.append({
                    "outcome": out_key,
                    "label": out_lbl,
                    "reference_pool": clean_mode,
                    "carrier_group": "LOH at locus" if state else "no LOH at locus",
                    "carriers": int(len(grp)),
                    "mean_z_carriers": float(grp["y"].mean()),
                    "mean_z_ref_same_loh": float(grp["ref_same"].mean()),
                    "matched_excess": float(exc.mean()),
                    "se": float(exc.std(ddof=1) / np.sqrt(len(grp))),
                    "p": float(t.pvalue),
                })

    # Also measure how strongly somatic BRCA1/RAD51C methylation alone elevates HRD in non-carriers
    y_hrd = residual_z(samples, samples["hrd_score"])
    epi_nonc = epi_hr_pats - hr_strong_pats
    epi_hrd_diffs = []
    for pat in epi_nonc:
        if pd.isna(y_hrd.get(pat)):
            continue
        can = cancer_s.at[pat]
        ctrl = y_hrd[(cancer_s == can) & (~samples.index.isin(hr_strong_pats | hr_phenocopies))].dropna()
        if len(ctrl) >= 5:
            epi_hrd_diffs.append(float(y_hrd.at[pat] - ctrl.mean()))

    ph_df = pd.DataFrame(ph_rows)
    ph_df.to_csv(RESULTS / f"A4d_phenocopy_clean_hrd_{args.tag}.tsv", sep="\t", index=False)

    summary = {
        "ddr_panel_genes_assayed_epi": int(epi.shape[1]),
        "ddr_cases_assayed_epi": int(epi.notna().any(axis=1).sum()),
        "ddr_cases_assayed_footprints": int(fp["PARPi7"].notna().sum()),
        "hr_phenocopy_tumors_excluded": {
            "total_unique": int(len(hr_phenocopies)),
            "somatic_brca1_rad51c_methylated": int(len(epi_hr_pats)),
            "somatic_hr_lof_mutated": int(len(som_hr_lof_pats)),
            "somatic_hr_deep_deleted": int(len(del_hr_pats)),
        },
        "sporadic_brca1_rad51c_methylation_hrd_shift": {
            "n_tumors": int(len(epi_hrd_diffs)),
            "mean_diff_z": float(np.mean(epi_hrd_diffs)) if epi_hrd_diffs else np.nan,
            "se": float(np.std(epi_hrd_diffs, ddof=1) / np.sqrt(len(epi_hrd_diffs))) if len(epi_hrd_diffs) > 1 else np.nan,
            "p": float(stats.ttest_1samp(epi_hrd_diffs, 0.0).pvalue) if len(epi_hrd_diffs) > 1 else np.nan,
        },
        "exclusivity_highlights": excl_df[excl_df["scope"] == "class"].to_dict("records"),
        "three_hit_highlights": th_rows,
    }
    write_json(RESULTS / f"A4d_summary_{args.tag}.json", summary)
    print("=== A4d Epigenetic Exclusivity ===")
    print(excl_df.round(4).to_string(index=False))
    print("\n=== A4d Three-Hit Summary ===")
    print(th_df.round(4).to_string(index=False))
    print("\n=== A4d Phenocopy-Cleaned HRD/PARPi7/RPS ===")
    print(ph_df.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
