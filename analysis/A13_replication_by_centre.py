#!/usr/bin/env python3
"""A13: internal replication of the main tumor findings across sequencing centres.

No second germline-plus-tumor cohort is available, so the cases are split by sequencing centre, which separates different sequencing
sites, calling batches and tumors (cancer types are mostly single-centre, so the groups also differ in cancer mix):
    discovery group   centre 08 (Broad), 5,903 cases
    replication group centres 09 (WashU), 10 (Baylor) and the rest, 4,477 cases
Each finding is estimated strictly within its own centre group (recomputing non-carrier LOH baselines, within-cancer expression
percentiles, and phenotype z-scores inside the group, excluding cancers with < 10 cases in the split to prevent degenerate ranks)
so there is no cross-split leakage.

Outputs: results/A13_replication_by_centre.tsv, results/A13_summary.json
Usage: python3 -I analysis/A13_replication_by_centre.py
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import LOF_PATTERN, RARE_AF, RESULTS, TABLES, carrier_matrix, load_carriers, load_panel, load_samples, write_json  # noqa: E402
from seg_lib import baseline_loh, load_segments, state_at  # noqa: E402
from stats_lib import poisson_binomial_sf  # noqa: E402

GROUPS = {"discovery_08": ["08"], "replication_09_10_other": ["09", "10", "other"]}
HR_STRONG = ["BRCA1", "BRCA2", "PALB2", "RAD51C", "RAD51D", "BRIP1"]
MMR = ["MLH1", "MSH2", "MSH6", "PMS2", "EPCAM"]
MIN_CANCER_N = 10


def zwithin(df: pd.DataFrame, col: str, log: bool = False) -> pd.Series:
    v = np.log10(df[col] + 0.01) if log else df[col]
    sizes = df["cancer"].value_counts()
    keep = df["cancer"].isin(sizes[sizes >= MIN_CANCER_N].index)
    v = v.where(keep)
    return v.groupby(df["cancer"]).transform(lambda s: (s - s.mean()) / (s.std(ddof=0) if s.std(ddof=0) > 0 else np.nan))


def phenotype_shift(samples: pd.DataFrame, mat: pd.DataFrame, genes: list[str], col: str, log: bool = False) -> dict:
    carrier = mat[[g for g in genes if g in mat.columns]].any(axis=1).reindex(samples.index, fill_value=False)
    y = zwithin(samples.reset_index(), col, log).set_axis(samples.index)
    ok = y.notna() & samples["abs_purity"].notna()
    X = pd.DataFrame({"carrier": carrier[ok].astype(float), "purity": samples.loc[ok, "abs_purity"]})
    X = pd.concat([X, pd.get_dummies(samples.loc[ok, "cancer"], drop_first=True).astype(float)], axis=1)
    if carrier[ok].sum() < 5:
        return {"n_carriers": int(carrier[ok].sum()), "beta": np.nan, "se": np.nan, "p": np.nan}
    fit = sm.OLS(y[ok], sm.add_constant(X)).fit()
    return {"n_carriers": int(carrier[ok].sum()), "beta": float(fit.params["carrier"]), "se": float(fit.bse["carrier"]),
            "p": float(fit.pvalues["carrier"])}


def main() -> int:
    samples_all = load_samples().set_index("patient")
    panel = load_panel().set_index("gene")
    ad = sorted(panel.index[(panel["moi_class"] == "AD") & panel["established"]])
    tsg_ad = set(panel.index[(panel["moi_class"] == "AD") & panel["established"] & (panel["mechanism"] == "LoF")])
    carriers = load_carriers()
    rare = carriers["gnomad_max_af"].isna() | (carriers["gnomad_max_af"] <= RARE_AF)
    plp_tsg = carriers[(carriers["tier"] == "P/LP") & carriers["qc_pass"].astype(bool) & carriers["gene"].isin(tsg_ad) & rare].copy()
    plp_tsg["chrom"] = plp_tsg["chrom37"].astype(str)
    plp_tsg["pos"] = plp_tsg["pos37"].astype("int64")
    plp_tsg["truncating"] = plp_tsg["consequence"].fillna("").str.contains(LOF_PATTERN)
    mat_all = carrier_matrix(carriers, ad)
    seg_all = load_segments()
    expr_all = pd.read_parquet(TABLES / "expr_panel.parquet")
    expr_all = expr_all[~expr_all.index.duplicated()]

    rows = []
    for name, centres in GROUPS.items():
        pat = set(samples_all.index[samples_all["center_group"].isin(centres)])
        s = samples_all.loc[sorted(pat)]
        # LOH enrichment recomputed strictly within this centre group (non-carrier baseline within split)
        g = plp_tsg[plp_tsg["patient"].isin(pat)].drop_duplicates(["patient", "gene"]).copy()
        g["cancer"] = g["patient"].map(s["cancer"])
        seg_s = seg_all[seg_all["patient"].isin(pat)]
        st = state_at(seg_s, g)
        g = pd.concat([g.reset_index(drop=True), st.reset_index(drop=True).add_prefix("abs_")], axis=1)
        g = g[g["abs_total_cn"].notna()].copy()
        g["loh"] = g["abs_is_loh"].astype(bool)
        by_cancer = {c: grp.index.tolist() for c, grp in s.groupby("cancer")}
        plp_by_gene = g.groupby("gene")["patient"].apply(set).to_dict()
        locus_to_gene = g.drop_duplicates(["chrom", "pos"]).set_index(["chrom", "pos"])["gene"].to_dict()
        excl = {(str(ch), int(p)): plp_by_gene.get(gn, set()) for (ch, p), gn in locus_to_gene.items()}
        base = baseline_loh(seg_s, g[["chrom", "pos"]].drop_duplicates(), by_cancer, exclude_patients_by_locus=excl)
        g = g.merge(base[["chrom", "pos", "cancer", "loh_rate"]].rename(columns={"loh_rate": "baseline_loh"}),
                    on=["chrom", "pos", "cancer"], how="left")
        g = g[g["baseline_loh"].notna()]
        obs, exp = int(g["loh"].sum()), float(g["baseline_loh"].sum())
        rows.append({"group": name, "finding": "LOH at locus, dominant TSG P/LP carriers (observed/expected)", "n": len(g),
                     "estimate": obs / exp if exp else np.nan, "detail": f"{obs} observed, {exp:.1f} expected",
                     "p": poisson_binomial_sf(obs, g["baseline_loh"].to_numpy())})

        # Expression percentiles recomputed strictly within this centre group (cancers with >= MIN_CANCER_N cases)
        e_expr = expr_all.reindex(s.index).dropna(how="all")
        e_cancer = s["cancer"].reindex(e_expr.index)
        csz = e_cancer.value_counts()
        e_keep = e_cancer.isin(csz[csz >= MIN_CANCER_N].index)
        pct_s = e_expr[e_keep].groupby(e_cancer[e_keep]).rank(pct=True)
        tr = plp_tsg[plp_tsg["patient"].isin(pat) & plp_tsg["truncating"]].drop_duplicates(["patient", "gene"]).copy()
        tr = tr[tr["patient"].isin(pct_s.index) & tr["gene"].isin(pct_s.columns)]
        tr["pct"] = [pct_s.at[p, gn] for p, gn in zip(tr["patient"], tr["gene"])]
        tr = tr.dropna(subset=["pct"])
        low = int((tr["pct"] <= 0.25).sum())
        rows.append({"group": name, "finding": "truncating TSG carriers in bottom expression quartile", "n": len(tr),
                     "estimate": low / len(tr) if len(tr) else np.nan, "detail": f"{low} of {len(tr)}",
                     "p": float(stats.binomtest(low, len(tr), 0.25, alternative="greater").pvalue) if len(tr) else np.nan})

        # Phenotype shifts within this centre group
        mat = mat_all.reindex(s.index, fill_value=False)
        for label, genes, col, log in (("HRD score shift (SD), strong HR gene carriers", HR_STRONG, "hrd_score", False),
                                       ("mutation burden shift (SD), mismatch repair carriers", MMR, "tmb_nonsilent_per_mb", True)):
            r = phenotype_shift(s, mat, genes, col, log)
            rows.append({"group": name, "finding": label, "n": r["n_carriers"], "estimate": r["beta"], "detail": f"se {r['se']:.3f}", "p": r["p"]})

        # Tumor-evidence likelihood ratio, run through A10 for the group (aggregate calibration only in results/)
        tag = f"main_{name}"
        proc = subprocess.run([sys.executable, "-I", str(Path(__file__).parent / "A10_vus_nomination.py"), "--tag", tag, "--centres", ",".join(centres),
                               "--second-hits-tag", "main"], capture_output=True, text=True)
        if proc.returncode != 0:
            raise SystemExit(f"A10 failed for the cases of {name} (exit code {proc.returncode}):\n{proc.stderr[-2000:]}")
        cal = json.loads((RESULTS / f"A10_calibration_{tag}.json").read_text())
        rows.append({"group": name, "finding": "likelihood ratio of two or more tumor evidence lines", "n": cal["n_pos"],
                     "estimate": cal["lr_ge2"], "detail": f"95% interval {cal['lr_ge2_ci'][0]:.1f} to {cal['lr_ge2_ci'][1]:.1f}; {cal['n_neg']} benign-like", "p": np.nan})
        if "missense" in cal.get("matched", {}):
            m = cal["matched"]["missense"]
            rows.append({"group": name, "finding": "missense-matched likelihood ratio of two or more tumor evidence lines", "n": m["n_pos"],
                         "estimate": m["lr_ge2"], "detail": f"95% interval {m['lr_ge2_ci'][0]:.1f} to {m['lr_ge2_ci'][1]:.1f}; {m['n_neg']} benign-like", "p": np.nan})
        if "missense" in cal.get("within_genes", {}):
            w = cal["within_genes"]["missense"]
            rows.append({"group": name, "finding": "within-gene likelihood ratio of two or more tumor evidence lines between missense variants",
                         "n": w["n_pos_shared"], "estimate": w["lr_ge2"],
                         "detail": f"95% interval {w['lr_ge2_ci'][0]:.1f} to {w['lr_ge2_ci'][1]:.1f}; {w['n_neg_shared']} shared benign-like in {w['genes_shared']} genes",
                         "p": np.nan})
    out = pd.DataFrame(rows)
    out.to_csv(RESULTS / "A13_replication_by_centre.tsv", sep="\t", index=False)
    print(out.round(4).to_string(index=False))
    write_json(RESULTS / "A13_summary.json", out.to_dict("records"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
