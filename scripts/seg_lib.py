"""Copy-number state of a tumor at a germline variant locus, from ABSOLUTE allele-specific segments (hg19).

ABSOLUTE reports for each segment the homolog-specific copy numbers hscn1 <= hscn2 and the total copy number.
  LOH             hscn1 == 0 (one parental copy lost), homozygous deletion excluded
  loh_type        deletion (total <= 1), copy-neutral (total == 2), amplified (total >= 3)
  homdel          both copies lost
The segments use hg19, the build of the germline calls, so no coordinate conversion is needed.

total_cn is the ABSOLUTE column Modal_Total_CN and hscn1, hscn2 are the columns Modal_HSCN_1 and Modal_HSCN_2 of the same segment table.
They are separate columns and do not always add up: in the table that stage 6 builds, total_cn differs from hscn1 + hscn2 in 149,711 of
1,842,189 segments (8.1%), by exactly 1 in 121,102 of them.
The LOH and homdel calls use only hscn1 and hscn2.
Only loh_type uses total_cn, as published and without reconciling it with hscn1 + hscn2:
16,632 of the 459,418 LOH segments (3.6%) would change sub-type if hscn1 + hscn2 were used instead.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
SEG_PATH = ROOT / "analysis/tables/abs_segments.parquet"


def load_segments() -> pd.DataFrame:
    seg = pd.read_parquet(SEG_PATH)
    valid = seg["hscn1"].notna() & seg["hscn2"].notna()
    seg["is_loh"] = pd.Series(pd.NA, index=seg.index, dtype="boolean")
    seg.loc[valid, "is_loh"] = (seg.loc[valid, "hscn1"] == 0) & (seg.loc[valid, "hscn2"] > 0)
    seg["is_homdel"] = pd.Series(pd.NA, index=seg.index, dtype="boolean")
    seg.loc[valid, "is_homdel"] = (seg.loc[valid, "hscn1"] == 0) & (seg.loc[valid, "hscn2"] == 0)
    loh_vals = np.select(
        [seg["is_homdel"].fillna(False), ~seg["is_loh"].fillna(False), seg["total_cn"] <= 1, seg["total_cn"] == 2],
        ["homdel", "none", "deletion", "copy_neutral"], default="amplified")
    seg["loh_type"] = np.where(valid, loh_vals, pd.NA)
    return seg


def state_at(seg: pd.DataFrame, query: pd.DataFrame) -> pd.DataFrame:
    """For each query row (patient, chrom, pos) return the covering segment's state; NaN where the tumor has no segment.

    Handles overlapping segments by checking every segment whose start <= pos for that patient and chromosome (falling back
    from the fast merge_asof lookup whenever a patient has overlapping or endpoint-touching segments on that chromosome).
    """
    cols = ["total_cn", "hscn1", "hscn2", "is_loh", "is_homdel", "loh_type"]
    res = pd.DataFrame(index=query.index, columns=cols, dtype=object)
    if len(query) == 0 or len(seg) == 0:
        return res
    q = query[["patient", "chrom", "pos"]].copy()
    q["pos"] = q["pos"].astype("int64")
    q["qi"] = np.arange(len(q))
    parts = []
    for chrom, qc in q.groupby("chrom"):
        sc = seg[seg["chrom"] == chrom].sort_values(["start", "end"], ascending=[True, False])
        if sc.empty:
            continue
        # Detect patients with overlapping segments on this chromosome (previous max end > current start)
        sc_p = sc.sort_values(["patient", "start", "end"], ascending=[True, True, False])
        prev_max_end = sc_p.groupby("patient", sort=False)["end"].cummax().shift(1)
        same_pat = sc_p["patient"] == sc_p["patient"].shift(1)
        overlap_pats = set(sc_p.loc[same_pat & (sc_p["start"] <= prev_max_end), "patient"])

        qc_fast = qc[~qc["patient"].isin(overlap_pats)].sort_values("pos")
        if not qc_fast.empty:
            sc_fast = sc[~sc["patient"].isin(overlap_pats)].sort_values("start")
            m = pd.merge_asof(qc_fast, sc_fast, left_on="pos", right_on="start", by="patient", direction="backward")
            m = m[m["end"] >= m["pos"]]
            if not m.empty:
                parts.append(m[["qi", *cols]])

        qc_ov = qc[qc["patient"].isin(overlap_pats)]
        if not qc_ov.empty:
            sc_ov = sc[sc["patient"].isin(overlap_pats)]
            m = qc_ov.merge(sc_ov, on="patient", how="inner")
            m = m[(m["start"] <= m["pos"]) & (m["end"] >= m["pos"])]
            if not m.empty:
                # Deterministic preference: longest covering segment, then earliest start
                m = m.assign(_span=m["end"] - m["start"]).sort_values(["_span", "start"], ascending=[False, True])
                m = m.drop_duplicates("qi")
                parts.append(m[["qi", *cols]])

    if parts:
        out = pd.concat(parts, ignore_index=True).set_index("qi")
        res_pos = pd.DataFrame(index=np.arange(len(q)), columns=cols, dtype=object)
        res_pos.loc[out.index, cols] = out[cols].to_numpy()
        res_pos.index = query.index
        return res_pos
    return res


def baseline_loh(seg: pd.DataFrame, positions: pd.DataFrame, patients_by_cancer: dict[str, list[str]],
                 exclude_patients_by_locus: dict[tuple[str, int], set[str]] | None = None) -> pd.DataFrame:
    """Per unique locus (chrom, pos) and cancer: fraction of tumors with LOH and number of tumors with a segment there.

    When `exclude_patients_by_locus` is given, patients listed for `(str(chrom), int(pos))` (for example carriers of the gene at
    that locus) are excluded so the baseline reflects non-carrier tumors only.
    """
    rows = []
    by_chrom = {c: g for c, g in seg.groupby("chrom")}
    for chrom, pos in positions[["chrom", "pos"]].drop_duplicates().itertuples(index=False):
        g = by_chrom.get(chrom)
        if g is None:
            continue
        pos_i = int(pos)
        hit = g[(g["start"] <= pos_i) & (g["end"] >= pos_i)]
        if not hit.empty and hit["patient"].duplicated().any():
            hit = hit.assign(_span=hit["end"] - hit["start"]).sort_values("_span", ascending=False).drop_duplicates("patient")
        loh = hit.set_index("patient")["is_loh"].astype("float64")
        excl = exclude_patients_by_locus.get((str(chrom), pos_i)) if exclude_patients_by_locus else None
        for cancer, pats in patients_by_cancer.items():
            use = [p for p in pats if p not in excl] if excl else pats
            v = loh.reindex(use).dropna()
            rows.append((chrom, pos_i, cancer, int(len(v)), float(v.mean()) if len(v) else np.nan))
    return pd.DataFrame(rows, columns=["chrom", "pos", "cancer", "n_tumors", "loh_rate"])


def locus_states_for_patients(seg: pd.DataFrame, chrom: str, pos: int, patients: list[str] | pd.Index) -> pd.DataFrame:
    """Return one row per patient with ABSOLUTE total_cn, is_loh, and loh_type at (chrom, pos).

    Handles overlapping segments identically to `state_at` (preferring the longest covering segment).
    """
    g = seg[seg["chrom"] == str(chrom)]
    pos_i = int(pos)
    hit = g[(g["start"] <= pos_i) & (g["end"] >= pos_i)]
    if not hit.empty and hit["patient"].duplicated().any():
        hit = hit.assign(_span=hit["end"] - hit["start"]).sort_values(["_span", "start"], ascending=[False, True]).drop_duplicates("patient")
    cols = ["total_cn", "is_loh", "loh_type"]
    if hit.empty:
        return pd.DataFrame(index=pd.Index(patients, name="patient"), columns=cols)
    return hit.set_index("patient")[cols].reindex(patients)
