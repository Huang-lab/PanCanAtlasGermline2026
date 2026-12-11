import pandas as pd

import seg_lib


def make_segments():
    seg = pd.DataFrame({
        "patient": ["P1", "P1", "P2"], "chrom": ["17", "17", "17"], "start": [1, 1001, 1], "end": [1000, 2000, 2000],
        "hscn1": [1.0, 0.0, 0.0], "hscn2": [1.0, 2.0, 0.0], "total_cn": [2.0, 2.0, 0.0], "loh": [0.0, 1.0, 1.0],
        "homdel": [0.0, 0.0, 1.0], "ccf1": [None] * 3, "ccf2": [None] * 3})
    seg["is_loh"] = (seg["hscn1"] == 0) & (seg["hscn2"] > 0)
    seg["is_homdel"] = (seg["hscn1"] == 0) & (seg["hscn2"] == 0)
    seg["loh_type"] = ["none", "copy_neutral", "homdel"]
    return seg


def test_state_at_finds_the_covering_segment():
    seg = make_segments()
    q = pd.DataFrame({"patient": ["P1", "P1", "P2", "P3"], "chrom": ["17"] * 4, "pos": [500, 1500, 1200, 10]})
    st = seg_lib.state_at(seg, q)
    assert st["loh_type"].tolist()[:3] == ["none", "copy_neutral", "homdel"]
    assert pd.isna(st["total_cn"].iloc[3])
    assert bool(st["is_loh"].iloc[1]) and not bool(st["is_loh"].iloc[0])


def test_position_beyond_the_last_segment_has_no_state():
    seg = make_segments()
    q = pd.DataFrame({"patient": ["P1"], "chrom": ["17"], "pos": [5000]})
    assert pd.isna(seg_lib.state_at(seg, q)["total_cn"].iloc[0])


def test_overlapping_nested_segment_does_not_hide_enclosing_segment():
    # Segment 1 covers [1, 5000]; a short nested segment covers [1000, 1200].
    # A query at pos=3000 is past the short segment's end but still inside the long segment [1, 5000].
    seg = pd.DataFrame({
        "patient": ["P1", "P1"], "chrom": ["17", "17"], "start": [1, 1000], "end": [5000, 1200],
        "hscn1": [0.0, 1.0], "hscn2": [2.0, 1.0], "total_cn": [2.0, 2.0], "loh": [1.0, 0.0],
        "homdel": [0.0, 0.0], "ccf1": [None, None], "ccf2": [None, None],
        "is_loh": pd.Series([True, False], dtype="boolean"),
        "is_homdel": pd.Series([False, False], dtype="boolean"),
        "loh_type": ["copy_neutral", "none"],
    })
    q = pd.DataFrame({"patient": ["P1", "P1"], "chrom": ["17", "17"], "pos": [1100, 3000]})
    st = seg_lib.state_at(seg, q)
    assert bool(st["is_loh"].iloc[1]) and st["loh_type"].iloc[1] == "copy_neutral"


def test_empty_query_returns_empty_dataframe():
    seg = make_segments()
    q = pd.DataFrame({"patient": pd.Series([], dtype=str), "chrom": pd.Series([], dtype=str), "pos": pd.Series([], dtype=int)})
    st = seg_lib.state_at(seg, q)
    assert len(st) == 0 and "is_loh" in st.columns


def test_baseline_loh_excludes_gene_carriers():
    # Three tumors of cancer C1: P1 (carrier, LOH=True), P2 (non-carrier, LOH=False), P3 (non-carrier, LOH=False)
    seg = pd.DataFrame({
        "patient": ["P1", "P2", "P3"], "chrom": ["17", "17", "17"], "start": [1, 1, 1], "end": [1000, 1000, 1000],
        "hscn1": [0.0, 1.0, 1.0], "hscn2": [2.0, 1.0, 1.0], "total_cn": [2.0, 2.0, 2.0], "loh": [1.0, 0.0, 0.0],
        "homdel": [0.0, 0.0, 0.0], "ccf1": [None] * 3, "ccf2": [None] * 3,
        "is_loh": pd.Series([True, False, False], dtype="boolean"),
        "is_homdel": pd.Series([False, False, False], dtype="boolean"),
        "loh_type": ["copy_neutral", "none", "none"],
    })
    positions = pd.DataFrame({"chrom": ["17"], "pos": [500]})
    patients_by_cancer = {"C1": ["P1", "P2", "P3"]}
    all_b = seg_lib.baseline_loh(seg, positions, patients_by_cancer)
    noncar_b = seg_lib.baseline_loh(seg, positions, patients_by_cancer, exclude_patients_by_locus={("17", 500): {"P1"}})
    assert abs(all_b["loh_rate"].iloc[0] - 1 / 3) < 1e-12
    assert noncar_b["loh_rate"].iloc[0] == 0.0 and noncar_b["n_tumors"].iloc[0] == 2
