"""Mantel-Haenszel ratio within strata (stats_lib), the likelihood-ratio bootstrap of A10, and the helpers of A20."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import stats_lib

ROOT = Path(__file__).resolve().parent.parent


def load(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "analysis" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


a10, a20 = load("A10_vus_nomination"), load("A20_control_sensitivity")


def test_mh_ratio_equals_the_common_ratio_when_it_is_the_same_in_every_stratum():
    # stratum g1: 50% of 20 against 25% of 20; stratum g2: 20% of 10 against 10% of 40 (both ratios 2)
    pos = np.array([1] * 10 + [0] * 10 + [1] * 2 + [0] * 8)
    pos_s = np.array(["g1"] * 20 + ["g2"] * 10)
    neg = np.array([1] * 5 + [0] * 15 + [1] * 4 + [0] * 36)
    neg_s = np.array(["g1"] * 20 + ["g2"] * 40)
    d = stats_lib.mh_risk_ratio_detail(pos, pos_s, neg, neg_s, reps=300)
    ratio, lo, hi = d["ratio"], d["lo"], d["hi"]
    assert ratio == pytest.approx(2.0)
    assert lo < ratio < hi


def test_mh_ratio_removes_the_effect_of_gene_composition():
    # no association inside any gene (the flag rate is 0.8 in one gene and 0.1 in the other for both sets), but the positives sit in the
    # gene where the flag is common and the negatives in the gene where it is rare
    pos = np.array([1] * 24 + [0] * 6 + [1] * 1 + [0] * 9)
    pos_s = np.array(["common"] * 30 + ["rare"] * 10)
    neg = np.array([1] * 8 + [0] * 2 + [1] * 9 + [0] * 81)
    neg_s = np.array(["common"] * 10 + ["rare"] * 90)
    crude = pos.mean() / neg.mean()
    ratio = stats_lib.mh_risk_ratio_detail(pos, pos_s, neg, neg_s, reps=200)["ratio"]
    assert crude > 3
    assert ratio == pytest.approx(1.0, abs=0.01)


def test_mh_ratio_ignores_strata_that_hold_only_one_set():
    pos = np.array([1, 0, 1, 0])
    pos_s = np.array(["a", "a", "only_pos", "only_pos"])
    neg = np.array([1, 0, 0])
    neg_s = np.array(["a", "a", "only_neg"])
    ratio = stats_lib.mh_risk_ratio_detail(pos, pos_s, neg, neg_s, reps=50)["ratio"]
    assert ratio == pytest.approx(1.0)


def test_ratio_ci_is_the_ratio_of_the_two_rates():
    pos = np.array([True] * 30 + [False] * 70)
    neg = np.array([True] * 10 + [False] * 90)
    ratio, lo, hi = a10.ratio_ci(pos, neg, reps=500)
    assert ratio == pytest.approx(3.0)
    assert lo < 3.0 < hi


def test_expected_per_case_is_the_probability_of_at_least_one_carrier():
    aaf = pd.DataFrame({"nfe": [0.01, 0.02], "all": [0.03, 0.04]}, index=["G1", "G2"])
    group = pd.Series(["nfe", "all"], index=["p1", "p2"])
    got = a20.expected_per_case(aaf, ["G1", "G2"], group)
    assert got["p1"] == pytest.approx(1 - 0.99 * 0.98)
    assert got["p2"] == pytest.approx(1 - 0.97 * 0.96)


def test_compare_calibrates_with_the_recessive_factor():
    idx = [f"p{i}" for i in range(100)]
    obs = pd.Series([True] * 20 + [False] * 80, index=idx)
    exp = pd.Series(0.1, index=idx)  # 10 expected
    obs_ar = pd.Series([True] * 9 + [False] * 91, index=idx)
    exp_ar = pd.Series(0.1, index=idx)  # factor 0.9
    r = a20.compare(obs, exp, obs_ar, exp_ar)
    assert r["observed"] == 20 and r["expected"] == pytest.approx(10)
    assert r["recessive_factor"] == pytest.approx(0.9)
    assert r["excess_per_100"] == pytest.approx(10.0)
    assert r["excess_calibrated_per_100"] == pytest.approx(11.0)
