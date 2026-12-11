import numpy as np

from stats_lib import bh_fdr, firth_logit, poisson_enrichment, stratified_fisher_enrichment


def test_stratified_exact_matches_fisher_for_one_stratum():
    from scipy.stats import fisher_exact
    r = stratified_fisher_enrichment([5], [100], [8], [1000])
    _, p = fisher_exact([[5, 95], [3, 897]], alternative="greater")
    assert abs(r["p"] - p) < 1e-12
    assert r["observed"] == 5


def test_stratified_exact_is_not_anticonservative_under_the_null():
    rng = np.random.default_rng(3)
    ps = []
    for _ in range(400):
        ks, ns, ka, na = [], [], [], []
        for freq, n in ((0.01, 2000), (0.03, 400)):
            case = rng.random(n) < 0.1
            car = rng.random(n) < freq
            ks.append(int((case & car).sum()))
            ns.append(int(case.sum()))
            ka.append(int(car.sum()))
            na.append(n)
        ps.append(stratified_fisher_enrichment(ks, ns, ka, na)["p"])
    assert (np.array(ps) < 0.05).mean() <= 0.065


def test_stratified_confounding_is_removed():
    # Carriers are 10% of subjects in both strata, but the cancer's cases sit mostly in the high-carrier stratum.
    from scipy.stats import fisher_exact
    r = stratified_fisher_enrichment([50, 1], [500, 100], [100, 10], [1000, 1000])
    _, pooled = fisher_exact([[51, 549], [59, 1341]], alternative="greater")
    assert pooled < 0.01
    assert r["p"] > 0.2
    assert abs(r["mh_or"] - 1.0) < 0.1


def test_firth_gives_finite_estimate_under_separation():
    y = np.r_[np.ones(10), np.zeros(990)]
    x = np.r_[np.ones(4), np.zeros(6), np.zeros(990)]
    f = firth_logit(y, x)
    assert np.isfinite(f["or"]) and f["or"] > 1 and f["p"] < 0.01


def test_firth_agrees_with_maximum_likelihood_at_large_n():
    import statsmodels.api as sm
    rng = np.random.default_rng(0)
    n = 20000
    x = (rng.random(n) < 0.2).astype(float)
    y = (rng.random(n) < 1 / (1 + np.exp(-(-2 + x)))).astype(float)
    f = firth_logit(y, x)
    ml = sm.Logit(y, sm.add_constant(x)).fit(disp=0).params[1]
    assert abs(f["beta"] - ml) < 0.01


def test_firth_p_value_is_calibrated_under_the_null_with_a_covariate():
    # Fitting the null model on its own reduced design adds about log(information on the tested coefficient) to the likelihood-ratio
    # statistic: such a test rejected 14% of true nulls at the 5% level with 2,000 subjects and 2% carriers. The restricted fit
    # must keep the penalty of the full design.
    rng = np.random.default_rng(11)
    n, reps = 2000, 300
    p = []
    for _ in range(reps):
        tmb = rng.normal(size=n)
        x = (rng.random(n) < 0.02).astype(float)
        y = (rng.random(n) < 1 / (1 + np.exp(-(-1.4 + 0.5 * tmb)))).astype(float)
        f = firth_logit(y, x, covars=tmb[:, None])
        assert f["converged"]
        p.append(f["p"])
    assert 0.02 <= (np.array(p) < 0.05).mean() <= 0.09


def test_firth_likelihood_ratio_matches_the_maximum_likelihood_statistic_at_large_n():
    import statsmodels.api as sm
    from scipy import stats
    rng = np.random.default_rng(5)
    n = 30000
    tmb = rng.normal(size=n)
    x = (rng.random(n) < 0.05).astype(float)
    y = (rng.random(n) < 1 / (1 + np.exp(-(-2 + 0.3 * x + 0.5 * tmb)))).astype(float)
    f = firth_logit(y, x, covars=tmb[:, None])
    full = sm.Logit(y, sm.add_constant(np.column_stack([x, tmb]))).fit(disp=0)
    null = sm.Logit(y, sm.add_constant(tmb)).fit(disp=0)
    chi_ml = 2 * (full.llf - null.llf)
    chi_firth = stats.chi2.isf(f["p"], 1)
    assert abs(chi_firth - chi_ml) / chi_ml < 0.02


def test_poisson_enrichment():
    r = poisson_enrichment(5, 100, 0.01)
    assert abs(r["expected"] - 1.0) < 1e-12 and abs(r["p"] - 0.0036598) < 1e-6


def test_bh_fdr_is_monotone_and_bounded():
    q = bh_fdr(np.array([0.01, 0.04, 0.03, 0.5]))
    assert np.allclose(q, [0.04, 0.0533333, 0.0533333, 0.5], atol=1e-6)
    assert (q <= 1).all()


def test_poisson_binomial_tail_matches_binomial_when_probabilities_are_equal():
    from scipy.stats import binom
    from stats_lib import poisson_binomial_sf
    q = np.full(40, 0.1)
    for k in (0, 1, 4, 8, 20):
        assert abs(poisson_binomial_sf(k, q) - binom.sf(k - 1, 40, 0.1)) < 1e-10
    assert poisson_binomial_sf(5, np.array([0.5, 0.5])) == 0.0


def test_poisson_binomial_exact_tail_is_larger_than_the_normal_approximation_for_small_expectations():
    from scipy import stats
    from stats_lib import poisson_binomial_sf
    q = np.full(100, 0.0104)  # expected 1.04, observed 6, as for FH in the second-hit analysis
    exact = poisson_binomial_sf(6, q)
    z = (6 - q.sum()) / np.sqrt((q * (1 - q)).sum())
    assert exact > 100 * stats.norm.sf(z)


def test_bh_family_size_inflates_adjusted_p_values():
    p = np.array([0.001, 0.01])
    assert (bh_fdr(p, m=100) > bh_fdr(p)).all()
    assert np.allclose(bh_fdr(p, m=2), bh_fdr(p))


def test_poisson_enrichment_floors_a_zero_control_rate():
    r = poisson_enrichment(2, 10000, 0.0)
    assert r["p"] > 0 and r["expected"] > 0


def test_carrier_enrichment_expects_two_carriers_per_allele_frequency():
    from scipy import stats as sps
    from stats_lib import carrier_enrichment_p
    # allele frequency 1e-3 in 1,000 cases: a person carries with probability 1 - (1 - f)^2, so about 2 carriers are expected
    expected = 1000 * (1 - (1 - 1e-3) ** 2)
    assert abs(carrier_enrichment_p(2, 1000, 1e-3) - sps.poisson.sf(1, expected)) < 1e-12
    assert carrier_enrichment_p(2, 1000, 1e-3) > 0.5  # two carriers are what chance gives, not an enrichment
    # absent from the controls: the floor stops a zero expectation from giving a zero p-value
    assert 0 < carrier_enrichment_p(2, 10000, float("nan")) < 0.01


def test_firth_single_carrier_reaches_the_penalized_maximum():
    """With exactly one carrier the plain Newton step did not converge (step cap only); step-halving must reach the optimum."""
    from scipy import optimize

    import stats_lib

    rng = np.random.default_rng(7)
    n = 2000
    for carrier_is_case in (True, False):
        y = (rng.random(n) < 0.3).astype(float)
        x = np.zeros(n)
        i = int(np.where(y == (1.0 if carrier_is_case else 0.0))[0][0])
        x[i] = 1.0
        X = np.column_stack([np.ones(n), x])
        beta, pen, converged = stats_lib._firth_fit(X, y)
        assert converged
        direct = optimize.minimize(lambda b, X=X, y=y: -stats_lib._pen_loglik(X, y, b), np.zeros(2), method="BFGS")
        assert pen >= -direct.fun - 1e-6
        assert np.allclose(beta, direct.x, atol=1e-3)


def test_risk_ratio_ci_koopman_edge_cases():
    from stats_lib import risk_ratio_ci

    # 0 events in both sets -> undefined (NaN), not an asymmetric continuity-correction ratio
    rr, lo, hi = risk_ratio_ci(0, 69, 0, 1402)
    assert np.isnan(rr) and np.isnan(lo) and np.isnan(hi)
    # 0 in exposed vs 32 in unexposed -> point 0, lo 0, finite hi > 0
    rr, lo, hi = risk_ratio_ci(0, 24, 32, 345)
    assert rr == 0.0 and lo == 0.0 and 0.5 < hi < 5.0
    # positive in exposed vs 0 in unexposed -> point +inf, finite lo > 0, hi +inf
    rr, lo, hi = risk_ratio_ci(5, 20, 0, 100)
    assert np.isinf(rr) and lo > 1.0 and np.isinf(hi)
    # sparse 1/24 vs 3/345 -> interval spans 1 cleanly
    rr, lo, hi = risk_ratio_ci(1, 24, 3, 345)
    assert abs(rr - (1 / 24) / (3 / 345)) < 1e-12 and lo < 1.0 < hi


def test_bh_fdr_preserves_nans_and_poisson_guards_empty():
    q = bh_fdr(np.array([0.01, np.nan, 0.04]))
    assert np.isnan(q[1]) and abs(q[0] - 0.02) < 1e-12 and abs(q[2] - 0.04) < 1e-12
    r0 = poisson_enrichment(0, 0, 0.01)
    assert r0["expected"] == 0.0 and np.isnan(r0["fold"]) and r0["p"] == 1.0
    assert poisson_enrichment(2, 1000, float("nan"))["expected"] > 0


def test_mh_risk_ratio_detail_retains_inf_without_warning():
    import warnings
    from stats_lib import mh_risk_ratio_detail

    pos = np.array([1, 1, 1, 0, 0])
    pos_s = np.array(["g1"] * 5)
    neg = np.array([1, 0, 0, 0, 0, 0, 0, 0, 0, 0])
    neg_s = np.array(["g1"] * 10)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        d = mh_risk_ratio_detail(pos, pos_s, neg, neg_s, reps=500, seed=1)
    assert not w  # no RuntimeWarning from inf - inf in percentile
    assert d["n_strata"] == 1 and d["n_pos_shared"] == 5 and d["n_neg_shared"] == 10
    assert d["events_pos"] == 3 and d["events_neg"] == 1 and d["lo"] > 0.5
