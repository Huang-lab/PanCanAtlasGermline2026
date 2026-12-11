"""Statistics used by the association analyses.

firth_logit        Firth (Jeffreys-penalized) logistic regression, with a penalized likelihood-ratio test for one coefficient.
                   Finite estimates under complete separation, which is the usual situation for rare carriers. Used for the
                   mutation-burden-adjusted germline-somatic epistasis tests (A6d). The within-TCGA carrier test is the stratified exact
                   test instead, because cancer type is almost completely confounded with sequencing centre.
poisson_enrichment exact one-sided Poisson test of an observed carrier count against an expectation from a control frequency.
bh_fdr             Benjamini-Hochberg adjusted p-values.
mh_risk_ratio_detail
                   Mantel-Haenszel ratio of a flag rate between two sets within strata, with a stratified bootstrap interval.
auc                rank AUC of positives against negatives.
oddspath_*         Brnich OddsPath calibration of a functional assay and its mapping to SVC v4.0 points.
lr_to_acmg_v4      SVC v4.0 points of a likelihood ratio and its confidence interval (the tumor criteria of A10c, the LOH atlas of A21).
"""
from __future__ import annotations

import numpy as np
from scipy import optimize, stats


def _inverse(a: np.ndarray) -> np.ndarray:
    try:
        return np.linalg.inv(a)
    except np.linalg.LinAlgError:
        return np.linalg.pinv(a)


def _firth_fit(X: np.ndarray, y: np.ndarray, fixed: int | None = None, max_iter: int = 100, tol: float = 1e-8):
    """Return (beta, penalized loglik, converged).

    With `fixed` set, that coefficient is held at zero and only the others are estimated, but the Jeffreys penalty (the hat
    diagonal of the score and the log determinant of the likelihood) still comes from the FULL design X. This is the restricted
    fit of the penalized likelihood-ratio test (Heinze and Schemper 2001, the logistf convention): the full and the restricted
    penalized log-likelihoods then carry the same penalty, so their difference is a proper likelihood-ratio statistic. Fitting the
    restricted model on its own, reduced design adds about log(information on the tested coefficient) to the statistic.
    """
    k = X.shape[1]
    free = np.array([j for j in range(k) if j != fixed])
    beta = np.zeros(k)
    for _ in range(max_iter):
        eta = X @ beta
        p = 1.0 / (1.0 + np.exp(-np.clip(eta, -30, 30)))
        w = p * (1 - p)
        xtwx = X.T @ (X * w[:, None])
        inv = _inverse(xtwx)
        # hat diagonal of W^(1/2) X (X'WX)^-1 X' W^(1/2)
        h = np.einsum("ij,jk,ik->i", X, inv, X) * w
        score = X.T @ (y - p + h * (0.5 - p))
        score = score[free]
        step = np.zeros(k)
        step[free] = (inv if fixed is None else _inverse(xtwx[np.ix_(free, free)])) @ score
        # cap the step, then halve it until the penalized likelihood does not decrease
        max_step = np.max(np.abs(step))
        if max_step > 5:
            step *= 5 / max_step
        pen0 = _pen_loglik(X, y, beta)
        for _half in range(40):
            pen1 = _pen_loglik(X, y, beta + step)
            if np.isfinite(pen1) and pen1 >= pen0 - 1e-12:
                break
            step = step / 2
        else:
            # no step increases the penalized likelihood: converged if the penalized score is zero to numerical precision
            # (the score is only accurate to about 1e-5 at a likelihood of this size)
            return beta, pen0, bool(np.max(np.abs(score)) < 1e-3)
        beta_new = beta + step
        # converged when the step is tiny, or when the penalized likelihood no longer changes to numerical precision
        if np.max(np.abs(step)) < tol or abs(pen1 - pen0) <= 1e-11 * (1 + abs(pen0)):
            beta = beta_new
            break
        beta = beta_new
    else:
        return beta, _pen_loglik(X, y, beta), False
    return beta, _pen_loglik(X, y, beta), True


def _pen_loglik(X: np.ndarray, y: np.ndarray, beta: np.ndarray) -> float:
    eta = X @ beta
    p = 1.0 / (1.0 + np.exp(-np.clip(eta, -30, 30)))
    w = p * (1 - p)
    xtwx = X.T @ (X * w[:, None])
    sign, logdet = np.linalg.slogdet(xtwx)
    ll = np.sum(y * np.log(np.clip(p, 1e-300, 1)) + (1 - y) * np.log(np.clip(1 - p, 1e-300, 1)))
    return ll + 0.5 * logdet


def firth_logit(y: np.ndarray, x: np.ndarray, covars: np.ndarray | None = None) -> dict:
    """Firth logistic regression of y on x (1-D exposure) plus optional covariates.

    Returns the exposure odds ratio, its penalized likelihood-ratio p-value and a Wald-type 95% interval.
    """
    y = np.asarray(y, dtype=float)
    cols = [np.ones(len(y)), np.asarray(x, dtype=float)]
    if covars is not None and covars.size:
        cols += [covars[:, j] for j in range(covars.shape[1])]
    X = np.column_stack(cols)
    beta, ll_full, ok = _firth_fit(X, y)
    _, ll_null, ok0 = _firth_fit(X, y, fixed=1)
    lr = max(2 * (ll_full - ll_null), 0.0)
    p = float(stats.chi2.sf(lr, 1))
    eta = X @ beta
    pr = 1 / (1 + np.exp(-np.clip(eta, -30, 30)))
    w = pr * (1 - pr)
    cov = np.linalg.pinv(X.T @ (X * w[:, None]))
    se = float(np.sqrt(cov[1, 1]))
    b = float(beta[1])
    return {"beta": b, "or": float(np.exp(b)), "or_lo": float(np.exp(b - 1.96 * se)), "or_hi": float(np.exp(b + 1.96 * se)),
            "p": p, "converged": bool(ok and ok0)}


CONTROL_FLOOR = 2e-6  # per-case carrier probability floor: about one carrier among 500,000 controls, so a zero control rate is not exact


def poisson_enrichment(observed: int, n_cases: int, control_freq: float, floor: float = CONTROL_FLOOR) -> dict:
    """One-sided exact Poisson test: observed carriers vs n_cases * max(control_freq, floor) expected."""
    if n_cases <= 0:
        return {"expected": 0.0, "fold": np.nan, "p": 1.0}
    cf = 0.0 if control_freq is None or np.isnan(control_freq) else float(max(control_freq, 0.0))
    expected = n_cases * max(cf, floor)
    p = float(stats.poisson.sf(observed - 1, expected)) if observed > 0 else 1.0
    return {"expected": expected, "fold": observed / expected, "p": p}


def carrier_enrichment_p(k: int, n_cases: int, allele_freq: float, floor: float = CONTROL_FLOOR) -> float:
    """Exact one-sided Poisson p-value for k carriers of one variant among n_cases cases, against the carriers expected from the control
    allele frequency. A person carries the variant with probability 1 - (1 - f)^2, about 2f, so the expectation is 2 * f * n_cases and
    not f * n_cases (an allele frequency is per chromosome). The floor is a per-case carrier probability, as in poisson_enrichment."""
    f = 0.0 if allele_freq is None or np.isnan(allele_freq) else float(min(max(allele_freq, 0.0), 1.0))
    expected = n_cases * max(1.0 - (1.0 - f) ** 2, floor)
    return float(stats.poisson.sf(k - 1, max(expected, 1e-9)))


def bh_fdr(p: np.ndarray, m: int | None = None) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values. m is the size of the whole family of tests (at least the number of finite p-values);
    pairs that were never tested because they failed a count filter belong to the family, so pass m when the tested set was selected.
    NaN entries are preserved as NaN without poisoning finite entries."""
    p = np.asarray(p, dtype=float)
    out = np.full(len(p), np.nan, dtype=float)
    finite = np.isfinite(p)
    if not np.any(finite):
        return out
    pf = p[finite]
    n = len(pf)
    m_eff = max(int(m), n) if m is not None else n
    order = np.argsort(pf)
    ranked = pf[order] * m_eff / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.empty(n, dtype=float)
    adj[order] = np.minimum(ranked, 1.0)
    out[finite] = adj
    return out


def stratified_fisher_enrichment(k_case, n_case, k_all, n_all) -> dict:
    """Exact one-sided test that carriers are enriched among the cases of one cancer, stratified (e.g. by ancestry).

    For each stratum s: k_case[s] carriers among n_case[s] cases of the cancer, k_all[s] carriers among n_all[s] subjects in total
    (the cancer's cases included). Under the null, k_case[s] is hypergeometric given the stratum margins; the strata are
    independent, so the null distribution of the sum is the convolution of the strata's pmfs. The p-value is P(sum >= observed).
    The Mantel-Haenszel odds ratio summarizes the effect.
    """
    pmf = np.array([1.0])
    obs = 0
    num = den = 0.0
    for kc, nc, ka, na in zip(k_case, n_case, k_all, n_all):
        kc, nc, ka, na = int(kc), int(nc), int(ka), int(na)
        obs += kc
        if na == 0:
            continue
        lo, hi = max(0, ka - (na - nc)), min(ka, nc)
        support = np.arange(lo, hi + 1)
        pm = stats.hypergeom.pmf(support, na, ka, nc)
        full = np.zeros(hi + 1)
        full[lo:hi + 1] = pm
        pmf = np.convolve(pmf, full)
        a, b, c, d = kc, nc - kc, ka - kc, (na - nc) - (ka - kc)
        num += a * d / na
        den += b * c / na
    p = float(pmf[obs:].sum()) if obs < len(pmf) else 0.0
    mh = num / den if den > 0 else (np.inf if num > 0 else np.nan)
    return {"observed": obs, "p": min(p, 1.0), "mh_or": float(mh)}


def poisson_binomial_sf(k: int, probs: np.ndarray) -> float:
    """P(X >= k) for X the number of successes among independent Bernoulli trials with the given probabilities (exact)."""
    probs = np.asarray(probs, dtype=float)
    if np.any(~np.isfinite(probs)) or np.any((probs < 0.0) | (probs > 1.0)):
        raise ValueError("probs must be finite numbers in [0, 1]")
    if k <= 0:
        return 1.0
    if k > len(probs):
        return 0.0
    pmf = np.zeros(k + 1)
    pmf[0] = 1.0
    for q in probs:
        # only the mass at 0..k-1 matters; mass at k and above is absorbed into the last bin
        nxt = pmf * (1 - q)
        nxt[1:] += pmf[:-1] * q
        nxt[k] += pmf[k] * q
        pmf = nxt
    return float(min(max(pmf[k], 0.0), 1.0))


def _koopman_chi2(k1: int, n1: int, k0: int, n0: int, phi: float) -> float:
    """Koopman (1984) score chi-square statistic for H0: p1 / p0 = phi."""
    a = (n1 + n0) * phi
    b = -(phi * (n1 + k0) + k1 + n0)
    c = k1 + k0
    disc = max(b * b - 4.0 * a * c, 0.0)
    p0 = (-b - np.sqrt(disc)) / (2.0 * a)
    p1 = phi * p0
    # Clamp tiny floating-point overshoot at boundaries
    p0 = min(max(p0, 1e-15), 1.0 - 1e-15)
    p1 = min(max(p1, 1e-15), 1.0 - 1e-15)
    t1 = (k1 - n1 * p1) ** 2 / (n1 * p1 * (1.0 - p1))
    t0 = (k0 - n0 * p0) ** 2 / (n0 * p0 * (1.0 - p0))
    return float(t1 + t0)


def risk_ratio_ci(k1: int, n1: int, k0: int, n0: int, alpha: float = 0.05) -> tuple[float, float, float]:
    """Unsmoothed risk ratio (k1/n1)/(k0/n0) and Koopman (1984) score confidence interval.

    Avoids the bias of adding a fixed continuity pseudocount (+0.5) across groups of unequal size:
    when k1 == 0 and k0 == 0 the ratio is undefined (NaN, NaN, NaN); when k1 == 0, k0 > 0 it returns
    (0.0, 0.0, upper); when k1 > 0, k0 == 0 it returns (inf, lower, inf).
    """
    k1, n1, k0, n0 = int(k1), int(n1), int(k0), int(n0)
    if n1 <= 0 or n0 <= 0 or (k1 == 0 and k0 == 0):
        return np.nan, np.nan, np.nan
    crit = float(stats.chi2.ppf(1.0 - alpha, 1))
    def f(lp: float) -> float:
        return _koopman_chi2(k1, n1, k0, n0, float(np.exp(lp))) - crit

    if k1 == n1 and k0 == n0:
        # Both rates are 1.0: point is 1.0; find score bounds around 1.0
        pt = 1.0
        lo = float(np.exp(optimize.brentq(f, -20.0, 0.0))) if f(-20.0) > 0 else 0.0
        hi = float(np.exp(optimize.brentq(f, 0.0, 20.0))) if f(20.0) > 0 else np.inf
        return pt, lo, hi
    if k1 == 0:
        pt = 0.0
        lo = 0.0
        # f -> 0 as lp -> -inf, increases monotonically in lp
        hi_br = 1.0
        while hi_br < 30.0 and f(hi_br) <= 0.0:
            hi_br *= 2.0
        hi = float(np.exp(optimize.brentq(f, -30.0, hi_br))) if f(hi_br) > 0 else np.inf
        return pt, lo, hi
    if k0 == 0:
        pt = np.inf
        hi = np.inf
        lo_br = -1.0
        while lo_br > -30.0 and f(lo_br) <= 0.0:
            lo_br *= 2.0
        lo = float(np.exp(optimize.brentq(f, lo_br, 30.0))) if f(lo_br) > 0 else 0.0
        return pt, lo, hi
    pt = (k1 / n1) / (k0 / n0)
    lp0 = float(np.log(pt))
    lo_br = lp0 - 1.0
    while lo_br > -30.0 and f(lo_br) <= 0.0:
        lo_br -= 2.0
    hi_br = lp0 + 1.0
    while hi_br < 30.0 and f(hi_br) <= 0.0:
        hi_br += 2.0
    lo = float(np.exp(optimize.brentq(f, lo_br, lp0))) if f(lo_br) > 0 else 0.0
    hi = float(np.exp(optimize.brentq(f, lp0, hi_br))) if f(hi_br) > 0 else np.inf
    return float(pt), lo, hi


def mh_risk_ratio_detail(pos_flag, pos_strata, neg_flag, neg_strata, reps: int = 2000, seed: int = 7) -> dict:
    """Mantel-Haenszel ratio of a binary flag's rate in one set over its rate in another, within strata, plus stratum diagnostics.

    Retains +inf bootstrap draws (when a replicate has zero negative-set events and positive numerator) so upper bounds are not
    biased downward; only 0/0 NaN draws are omitted.
    """
    pos_flag, neg_flag = np.asarray(pos_flag, dtype=float), np.asarray(neg_flag, dtype=float)
    pos_strata, neg_strata = np.asarray(pos_strata), np.asarray(neg_strata)
    levels = sorted(set(pos_strata) & set(neg_strata), key=str)
    groups = [(pos_flag[pos_strata == s], neg_flag[neg_strata == s]) for s in levels]

    def pooled(parts) -> float:
        num = den = 0.0
        for a, b in parts:
            total = len(a) + len(b)
            num += a.sum() * len(b) / total
            den += b.sum() * len(a) / total
        if den > 0:
            return num / den
        return np.inf if num > 0 else np.nan

    point = pooled(groups)
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(reps):
        r = pooled([(rng.choice(a, len(a)), rng.choice(b, len(b))) for a, b in groups])
        if not np.isnan(r):
            boots.append(r)
    if boots:
        arr = np.sort(np.asarray(boots, dtype=float))

        def _pct(q: float) -> float:
            pos = q * (len(arr) - 1)
            i = int(np.floor(pos))
            j = int(np.ceil(pos))
            if i == j or arr[i] == arr[j]:
                return float(arr[i])
            if not np.isfinite(arr[j]):
                return float(arr[j])
            return float(arr[i] + (pos - i) * (arr[j] - arr[i]))

        lo, hi = _pct(0.025), _pct(0.975)
    else:
        lo, hi = np.nan, np.nan
    return {
        "ratio": float(point),
        "lo": float(lo),
        "hi": float(hi),
        "n_strata": len(groups),
        "n_pos_shared": int(sum(len(a) for a, _ in groups)),
        "n_neg_shared": int(sum(len(b) for _, b in groups)),
        "events_pos": int(sum(a.sum() for a, _ in groups)),
        "events_neg": int(sum(b.sum() for _, b in groups)),
    }


def rank_int(values: np.ndarray, min_n: int = 10) -> np.ndarray:
    """Rank-based inverse-normal transformation, Phi^-1((r - 0.5) / n) with r the average rank among the n finite values.

    This is the Hazen rule. Blom's rule would use (r - 3/8) / (n + 1/4) and van der Waerden's r / (n + 1).
    Preserves NaN entries and returns all-NaN when fewer than `min_n` finite values are present.
    Bounded tails prevent single extreme outliers from dominating small-carrier OLS regressions.
    """
    arr = np.asarray(values, dtype=float)
    out = np.full(len(arr), np.nan, dtype=float)
    ok = np.isfinite(arr)
    n = int(ok.sum())
    if n < min_n:
        return out
    ranks = stats.rankdata(arr[ok], method="average")
    out[ok] = stats.norm.ppf((ranks - 0.5) / n)
    return out


def auc(pos: np.ndarray, neg: np.ndarray) -> float:
    """Probability that a random positive scores above a random negative (Mann-Whitney U / (n_pos * n_neg)); ties count one half."""
    return float(stats.mannwhitneyu(pos, neg, alternative="two-sided").statistic / (len(pos) * len(neg)))


def oddspath_strength(op: float) -> tuple[str, int]:
    """Map a ClinGen SVI OddsPath (Brnich et al., Genome Med 2020; Tavtigian et al. 2020) to the ACMG code and SVC v4.0 points.

    PS3 and BS3 are capped at Strong (+/-4 points). Thresholds are the odds of pathogenicity of the Supporting, Moderate and Strong levels.
    """
    if not np.isfinite(op):
        return ("indeterminate", 0)
    if op >= 18.7:
        return ("PS3_Strong", 4)
    if op >= 4.33:
        return ("PS3_Moderate", 2)
    if op >= 2.08:
        return ("PS3_Supporting", 1)
    if op <= 1.0 / 18.7:
        return ("BS3_Strong", -4)
    if op <= 1.0 / 4.33:
        return ("BS3_Moderate", -2)
    if op <= 1.0 / 2.08:
        return ("BS3_Supporting", -1)
    return ("indeterminate", 0)


def oddspath_calibration(pos_z: np.ndarray, neg_z: np.ndarray) -> dict:
    """Brnich et al. (2019) OddsPath of one functional assay, from the damage z-scores of reference pathogenic and benign variants.

    The abnormal threshold is the larger of 1.5 and the 95th percentile of the benign reference; the normal threshold is the smaller of
    0.5 and the 75th percentile of the benign reference. A zero count of false calls is bounded as 1 / (N + 1), as in the SVI calculator.
    The thresholds come from the same benign variants whose false calls are then counted, so numbers from one call are in-sample: score
    variants with a calibration fitted on other variants (cross-fitting) to benchmark. Fewer than 4 pathogenic or 10 benign reference
    variants leave the assay uncalibrated (OddsPath NaN, default thresholds 2.0 and 0.5).
    """
    pos_z, neg_z = np.asarray(pos_z, dtype=float), np.asarray(neg_z, dtype=float)
    if len(pos_z) < 4 or len(neg_z) < 10:
        return {"thr_abn": 2.0, "thr_nrm": 0.5, "op_abn": np.nan, "op_nrm": np.nan, "tp": 0, "fp": 0, "fn": 0, "tn": 0}
    thr_abn = float(max(1.5, np.quantile(neg_z, 0.95)))
    thr_nrm = float(min(0.5, np.quantile(neg_z, 0.75)))
    tp, fp = int((pos_z >= thr_abn).sum()), int((neg_z >= thr_abn).sum())
    fn, tn = int((pos_z <= thr_nrm).sum()), int((neg_z <= thr_nrm).sum())
    p1 = len(pos_z) / (len(pos_z) + len(neg_z))
    p2_abn = tp / (tp + 1.0) if (fp == 0 and tp > 0) else (tp / (tp + fp) if (tp + fp) > 0 else p1)
    op_abn = (p2_abn * (1.0 - p1)) / max((1.0 - p2_abn) * p1, 1e-9) if p2_abn > p1 else 1.0
    p2_nrm = 1.0 / (tn + 1.0) if (fn == 0 and tn > 0) else (fn / (fn + tn) if (fn + tn) > 0 else p1)
    op_nrm = (p2_nrm * (1.0 - p1)) / max((1.0 - p2_nrm) * p1, 1e-9) if p2_nrm < p1 else 1.0
    return {"thr_abn": thr_abn, "thr_nrm": thr_nrm, "op_abn": op_abn, "op_nrm": op_nrm, "tp": tp, "fp": fp, "fn": fn, "tn": tn}


def lr_to_acmg_v4(lr: float, ci_lo: float, ci_hi: float) -> tuple[str, int]:
    """Points of ACMG/ClinGen SVC v4.0 for a likelihood ratio, with the confidence interval required to support the strength.

    Pathogenic levels need the point estimate at the level's odds of pathogenicity (Supporting 2.08, Moderate 4.33, Strong 18.7;
    Tavtigian et al. 2020) and the lower bound of the interval at the level below. The benign side is the mirror image on the
    inverse odds, capped at Moderate (-2 points).
    """
    if not np.isfinite(lr):
        return ("indeterminate", 0)
    if lr >= 18.7 and ci_lo >= 4.33:
        return ("Strong_P (+4 pts)", 4)
    if lr >= 4.33 and ci_lo >= 2.08:
        return ("Moderate_P (+2 pts)", 2)
    if lr >= 2.08 and ci_lo > 1.0:
        return ("Supporting_P (+1 pt)", 1)
    if lr <= 1.0 / 4.33 and ci_hi <= 1.0 / 2.08:
        return ("Moderate_B (-2 pts)", -2)
    if lr <= 1.0 / 2.08 and ci_hi < 1.0:
        return ("Supporting_B (-1 pt)", -1)
    return ("Neutral (0 pts)", 0)
