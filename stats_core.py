"""Pure-stdlib statistical helpers (no scipy dependency)."""

import math


def _gammainc_upper_reg(s, x):
    """Regularized upper incomplete gamma Q(s, x)."""
    if x < 0 or s <= 0:
        raise ValueError("domain")
    if x == 0:
        return 1.0
    if x < s + 1.0:
        # Series for P(s, x), then Q = 1 - P.
        term = 1.0 / s
        total = term
        n = s
        for _ in range(10000):
            n += 1.0
            term *= x / n
            total += term
            if abs(term) < abs(total) * 1e-16:
                break
        return 1.0 - total * math.exp(-x + s * math.log(x) - math.lgamma(s))
    # Continued fraction for Q(s, x) (Lentz).
    tiny = 1e-300
    b = x + 1.0 - s
    c = 1.0 / tiny
    d = 1.0 / b
    h = d
    for i in range(1, 10000):
        an = -i * (i - s)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-16:
            break
    return h * math.exp(-x + s * math.log(x) - math.lgamma(s))


def chi2_sf(stat, df):
    """Upper tail probability of a chi-square statistic."""
    if df <= 0:
        return float("nan")
    if stat <= 0:
        return 1.0
    return _gammainc_upper_reg(df / 2.0, stat / 2.0)


def normal_sf(z):
    """Upper tail of the standard normal."""
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def proportion_z_test(successes, trials, p_null):
    """Two-sided z-test for an observed proportion against p_null."""
    if trials == 0:
        return float("nan"), float("nan"), float("nan")
    phat = successes / trials
    se = math.sqrt(p_null * (1.0 - p_null) / trials)
    z = (phat - p_null) / se if se > 0 else float("nan")
    return phat, z, 2.0 * normal_sf(abs(z))


def chi2_gof(observed, expected):
    """Chi-square goodness of fit. Returns (stat, df, p, n_pooled_bins)."""
    obs, exp = [], []
    pooled_o = pooled_e = 0.0
    for o, e in zip(observed, expected):
        if e >= 5.0:
            obs.append(o)
            exp.append(e)
        else:
            pooled_o += o
            pooled_e += e
    if pooled_e > 0:
        obs.append(pooled_o)
        exp.append(pooled_e)
    if len(obs) < 2:
        return float("nan"), 0, float("nan"), len(obs)
    stat = sum((o - e) ** 2 / e for o, e in zip(obs, exp))
    df = len(obs) - 1
    return stat, df, chi2_sf(stat, df), len(obs)


def benjamini_hochberg(pvalues, alpha=0.05):
    """Return the BH-adjusted rejection threshold and the count rejected."""
    clean = sorted(p for p in pvalues if p == p)
    m = len(clean)
    if m == 0:
        return 0.0, 0
    threshold = 0.0
    rejected = 0
    for i, p in enumerate(clean, start=1):
        if p <= alpha * i / m:
            threshold = p
            rejected = i
    return threshold, rejected


def chi2_power_probe(n, q, delta, sims=400, alpha=0.05, seed=11):
    """Estimate the power of a chi-square uniformity test over q bins.

    One residue class is inflated by a factor (1 + delta); the rest are
    renormalized.  Bin counts are simulated with a normal approximation
    (valid here since n / q is comfortably above 5), so this is a power
    estimate, not an exact calculation.
    """
    import random as _random

    rng = _random.Random(seed)
    base = 1.0 / q
    biased = base * (1.0 + delta)
    others = (1.0 - biased) / (q - 1)
    probs = [biased] + [others] * (q - 1)

    critical = None
    lo, hi = 0.0, 10.0 * q
    for _ in range(200):
        mid = (lo + hi) / 2
        if chi2_sf(mid, q - 1) > alpha:
            lo = mid
        else:
            hi = mid
    critical = hi

    rejections = 0
    for _ in range(sims):
        stat = 0.0
        for p in probs:
            mean = n * p
            sd = math.sqrt(n * p * (1.0 - p))
            count = max(0.0, rng.gauss(mean, sd))
            expected = n / q
            stat += (count - expected) ** 2 / expected
        if stat > critical:
            rejections += 1

    return rejections / sims


def min_detectable_bias(n, q, target_power=0.80, sims=400, seed=11):
    """Smallest single-class inflation detectable at target_power."""
    lo, hi = 0.0, 4.0
    for _ in range(18):
        mid = (lo + hi) / 2
        if chi2_power_probe(n, q, mid, sims=sims, seed=seed) < target_power:
            lo = mid
        else:
            hi = mid
    return hi


def chi2_independence(table):
    """Chi-square test of independence on a contingency table.

    `table` is a list of rows of counts.  Returns (stat, df, p).
    """
    rows = len(table)
    cols = len(table[0]) if rows else 0
    n = sum(sum(r) for r in table)
    if n == 0 or rows < 2 or cols < 2:
        return float("nan"), 0, float("nan")

    row_sums = [sum(r) for r in table]
    col_sums = [sum(table[i][j] for i in range(rows)) for j in range(cols)]

    stat = 0.0
    for i in range(rows):
        for j in range(cols):
            expected = row_sums[i] * col_sums[j] / n
            if expected > 0:
                stat += (table[i][j] - expected) ** 2 / expected

    df = (rows - 1) * (cols - 1)
    return stat, df, chi2_sf(stat, df)
