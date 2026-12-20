#!/usr/bin/env python3
"""Does any coordinate statistic carry information about the scalar k?

Builds contingency tables between features of k and features of (x, y)
for k*G, and runs chi-square tests of independence.  Includes a positive
control with a deliberately injected leak, so the power of the test is
measured rather than assumed.
"""

import math
import random
import sys

from cryptography.hazmat.primitives.asymmetric import ec
from stats_core import chi2_independence, benjamini_hochberg

P = 2**256 - 2**32 - 977
N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141


def scalar_mult(k):
    pub = ec.derive_private_key(k, ec.SECP256K1()).public_key()
    numbers = pub.public_numbers()
    return numbers.x, numbers.y


def legendre(a, p=P):
    return 0 if a % p == 0 else (1 if pow(a % p, (p - 1) // 2, p) == 1 else -1)


# ---- features of the scalar (what an attacker wants) -------------
SCALAR_FEATURES = {
    "k mod 2": lambda k: k % 2,
    "k mod 3": lambda k: k % 3,
    "k mod 5": lambda k: k % 5,
    "k mod 7": lambda k: k % 7,
    "k mod 11": lambda k: k % 11,
    "k top 3 bits": lambda k: k >> 253,
}

# ---- features of the public point (what an attacker sees) --------
POINT_FEATURES = {
    "x mod 2": lambda x, y: x % 2,
    "x mod 3": lambda x, y: x % 3,
    "x mod 5": lambda x, y: x % 5,
    "x mod 7": lambda x, y: x % 7,
    "x mod 11": lambda x, y: x % 11,
    "y mod 2": lambda x, y: y % 2,
    "y mod 7": lambda x, y: y % 7,
    "legendre(x)": lambda x, y: (legendre(x) + 1) // 2,
    "gcd(x,y)>1": lambda x, y: int(math.gcd(x, y) > 1),
    "x top 3 bits": lambda x, y: x >> 253,
    "x mod 7 ^ y mod 7": lambda x, y: (x % 7) ^ (y % 7),
}


def cross_test(samples, label, extra_scalar=None):
    """All scalar-feature x point-feature independence tests."""
    scalar_features = dict(SCALAR_FEATURES)
    if extra_scalar:
        scalar_features.update(extra_scalar)

    results = []
    for sname, sfun in scalar_features.items():
        for pname, pfun in POINT_FEATURES.items():
            svals = [sfun(k) for k, x, y in samples]
            pvals = [pfun(x, y) for k, x, y in samples]
            srange = sorted(set(svals))
            prange = sorted(set(pvals))
            if len(srange) < 2 or len(prange) < 2:
                continue
            sindex = {v: i for i, v in enumerate(srange)}
            pindex = {v: i for i, v in enumerate(prange)}
            table = [[0] * len(prange) for _ in srange]
            for sv, pv in zip(svals, pvals):
                table[sindex[sv]][pindex[pv]] += 1
            stat, df, p = chi2_independence(table)
            if df > 0 and p == p:
                results.append((sname, pname, stat, df, p))

    pvalues = [r[4] for r in results]
    _, rejected = benjamini_hochberg(pvalues, alpha=0.05)
    naive = sum(1 for p in pvalues if p < 0.05)

    print(f"\n{label}")
    print(f"  tests run: {len(results)}")
    print(f"  p < 0.05 uncorrected: {naive}  (expect ~{len(pvalues)*0.05:.1f} "
          f"by chance)")
    print(f"  surviving Benjamini-Hochberg at alpha=0.05: {rejected}")

    results.sort(key=lambda r: r[4])
    print(f"  strongest 5:")
    for sname, pname, stat, df, p in results[:5]:
        print(f"    {sname:<14} vs {pname:<18} "
              f"chi2={stat:>9.2f} df={df:<4} p={p:.4g}")
    return rejected


def leak_control(samples, epsilon, rng):
    """Positive control: a scalar feature that leaks into a fake coordinate.

    With probability epsilon the fake feature equals k mod 7; otherwise it
    is uniform noise.  Measures the smallest leak the test would catch.
    """
    table = [[0] * 7 for _ in range(7)]
    for k, x, y in samples:
        true_digit = k % 7
        observed = true_digit if rng.random() < epsilon else rng.randrange(7)
        table[true_digit][observed] += 1
    stat, df, p = chi2_independence(table)
    return p


def main(n_points=20000, seed=5):
    rng = random.Random(seed)
    print(f"Generating {n_points} points with known scalars...")
    samples = []
    for i in range(n_points):
        k = rng.randrange(1, N - 1)
        x, y = scalar_mult(k)
        samples.append((k, x, y))
        if (i + 1) % 5000 == 0:
            print(f"  {i+1}")

    rejected = cross_test(
        samples,
        f"INDEPENDENCE OF SCALAR FEATURES AND POINT FEATURES (n={n_points})",
    )

    print(f"\nPOSITIVE CONTROL: smallest detectable leak of 'k mod 7'")
    print(f"  (fraction of samples where the observable equals k mod 7,")
    print(f"   rest uniform noise; n={n_points}, 40 repeats per level)")
    for eps in (0.05, 0.02, 0.015, 0.01, 0.0075, 0.005, 0.002, 0.0):
        hits = sum(
            leak_control(samples, eps, rng) < 0.05
            for _ in range(40)
        )
        print(f"    leak = {eps*100:>5.2f}%   detection rate = "
              f"{hits/40:>5.0%}")

    print(f"\nVERDICT: {rejected} of the real tests survived correction.")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 20000)
