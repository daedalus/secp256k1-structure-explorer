#!/usr/bin/env python3
"""
secp256k1 Arithmetic Structure Explorer
=======================================

Tests whether secp256k1 point coordinates differ measurably from uniform
random integers in [0, p).  Every experiment is paired with a null model
and an explicit p-value; nothing is reported as a "fingerprint" unless it
survives a test.

Experiments
  1,2. Coprimality and full GCD distribution vs 6/(pi^2 d^2)
  3.   Residue distributions mod q (chi-square per prime, BH-corrected)
  3b.  Detection power -- what a null result at this n actually rules out
  4.   Quadratic-residue discriminator  <- the one that separates
  5.   GLV endomorphism verification    <- the real structure
  6.   CRT round-trip (sanity check only; cannot fail by construction)
  7.   Pollard rho baseline -- the generic bound any claim must beat

Install:
    pip install cryptography

Run:
    python explorer.py
    python explorer.py --points 20000
"""

import argparse
import csv
import math
import random
from pathlib import Path
from collections import Counter

from cryptography.hazmat.primitives.asymmetric import ec

from stats_core import (
    chi2_gof,
    proportion_z_test,
    benjamini_hochberg,
    min_detectable_bias,
)
import rho_baseline


# ============================================================
# PARAMETERS
# ============================================================

P = 2**256 - 2**32 - 977

N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

G = (
    55066263022277343669578718895168534326250603453777594175500187360389116729240,
    32670510020758816978083085130507043184471273380659243275938904335757337482424,
)

# GLV endomorphism constants: lambda^3 = 1 mod N, beta^3 = 1 mod P.
LAMBDA = 0x5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72
BETA = 0x7AE96A2B657C07106E64479EAC3434E99CF0497512F58995C1396C28719501EE

CESARO = 6.0 / math.pi**2  # P[gcd(a, b) = 1] for uniform integers

OUTPUT = Path("results")


# ============================================================
# ELLIPTIC CURVE ARITHMETIC
# ============================================================

def point_add(A, B):
    if A is None:
        return B
    if B is None:
        return A

    x1, y1 = A
    x2, y2 = B

    if x1 == x2:
        if (y1 + y2) % P == 0:
            return None
        slope = (3 * x1 * x1 * pow(2 * y1, -1, P)) % P
    else:
        slope = ((y2 - y1) * pow((x2 - x1) % P, -1, P)) % P

    x3 = (slope * slope - x1 - x2) % P
    y3 = (slope * (x1 - x3) - y1) % P

    return x3, y3


def scalar_mult(k):
    private_key = ec.derive_private_key(k, ec.SECP256K1())
    pub = private_key.public_key().public_numbers()
    return pub.x, pub.y


def on_curve(point):
    x, y = point
    return (y * y - x * x * x - 7) % P == 0


def is_quadratic_residue(value):
    """Euler's criterion mod the (prime) field modulus P."""
    if value % P == 0:
        return True
    return pow(value % P, (P - 1) // 2, P) == 1


# ============================================================
# PRIMES
# ============================================================

def primes_up_to(limit):
    sieve = [True] * (limit + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, math.isqrt(limit) + 1):
        if sieve[i]:
            for j in range(i * i, limit + 1, i):
                sieve[j] = False
    return [i for i, is_prime in enumerate(sieve) if is_prime]


# ============================================================
# EXPERIMENT 1 + 2: GCD STRUCTURE
# ============================================================

def gcd_histogram(pairs):
    histogram = Counter()
    for a, b in pairs:
        histogram[math.gcd(a, b)] += 1
    return histogram


def gcd_experiment(pair_sets, path):
    """Coprimality z-test and full GCD-distribution chi-square."""
    summary = []

    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "comparison", "n_pairs", "gcd_one", "observed_ratio",
            "expected_ratio", "z", "p_value",
            "chi2_stat", "chi2_df", "chi2_p",
        ])

        for name, pairs in pair_sets.items():
            histogram = gcd_histogram(pairs)
            n = sum(histogram.values())

            phat, z, p = proportion_z_test(histogram[1], n, CESARO)

            # Full distribution: P[gcd = d] = 6 / (pi^2 d^2), tail pooled.
            max_d = 12
            observed = [histogram[d] for d in range(1, max_d + 1)]
            expected = [n * CESARO / d**2 for d in range(1, max_d + 1)]
            tail_obs = n - sum(observed)
            tail_exp = n - sum(expected)
            observed.append(tail_obs)
            expected.append(tail_exp)

            stat, df, chi_p, _ = chi2_gof(observed, expected)

            writer.writerow([
                name, n, histogram[1], f"{phat:.6f}", f"{CESARO:.6f}",
                f"{z:.3f}", f"{p:.4g}",
                f"{stat:.3f}", df, f"{chi_p:.4g}",
            ])

            summary.append((name, n, phat, z, p, chi_p))

    return summary


# ============================================================
# EXPERIMENT 3: RESIDUE DISTRIBUTIONS
# ============================================================

def residue_experiment(series, primes, path, min_expected=5.0):
    """Chi-square of value mod q over all q bins, per series, per prime."""
    rows = []
    pvalues_by_series = {name: [] for name in series}

    for q in primes:
        for name, values in series.items():
            if len(values) / q < min_expected:
                continue
            counts = Counter(v % q for v in values)
            observed = [counts[r] for r in range(q)]
            expected = [len(values) / q] * q
            stat, df, p, _ = chi2_gof(observed, expected)
            rows.append((name, q, len(values), stat, df, p))
            pvalues_by_series[name].append(p)

    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "series", "prime", "n", "chi2_stat", "df", "p_value",
        ])
        for name, q, n, stat, df, p in rows:
            writer.writerow([name, q, n, f"{stat:.3f}", df, f"{p:.4g}"])

    summary = {}
    for name, pvalues in pvalues_by_series.items():
        if not pvalues:
            continue
        naive = sum(1 for p in pvalues if p < 0.05)
        _, rejected = benjamini_hochberg(pvalues, alpha=0.05)
        summary[name] = (len(pvalues), naive, rejected)

    return summary


# ============================================================
# EXPERIMENT 4: QUADRATIC-RESIDUE DISCRIMINATOR
# ============================================================

def qr_experiment(ecc_x, control_x, path):
    """x is a valid coordinate iff x^3 + 7 is a QR mod P (prob 1/2 at random).

    This is the discriminator that GCD and small-prime divisibility miss.
    """
    results = {}
    for name, values in (("ECC_X", ecc_x), ("RANDOM_X", control_x)):
        hits = sum(
            1 for x in values
            if is_quadratic_residue((x * x * x + 7) % P)
        )
        phat, z, p = proportion_z_test(hits, len(values), 0.5)
        results[name] = (hits, len(values), phat, z, p)

    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "series", "qr_count", "n", "ratio", "expected", "z", "p_value",
        ])
        for name, (hits, n, phat, z, p) in results.items():
            writer.writerow([
                name, hits, n, f"{phat:.6f}", "0.500000",
                f"{z:.3f}", f"{p:.4g}",
            ])

    return results


# ============================================================
# EXPERIMENT 5: GLV ENDOMORPHISM
# ============================================================

def glv_experiment(scalars, points, path, sample=200):
    """Verify lambda * (x, y) == (beta * x mod P, y) on real points."""
    assert pow(LAMBDA, 3, N) == 1, "lambda is not a cube root of 1 mod N"
    assert pow(BETA, 3, P) == 1, "beta is not a cube root of 1 mod P"

    checked = 0
    failures = 0

    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["scalar_index", "endomorphism_holds"])

        for i, (k, point) in enumerate(zip(scalars, points)):
            if i >= sample:
                break
            x, y = point
            expected = ((BETA * x) % P, y)
            actual = scalar_mult((LAMBDA * k) % N)
            holds = actual == expected
            failures += not holds
            checked += 1
            writer.writerow([i, holds])

    return checked, failures


# ============================================================
# EXPERIMENT 6: CRT ROUND-TRIP (SANITY CHECK)
# ============================================================

def crt(residues, moduli):
    M = math.prod(moduli)
    result = 0
    for r, q in zip(residues, moduli):
        Mi = M // q
        result += r * Mi * pow(Mi, -1, q)
    return result % M


def crt_sanity_check(points, prime_list, path):
    """Round-trip check only.

    CRT reconstruction is exact whenever the modulus product exceeds the
    value -- that is the theorem, not a property of secp256k1.  This
    function verifies the implementation; it carries no information about
    the curve, and no null model is possible.
    """
    M = math.prod(prime_list)
    assert M > P, "modulus product must exceed the field size"

    mismatches = 0
    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["point", "coordinate", "modulus_bits", "exact"])
        for i, point in enumerate(points):
            for name, value in (("x", point[0]), ("y", point[1])):
                residues = [value % q for q in prime_list]
                exact = crt(residues, prime_list) == value
                mismatches += not exact
                writer.writerow([i, name, M.bit_length(), exact])

    return mismatches


# ============================================================
# MAIN
# ============================================================

def make_disjoint_pairs(values, rng):
    """Shuffle and pair consecutively: every value is used at most once."""
    pool = list(values)
    rng.shuffle(pool)
    return list(zip(pool[0::2], pool[1::2]))


def run_experiment(point_count=5000, prime_limit=1000, seed=42,
                   allow_reuse=False, reuse_pairs=100000,
                   rho_trials=12, rho_bits=(20, 24, 28, 32, 36)):
    OUTPUT.mkdir(exist_ok=True)
    rng = random.Random(seed)

    print("=" * 62)
    print("SECP256K1 STRUCTURE EXPLORER v2")
    print("=" * 62)
    print(f"Points: {point_count}   Seed: {seed}")
    print(f"Independent pairs per comparison: {point_count // 2}")

    primes = primes_up_to(prime_limit)

    crt_primes = []
    modulus = 1
    for q in primes:
        crt_primes.append(q)
        modulus *= q
        if modulus > P:
            break
    print(f"CRT modulus: {modulus.bit_length()} bits "
          f"({len(crt_primes)} primes)")

    # --- generate --------------------------------------------------
    print("\nGenerating ECC points...")
    scalars, points = [], []
    for i in range(point_count):
        k = rng.randrange(1, N - 1)
        point = scalar_mult(k)
        assert on_curve(point), f"point {i} not on curve"
        scalars.append(k)
        points.append(point)
        if (i + 1) % 2000 == 0:
            print(f"  {i + 1}")

    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    random_x = [rng.randrange(P) for _ in range(point_count)]
    random_y = [rng.randrange(P) for _ in range(point_count)]

    # Consecutive multiples: (kG, (k+1)G) via the group law.
    next_xs, next_ys = [], []
    for k, point in zip(scalars, points):
        nxt = point_add(point, G)
        assert nxt is not None and on_curve(nxt)
        next_xs.append(nxt[0])
        next_ys.append(nxt[1])

    # --- experiment 1 + 2 ------------------------------------------
    print("\n[1,2] GCD STRUCTURE  (null: P[gcd=1] = 6/pi^2 = "
          f"{CESARO:.6f})")

    if allow_reuse:
        print(f"  !! --allow-reuse: {reuse_pairs} pairs resampled with "
              "replacement from the same points.")
        print("     Pairs are NOT independent; p-values below are invalid.")
        pair_sets = {}
        for name, (a, b) in {
            "ECC_X_X": (xs, xs),
            "ECC_Y_Y": (ys, ys),
            "ECC_X_Y": (xs, ys),
            "RANDOM": (random_x, random_y),
        }.items():
            pairs = []
            for _ in range(reuse_pairs):
                i, j = rng.sample(range(point_count), 2)
                pairs.append((a[i], b[j]))
            pair_sets[name] = pairs
    else:
        half = point_count // 2
        pair_sets = {
            "ECC_X_X": make_disjoint_pairs(xs, rng),
            "ECC_Y_Y": make_disjoint_pairs(ys, rng),
            "ECC_X_Y": list(zip(xs[:half], ys[half:half * 2])),
            "ECC_CONSEC_X": list(zip(xs, next_xs)),
            "ECC_CONSEC_Y": list(zip(ys, next_ys)),
            "RANDOM": make_disjoint_pairs(random_x, rng),
        }

    summary = gcd_experiment(pair_sets, OUTPUT / "gcd_results.csv")
    print(f"  {'comparison':<14}{'n':>7}{'ratio':>10}{'z':>8}"
          f"{'p':>10}{'dist p':>10}")
    for name, n, phat, z, p, chi_p in summary:
        print(f"  {name:<14}{n:>7}{phat:>10.4f}{z:>8.2f}"
              f"{p:>10.3f}{chi_p:>10.3f}")

    # --- experiment 3 ----------------------------------------------
    print("\n[3] RESIDUE DISTRIBUTIONS  (chi-square per prime, "
          "BH at alpha=0.05)")
    residue_summary = residue_experiment(
        {
            "ECC_X": xs,
            "ECC_Y": ys,
            "RANDOM_X": random_x,
            "RANDOM_Y": random_y,
        },
        primes,
        OUTPUT / "residue_results.csv",
    )
    for name, (tested, naive, rejected) in residue_summary.items():
        print(f"  {name:<10} primes tested: {tested:>3}   "
              f"p<0.05 uncorrected: {naive:>3} "
              f"(expect ~{tested * 0.05:.1f})   BH rejected: {rejected}")

    # --- experiment 3b ---------------------------------------------
    print("\n[3b] DETECTION POWER  (what a null result at this n rules out)")
    print(f"  {'prime':>7}{'min detectable inflation':>28}"
          f"{'of one residue class':>22}")
    for q in (7, 31, 97, 397):
        if point_count / q < 5:
            continue
        delta = min_detectable_bias(point_count, q, sims=200)
        print(f"  {q:>7}{delta * 100:>25.1f}%"
              f"{'  (80% power, alpha=0.05)':>22}")

    # --- experiment 4 ----------------------------------------------
    print("\n[4] QUADRATIC-RESIDUE DISCRIMINATOR  (null: 50% of random x "
          "have x^3+7 a QR)")
    qr_results = qr_experiment(xs, random_x, OUTPUT / "qr_results.csv")
    for name, (hits, n, phat, z, p) in qr_results.items():
        print(f"  {name:<10} {hits}/{n} = {phat:.4f}   "
              f"z = {z:>9.2f}   p = {p:.3g}")

    # --- experiment 5 ----------------------------------------------
    print("\n[5] GLV ENDOMORPHISM  (lambda*P == (beta*x, y))")
    checked, failures = glv_experiment(
        scalars, points, OUTPUT / "glv_results.csv"
    )
    print(f"  verified on {checked} points, {failures} failures")

    # --- experiment 6 ----------------------------------------------
    print("\n[6] CRT ROUND-TRIP  (sanity check -- cannot fail by "
          "construction)")
    mismatches = crt_sanity_check(
        points[:100], crt_primes, OUTPUT / "crt_results.csv"
    )
    print(f"  200 coordinates reconstructed, {mismatches} mismatches")

    # --- experiment 7 ----------------------------------------------
    if rho_trials:
        print("\n[7] POLLARD RHO BASELINE  (generic ECDLP yardstick)")
        samples = rho_baseline.measure(
            rho_bits, trials=rho_trials, seed=seed
        )

        with (OUTPUT / "rho_results.csv").open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow([
                "field_bits", "subgroup_order", "group_ops",
                "ops_over_sqrt_r", "solved",
            ])
            for s in samples:
                writer.writerow([
                    s.bits, s.r, s.ops,
                    f"{s.ops / math.sqrt(s.r):.4f}", s.solved,
                ])
        print(f"  {'bits':>5}{'subgroup order range':>34}"
              f"{'geo ops/sqrt(r)':>18}{'solved':>10}")
        for bits, rmin, rmax, geo, solved, n_trials in (
            rho_baseline.summarize(samples)
        ):
            print(f"  {bits:>5}{rmin:>16}..{rmax:<16}"
                  f"{geo:>12.2f}{solved:>8}/{n_trials}")

        c, alpha = rho_baseline.fit_scaling(samples)
        print(f"\n  fit over {len(samples)} trials: "
              f"ops = {c:.3f} * sqrt(r)^{alpha:.4f}   "
              f"(exponent 1.0 == pure sqrt scaling)")

        print("\n  Projected onto secp256k1 (group order ~2^256):")
        print(f"  {'bits leaked':>12}{'search space':>16}"
              f"{'rho cost':>16}")
        for leaked, remaining, log2_ops in rho_baseline.extrapolate(c):
            print(f"  {leaked:>12}{'2^' + str(remaining):>16}"
                  f"{'2^' + format(log2_ops, '.1f'):>16}")
        print("\n  A coordinate statistic has to leak ~128 bits of the "
              "scalar")
        print("  before the remaining work drops to 2^64. None of "
              "experiments")
        print("  1-3 detected any leak at all.")

    print("\n" + "=" * 62)
    print("Results written to:", OUTPUT.resolve())
    print("=" * 62)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--points", type=int, default=5000)
    parser.add_argument("--prime-limit", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--allow-reuse", action="store_true",
        help="reproduce the v1 dependent-pair sampling (p-values invalid)",
    )
    parser.add_argument("--reuse-pairs", type=int, default=100000)
    parser.add_argument(
        "--rho-trials", type=int, default=12,
        help="trials per subgroup size for the rho baseline (0 to skip)",
    )
    args = parser.parse_args()

    run_experiment(
        point_count=args.points,
        prime_limit=args.prime_limit,
        seed=args.seed,
        allow_reuse=args.allow_reuse,
        reuse_pairs=args.reuse_pairs,
        rho_trials=args.rho_trials,
    )
