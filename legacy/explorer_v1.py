
#!/usr/bin/env python3
"""
secp256k1 Arithmetic Structure Explorer
========================================

Investigates:
  1. Random scalar multiplication
  2. Coordinate GCD distributions
  3. Prime divisibility fingerprints
  4. Consecutive scalar multiples
  5. Cross-coordinate correlations
  6. CRT reconstruction
  7. Modular residue distributions
  8. Reproducible random controls

Install:
    pip install cryptography

Run:
    python explorer.py

For larger experiments:
    python explorer.py --points 20000 --pairs 1000000
"""

import argparse
import csv
import math
import random
from pathlib import Path
from collections import Counter, defaultdict

from cryptography.hazmat.primitives.asymmetric import ec


# ============================================================
# PARAMETERS
# ============================================================

P = 2**256 - 2**32 - 977

N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

G = (
    55066263022277343669578718895168534326250603453777594175500187360389116729240,
    32670510020758816978083085130507043184471273380659243275938904335757337482424
)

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

        slope = (
            3 * x1 * x1 *
            pow(2 * y1, -1, P)
        ) % P

    else:

        slope = (
            (y2-y1) *
            pow((x2-x1) % P, -1, P)
        ) % P

    x3 = (slope*slope-x1-x2) % P
    y3 = (slope*(x1-x3)-y1) % P

    return x3, y3


def scalar_mult(k):

    private_key = ec.derive_private_key(
        k,
        ec.SECP256K1()
    )

    pub = private_key.public_key().public_numbers()

    return pub.x, pub.y


def validate_point(point):

    x, y = point

    assert (y*y - x*x*x - 7) % P == 0

    return True


# ============================================================
# PRIME GENERATION
# ============================================================

def primes_up_to(limit):

    sieve = [True] * (limit + 1)

    sieve[0] = False
    sieve[1] = False

    for i in range(2, math.isqrt(limit)+1):

        if sieve[i]:

            for j in range(i*i, limit+1, i):
                sieve[j] = False

    return [
        i for i, is_prime in enumerate(sieve)
        if is_prime
    ]


# ============================================================
# CHINESE REMAINDER THEOREM
# ============================================================

def crt(residues, moduli):

    M = math.prod(moduli)

    result = 0

    for r, q in zip(residues, moduli):

        Mi = M // q

        inverse = pow(Mi, -1, q)

        result += r * Mi * inverse

    return result % M


def crt_reconstruct(value, prime_list):

    residues = [
        value % q
        for q in prime_list
    ]

    M = math.prod(prime_list)

    reconstructed = crt(
        residues,
        prime_list
    )

    return reconstructed, M, residues


def crt_experiment(points, primes):

    path = OUTPUT / "crt_results.csv"

    with path.open("w", newline="") as f:

        writer = csv.writer(f)

        writer.writerow([
            "point",
            "coordinate",
            "modulus_bits",
            "reconstructed",
            "exact"
        ])

        for i, point in enumerate(points):

            for name, value in [
                ("x", point[0]),
                ("y", point[1])
            ]:

                reconstructed, M, residues = (
                    crt_reconstruct(value, primes)
                )

                exact = (
                    M > P and
                    reconstructed == value
                )

                writer.writerow([
                    i,
                    name,
                    M.bit_length(),
                    reconstructed,
                    exact
                ])

                if M > P:
                    assert exact

    print("CRT reconstruction:", path)


# ============================================================
# STATISTICAL UTILITIES
# ============================================================

def gcd_stats(pairs):

    histogram = Counter()

    for a, b in pairs:

        histogram[math.gcd(a, b)] += 1

    total = sum(histogram.values())

    return {
        "total": total,
        "gcd_one": histogram[1],
        "gcd_gt_one": total-histogram[1],
        "gcd_one_ratio": histogram[1]/total,
        "largest_gcd": max(histogram),
        "histogram": histogram
    }


def save_gcd_results(results):

    path = OUTPUT / "gcd_results.csv"

    with path.open("w", newline="") as f:

        writer = csv.writer(f)

        writer.writerow([
            "comparison",
            "gcd",
            "frequency"
        ])

        for name, stats in results.items():

            for g, count in sorted(
                stats["histogram"].items()
            ):

                writer.writerow([
                    name,
                    g,
                    count
                ])

    return path


def prime_fingerprint(values, primes):

    return {
        q: sum(v % q == 0 for v in values)
        for q in primes
    }


# ============================================================
# MODULAR RESIDUE DISTRIBUTIONS
# ============================================================

def residue_experiment(ecc_values, control_values, primes):

    path = OUTPUT / "residue_results.csv"

    with path.open("w", newline="") as f:

        writer = csv.writer(f)

        writer.writerow([
            "prime",
            "ecc_zero_count",
            "control_zero_count",
            "ecc_zero_frequency",
            "control_zero_frequency"
        ])

        for q in primes:

            ecc_count = sum(
                v % q == 0
                for v in ecc_values
            )

            control_count = sum(
                v % q == 0
                for v in control_values
            )

            writer.writerow([
                q,
                ecc_count,
                control_count,
                ecc_count/len(ecc_values),
                control_count/len(control_values)
            ])

    return path


# ============================================================
# CONSECUTIVE MULTIPLES
# ============================================================

def consecutive_experiment(points):

    path = OUTPUT / "consecutive_results.csv"

    pairs = {
        "X": [],
        "Y": [],
        "X_Y": []
    }

    for k, point in points:

        next_point = point_add(point, G)

        x1, y1 = point
        x2, y2 = next_point

        pairs["X"].append((x1, x2))
        pairs["Y"].append((y1, y2))
        pairs["X_Y"].append((x1, y2))

        assert next_point == scalar_mult(k+1)

    with path.open("w", newline="") as f:

        writer = csv.writer(f)

        writer.writerow([
            "comparison",
            "gcd",
            "frequency"
        ])

        for name, values in pairs.items():

            stats = gcd_stats(values)

            for g, count in sorted(
                stats["histogram"].items()
            ):

                writer.writerow([
                    name,
                    g,
                    count
                ])

            print(
                "Consecutive",
                name,
                "GCD=1:",
                stats["gcd_one_ratio"]
            )

    return path


# ============================================================
# MAIN EXPERIMENT
# ============================================================

def run_experiment(
    point_count=5000,
    pair_count=100000,
    prime_limit=1000,
    seed=42
):

    OUTPUT.mkdir(exist_ok=True)

    rng = random.Random(seed)

    print("="*60)
    print("SECP256K1 STRUCTURE EXPLORER")
    print("="*60)

    print("Points:", point_count)
    print("Pairs:", pair_count)
    print("Seed:", seed)

    primes = primes_up_to(prime_limit)

    # Include enough pairwise coprime moduli for CRT.
    crt_primes = []

    modulus = 1

    for q in primes:

        crt_primes.append(q)
        modulus *= q

        if modulus > P:
            break

    print(
        "CRT modulus bits:",
        modulus.bit_length()
    )

    # --------------------------------------------------------
    # Generate scalar multiples
    # --------------------------------------------------------

    print("\nGenerating ECC points...")

    points = []
    consecutive = []

    for i in range(point_count):

        k = rng.randrange(1, N-1)

        point = scalar_mult(k)

        validate_point(point)

        points.append(point)
        consecutive.append((k, point))

        if (i+1) % 500 == 0:
            print("Generated:", i+1)

    xs = [point[0] for point in points]
    ys = [point[1] for point in points]

    # --------------------------------------------------------
    # Random integer controls
    # --------------------------------------------------------

    print("\nGenerating controls...")

    random_x = [
        rng.randrange(P)
        for _ in range(point_count)
    ]

    random_y = [
        rng.randrange(P)
        for _ in range(point_count)
    ]

    # --------------------------------------------------------
    # Prime fingerprints
    # --------------------------------------------------------

    print("\nPRIME FINGERPRINTS")

    fingerprints = {
        "ECC_X": prime_fingerprint(xs, primes),
        "ECC_Y": prime_fingerprint(ys, primes),
        "RANDOM_X": prime_fingerprint(random_x, primes),
        "RANDOM_Y": prime_fingerprint(random_y, primes)
    }

    with (
        OUTPUT / "prime_fingerprints.csv"
    ).open("w", newline="") as f:

        writer = csv.writer(f)

        writer.writerow([
            "prime",
            *fingerprints.keys()
        ])

        for q in primes:

            writer.writerow([
                q,
                *[
                    fingerprints[name][q]
                    for name in fingerprints
                ]
            ])

    for name, fingerprint in fingerprints.items():

        top = sorted(
            fingerprint.items(),
            key=lambda item: -item[1]
        )[:10]

        print(name, top)

    # --------------------------------------------------------
    # GCD experiments
    # --------------------------------------------------------

    print("\nGCD EXPERIMENTS")

    pair_types = defaultdict(list)

    for _ in range(pair_count):

        i, j = rng.sample(
            range(point_count), 2
        )

        pair_types["ECC_X_X"].append(
            (xs[i], xs[j])
        )

        pair_types["ECC_Y_Y"].append(
            (ys[i], ys[j])
        )

        pair_types["ECC_X_Y"].append(
            (xs[i], ys[j])
        )

        pair_types["ECC_Y_X"].append(
            (ys[i], xs[j])
        )

        pair_types["RANDOM"].append((
            rng.randrange(P),
            rng.randrange(P)
        ))

    gcd_results = {}

    for name, pairs in pair_types.items():

        stats = gcd_stats(pairs)

        gcd_results[name] = stats

        print(
            name,
            "GCD=1:",
            round(stats["gcd_one_ratio"], 6),
            "largest:",
            stats["largest_gcd"]
        )

    save_gcd_results(gcd_results)

    # --------------------------------------------------------
    # Consecutive scalar multiples
    # --------------------------------------------------------

    print("\nCONSECUTIVE MULTIPLES")

    consecutive_experiment(consecutive)

    # --------------------------------------------------------
    # CRT reconstruction
    # --------------------------------------------------------

    print("\nCRT")

    crt_experiment(
        points[:100],
        crt_primes
    )

    # --------------------------------------------------------
    # Residue distribution
    # --------------------------------------------------------

    print("\nRESIDUE EXPERIMENT")

    residue_experiment(
        xs,
        random_x,
        primes
    )

    residue_experiment(
        ys,
        random_y,
        primes
    )

    # --------------------------------------------------------
    # Final validation
    # --------------------------------------------------------

    print("\nVALIDATION")

    assert all(
        math.gcd(a, b) >= 1
        for a, b in pair_types["ECC_X_X"]
    )

    assert all(
        validate_point(point)
        for point in points[:100]
    )

    print("All point validations passed.")
    print("CRT reconstruction checked.")
    print("Results written to:", OUTPUT.resolve())


# ============================================================
# COMMAND LINE
# ============================================================

if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--points",
        type=int,
        default=5000
    )

    parser.add_argument(
        "--pairs",
        type=int,
        default=100000
    )

    parser.add_argument(
        "--prime-limit",
        type=int,
        default=1000
    )

    parser.add_argument(
        "--seed",
        type=int,
        default=42
    )

    args = parser.parse_args()

    run_experiment(
        point_count=args.points,
        pair_count=args.pairs,
        prime_limit=args.prime_limit,
        seed=args.seed
    )
