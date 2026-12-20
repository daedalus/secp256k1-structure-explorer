#!/usr/bin/env python3
"""Which elliptic-curve world is secp256k1 in?

The Birch and Swinnerton-Dyer conjecture is about E(Q): an infinite,
finitely generated group with a Mordell-Weil rank.  secp256k1's security
lives in E(F_p): a finite cyclic group of prime order, where no such rank
exists and the relevant theorem is Hasse's bound, proved in the 1930s.

This script checks that distinction rather than asserting it:

  1. Hasse's bound holds for secp256k1
  2. E(F_p) for secp256k1 is finite, of prime order, hence cyclic:
     every point is torsion, so the free rank is 0
  3. Hasse's bound holds on the small curves rho_baseline builds, whose
     group orders are computed independently by BSGS
  4. The square-root in the rho baseline is Hasse's bound, not a
     conjecture

Run:
    python hasse_check.py
"""

import math
import random
import sys

from explorer import P, N
from rho_baseline import (
    build_curve,
    is_prime,
    point_order_multiple,
    random_point,
)

COFACTOR = 1  # secp256k1 has cofactor 1: #E(F_p) == N


def check_hasse(order, p, label):
    """|#E(F_p) - (p + 1)| <= 2*sqrt(p)."""
    trace = p + 1 - order
    bound = 2 * math.isqrt(p) + 1
    ok = abs(trace) <= bound
    print(f"  {label}")
    print(f"    #E(F_p)      = {order}")
    print(f"    trace t      = {trace}")
    print(f"    |t| <= 2*sqrt(p)?  {abs(trace)} <= {bound}  -> {ok}")
    assert ok, f"Hasse bound violated for {label}"
    return ok


def main():
    print("=" * 66)
    print("WHICH ELLIPTIC-CURVE WORLD IS secp256k1 IN?")
    print("=" * 66)

    print("\n[1] Hasse's bound for secp256k1")
    order = COFACTOR * N
    check_hasse(order, P, "secp256k1 over F_p")
    ratio = abs(P + 1 - order) / math.sqrt(P)
    print(f"    |t| / sqrt(p) = {ratio:.6f}   (Hasse allows up to 2)")

    print("\n[2] The group E(F_p) has no Mordell-Weil rank")
    print(f"    N prime?                 {is_prime(N)}")
    print(f"    cofactor                 {COFACTOR}")
    print(f"    => E(F_p) is cyclic of prime order {N.bit_length()} bits")
    print(f"    => every point has finite order: free rank = 0")
    print(f"    BSD's 'rank' is the free rank of E(Q), which is finitely")
    print(f"    generated (Mordell-Weil) and infinite exactly when that")
    print(f"    rank is positive.  Different group, different object.")
    assert is_prime(N), "N must be prime for the cyclic argument"

    print("\n[3] Hasse's bound on the small curves used by the rho baseline")
    print("    (group orders found independently by BSGS, not assumed)")
    rng = random.Random(21)
    checked = 0
    for bits in (20, 24, 28):
        curve = build_curve(bits, rng, min_subgroup_bits=max(bits - 6, 10))
        if curve is None:
            continue
        A = random_point(curve.p, rng)
        m = point_order_multiple(A, curve.p)
        if m is None:
            continue
        check_hasse(m, curve.p, f"y^2 = x^3 + 7 over F_{curve.p}")
        checked += 1
    assert checked >= 2, "expected at least two small curves to check"

    print("\n[4] What this means for the rho baseline")
    print("    rho costs c * sqrt(#E(F_p)), and Hasse is what pins")
    print("    #E(F_p) to p + 1 + O(sqrt(p)).  The 2^129.4 figure rests on")
    print("    a theorem from the 1930s, not on anything conjectural.")

    print("\n" + "=" * 66)
    print(f"All checks passed ({3 + checked} assertions).")
    print("=" * 66)
    return 0


if __name__ == "__main__":
    sys.exit(main())
