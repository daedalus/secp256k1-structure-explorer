"""Generic Pollard rho ECDLP baseline.

Solves the discrete log on small curves of the same shape as secp256k1
(y^2 = x^3 + 7) across a range of subgroup sizes, measures the empirical
scaling constant in ops = c * sqrt(r), and extrapolates to secp256k1.

The point is to give the structural experiments a yardstick: any claimed
"structure" in the coordinates has to beat this generic bound to mean
anything.
"""

import math
import random
from collections import namedtuple


CurveSpec = namedtuple("CurveSpec", "p r generator")
RhoSample = namedtuple("RhoSample", "bits r ops solved")


# ------------------------------------------------------------
# Small-curve arithmetic: y^2 = x^3 + 7 over F_p
# ------------------------------------------------------------

def add(A, B, p):
    if A is None:
        return B
    if B is None:
        return A
    x1, y1 = A
    x2, y2 = B
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        s = (3 * x1 * x1) * pow(2 * y1, -1, p) % p
    else:
        s = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (s * s - x1 - x2) % p
    return x3, (s * (x1 - x3) - y1) % p


def mul(k, A, p):
    result = None
    addend = A
    while k:
        if k & 1:
            result = add(result, addend, p)
        addend = add(addend, addend, p)
        k >>= 1
    return result


def random_point(p, rng):
    while True:
        x = rng.randrange(p)
        rhs = (x * x * x + 7) % p
        if rhs == 0:
            return x, 0
        if pow(rhs, (p - 1) // 2, p) != 1:
            continue
        y = tonelli_shanks(rhs, p)
        if y is not None:
            return x, y


def tonelli_shanks(a, p):
    if p % 4 == 3:
        y = pow(a, (p + 1) // 4, p)
        return y if y * y % p == a else None
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, y = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
            if i == m:
                return None
        b = pow(c, 1 << (m - i - 1), p)
        m, c = i, b * b % p
        t, y = t * c % p, y * b % p
    return y if y * y % p == a else None


# ------------------------------------------------------------
# Order finding (BSGS over the Hasse interval)
# ------------------------------------------------------------

def point_order_multiple(A, p):
    """Find m > 0 in the Hasse interval with m*A = O, via BSGS."""
    lo = p + 1 - 2 * math.isqrt(p) - 1
    hi = p + 1 + 2 * math.isqrt(p) + 1
    width = hi - lo
    step = math.isqrt(width) + 1

    base = mul(lo, A, p)
    giant = mul(step, A, p)

    # Baby steps: table[j*A] = j  for j in [0, step]
    table = {}
    current = None
    for j in range(step + 1):
        key = "O" if current is None else current
        table.setdefault(key, j)
        current = add(current, A, p)

    # Giant steps: look for (lo + i*step)*A == j*A, so m = lo + i*step - j
    current = base
    for i in range(step + 2):
        key = "O" if current is None else current
        if key in table:
            m = lo + i * step - table[key]
            if m > 0 and mul(m, A, p) is None:
                return m
        current = add(current, giant, p)
    return None


def factorize(n):
    factors = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            factors[d] = factors.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


def is_prime(n):
    if n < 2:
        return False
    for small in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % small == 0:
            return n == small
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def random_prime(lo, hi, rng):
    while True:
        candidate = rng.randrange(lo, hi) | 1
        if candidate % 3 and candidate % 7 and is_prime(candidate):
            return candidate


def build_curve(bits, rng, min_subgroup_bits):
    """Find a curve y^2=x^3+7 over F_p with a large prime-order subgroup."""
    for _ in range(200):
        p = random_prime(1 << (bits - 1), 1 << bits, rng)
        if p <= 3:
            continue
        A = random_point(p, rng)
        if A is None:
            continue
        m = point_order_multiple(A, p)
        if not m:
            continue
        r = max(factorize(m))
        if r.bit_length() < min_subgroup_bits or r < 1000:
            continue
        generator = mul(m // r, A, p)
        if generator is None:
            continue
        return CurveSpec(p=p, r=r, generator=generator)
    return None


# ------------------------------------------------------------
# Pollard rho (r-adding walk, Floyd cycle detection)
# ------------------------------------------------------------

def rho_dlog(Q, Gen, r, p, rng, branches=20, max_ops=50_000_000):
    """Solve Q = x*Gen in a subgroup of prime order r. Returns (x, ops)."""
    coeffs = [
        (rng.randrange(r), rng.randrange(r))
        for _ in range(branches)
    ]
    steps = [
        add(mul(a, Gen, p), mul(b, Q, p), p)
        for a, b in coeffs
    ]

    def branch(point):
        return point[0] % branches if point else 0

    def walk(point, a, b):
        i = branch(point)
        da, db = coeffs[i]
        return add(point, steps[i], p), (a + da) % r, (b + db) % r

    a0, b0 = rng.randrange(r), rng.randrange(r)
    start = add(mul(a0, Gen, p), mul(b0, Q, p), p)

    ta, tb, tortoise = a0, b0, start
    ha, hb, hare = a0, b0, start
    ops = 0

    while ops < max_ops:
        tortoise, ta, tb = walk(tortoise, ta, tb)
        hare, ha, hb = walk(hare, ha, hb)
        hare, ha, hb = walk(hare, ha, hb)
        ops += 3

        if tortoise == hare:
            denominator = (tb - hb) % r
            if denominator == 0:
                return None, ops
            x = (ha - ta) * pow(denominator, -1, r) % r
            return x, ops

    return None, ops


def measure(bits_list, trials, seed=7, min_subgroup_bits=None):
    """Run rho across subgroup sizes.

    Returns one RhoSample per trial.  Each trial builds its own curve, so
    samples are kept individually -- averaging ops over trials with
    different subgroup orders would be meaningless.
    """
    rng = random.Random(seed)
    samples = []

    for bits in bits_list:
        floor_bits = min_subgroup_bits or max(bits - 6, 10)

        for _ in range(trials):
            curve = build_curve(bits, rng, floor_bits)
            if curve is None:
                continue
            secret = rng.randrange(1, curve.r)
            Q = mul(secret, curve.generator, curve.p)
            recovered, ops = rho_dlog(
                Q, curve.generator, curve.r, curve.p, rng
            )
            samples.append(RhoSample(
                bits=bits,
                r=curve.r,
                ops=ops,
                solved=(recovered is not None
                        and recovered % curve.r == secret),
            ))

    return samples


def summarize(samples):
    """Geometric mean of ops/sqrt(r), grouped by requested field size."""
    groups = {}
    for s in samples:
        groups.setdefault(s.bits, []).append(s)

    rows = []
    for bits in sorted(groups):
        group = groups[bits]
        ratios = [s.ops / math.sqrt(s.r) for s in group]
        geo = math.exp(sum(math.log(x) for x in ratios) / len(ratios))
        rows.append((
            bits,
            min(s.r for s in group),
            max(s.r for s in group),
            geo,
            sum(s.solved for s in group),
            len(group),
        ))
    return rows


def fit_scaling(results):
    """Least squares on log(ops) = log(c) + alpha * log(sqrt(r))."""
    xs = [math.log(math.sqrt(s.r)) for s in results]
    ys = [math.log(s.ops) for s in results]
    n = len(xs)
    if n < 2:
        return float("nan"), float("nan")
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    alpha = sxy / sxx
    log_c = my - alpha * mx
    return math.exp(log_c), alpha


def extrapolate(c, group_bits=256, leak_bits=(0, 32, 64, 96, 128, 160)):
    """Project the measured constant onto secp256k1.

    A structural attack that leaks `b` bits of the scalar leaves a search
    space of 2^(group_bits - b), which generic rho clears in
    c * 2^((group_bits - b) / 2) group operations.
    """
    rows = []
    for b in leak_bits:
        remaining = group_bits - b
        log2_ops = math.log2(c) + remaining / 2.0
        rows.append((b, remaining, log2_ops))
    return rows
