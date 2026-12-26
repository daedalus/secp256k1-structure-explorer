# secp256k1 Arithmetic Structure Explorer

I, Darío Clavijo can only take credit for prompting several LLMs to make this piece of work.

Tests whether secp256k1 point coordinates differ measurably from uniform
random integers in `[0, p)`.

Every experiment is paired with an explicit null model and a p-value.
Nothing is reported as a "fingerprint" unless it survives a test, and the
one statistic that *does* separate ECC coordinates from random integers is
included precisely to show what a real discriminator looks like next to the
ones that find nothing.

## Install and run

```sh
pip install -r requirements.txt
python explorer.py                  # ~11 s, 5000 points
python explorer.py --points 20000
python explorer.py --rho-trials 0   # skip the Pollard rho baseline
```

CSV output lands in `results/`.

## Experiments

| # | Test | Null model |
|---|------|-----------|
| 1 | Coprimality of coordinate pairs | `P[gcd = 1] = 6/pi^2 = 0.607927` |
| 2 | Full GCD distribution | `P[gcd = d] = 6/(pi^2 d^2)` |
| 3 | Residue distribution mod q | uniform over `q` bins, chi-square, Benjamini-Hochberg across primes |
| 3b | Detection power | what magnitude of bias the current `n` could have caught |
| 4 | Quadratic-residue discriminator | 50% of random `x` have `x^3 + 7` a QR |
| 5 | GLV endomorphism | `lambda * P == (beta * x, y)` |
| 6 | CRT round-trip | sanity check only — cannot fail by construction |
| 7 | Pollard rho baseline | measured `ops = c * sqrt(r)` on small curves |

`leakage_test.py` runs separately and asks the question the table above
circles: does any coordinate statistic carry information about the scalar?

```sh
python leakage_test.py 20000
```

## Results

**GCD and residue tests find nothing**, as expected. At 5000 points, with
disjoint (independent) pairs:

```
comparison          n     ratio       z         p    dist p
ECC_X_X          2500    0.6064   -0.16     0.876     0.973
ECC_Y_Y          2500    0.6032   -0.48     0.628     0.333
ECC_CONSEC_X     5000    0.5966   -1.64     0.101     0.660
RANDOM           2500    0.6156    0.79     0.432     0.240
```

Residue chi-squares across 168 primes: zero rejections after BH correction,
for ECC and control alike.

**The quadratic-residue test separates perfectly:**

```
ECC_X      5000/5000 = 1.0000   z = 70.71   p = 0
RANDOM_X   2499/5000 = 0.4998   z = -0.03   p = 0.977
```

Every valid x-coordinate has `x^3 + 7` a quadratic residue mod p; a random
integer has it half the time. This is the curve's definition, not a leak —
it separates perfectly and is worth nothing to an attacker. Included as a
positive control: a test that *can* detect structure, to show the GCD tests
aren't simply blind.

**Pollard rho baseline.** Generic ECDLP solved on small curves of the same
shape (`y^2 = x^3 + 7`), group order found by BSGS over the Hasse interval,
prime-order subgroup extracted, solved with a 20-branch r-adding walk:

```
fit over 60 trials: ops = 2.611 * sqrt(r)^1.0025     60/60 solved
```

Exponent 1.0025 across subgroup orders from 2^7 to 6e10 — pure square-root
scaling. Projected onto secp256k1:

| bits leaked | search space | rho cost |
|---|---|---|
| 0 | 2^256 | **2^129.4** |
| 64 | 2^192 | 2^97.4 |
| 128 | 2^128 | 2^65.4 |

A coordinate statistic must leak ~128 bits of the scalar before the
remaining work reaches even 2^64. Experiments 1–3 detect zero bits.

**Scalar leakage: none detected.** 66 chi-square independence tests between
features of `k` (`k mod {2,3,5,7,11}`, top bits) and features of `(x, y)`
(`x mod q`, `y mod q`, `legendre(x)`, `gcd(x,y)>1`, top bits), over 20 000
known-scalar points:

```
p < 0.05 uncorrected: 3   (expect ~3.3 by chance)
surviving Benjamini-Hochberg: 0
```

With a positive control establishing the test is not blind — an observable
equal to `k mod 7` a fraction of the time, noise otherwise:

```
leak = 5.00%   detection rate = 100%
leak = 1.50%   detection rate =  85%
leak = 1.00%   detection rate =  35%
leak = 0.00%   detection rate =   2%
```

The tests would catch a leak of 1.5% of a single base-7 digit. They find
zero. This is expected: GCD and divisibility are properties of the integer
lift of a coordinate, and neither `P -> x(P)` nor `F_p -> Z` is a
homomorphism, so there is no algebraic pullback to `k`. The only CRT-style
attack on a discrete log is Pohlig-Hellman, which factors the *group order* —
and secp256k1's `n` is prime with cofactor 1.

**The structure that does exist.** `p = 1 mod 3`, so the curve has CM by
`Z[zeta_3]` and a six-element automorphism group: `(beta^i * x, +/- y)` for
`i = 0,1,2`, each equal to `+/- lambda^i * P` (experiment 5 verifies this).
Rho gains `sqrt(|Aut|)` on such a curve, so `sqrt(6) ~ 2.45`:

```
2^129.4  ->  2^128.1
```

That is the complete inventory of known exploitable structure, and it is
worth 1.3 bits. The GLV endomorphism is the speedup, not a weakness, and it
has already been banked.

## Methodological notes

Three things this version does that the original (`legacy/explorer_v1.py`)
did not:

**Pairs are independent.** v1 drew 100 000 pairs from 5 000 points via
`rng.sample`, so each coordinate appeared ~40 times. The effective sample
size was far below 100 000 and the variance was badly understated. Under
that scheme `ECC_Y_Y` reads z = 4.08, p < 0.001, and the distribution
chi-square reads p ~ 0 for *every* group including the random control. With
disjoint pairs the same data gives |z| < 0.5 everywhere. The "signal" was
the reuse. Pass `--allow-reuse` to reproduce it.

**Null results are quantified.** Experiment 3b reports the smallest bias the
test could have caught at the current sample size:

```
prime 7     12.9%   min detectable inflation of one residue class
prime 97    90.5%   (80% power, alpha = 0.05, n = 5000)
```

So "we found nothing" at q = 97 rules out almost nothing. Power scales as
`sqrt(n)`.

**The CRT section claims nothing.** CRT reconstruction is exact whenever the
modulus product exceeds the value — that is the theorem, not a property of
secp256k1. It would produce identical output for random integers. Kept as an
implementation sanity check and labelled as one.

## Two different elliptic-curve worlds

The Birch and Swinnerton-Dyer conjecture is about elliptic curves, and so is
this repository, but they are not about the same group. Worth stating
plainly, because the conflation is easy to make in both directions.

| | BSD | secp256k1 |
|---|---|---|
| Group | `E(Q)` | `E(F_p)` |
| Structure | finitely generated, free part + torsion | finite cyclic, prime order |
| "Rank" | free rank — what BSD computes | does not exist; every point is torsion |
| Relevant theorem | BSD (open / claimed) | Hasse's bound (proved, 1930s) |

The finite-field analogue of the Riemann hypothesis is Hasse's bound,
`|#E(F_p) - (p+1)| <= 2*sqrt(p)`. That is what pins the group order, and it
is what `point_order_multiple` in `rho_baseline.py` searches over. The
square root in the `2^129.4` figure is Hasse's, and it has been a theorem
since the 1930s. `hasse_check.py` verifies this rather than asserting it:

```sh
python hasse_check.py
```

It checks the bound on secp256k1 itself (`|t|/sqrt(p) = 1.2708`, against an
allowed 2), confirms `N` is prime with cofactor 1 so that `E(F_p)` is cyclic
and free rank 0, and re-checks the bound on small curves whose orders are
found independently by BSGS.

### The one place rank theory did meet the ECDLP

Not a distant connection: Silverman's *xedni calculus* lifts points from
`F_p` to `Q` and builds an elliptic curve over `Q` through them — if the
lifted points are linearly dependent, the ECDLP is solved. Dependency is
exactly a statement about the Mordell-Weil rank of the lifted curve.

It fails anyway, and a proof of BSD does not revive it. The obstruction is
heights, not unknown ranks: the odds against finding a suitable lifting are
prohibitive, because the attack requires lifting an asymptotically
increasing number of random points to rational points of bounded height.
Knowing `rank = ord_{s=1} L(E,s)` tells you the rank of a curve you already
have; it does not produce curves of small rank *and* small height through
prescribed points.

- J. H. Silverman, *The xedni calculus and the elliptic curve discrete
  logarithm problem*, Des. Codes Cryptogr. 20 (2000).
- M. J. Jacobson, N. Koblitz, J. H. Silverman, A. Stein, E. Teske,
  *Analysis of the xedni calculus attack*, Des. Codes Cryptogr. 20 (2000),
  41-64.
- J. H. Silverman, J. Suzuki, *Elliptic curve discrete logarithms and the
  index calculus*, ASIACRYPT 1998, LNCS 1514, 110-125.
- J. H. Silverman, *Lifting and elliptic curve discrete logarithms*, SAC
  2008, LNCS 5381, 82-102.

## Caveat

Experiment 7 measures the *generic* bound. It is the floor any claimed break
has to beat, not evidence that no break exists. It says nothing about
structure-specific attacks.

## Files

```
explorer.py             main entry point
leakage_test.py         scalar-vs-coordinate independence tests + positive control
hasse_check.py          verifies which curve world secp256k1 lives in
stats_core.py           chi-square / normal tails, BH, power probe (stdlib only)
rho_baseline.py         small-curve ECDLP: BSGS order finding + Pollard rho
legacy/explorer_v1.py   original script, kept for the --allow-reuse comparison
```
