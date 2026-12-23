"""Products B=x*y with a conditional one-witness proof for N=B^L+1.

Here x is even, 3 does not divide B, 4y>x, and L is a positive power
of two greater than 1. Put R=rad(odd part of y), H=3^((N-1)/(2R)) mod N.
If N is prime, N=5 mod 12 implies H^R=-1 by Euler's criterion.

Suppose H^R=-1 mod N and gcd(N, product(H^(R/r)+1 for primes r|R))=1.
For every prime q|N the order of 3 mod q divides N-1 and has its full
2-part. If that order divided (N-1)/r, H^(R/r) would square to 1 mod q
and have odd r-th power -1, hence equal -1. The gcd excludes this.
Thus the order also contains the full r-parts of N-1 for every r|R.
Since 2y divides B even when y is even, (2y)^L divides q-1. Now
(2y)^2>B implies q>=1+(2y)^L>sqrt(N), proving primality.

A proper nontrivial gcd proves compositeness. When the sign test passes
and the gcd is N, this witness is inconclusive.
"""
from itertools import count, islice
from math import gcd, isqrt, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import family


def axes():
    xs = list(islice((x for x in count(1088, 2) if x % 3), 128))
    ys = list(islice((y for y in count(784) if y % 3), 127))
    return xs, ys


def factors(y):
    """Return the distinct odd prime divisors of y, in ascending order."""
    family.require(y > 0, "expected a positive multiplier")
    y //= y & -y
    primes = []
    p = 3
    while p * p <= y:
        if y % p == 0:
            primes.append(p)
            while y % p == 0:
                y //= p
        p += 2
    if y > 1:
        primes.append(y)
    return primes


def witness(x, y):
    """Proof parameters only. The large exponentiation is a separate job."""
    family.require(x > 0 and x % 2 == 0 and x < 4 * y and x * y % 3,
                   "invalid product for the base-3 proof")
    primes = factors(y)
    return dict(B=x * y, odd_primes=primes, R=prod(primes), order_base=2 * y)


def _inventory():
    xs, ys = axes()
    low = family.minimum_base()
    products = [x * y for x in xs for y in ys if low <= x * y <= family.MAX_B]
    distinct = set(products)
    previous = distinct.intersection(row["B"] for row in family.family())
    splits = {B for B in distinct if family.split(B) is not None}
    bases = sorted(distinct - previous - splits)
    stats = dict(pairs=len(xs) * len(ys), in_range_pairs=len(products),
                 distinct_in_range=len(distinct), previous_proth=len(previous),
                 algebraic_splits=sorted(splits), candidates=len(bases),
                 minimum_B=bases[0], maximum_B=bases[-1])
    return bases, stats


def candidates():
    """Ascending distinct eligible bases after earlier work and algebraic splits."""
    return _inventory()[0]


def _small_test(x, y, length):
    params = witness(x, y)
    N = params["B"]**length + 1
    R = params["R"]
    H = pow(3, (N - 1) // (2 * R), N)
    sign = pow(H, R, N)
    g = gcd(N, prod(pow(H, R // r, N) + 1 for r in params["odd_primes"]))
    family.require((N - 1) % (2 * R) == 0 and N % 12 == 5 and
                   sign == pow(3, (N - 1) // 2, N), "incorrect witness exponent")
    if 1 < g < N or sign != N - 1:
        result = "composite"
    elif g == N:
        result = "inconclusive"
    else:
        result = "prime"

    divisor = next((p for p in range(3, isqrt(N) + 1, 2) if N % p == 0), None)
    family.require(result == "inconclusive" or (result == "prime") == (divisor is None),
                   "witness disagrees with trial division")
    return dict(x=x, y=y, length=length, N=N, R=R, H=H, gcd=g,
                result=result, first_divisor=divisor)


def controls():
    xs, ys = axes()
    family.require(max(xs) < 4 * min(ys) and all(x % 2 == 0 and x % 3 for x in xs)
                   and all(y % 3 for y in ys), "bad proof domain")
    for y in ys:
        expected = [r for r in range(3, y + 1, 2) if y % r == 0 and
                    all(r % p for p in range(3, isqrt(r) + 1, 2))]
        family.require(factors(y) == expected, "wrong odd prime divisors")
    bases, stats = _inventory()
    family.require(family.digits(bases[0]) >= family.MIN_DIGITS, "below digit threshold")
    for B in bases:
        family.carry_bounds(B)

    cases = [(2, 2, 2), (2, 5, 4), (2, 10, 2), (2, 70, 2), (2, 70, 4),
             (4, 70, 2), (38, 25, 2), (28, 53, 2)]
    tests = [_small_test(*case) for case in cases]
    uncertain = {t["first_divisor"] is None for t in tests if t["result"] == "inconclusive"}
    family.require(uncertain == {False, True} and any(1 < t["gcd"] < t["N"] for t in tests)
                   and any(t["result"] == "prime" and t["R"] > 1 for t in tests),
                   "missing witness outcomes")
    return dict(**stats, proof_controls=tests)
