"""Local prime-density bounds when adding independent Proth exponent axes."""

from itertools import product
from math import gcd, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import gcd as mp_gcd
from gmpy2 import jacobi, powmod, primorial

from grid_eisenstein_slice import prime_range

X = 2**26
T = 8_000_000_000
K = 9999
ODD = prime_range(5, 53)
BASES = [4] + [p if p % 3 == 1 else 2 * p for p in ODD]
RANKS = (2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15)


def progression(m, phi, log_y):
    """Upper bound on the reciprocal sum in one reduced residue class."""
    assert 3 <= m <= K
    top, bottom = arb(T).log(), arb(X).log()
    a, b = top - arb(m).log(), bottom - arb(m).log()
    small = 2 * (1 / a + (a / b).log()) / phi
    large = (log_y / top).log() / phi + (1 / top + 2 / top**2) / 840
    return small + large


def missed(r, log_y):
    """For an odd subgroup, 4 has odd order and the other bases are squares."""
    # Bound the cumulative count by successively tighter projections.
    left = X
    value = arb(0)
    for j in range(2, r + 1):
        m = 8 * prod(ODD[: j - 1])
        weight = arb(3) / 2**j
        if j == r:
            top = log_y - arb(m).log()
            value += weight * (1 / top + (top / (arb(left).log() - arb(m).log())).log())
            break
        right = m * ODD[j - 1] ** 2
        if right > left:
            assert m < left and arb(right).log() < log_y
            value += (
                weight
                * (
                    (arb(right).log() - arb(m).log()) / (arb(left).log() - arb(m).log())
                ).log()
            )
            left = right
    return value


def signed_bound(r, log_y, large):
    """Account for the guaranteed extra strikes at p = 5 mod 8."""
    m = 8 * prod(ODD[: r - 1])
    phi = 4 * prod(p - 1 for p in ODD[: r - 1])
    actions = {}
    for a in range(1, m, 2):
        if gcd(a, m) != 1:
            continue
        all_squares = all(jacobi(b, a) == 1 for b in BASES[1:r])
        actions[a] = 1 if not all_squares else (2 if a % 8 == 5 else 0)
    assert len(actions) == phi and m <= K
    top, bottom = arb(T).log(), arb(X).log()
    main = (log_y / top).log()
    error = (1 / top + 2 / top**2) / 840
    early = ((top + 1 / (5 * top)) / (bottom - 1 / (5 * bottom))).log()
    deficit = sum(1 - e for e in actions.values()) * main / phi
    deficit += sum(abs(1 - e) for e in actions.values()) * error
    extra = 2 * large / K ** (r - 2)
    for p in prime_range(3, K):
        if m % p == 0:
            count = sum(e for a, e in actions.items() if a % p == 1)
            projected = count * (main / phi + error)
        elif m * p <= K:
            projected = sum(actions.values()) * (main / (phi * (p - 1)) + error)
        else:
            projected = 2 * (main / (p - 1) + error)
        extra += projected * (p - 1) / (p**r - 1)
    return early + deficit + extra + arb(1) / T


def upper_bounds():
    log_y = arb(10).log() * 50_100_000
    log_x = arb(X).log()
    large = (2 + arb(K).log() + 4 / log_x + 4 * (log_y / log_x).log()) / K
    weights = [(p, progression(p, p - 1, log_y)) for p in prime_range(3, K)]
    for r in RANKS:
        if r <= 4:
            print(
                "rank, signed multiplier",
                r,
                signed_bound(r, log_y, large).exp().str(10),
            )
            continue
        extra = large / K ** (r - 2)
        for p, value in weights:
            extra += value * (p - 1) / (p**r - 1)
        missing = missed(r, log_y)
        multiplier = (missing + extra + arb(1) / X).exp()
        print(
            "rank, missed, primitive, multiplier",
            r,
            missing.str(10),
            extra.str(10),
            multiplier.str(10),
        )


def complete_periods():
    """Count strikes directly on small complete periods, including odd orders."""
    checked = 0
    for r in (2, 3, 4):
        bases = BASES[:r]
        for p in prime_range(3, 23):
            if any(b % p == 0 for b in bases):
                continue
            group = {1}
            for b in bases:
                group = {x * pow(b, j, p) % p for x in group for j in range(p - 1)}
            m = len(group)
            odd = m
            while odd % 2 == 0:
                odd //= 2
            hits = total = 0
            table = [[pow(b, e, p) for e in range(m)] for b in bases]
            for exponents in product(range(m), repeat=r):
                if gcd(odd, *exponents) != 1:
                    continue
                total += 1
                hits += prod(row[e] for row, e in zip(table, exponents)) % p == p - 1
            lhs = hits * m
            rhs = total if m % 2 == 0 else 0
            for ell in prime_range(3, max(3, odd)):
                if odd % ell == 0:
                    lhs *= ell**r - 1
                    rhs *= ell**r - ell
            assert lhs == rhs
            checked += 1
    print("complete periods", checked)


def fresh_interval():
    primes = prime_range(X + 1, X + 2**18)
    counts = [0] * (len(BASES) + 1)
    for p in primes:
        if p % 8 == 5:
            continue
        for r, b in enumerate(BASES[1:], 2):
            if jacobi(b, p) != 1:
                break
            counts[r] += 1
    print(
        "fresh primes",
        len(primes),
        "necessary odd-order counts",
        [(r, counts[r]) for r in RANKS],
    )


def reduced():
    """Exercise the fixed base-three certificate and count actual primes."""
    rng = Random(670183)
    wheel = primorial(4096)
    for r in (2, 3, 4, 5, 8, 12):
        limits = [140 // ((r - 1) * p.bit_length()) for p in ODD[: r - 1]]
        seen = set()
        survivors = primes = 0
        while len(seen) < 2048:
            exponents = (rng.randrange(72, 144), *(rng.randint(1, hi) for hi in limits))
            common = gcd(*exponents)
            if common & (common - 1) or exponents in seen:
                continue
            seen.add(exponents)
            n = 1 + prod(b**e for b, e in zip(BASES, exponents))
            two_part = (n - 1) & (1 - n)
            assert n % 12 == 5 and n - 1 < two_part**2
            passing = powmod(3, (n - 1) // 2, n) == n - 1
            assert passing == bool(fmpz(n).is_prime())
            survivors += mp_gcd(n, wheel) == 1
            primes += passing
        print("rank, inputs, survivors, primes", r, len(seen), survivors, primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.prec = 144
    start = process_time()
    upper_bounds()
    complete_periods()
    fresh_interval()
    reduced()
    print("CPU seconds", round(process_time() - start, 3))
